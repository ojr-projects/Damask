"""Frozen top-order signatures, decoy panels, and cluster-aware transfer projection.

Implements §6 and §7 step 1 of ``docs/SIGNATURE_TRANSFER_PLAN.md``:

- :func:`build_signature`: computes per-mask pure top-order log-linear
  interaction vectors ``v = P_r(log p_X - log p_Y)`` (contrast),
  ``P_r(log p_fwd - log p_rc)`` (strand), or ``P_r(log p_X)`` (state, explicitly
  labelled as genome-wide dominated) using :func:`damask.ipf.top_interaction`.
  Captures unit-level delete-one jackknife covariance, split-half cosine
  reproducibility (overall and antisymmetric for ``order >= 3`` palindromic
  masks), strict no-pseudocount support flags, source-derived permutation
  decoys, and SHA-256 content-hash provenance.
- :func:`save_signature` / :func:`load_signature`: strict RFC-8259 versioned
  JSON persistence with mandatory content-hash verification on load.
- :func:`project_signature` / :func:`project_signatures`: projects frozen unit
  directions ``w = v / ||v||`` (or ``v_- / ||v_-||`` onto strand targets) onto
  a target corpus under the **broad null** (``theta = 0`` while arbitrary
  lower-order shifts and orthogonal top-order structure are allowed), using
  cluster-aware delete-one jackknife inference with Satterthwaite degrees of
  freedom, a separately budgeted omnibus test, Holm FWER adjustment across all
  tested ``(signature, mask)`` pairs, and unpooled mandatory/reference decoy
  ranking.

Design invariants:
- No pseudocounts: centring couples every cell, so any cell below
  ``min_cell_count`` (or producing a zero delete-one total) marks the entire
  mask ``status="untested"`` (``untested_reason="sparse_support"``).
- ``min_cell_count`` default is ``15`` (chosen via dev simulation on skewed
  ``0.44/0.40/0.08/0.08`` lower-order tables, 20 units, ``n=600`` replicates,
  dev seeds ``2000..2020``: ``5 -> size 0.0480 [0.032, 0.069], cov 0.9520``,
  ``10 -> size 0.0391 [0.024, 0.059], cov 0.9609``,
  ``15 -> size 0.0256 [0.013, 0.044], cov 0.9744``,
  ``20 -> size 0.0323 [0.017, 0.055], cov 0.9677``; ``15`` provides clean
  headroom against Jensen log-ratio bias with zero pseudocounts).
- Never whiten or rotate source and target separately.
- Never modify existing scan statistics or result schemas.
"""

from __future__ import annotations

import functools
import hashlib
import json
import math
import subprocess
from collections.abc import Hashable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

import numpy as np
from scipy import stats as sp_stats

import damask
from damask import calibration, counting, ipf, surrogates
from damask.masks import build_rc_word_perm, format_sparse_word
from damask.types import ALPHABET_SIZE, BASE_CHARS, Corpus, Mask, StrandMode

SIGNATURE_SCHEMA_VERSION = "damask.signature.v1"
DEFAULT_MIN_CELL_COUNT = 15
DEFAULT_MIN_UNITS = 6
DEFAULT_MIN_EFFECTIVE_UNITS = 6.0
DEFAULT_MAX_UNIT_SHARE = 0.35
DEFAULT_MIN_ANTISYM_SHARE = 0.05
DEFAULT_MIN_ANTISYM_REPRO = 0.50
_TIE_RTOL = 1e-12
_TIE_ATOL = 1e-15

SignatureKind = Literal["state", "contrast", "strand"]
RankStat = Literal["abs_cos", "abs_theta", "abs_t"]
DecoyMethod = Literal["column_permute_within_class", "within_seq_base_shuffle"]


# ---------------------------------------------------------------------------
# Provenance & strict JSON helpers
# ---------------------------------------------------------------------------
def _git_commit(repo_root: Path | None = None) -> str:
    root = Path(__file__).resolve().parents[2] if repo_root is None else Path(repo_root)
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=root,
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
        return out or "unknown"
    except Exception:
        return "unknown"


def _git_dirty(repo_root: Path | None = None) -> bool | None:
    root = Path(__file__).resolve().parents[2] if repo_root is None else Path(repo_root)
    try:
        proc = subprocess.run(
            [
                "git",
                "status",
                "--porcelain",
                "--untracked-files=all",
                "--",
                "src",
                "CMakeLists.txt",
                "pyproject.toml",
                "scripts",
            ],
            cwd=root,
            capture_output=True,
            text=True,
            check=False,
        )
    except Exception:
        return None
    if proc.returncode != 0:
        return None
    return bool(proc.stdout.strip())


def _canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(
        _sanitize_json(obj),
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")


def _sanitize_json(obj: Any) -> Any:
    if isinstance(obj, bool):
        return obj
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        fv = float(obj)
        return fv if math.isfinite(fv) else None
    if isinstance(obj, np.ndarray):
        return _sanitize_json(obj.tolist())
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    return obj


def _restore_float_array(raw: Any, shape: tuple[int, ...] | None = None) -> np.ndarray:
    def _conv(x: Any) -> Any:
        if x is None:
            return float("nan")
        if isinstance(x, list):
            return [_conv(v) for v in x]
        return float(x)

    arr = np.asarray(_conv(raw), dtype=np.float64)
    if shape is not None:
        arr = arr.reshape(shape)
    return arr


def _sha256_inputs(
    corpus: Corpus,
    unit_ids: Sequence[Hashable] | None,
    labels: np.ndarray | None,
    masks: Sequence[Mask],
    kind: str,
) -> str:
    h = hashlib.sha256()
    h.update(corpus.concat_bases.tobytes())
    h.update(corpus.offsets.tobytes())
    h.update(corpus.strand_mode.encode("utf-8"))
    h.update(kind.encode("utf-8"))
    if labels is not None:
        h.update(np.asarray(labels, dtype=np.int32).tobytes())
    if unit_ids is not None:
        for uid in unit_ids:
            h.update(str(uid).encode("utf-8"))
            h.update(b"\x00")
    for m in masks:
        h.update(",".join(str(p) for p in m.positions).encode("utf-8"))
        h.update(b";")
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Subspace geometry helpers (P_r, antisymmetric projection, random directions)
# ---------------------------------------------------------------------------
def _center_vec(raw_vec: np.ndarray, order: int) -> np.ndarray:
    return ipf.top_interaction(raw_vec.reshape((ALPHABET_SIZE,) * order)).ravel()


def _antisymmetric_part(vec: np.ndarray, order: int) -> np.ndarray:
    rc_perm = build_rc_word_perm(order)
    return 0.5 * (vec - vec[rc_perm])


def _normalize(vec: np.ndarray) -> tuple[np.ndarray, float]:
    nrm = float(np.linalg.norm(vec))
    if not math.isfinite(nrm) or nrm <= 0.0:
        return np.full_like(vec, np.nan, dtype=np.float64), 0.0
    return (vec / nrm).astype(np.float64), nrm


def _cosine(a: np.ndarray, b: np.ndarray) -> float:
    na = float(np.linalg.norm(a))
    nb = float(np.linalg.norm(b))
    if not (math.isfinite(na) and math.isfinite(nb)) or na <= 0.0 or nb <= 0.0:
        return float("nan")
    val = float(np.dot(a, b) / (na * nb))
    return float(max(-1.0, min(1.0, val)))


SubspaceKind = Literal["full", "antisymmetric", "symmetric"]


@functools.lru_cache(maxsize=16)
def _interaction_basis(
    order: int,
    antisymmetric: bool = False,
    subspace: SubspaceKind | None = None,
) -> np.ndarray:
    """Orthonormal basis Q of shape (4^r, d) for V_r, V_r^-, or V_r^+."""
    eff_sub: SubspaceKind = ("antisymmetric" if antisymmetric else "full") if subspace is None else subspace
    if eff_sub not in ("full", "antisymmetric", "symmetric"):
        raise ValueError(f"Invalid subspace: {eff_sub!r}")
    n_words = ALPHABET_SIZE ** order
    # Apply P_r to I_{4^r} via tensor-axis centering.
    eye = np.eye(n_words, dtype=np.float64).reshape((n_words,) + (ALPHABET_SIZE,) * order)
    for ax in range(1, order + 1):
        eye -= eye.mean(axis=ax, keepdims=True)
    proj = eye.reshape(n_words, n_words)
    if eff_sub == "antisymmetric":
        rc_perm = build_rc_word_perm(order)
        proj = 0.5 * (proj - proj[:, rc_perm])
    elif eff_sub == "symmetric":
        rc_perm = build_rc_word_perm(order)
        proj = 0.5 * (proj + proj[:, rc_perm])
    # Eigendecompose symmetric projector (eigenvalues are strictly 0 or 1).
    sym = 0.5 * (proj + proj.T)
    vals, vecs = np.linalg.eigh(sym)
    keep = vals > 0.5
    q = np.ascontiguousarray(vecs[:, keep], dtype=np.float64)
    q.setflags(write=False)
    return q


def _draw_random_unit_directions(
    order: int,
    antisymmetric: bool = False,
    n_draws: int = 1000,
    seed: int = 0,
    *,
    subspace: SubspaceKind | None = None,
) -> np.ndarray:
    """Draw ``n_draws`` isotropic unit vectors in V_r, V_r^-, or V_r^+, shape (n_draws, 4^r)."""
    q = _interaction_basis(order, antisymmetric=antisymmetric, subspace=subspace)
    d = q.shape[1]
    if n_draws <= 0 or d == 0:
        return np.empty((0, ALPHABET_SIZE ** order), dtype=np.float64)
    rng = np.random.default_rng(seed)
    z = rng.standard_normal((n_draws, d))
    z /= np.linalg.norm(z, axis=1, keepdims=True)
    return z @ q.T


# ---------------------------------------------------------------------------
# Dataclasses
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class SignatureMaskEntry:
    """Per-mask frozen top-order signature estimate, uncertainty, support, and source decoys."""

    mask: Mask
    order: int
    is_palindromic: bool
    status: Literal["tested", "untested"]
    untested_reason: str | None
    raw_vector: np.ndarray                 # float64, shape (4^r,)
    norm: float
    antisymmetric_vector: np.ndarray | None  # float64, shape (4^r,) when palindromic
    antisymmetric_norm: float | None
    antisymmetric_share: float | None
    covariance: np.ndarray | None          # float64, shape (4^r, 4^r) when order <= 4 and tested
    n_units: int
    n_units_x: int
    n_units_y: int
    effective_n_units: float
    effective_n_units_x: float
    effective_n_units_y: float
    max_unit_share: float
    split_half_cosine_median: float
    split_half_cosine_iqr: float
    antisymmetric_split_half_cosine_median: float | None
    min_cell_count: int
    min_observed_cell: int
    support_mask: np.ndarray               # bool, shape (4^r,)
    decoy_method: DecoyMethod | None
    decoy_seed: int | None
    permuted_source_decoys: np.ndarray | None  # float64, shape (N_decoy, 4^r), unit-norm vectors

    def to_payload(self) -> dict[str, Any]:
        return {
            "mask": list(self.mask.positions),
            "order": int(self.order),
            "is_palindromic": bool(self.is_palindromic),
            "status": self.status,
            "untested_reason": self.untested_reason,
            "raw_vector": _sanitize_json(self.raw_vector),
            "norm": _sanitize_json(self.norm),
            "antisymmetric_vector": (
                None if self.antisymmetric_vector is None else _sanitize_json(self.antisymmetric_vector)
            ),
            "antisymmetric_norm": (
                None if self.antisymmetric_norm is None else _sanitize_json(self.antisymmetric_norm)
            ),
            "antisymmetric_share": (
                None if self.antisymmetric_share is None else _sanitize_json(self.antisymmetric_share)
            ),
            "covariance": None if self.covariance is None else _sanitize_json(self.covariance),
            "n_units": int(self.n_units),
            "n_units_x": int(self.n_units_x),
            "n_units_y": int(self.n_units_y),
            "effective_n_units": _sanitize_json(self.effective_n_units),
            "effective_n_units_x": _sanitize_json(self.effective_n_units_x),
            "effective_n_units_y": _sanitize_json(self.effective_n_units_y),
            "max_unit_share": _sanitize_json(self.max_unit_share),
            "split_half_cosine_median": _sanitize_json(self.split_half_cosine_median),
            "split_half_cosine_iqr": _sanitize_json(self.split_half_cosine_iqr),
            "antisymmetric_split_half_cosine_median": (
                None
                if self.antisymmetric_split_half_cosine_median is None
                else _sanitize_json(self.antisymmetric_split_half_cosine_median)
            ),
            "min_cell_count": int(self.min_cell_count),
            "min_observed_cell": int(self.min_observed_cell),
            "support_mask": [bool(x) for x in self.support_mask.tolist()],
            "decoy_method": self.decoy_method,
            "decoy_seed": self.decoy_seed,
            "permuted_source_decoys": (
                None if self.permuted_source_decoys is None else _sanitize_json(self.permuted_source_decoys)
            ),
        }

    @classmethod
    def from_payload(cls, d: dict[str, Any]) -> SignatureMaskEntry:
        order = int(d["order"])
        n_words = ALPHABET_SIZE ** order
        return cls(
            mask=Mask(tuple(int(p) for p in d["mask"])),
            order=order,
            is_palindromic=bool(d["is_palindromic"]),
            status=d["status"],
            untested_reason=d["untested_reason"],
            raw_vector=_restore_float_array(d["raw_vector"], (n_words,)),
            norm=float("nan") if d["norm"] is None else float(d["norm"]),
            antisymmetric_vector=(
                None
                if d["antisymmetric_vector"] is None
                else _restore_float_array(d["antisymmetric_vector"], (n_words,))
            ),
            antisymmetric_norm=(
                None if d["antisymmetric_norm"] is None else float(d["antisymmetric_norm"])
            ),
            antisymmetric_share=(
                None if d["antisymmetric_share"] is None else float(d["antisymmetric_share"])
            ),
            covariance=(
                None
                if d["covariance"] is None
                else _restore_float_array(d["covariance"], (n_words, n_words))
            ),
            n_units=int(d["n_units"]),
            n_units_x=int(d["n_units_x"]),
            n_units_y=int(d["n_units_y"]),
            effective_n_units=float("nan") if d["effective_n_units"] is None else float(d["effective_n_units"]),
            effective_n_units_x=float("nan") if d["effective_n_units_x"] is None else float(d["effective_n_units_x"]),
            effective_n_units_y=float("nan") if d["effective_n_units_y"] is None else float(d["effective_n_units_y"]),
            max_unit_share=float("nan") if d["max_unit_share"] is None else float(d["max_unit_share"]),
            split_half_cosine_median=(
                float("nan")
                if d["split_half_cosine_median"] is None
                else float(d["split_half_cosine_median"])
            ),
            split_half_cosine_iqr=(
                float("nan")
                if d["split_half_cosine_iqr"] is None
                else float(d["split_half_cosine_iqr"])
            ),
            antisymmetric_split_half_cosine_median=(
                None
                if d["antisymmetric_split_half_cosine_median"] is None
                else float(d["antisymmetric_split_half_cosine_median"])
            ),
            min_cell_count=int(d["min_cell_count"]),
            min_observed_cell=int(d["min_observed_cell"]),
            support_mask=np.asarray(d["support_mask"], dtype=bool),
            decoy_method=d["decoy_method"],
            decoy_seed=d["decoy_seed"],
            permuted_source_decoys=(
                None
                if d["permuted_source_decoys"] is None
                else _restore_float_array(d["permuted_source_decoys"])
            ),
        )


@dataclass(frozen=True)
class FrozenSignature:
    """Versioned, content-hashed frozen signature across one or more masks."""

    schema_version: str
    name: str
    kind: SignatureKind
    label_note: str
    alphabet: tuple[str, ...]
    axis_order: str
    strand_mode: StrandMode
    sign_convention: str
    unit_kind: str
    entries: tuple[SignatureMaskEntry, ...]
    input_hash: str
    git_commit: str
    git_dirty: bool | None
    seed: int
    damask_version: str
    content_hash: str

    def _payload_without_hash(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "name": self.name,
            "kind": self.kind,
            "label_note": self.label_note,
            "alphabet": list(self.alphabet),
            "axis_order": self.axis_order,
            "strand_mode": self.strand_mode,
            "sign_convention": self.sign_convention,
            "unit_kind": self.unit_kind,
            "entries": [e.to_payload() for e in self.entries],
            "input_hash": self.input_hash,
            "git_commit": self.git_commit,
            "git_dirty": self.git_dirty,
            "seed": int(self.seed),
            "damask_version": self.damask_version,
        }

    def compute_content_hash(self) -> str:
        return hashlib.sha256(_canonical_json_bytes(self._payload_without_hash())).hexdigest()

    def verify_integrity(self) -> None:
        actual = self.compute_content_hash()
        if actual != self.content_hash:
            raise ValueError(
                f"Signature {self.name!r} content hash mismatch: "
                f"stored={self.content_hash}, computed={actual}"
            )

    def to_payload(self) -> dict[str, Any]:
        out = self._payload_without_hash()
        out["content_hash"] = self.content_hash
        return out

    def entry_for_mask(self, mask: Mask) -> SignatureMaskEntry:
        for e in self.entries:
            if e.mask == mask:
                return e
        raise KeyError(f"Mask {mask.positions} not found in signature {self.name!r}")

    @classmethod
    def from_payload(cls, d: dict[str, Any]) -> FrozenSignature:
        if d.get("schema_version") != SIGNATURE_SCHEMA_VERSION:
            raise ValueError(
                f"Unsupported signature schema_version {d.get('schema_version')!r}; "
                f"expected {SIGNATURE_SCHEMA_VERSION!r}"
            )
        sig = cls(
            schema_version=str(d["schema_version"]),
            name=str(d["name"]),
            kind=d["kind"],
            label_note=str(d.get("label_note", "")),
            alphabet=tuple(str(c) for c in d["alphabet"]),
            axis_order=str(d["axis_order"]),
            strand_mode=d["strand_mode"],
            sign_convention=str(d["sign_convention"]),
            unit_kind=str(d["unit_kind"]),
            entries=tuple(SignatureMaskEntry.from_payload(e) for e in d["entries"]),
            input_hash=str(d["input_hash"]),
            git_commit=str(d["git_commit"]),
            git_dirty=d["git_dirty"],
            seed=int(d["seed"]),
            damask_version=str(d["damask_version"]),
            content_hash=str(d["content_hash"]),
        )
        sig.verify_integrity()
        return sig


@dataclass(frozen=True)
class DecoyFamilyRank:
    """Unpooled rank statistic for one decoy family."""

    family: Literal["permuted_source", "unrelated_assays", "random_directions"]
    rank_stat: RankStat
    n_decoys: int
    n_ge: int
    rank_p: float
    method: str | None = None
    observed_stat: float = float("nan")
    decoy_max_stat: float = float("nan")
    decoy_median_stat: float = float("nan")


@dataclass(frozen=True)
class ProjectionResult:
    """Projection result for one ``(signature, mask)`` pair on a target corpus."""

    signature_name: str
    signature_kind: SignatureKind
    target_kind: SignatureKind
    mask: Mask
    status: Literal["tested", "untested"]
    untested_reason: str | None
    used_antisymmetric: bool
    theta: float
    se_theta: float
    ci_low: float
    ci_high: float
    t_stat: float
    df: float
    p_value: float
    p_adj: float
    alignment_cos: float
    target_norm: float
    n_units: int
    effective_n_units: float
    max_unit_share: float
    omnibus_stat: float
    omnibus_p: float
    omnibus_p_adj: float
    decoy_ranks: dict[str, DecoyFamilyRank]
    transfer_claim_supported: bool
    transfer_claim_reasons: tuple[str, ...]
    ci_note: str = "Interval reflects target sampling uncertainty only; source direction w is fixed."
    alignment_note: str = "Sample alignment cos(w, u_hat) is shrunk towards zero by target estimation noise."
    alpha: float = 0.05
    decoy_alpha: float = 0.05
    rank_stat: RankStat = "abs_cos"

    def to_dict(self) -> dict[str, Any]:
        return _sanitize_json(
            {
                "signature_name": self.signature_name,
                "signature_kind": self.signature_kind,
                "target_kind": self.target_kind,
                "mask": list(self.mask.positions),
                "status": self.status,
                "untested_reason": self.untested_reason,
                "used_antisymmetric": self.used_antisymmetric,
                "theta": self.theta,
                "se_theta": self.se_theta,
                "ci_low": self.ci_low,
                "ci_high": self.ci_high,
                "t_stat": self.t_stat,
                "df": self.df,
                "p_value": self.p_value,
                "p_adj": self.p_adj,
                "alignment_cos": self.alignment_cos,
                "target_norm": self.target_norm,
                "n_units": self.n_units,
                "effective_n_units": self.effective_n_units,
                "max_unit_share": self.max_unit_share,
                "omnibus_stat": self.omnibus_stat,
                "omnibus_p": self.omnibus_p,
                "omnibus_p_adj": self.omnibus_p_adj,
                "decoy_ranks": {
                    k: {
                        "family": v.family,
                        "rank_stat": v.rank_stat,
                        "n_decoys": v.n_decoys,
                        "n_ge": v.n_ge,
                        "rank_p": v.rank_p,
                        "method": v.method,
                        "observed_stat": v.observed_stat,
                        "decoy_max_stat": v.decoy_max_stat,
                        "decoy_median_stat": v.decoy_median_stat,
                    }
                    for k, v in self.decoy_ranks.items()
                },
                "transfer_claim_supported": self.transfer_claim_supported,
                "transfer_claim_reasons": list(self.transfer_claim_reasons),
                "ci_note": self.ci_note,
                "alignment_note": self.alignment_note,
                "alpha": self.alpha,
                "decoy_alpha": self.decoy_alpha,
                "rank_stat": self.rank_stat,
            }
        )


# ---------------------------------------------------------------------------
# Unit-level counting helpers (strictly pairing strands & duplicate unit_ids)
# ---------------------------------------------------------------------------
def _unit_stats(counts: np.ndarray) -> tuple[int, float, float]:
    """Return ``(n_units, effective_n_units, max_unit_share)`` from row sums."""
    row_sums = counts.sum(axis=1).astype(np.float64)
    pos = row_sums > 0.0
    row_sums = row_sums[pos]
    n_u = int(row_sums.size)
    if n_u == 0:
        return 0, 0.0, 1.0
    tot = float(row_sums.sum())
    if tot <= 0.0:
        return 0, 0.0, 1.0
    s = row_sums / tot
    eff = float(1.0 / float(np.dot(s, s)))
    return n_u, eff, float(np.max(s))


def _satterthwaite_df_from_shares(row_sums: np.ndarray) -> float:
    """Effective df for weighted independent unit sum: (sum s_g^2)^2 / sum s_g^4 - 1."""
    rs = np.asarray(row_sums, dtype=np.float64)
    rs = rs[rs > 0.0]
    if rs.size < 2:
        return 1.0
    s = rs / float(rs.sum())
    s2 = s * s
    num = float(s2.sum()) ** 2
    den = float(np.dot(s2, s2))
    if den <= 0.0:
        return 1.0
    return max(1.0, (num / den) - 1.0)


def _aggregate_by_unit_ids(
    seq_counts: np.ndarray,
    unit_ids: Sequence[Hashable] | None,
) -> tuple[np.ndarray, list[str]]:
    """Sum sequence-level count rows sharing the same ``unit_id`` into one unit row."""
    n_seqs, n_words = seq_counts.shape
    if unit_ids is None:
        return seq_counts.astype(np.float64, copy=False), [str(i) for i in range(n_seqs)]
    if len(unit_ids) != n_seqs:
        raise ValueError(f"unit_ids length {len(unit_ids)} != corpus.n_seqs {n_seqs}")
    uid_to_idx: dict[Hashable, int] = {}
    ordered_labels: list[str] = []
    idx_map = np.empty(n_seqs, dtype=np.int64)
    for i, uid in enumerate(unit_ids):
        if uid not in uid_to_idx:
            uid_to_idx[uid] = len(ordered_labels)
            ordered_labels.append(str(uid))
        idx_map[i] = uid_to_idx[uid]
    n_u = len(ordered_labels)
    out = np.zeros((n_u, n_words), dtype=np.float64)
    np.add.at(out, idx_map, seq_counts.astype(np.float64, copy=False))
    return out, ordered_labels


def _count_per_seq_mask(corpus: Corpus, mask: Mask) -> np.ndarray:
    """Return per-sequence counts of shape ``(n_seqs, 4^r)`` using fast C++/NumPy counting."""
    n_words = ALPHABET_SIZE ** mask.order
    if corpus.n_seqs == 0:
        return np.empty((0, n_words), dtype=np.float64)
    bt = counting.count_mask_blocks(
        corpus,
        mask,
        block_unit="sequence",
        max_blocks=max(corpus.n_seqs, 1),
    )
    return bt.block_counts.reshape(corpus.n_seqs, n_words).astype(np.float64, copy=False)


def _count_unit_matrices(
    corpus: Corpus,
    mask: Mask,
    *,
    kind: SignatureKind,
    unit_ids: Sequence[Hashable] | None = None,
    unit_mode: Literal["sequence", "block"] = "sequence",
    block_size: int = 50_000,
    max_blocks: int = 256,
    labels: np.ndarray | None = None,
    label_x: int = 1,
    label_y: int = 0,
) -> tuple[np.ndarray, np.ndarray | None, list[str]]:
    """Return ``(counts_x, counts_y_or_none, unit_labels)`` with strict unit pairing.

    For ``kind == 'strand'``, ``counts_x`` is forward-strand counts and
    ``counts_y`` is reverse-complement counts for the **same** units (so both
    strands of every unit always stay paired on the same row index).
    """
    n_words = ALPHABET_SIZE ** mask.order

    if kind == "strand":
        if corpus.strand_mode != "single":
            raise ValueError("kind='strand' requires corpus.strand_mode == 'single'")
        rc_perm = build_rc_word_perm(mask.order)
        if unit_mode == "block":
            if unit_ids is not None:
                raise ValueError("Pass either unit_ids or unit_mode='block', not both")
            bt_fwd = counting.count_mask_blocks(
                corpus, mask, block_unit="chunk", block_size=block_size, max_blocks=max_blocks
            )
            c_fwd = bt_fwd.block_counts.reshape(bt_fwd.n_blocks, n_words).astype(np.float64)
            if mask.is_palindromic:
                c_rc = c_fwd[:, rc_perm]
            else:
                bt_mir = counting.count_mask_blocks(
                    corpus, mask.mirror(), block_unit="chunk", block_size=block_size, max_blocks=max_blocks
                )
                c_rc = bt_mir.block_counts.reshape(bt_mir.n_blocks, n_words)[:, rc_perm].astype(np.float64)
            u_labels = [f"blk_{i}" for i in range(bt_fwd.n_blocks)]
            return c_fwd, c_rc, u_labels
        # Sequence / explicit unit_ids mode.
        seq_fwd = _count_per_seq_mask(corpus, mask)
        if mask.is_palindromic:
            seq_rc = seq_fwd[:, rc_perm]
        else:
            seq_rc = _count_per_seq_mask(corpus, mask.mirror())[:, rc_perm]
        c_fwd, u_labels = _aggregate_by_unit_ids(seq_fwd, unit_ids)
        c_rc, _ = _aggregate_by_unit_ids(seq_rc, unit_ids)
        return c_fwd, c_rc, u_labels

    if kind == "state":
        if unit_mode == "block":
            if unit_ids is not None:
                raise ValueError("Pass either unit_ids or unit_mode='block', not both")
            bt = counting.count_mask_blocks(
                corpus, mask, block_unit="chunk", block_size=block_size, max_blocks=max_blocks
            )
            c_x = bt.block_counts.reshape(bt.n_blocks, n_words).astype(np.float64)
            return c_x, None, [f"blk_{i}" for i in range(bt.n_blocks)]
        seq_c = _count_per_seq_mask(corpus, mask)
        c_x, u_labels = _aggregate_by_unit_ids(seq_c, unit_ids)
        return c_x, None, u_labels

    # kind == "contrast"
    lbl = corpus.labels if labels is None else np.asarray(labels, dtype=np.int32)
    if lbl is None:
        raise ValueError("kind='contrast' requires labels on corpus or labels=... argument")
    if lbl.shape != (corpus.n_seqs,):
        raise ValueError(f"labels shape {lbl.shape} != ({corpus.n_seqs},)")
    mask_x = lbl == label_x
    mask_y = lbl == label_y
    if not np.any(mask_x) or not np.any(mask_y):
        raise ValueError(
            f"kind='contrast' requires non-empty classes label_x={label_x} and label_y={label_y}"
        )
    if unit_mode == "block":
        if unit_ids is not None:
            raise ValueError("Pass either unit_ids or unit_mode='block', not both")
        cx_corp = corpus.take(np.flatnonzero(mask_x), keep_strata=False)
        cy_corp = corpus.take(np.flatnonzero(mask_y), keep_strata=False)
        bt_x = counting.count_mask_blocks(
            cx_corp, mask, block_unit="chunk", block_size=block_size, max_blocks=max_blocks
        )
        bt_y = counting.count_mask_blocks(
            cy_corp, mask, block_unit="chunk", block_size=block_size, max_blocks=max_blocks
        )
        c_x = bt_x.block_counts.reshape(bt_x.n_blocks, n_words).astype(np.float64)
        c_y = bt_y.block_counts.reshape(bt_y.n_blocks, n_words).astype(np.float64)
        return c_x, c_y, [f"x_{i}" for i in range(bt_x.n_blocks)] + [f"y_{i}" for i in range(bt_y.n_blocks)]

    seq_c = _count_per_seq_mask(corpus, mask)
    uids_x = None if unit_ids is None else [unit_ids[i] for i in np.flatnonzero(mask_x).tolist()]
    uids_y = None if unit_ids is None else [unit_ids[i] for i in np.flatnonzero(mask_y).tolist()]
    c_x, lx = _aggregate_by_unit_ids(seq_c[mask_x], uids_x)
    c_y, ly = _aggregate_by_unit_ids(seq_c[mask_y], uids_y)
    # Refuse silently splitting the same unit across classes if user named unit_ids?
    # Note: identical unit_id across X and Y is valid for paired designs (e.g. same gene in two conditions),
    # whereas duplicates within a class are strictly summed above.
    return c_x, c_y, lx + ly


# ---------------------------------------------------------------------------
# Source decoys (column permutation or within-sequence base shuffle)
# ---------------------------------------------------------------------------
def _make_permuted_source_corpus(
    corpus: Corpus,
    *,
    kind: SignatureKind,
    aligned: bool,
    labels: np.ndarray | None,
    seed: int,
) -> tuple[Corpus, DecoyMethod]:
    lengths = corpus.lengths
    all_equal = bool(lengths.size > 0 and np.all(lengths == lengths[0]))
    if aligned and all_equal:
        # Column permutation within class (or across all sequences for state/strand).
        rng = np.random.default_rng(seed)
        L = int(lengths[0])
        mat = corpus.concat_bases.reshape(corpus.n_seqs, L).copy()
        if kind == "contrast" and labels is not None:
            for lv in np.unique(labels).tolist():
                rows = np.flatnonzero(labels == lv)
                if rows.size <= 1:
                    continue
                for col in range(L):
                    perm = rng.permutation(rows.size)
                    mat[rows, col] = mat[rows[perm], col]
        else:
            for col in range(L):
                perm = rng.permutation(corpus.n_seqs)
                mat[:, col] = mat[perm, col]
        perm_corp = Corpus(
            concat_bases=mat.ravel(),
            offsets=corpus.offsets.copy(),
            seq_ids=corpus.seq_ids,
            strand_mode=corpus.strand_mode,
            labels=None if labels is None else labels.copy(),
            covariates=None if corpus.covariates is None else corpus.covariates.copy(),
            strata=None if corpus.strata is None else corpus.strata.copy(),
        )
        return perm_corp, "column_permute_within_class"

    # Otherwise: within-sequence base shuffle (clearly labelled).
    shuf = surrogates.generate_within_seq_base_shuffle_surrogate(corpus, seed=seed)
    return shuf, "within_seq_base_shuffle"


# ---------------------------------------------------------------------------
# Split-half reproducibility & delete-one jackknife covariance
# ---------------------------------------------------------------------------
def _raw_vector_from_totals(
    t_x: np.ndarray,
    t_y: np.ndarray | None,
    order: int,
    kind: SignatureKind,
) -> np.ndarray:
    log_x = np.log(t_x)
    if kind == "state":
        return _center_vec(log_x, order)
    assert t_y is not None
    return _center_vec(log_x - np.log(t_y), order)


def _split_half_reproducibility(
    c_x: np.ndarray,
    c_y: np.ndarray | None,
    order: int,
    kind: SignatureKind,
    is_palindromic: bool,
    *,
    n_splits: int = 20,
    seed: int = 0,
) -> tuple[float, float, float | None]:
    rng = np.random.default_rng(seed)
    paired = kind == "strand"
    cos_all: list[float] = []
    cos_anti: list[float] = []

    gx = c_x.shape[0]
    gy = 0 if c_y is None else c_y.shape[0]
    if gx < 2 or (kind == "contrast" and gy < 2):
        return float("nan"), float("nan"), (float("nan") if (is_palindromic and order >= 3) else None)

    for _ in range(n_splits):
        px = rng.permutation(gx)
        hx = gx // 2
        x1 = c_x[px[:hx]].sum(axis=0)
        x2 = c_x[px[hx:]].sum(axis=0)
        if kind == "state":
            y1 = y2 = None
            if np.any(x1 <= 0.0) or np.any(x2 <= 0.0):
                continue
        elif paired:
            assert c_y is not None
            # Keep both strands of every unit in the SAME half!
            y1 = c_y[px[:hx]].sum(axis=0)
            y2 = c_y[px[hx:]].sum(axis=0)
            if np.any(x1 <= 0.0) or np.any(x2 <= 0.0) or np.any(y1 <= 0.0) or np.any(y2 <= 0.0):
                continue
        else:
            assert c_y is not None
            py = rng.permutation(gy)
            hy = gy // 2
            y1 = c_y[py[:hy]].sum(axis=0)
            y2 = c_y[py[hy:]].sum(axis=0)
            if np.any(x1 <= 0.0) or np.any(x2 <= 0.0) or np.any(y1 <= 0.0) or np.any(y2 <= 0.0):
                continue

        v1 = _raw_vector_from_totals(x1, y1, order, kind)
        v2 = _raw_vector_from_totals(x2, y2, order, kind)
        c_val = _cosine(v1, v2)
        if math.isfinite(c_val):
            cos_all.append(c_val)
        if is_palindromic and order >= 3:
            a1 = _antisymmetric_part(v1, order)
            a2 = _antisymmetric_part(v2, order)
            ca = _cosine(a1, a2)
            if math.isfinite(ca):
                cos_anti.append(ca)

    if not cos_all:
        med, iqr = float("nan"), float("nan")
    else:
        arr = np.asarray(cos_all, dtype=np.float64)
        med = float(np.median(arr))
        iqr = float(np.percentile(arr, 75) - np.percentile(arr, 25))
    anti_med: float | None = None
    if is_palindromic and order >= 3:
        anti_med = float(np.median(np.asarray(cos_anti, dtype=np.float64))) if cos_anti else float("nan")
    return med, iqr, anti_med


def _delete_one_cov_matrix(
    c_x: np.ndarray,
    c_y: np.ndarray | None,
    order: int,
    kind: SignatureKind,
) -> np.ndarray:
    """Exact delete-one jackknife covariance matrix of shape (4^r, 4^r)."""
    n_words = ALPHABET_SIZE ** order
    t_x = c_x.sum(axis=0)
    if kind == "contrast":
        assert c_y is not None
        t_y = c_y.sum(axis=0)
        loo_x = np.array([_center_vec(np.log(t_x - c_x[g]), order) for g in range(c_x.shape[0])])
        loo_x -= loo_x.mean(axis=0, keepdims=True)
        loo_y = np.array([_center_vec(np.log(t_y - c_y[g]), order) for g in range(c_y.shape[0])])
        loo_y -= loo_y.mean(axis=0, keepdims=True)
        return (loo_x.T @ loo_x) + (loo_y.T @ loo_y)
    if kind == "strand":
        assert c_y is not None
        t_y = c_y.sum(axis=0)
        loo = np.array(
            [_center_vec(np.log(t_x - c_x[g]) - np.log(t_y - c_y[g]), order) for g in range(c_x.shape[0])]
        )
        loo -= loo.mean(axis=0, keepdims=True)
        return loo.T @ loo
    loo = np.array([_center_vec(np.log(t_x - c_x[g]), order) for g in range(c_x.shape[0])])
    loo -= loo.mean(axis=0, keepdims=True)
    return loo.T @ loo if loo.shape[0] >= 2 else np.full((n_words, n_words), np.nan, dtype=np.float64)


# ---------------------------------------------------------------------------
# Public API: build_signature, save_signature, load_signature
# ---------------------------------------------------------------------------
def build_signature(
    corpus: Corpus,
    masks: Sequence[Mask],
    *,
    name: str,
    kind: SignatureKind,
    unit_kind: str = "sequence",
    unit_ids: Sequence[Hashable] | None = None,
    unit_mode: Literal["sequence", "block"] = "sequence",
    block_size: int = 50_000,
    max_blocks: int = 256,
    labels: np.ndarray | Sequence[int] | None = None,
    label_x: int = 1,
    label_y: int = 0,
    min_cell_count: int = DEFAULT_MIN_CELL_COUNT,
    n_splits: int = 20,
    n_decoys: int = 50,
    aligned: bool = False,
    seed: int = 0,
) -> FrozenSignature:
    """Build a frozen, content-hashed top-order signature across ``masks``."""
    if kind not in ("state", "contrast", "strand"):
        raise ValueError(f"Invalid signature kind: {kind!r}")
    if min_cell_count < 1:
        raise ValueError(f"min_cell_count must be >= 1, got {min_cell_count}")
    if len(masks) == 0:
        raise ValueError("masks must be non-empty")

    mask_list = tuple(masks)
    lbl_arr: np.ndarray | None = None
    if kind == "contrast":
        lbl_arr = corpus.labels if labels is None else np.asarray(labels, dtype=np.int32)
        if lbl_arr is None:
            raise ValueError("kind='contrast' requires labels on corpus or labels=...")
        sign_conv = f"label({label_x}) - label({label_y})"
        label_note = "Contrast signature: shared lower-order and genome-wide background cancel."
    elif kind == "strand":
        sign_conv = "sense - rc"
        label_note = "Strand signature: sense minus reverse complement (R*u = -u on palindromic masks)."
    else:
        sign_conv = "X"
        label_note = (
            "State signature: single-corpus top-order vector, dominated by genome-wide "
            "structure (not suitable for within-genome functional comparisons; Plan §3)."
        )

    # Pre-generate source-derived permuted decoys once (cannot be built later without source sequences).
    decoy_method: DecoyMethod | None = None
    decoy_corpora: list[Corpus] = []
    if n_decoys > 0:
        for d_i in range(n_decoys):
            dc, d_meth = _make_permuted_source_corpus(
                corpus, kind=kind, aligned=aligned, labels=lbl_arr, seed=seed + 10_000 + d_i
            )
            decoy_corpora.append(dc)
            decoy_method = d_meth

    entries: list[SignatureMaskEntry] = []
    for m_idx, m in enumerate(mask_list):
        order = m.order
        n_words = ALPHABET_SIZE ** order
        c_x, c_y, _ = _count_unit_matrices(
            corpus,
            m,
            kind=kind,
            unit_ids=unit_ids,
            unit_mode=unit_mode,
            block_size=block_size,
            max_blocks=max_blocks,
            labels=lbl_arr,
            label_x=label_x,
            label_y=label_y,
        )
        t_x = c_x.sum(axis=0)
        t_y = None if c_y is None else c_y.sum(axis=0)

        nx, eff_x, smax_x = _unit_stats(c_x)
        if kind == "contrast":
            assert c_y is not None
            ny, eff_y, smax_y = _unit_stats(c_y)
            n_u = min(nx, ny)
            eff_u = min(eff_x, eff_y)
            smax_u = max(smax_x, smax_y)
        elif kind == "strand":
            assert c_y is not None
            pair_sums = c_x.sum(axis=1) + c_y.sum(axis=1)
            n_u, eff_u, smax_u = _unit_stats(pair_sums[:, None])
            ny, eff_y = nx, eff_x
        else:
            n_u, eff_u, smax_u = nx, eff_x, smax_x
            ny, eff_y = 0, 0.0

        support_x = t_x >= float(min_cell_count)
        if t_y is not None:
            support_all = support_x & (t_y >= float(min_cell_count))
            min_obs = int(min(np.min(t_x), np.min(t_y))) if t_x.size > 0 else 0
        else:
            support_all = support_x
            min_obs = int(np.min(t_x)) if t_x.size > 0 else 0

        # Check delete-one positivity (zero-free LOO replicates, no pseudocounts).
        loo_ok = bool(np.all((t_x[None, :] - c_x) > 0.0)) if c_x.shape[0] > 0 else False
        if c_y is not None:
            loo_ok = loo_ok and (bool(np.all((t_y[None, :] - c_y) > 0.0)) if c_y.shape[0] > 0 else False)

        # Support trap: ANY cell below floor (or any zero delete-one cell) marks WHOLE mask untested.
        if not bool(np.all(support_all)) or not loo_ok:
            entries.append(
                SignatureMaskEntry(
                    mask=m,
                    order=order,
                    is_palindromic=m.is_palindromic,
                    status="untested",
                    untested_reason="sparse_support",
                    raw_vector=np.full(n_words, np.nan, dtype=np.float64),
                    norm=float("nan"),
                    antisymmetric_vector=(
                        np.full(n_words, np.nan, dtype=np.float64) if m.is_palindromic else None
                    ),
                    antisymmetric_norm=float("nan") if m.is_palindromic else None,
                    antisymmetric_share=float("nan") if m.is_palindromic else None,
                    covariance=None,
                    n_units=n_u,
                    n_units_x=nx,
                    n_units_y=ny,
                    effective_n_units=eff_u,
                    effective_n_units_x=eff_x,
                    effective_n_units_y=eff_y,
                    max_unit_share=smax_u,
                    split_half_cosine_median=float("nan"),
                    split_half_cosine_iqr=float("nan"),
                    antisymmetric_split_half_cosine_median=float("nan") if (m.is_palindromic and order >= 3) else None,
                    min_cell_count=int(min_cell_count),
                    min_observed_cell=min_obs,
                    support_mask=support_all,
                    decoy_method=decoy_method,
                    decoy_seed=seed + 10_000 if n_decoys > 0 else None,
                    permuted_source_decoys=None,
                )
            )
            continue

        raw_v = _raw_vector_from_totals(t_x, t_y, order, kind)
        _, v_norm = _normalize(raw_v)
        if m.is_palindromic:
            anti_v = _antisymmetric_part(raw_v, order)
            _, anti_norm = _normalize(anti_v)
            anti_share = float((anti_norm * anti_norm) / (v_norm * v_norm)) if v_norm > 0.0 else 0.0
        else:
            anti_v = None
            anti_norm = None
            anti_share = None

        cov = _delete_one_cov_matrix(c_x, c_y, order, kind) if order <= 4 else None
        sh_med, sh_iqr, sh_anti = _split_half_reproducibility(
            c_x, c_y, order, kind, m.is_palindromic, n_splits=n_splits, seed=seed + 1_000 + m_idx
        )

        # Build unit-normalized source decoy vectors (skip any decoy with a zero cell).
        decoy_vecs: list[np.ndarray] = []
        for dc in decoy_corpora:
            dx, dy, _ = _count_unit_matrices(
                dc,
                m,
                kind=kind,
                unit_ids=unit_ids,
                unit_mode=unit_mode,
                block_size=block_size,
                max_blocks=max_blocks,
                labels=lbl_arr,
                label_x=label_x,
                label_y=label_y,
            )
            tx_d = dx.sum(axis=0)
            ty_d = None if dy is None else dy.sum(axis=0)
            if np.any(tx_d <= 0.0) or (ty_d is not None and np.any(ty_d <= 0.0)):
                continue
            vd = _raw_vector_from_totals(tx_d, ty_d, order, kind)
            ud, nrm_d = _normalize(vd)
            if nrm_d > 0.0:
                decoy_vecs.append(ud)
        decoy_arr = np.vstack(decoy_vecs) if decoy_vecs else np.empty((0, n_words), dtype=np.float64)

        entries.append(
            SignatureMaskEntry(
                mask=m,
                order=order,
                is_palindromic=m.is_palindromic,
                status="tested",
                untested_reason=None,
                raw_vector=raw_v,
                norm=v_norm,
                antisymmetric_vector=anti_v,
                antisymmetric_norm=anti_norm,
                antisymmetric_share=anti_share,
                covariance=cov,
                n_units=n_u,
                n_units_x=nx,
                n_units_y=ny,
                effective_n_units=eff_u,
                effective_n_units_x=eff_x,
                effective_n_units_y=eff_y,
                max_unit_share=smax_u,
                split_half_cosine_median=sh_med,
                split_half_cosine_iqr=sh_iqr,
                antisymmetric_split_half_cosine_median=sh_anti,
                min_cell_count=int(min_cell_count),
                min_observed_cell=min_obs,
                support_mask=support_all,
                decoy_method=decoy_method,
                decoy_seed=seed + 10_000 if n_decoys > 0 else None,
                permuted_source_decoys=decoy_arr if n_decoys > 0 else None,
            )
        )

    tmp = FrozenSignature(
        schema_version=SIGNATURE_SCHEMA_VERSION,
        name=name,
        kind=kind,
        label_note=label_note,
        alphabet=BASE_CHARS,
        axis_order="msb_c_order",
        strand_mode=corpus.strand_mode,
        sign_convention=sign_conv,
        unit_kind=unit_kind,
        entries=tuple(entries),
        input_hash=_sha256_inputs(corpus, unit_ids, lbl_arr, mask_list, kind),
        git_commit=_git_commit(),
        git_dirty=_git_dirty(),
        seed=int(seed),
        damask_version=damask.__version__,
        content_hash="",
    )
    chash = tmp.compute_content_hash()
    return FrozenSignature(
        schema_version=tmp.schema_version,
        name=tmp.name,
        kind=tmp.kind,
        label_note=tmp.label_note,
        alphabet=tmp.alphabet,
        axis_order=tmp.axis_order,
        strand_mode=tmp.strand_mode,
        sign_convention=tmp.sign_convention,
        unit_kind=tmp.unit_kind,
        entries=tmp.entries,
        input_hash=tmp.input_hash,
        git_commit=tmp.git_commit,
        git_dirty=tmp.git_dirty,
        seed=tmp.seed,
        damask_version=tmp.damask_version,
        content_hash=chash,
    )


def save_signature(sig: FrozenSignature, path: str | Path) -> Path:
    """Save a frozen signature to strict RFC-8259 JSON with SHA-256 content hash."""
    sig.verify_integrity()
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(sig.to_payload(), indent=2, allow_nan=False), encoding="utf-8")
    return p


def load_signature(path: str | Path) -> FrozenSignature:
    """Load a frozen signature JSON (strict RFC-8259) and verify its SHA-256 content hash."""
    p = Path(path)

    def _reject_const(tok: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant {tok!r} in signature JSON {p}")

    raw = json.loads(p.read_text(encoding="utf-8"), parse_constant=_reject_const)
    return FrozenSignature.from_payload(raw)


# ---------------------------------------------------------------------------
# Broad-null delete-one jackknife projection + omnibus test
# ---------------------------------------------------------------------------
def _jackknife_theta_and_se(
    w: np.ndarray,
    c_x: np.ndarray,
    c_y: np.ndarray | None,
    target_kind: SignatureKind,
) -> tuple[float, float, float, float]:
    """Return ``(theta_hat, se_theta, df_satt, target_norm)`` for fixed unit vector ``w``.

    Because ``w`` lies in ``V_r`` (sum-to-zero on every axis), ``w^T P_r log(T) == w^T log(T)``.
    Variance uses the exact delete-one jackknife sum ``sum_g (theta_{(-g)} - mean)^2``
    (HC3-equivalent leverage protection under unequal unit sizes) with
    Satterthwaite degrees of freedom ``df = (sum s_g^2)^2 / sum s_g^4 - 1``
    (Welch–Satterthwaite across classes for unpaired contrast targets).
    """
    t_x = c_x.sum(axis=0)
    if target_kind == "state":
        u_hat = _center_vec(np.log(t_x), int(round(math.log(w.size, ALPHABET_SIZE))))
        theta = float(np.dot(w, u_hat))
        loo = np.log(t_x[None, :] - c_x) @ w
        loo_c = loo - float(loo.mean())
        var_hat = float(np.dot(loo_c, loo_c))
        df_val = _satterthwaite_df_from_shares(c_x.sum(axis=1))
        return theta, math.sqrt(max(var_hat, 0.0)), df_val, float(np.linalg.norm(u_hat))

    assert c_y is not None
    order = int(round(math.log(w.size, ALPHABET_SIZE)))
    t_y = c_y.sum(axis=0)
    u_hat = _center_vec(np.log(t_x) - np.log(t_y), order)
    theta = float(np.dot(w, u_hat))

    if target_kind == "strand":
        loo = (np.log(t_x[None, :] - c_x) - np.log(t_y[None, :] - c_y)) @ w
        loo_c = loo - float(loo.mean())
        var_hat = float(np.dot(loo_c, loo_c))
        df_val = _satterthwaite_df_from_shares(c_x.sum(axis=1) + c_y.sum(axis=1))
        return theta, math.sqrt(max(var_hat, 0.0)), df_val, float(np.linalg.norm(u_hat))

    # Unpaired contrast: independent delete-one variance per class + Welch-Satterthwaite df.
    loo_x = np.log(t_x[None, :] - c_x) @ w
    lx_c = loo_x - float(loo_x.mean())
    vx = float(np.dot(lx_c, lx_c))
    df_x = _satterthwaite_df_from_shares(c_x.sum(axis=1))

    loo_y = (-np.log(t_y[None, :] - c_y)) @ w
    ly_c = loo_y - float(loo_y.mean())
    vy = float(np.dot(ly_c, ly_c))
    df_y = _satterthwaite_df_from_shares(c_y.sum(axis=1))

    var_hat = vx + vy
    if var_hat <= 0.0:
        df_val = min(df_x, df_y)
    else:
        denom = (vx * vx) / max(df_x, 1.0) + (vy * vy) / max(df_y, 1.0)
        df_val = float((var_hat * var_hat) / denom) if denom > 0.0 else min(df_x, df_y)
    df_val = max(1.0, df_val)
    return theta, math.sqrt(max(var_hat, 0.0)), df_val, float(np.linalg.norm(u_hat))


def _target_omnibus_wb(
    c_x: np.ndarray,
    c_y: np.ndarray | None,
    order: int,
    target_kind: SignatureKind,
    *,
    antisymmetric: bool = False,
    subspace: SubspaceKind | None = None,
    n_boot: int = 999,
    seed: int = 0,
) -> tuple[float, float]:
    """Cluster-aware top-order omnibus test on target units using studentized Rademacher WB.

    Each delete-one difference ``-(u_{(-g)} - mean)`` is scaled by ``(1 - w_g)``
    (within class for unpaired contrasts) so ``z_c`` matches the centered
    block-score contract ``b_g = w_g (X_g - u_hat)`` expected by
    :func:`damask.calibration._studentized_rademacher_wb_p` without double-scaling
    by ``c_w = G / (G - 1)``.
    """
    q = _interaction_basis(order, antisymmetric=antisymmetric, subspace=subspace)
    eff_anti = (subspace == "antisymmetric") if subspace is not None else antisymmetric
    t_x = c_x.sum(axis=0)
    if target_kind == "state":
        u_hat = _center_vec(np.log(t_x), order)
        weights = c_x.sum(axis=1).astype(np.float64)
        keep = weights > 0.0
        cx_k = c_x[keep]
        weights = weights[keep]
        weights = weights / float(weights.sum())
        psi_u = np.log(t_x[None, :] - cx_k) - np.log(t_x)[None, :]
        z_raw = -(psi_u @ q) * (1.0 - weights)[:, None]
        z_c = (z_raw - z_raw.mean(axis=0, keepdims=True)).T  # (d, G)
    elif target_kind == "strand":
        assert c_y is not None
        t_y = c_y.sum(axis=0)
        u_hat = _center_vec(np.log(t_x) - np.log(t_y), order)
        if eff_anti:
            u_hat = _antisymmetric_part(u_hat, order)
        pair_w = (c_x.sum(axis=1) + c_y.sum(axis=1)).astype(np.float64)
        keep = pair_w > 0.0
        cx_k, cy_k = c_x[keep], c_y[keep]
        weights = pair_w[keep]
        weights = weights / float(weights.sum())
        psi_u = np.log(t_x[None, :] - cx_k) - np.log(t_y[None, :] - cy_k)
        z_raw = -(psi_u @ q) * (1.0 - weights)[:, None]
        z_c = (z_raw - z_raw.mean(axis=0, keepdims=True)).T  # (d, G)
    else:
        assert c_y is not None
        t_y = c_y.sum(axis=0)
        u_hat = _center_vec(np.log(t_x) - np.log(t_y), order)
        rx = c_x.sum(axis=1).astype(np.float64)
        ry = c_y.sum(axis=1).astype(np.float64)
        kx, ky = rx > 0.0, ry > 0.0
        cx_k, cy_k = c_x[kx], c_y[ky]
        wx_unit = rx[kx] / float(rx[kx].sum())
        wy_unit = ry[ky] / float(ry[ky].sum())
        zx = -(np.log(t_x[None, :] - cx_k) @ q)
        zx = (zx - zx.mean(axis=0, keepdims=True)) * (1.0 - wx_unit)[:, None]
        zy = (np.log(t_y[None, :] - cy_k) @ q)
        zy = (zy - zy.mean(axis=0, keepdims=True)) * (1.0 - wy_unit)[:, None]
        z_c = np.hstack([zx.T, zy.T])
        weights = np.concatenate([0.5 * wx_unit, 0.5 * wy_unit])

    u_q = u_hat @ q
    q_obs = float(np.dot(u_q, u_q))
    p_val = calibration._studentized_rademacher_wb_p(
        z_c, weights, q_obs, n_boot=n_boot, max_boot=min(50_000, max(n_boot, 9_999)), seed=seed
    )
    return q_obs, float(p_val)


def _rank_against_family(
    obs_stat: float,
    decoy_stats: np.ndarray,
    *,
    family: Literal["permuted_source", "unrelated_assays", "random_directions"],
    rank_stat: RankStat,
    method: str | None = None,
) -> DecoyFamilyRank:
    n_dec = int(decoy_stats.size)
    if n_dec == 0 or not math.isfinite(obs_stat):
        return DecoyFamilyRank(
            family=family,
            rank_stat=rank_stat,
            n_decoys=n_dec,
            n_ge=0,
            rank_p=float("nan"),
            method=method,
            observed_stat=obs_stat,
        )
    tol = _TIE_ATOL + _TIE_RTOL * max(abs(obs_stat), 1.0)
    n_ge = int(np.count_nonzero(decoy_stats + tol >= obs_stat))
    return DecoyFamilyRank(
        family=family,
        rank_stat=rank_stat,
        n_decoys=n_dec,
        n_ge=n_ge,
        rank_p=float((1 + n_ge) / (1 + n_dec)),
        method=method,
        observed_stat=obs_stat,
        decoy_max_stat=float(np.max(decoy_stats)),
        decoy_median_stat=float(np.median(decoy_stats)),
    )


def _stat_for_direction(
    w: np.ndarray,
    c_x: np.ndarray,
    c_y: np.ndarray | None,
    target_kind: SignatureKind,
    rank_stat: RankStat,
    *,
    u_hat: np.ndarray | None = None,
    target_norm: float | None = None,
) -> float:
    if rank_stat != "abs_t" and u_hat is not None and target_norm is not None:
        th = float(np.dot(w, u_hat))
        if rank_stat == "abs_theta":
            return abs(th)
        return abs(th / target_norm) if target_norm > 0.0 else float("nan")
    th, se, _, t_norm = _jackknife_theta_and_se(w, c_x, c_y, target_kind)
    if rank_stat == "abs_theta":
        return abs(th)
    if rank_stat == "abs_t":
        return abs(th / se) if se > 0.0 else float("nan")
    return abs(th / t_norm) if t_norm > 0.0 else float("nan")


def _holm_adjust(p_vals: Sequence[float]) -> np.ndarray:
    arr = np.asarray(p_vals, dtype=np.float64)
    out = np.full(arr.shape, np.nan, dtype=np.float64)
    fin_idx = np.flatnonzero(np.isfinite(arr))
    m = int(fin_idx.size)
    if m == 0:
        return out
    order = fin_idx[np.argsort(arr[fin_idx])]
    running_max = 0.0
    for rank, idx in enumerate(order.tolist()):
        adj = min(1.0, float(arr[idx]) * float(m - rank))
        if adj > running_max:
            running_max = adj
        out[idx] = running_max
    return out


# ---------------------------------------------------------------------------
# Public API: project_signature / project_signatures
# ---------------------------------------------------------------------------
def project_signatures(
    signatures: Sequence[FrozenSignature],
    target: Corpus,
    *,
    target_kind: SignatureKind,
    unit_ids: Sequence[Hashable] | None = None,
    unit_mode: Literal["sequence", "block"] = "sequence",
    block_size: int = 50_000,
    max_blocks: int = 256,
    labels: np.ndarray | Sequence[int] | None = None,
    label_x: int = 1,
    label_y: int = 0,
    unrelated_decoys: Sequence[FrozenSignature] = (),
    n_random_decoys: int = 1_000,
    rank_stat: RankStat = "abs_cos",
    alpha: float = 0.05,
    decoy_alpha: float = 0.05,
    min_cell_count: int = DEFAULT_MIN_CELL_COUNT,
    min_units: int = DEFAULT_MIN_UNITS,
    min_effective_units: float = DEFAULT_MIN_EFFECTIVE_UNITS,
    max_unit_share: float = DEFAULT_MAX_UNIT_SHARE,
    min_antisym_share: float = DEFAULT_MIN_ANTISYM_SHARE,
    min_antisym_repro: float = DEFAULT_MIN_ANTISYM_REPRO,
    n_omnibus_boot: int = 999,
    seed: int = 0,
) -> list[ProjectionResult]:
    """Project one or more frozen signatures onto ``target`` with Holm FWER & decoy ranking."""
    if target_kind not in ("state", "contrast", "strand"):
        raise ValueError(f"Invalid target_kind: {target_kind!r}")
    if rank_stat not in ("abs_cos", "abs_theta", "abs_t"):
        raise ValueError(f"Invalid rank_stat: {rank_stat!r}")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must be in (0, 1), got {alpha}")
    if not (0.0 < decoy_alpha < 1.0):
        raise ValueError(f"decoy_alpha must be in (0, 1), got {decoy_alpha}")
    if min_cell_count < 1:
        raise ValueError(f"min_cell_count must be >= 1, got {min_cell_count}")
    if target_kind == "strand" and target.strand_mode != "single":
        raise ValueError("target_kind='strand' requires target.strand_mode == 'single'")

    # Mandatory content-hash verification on every signature and decoy signature (B2 Rule 7).
    for sig in signatures:
        sig.verify_integrity()
    for dsig in unrelated_decoys:
        dsig.verify_integrity()

    # Coordinate and convention checks (B2 Rule 5) on signatures AND unrelated_decoys.
    def _validate_sig_coords(s: FrozenSignature, role: str) -> None:
        if s.alphabet != BASE_CHARS:
            raise ValueError(f"Alphabet mismatch in {role} {s.name!r}: {s.alphabet}")
        if s.axis_order != "msb_c_order":
            raise ValueError(f"Axis-order mismatch in {role} {s.name!r}: {s.axis_order!r}")
        if target_kind == "strand":
            if s.strand_mode != "single":
                raise ValueError(
                    f"{role} {s.name!r} has strand_mode={s.strand_mode!r}; "
                    "cannot project onto strand target."
                )
        elif s.strand_mode != target.strand_mode:
            raise ValueError(
                f"Strand-mode mismatch between {role} {s.name!r} ({s.strand_mode!r}) "
                f"and target ({target.strand_mode!r})."
            )

    for sig in signatures:
        _validate_sig_coords(sig, "signature")
    for dsig in unrelated_decoys:
        _validate_sig_coords(dsig, "unrelated_decoy")

    lbl_arr = None if labels is None else np.asarray(labels, dtype=np.int32)
    mask_cache: dict[Mask, tuple[np.ndarray, np.ndarray | None]] = {}
    omni_cache: dict[tuple[Mask, SubspaceKind], tuple[float, float]] = {}
    rand_cache: dict[tuple[int, SubspaceKind], np.ndarray] = {}

    raw_results: list[dict[str, Any]] = []
    pair_idx = 0
    for sig in signatures:
        for entry in sig.entries:
            m = entry.mask
            order = entry.order
            pair_idx += 1

            use_anti = False
            if target_kind == "strand":
                if not m.is_palindromic:
                    raise ValueError(
                        f"Cannot project signature {sig.name!r} onto non-palindromic strand mask {m.positions}; "
                        "antisymmetric projection v_- = (v - Rv)/2 is defined on palindromic masks."
                    )
                use_anti = True

            def _untested(reason: str, n_u: int = 0, eff_u: float = 0.0, smax: float = 1.0) -> dict[str, Any]:
                return {
                    "signature_name": sig.name,
                    "signature_kind": sig.kind,
                    "target_kind": target_kind,
                    "mask": m,
                    "status": "untested",
                    "untested_reason": reason,
                    "used_antisymmetric": use_anti,
                    "theta": float("nan"),
                    "se_theta": float("nan"),
                    "ci_low": float("nan"),
                    "ci_high": float("nan"),
                    "t_stat": float("nan"),
                    "df": float("nan"),
                    "p_value": float("nan"),
                    "alignment_cos": float("nan"),
                    "target_norm": float("nan"),
                    "n_units": n_u,
                    "effective_n_units": eff_u,
                    "max_unit_share": smax,
                    "omnibus_stat": float("nan"),
                    "omnibus_p": float("nan"),
                    "decoy_ranks": {},
                    "transfer_claim_supported": False,
                    "transfer_claim_reasons": (f"untested:{reason}",),
                }

            if entry.status != "tested":
                raw_results.append(_untested(f"source_{entry.untested_reason or 'untested'}"))
                continue

            # Extract fixed unit source vector w (antisymmetric for strand targets).
            if use_anti:
                share = entry.antisymmetric_share
                repro = entry.antisymmetric_split_half_cosine_median
                if (
                    entry.antisymmetric_vector is None
                    or share is None
                    or not math.isfinite(share)
                    or share < min_antisym_share
                    or (order >= 3 and (repro is None or not math.isfinite(repro) or repro < min_antisym_repro))
                ):
                    raw_results.append(_untested("negligible_or_unreproducible_antisymmetric_part"))
                    continue
                w, w_norm = _normalize(entry.antisymmetric_vector)
                if w_norm <= 0.0:
                    raw_results.append(_untested("zero_antisymmetric_norm"))
                    continue
            else:
                w, w_norm = _normalize(entry.raw_vector)
                if w_norm <= 0.0:
                    raw_results.append(_untested("zero_source_norm"))
                    continue

            if m not in mask_cache:
                c_x, c_y, _ = _count_unit_matrices(
                    target,
                    m,
                    kind=target_kind,
                    unit_ids=unit_ids,
                    unit_mode=unit_mode,
                    block_size=block_size,
                    max_blocks=max_blocks,
                    labels=lbl_arr,
                    label_x=label_x,
                    label_y=label_y,
                )
                mask_cache[m] = (c_x, c_y)
            c_x, c_y = mask_cache[m]

            # Target unit count / dominance checks.
            if target_kind == "contrast":
                assert c_y is not None
                nx, ex, sx = _unit_stats(c_x)
                ny, ey, sy = _unit_stats(c_y)
                n_u, eff_u, smax = min(nx, ny), min(ex, ey), max(sx, sy)
            elif target_kind == "strand":
                assert c_y is not None
                n_u, eff_u, smax = _unit_stats((c_x.sum(axis=1) + c_y.sum(axis=1))[:, None])
            else:
                n_u, eff_u, smax = _unit_stats(c_x)

            # Target support trap (no pseudocounts!).
            t_x = c_x.sum(axis=0)
            t_y = None if c_y is None else c_y.sum(axis=0)
            sparse_t = bool(np.any(t_x < float(min_cell_count)))
            if t_y is not None:
                sparse_t = sparse_t or bool(np.any(t_y < float(min_cell_count)))
            loo_ok = bool(c_x.shape[0] >= 2 and np.all((t_x[None, :] - c_x) > 0.0))
            if c_y is not None:
                loo_ok = loo_ok and bool(c_y.shape[0] >= 2 and np.all((t_y[None, :] - c_y) > 0.0))
            if sparse_t or not loo_ok:
                raw_results.append(_untested("sparse_support", n_u, eff_u, smax))
                continue
            if smax > max_unit_share:
                raw_results.append(_untested("dominant_unit", n_u, eff_u, smax))
                continue
            if n_u < min_units or eff_u < min_effective_units:
                raw_results.append(_untested("insufficient_effective_units", n_u, eff_u, smax))
                continue

            theta, se, df_val, t_norm = _jackknife_theta_and_se(w, c_x, c_y, target_kind)
            if not math.isfinite(se) or se <= 0.0:
                t_stat = float("nan")
                p_val = float("nan")
                ci_lo = ci_hi = float("nan")
            else:
                t_stat = float(theta / se)
                p_val = float(2.0 * sp_stats.t.sf(abs(t_stat), df=df_val))
                t_crit = float(sp_stats.t.isf(0.5 * alpha, df=df_val))
                ci_lo = float(theta - t_crit * se)
                ci_hi = float(theta + t_crit * se)
            align = float(theta / t_norm) if t_norm > 0.0 else float("nan")

            # Subspace matching the target & mask symmetry (V_r^-, V_r^+, or full V_r).
            eff_subspace: SubspaceKind = (
                "antisymmetric"
                if use_anti
                else ("symmetric" if (target.strand_mode == "both" and m.is_palindromic) else "full")
            )

            # Separate omnibus test (cached per (mask, subspace)).
            okey = (m, eff_subspace)
            if okey not in omni_cache:
                omni_cache[okey] = _target_omnibus_wb(
                    c_x,
                    c_y,
                    order,
                    target_kind,
                    subspace=eff_subspace,
                    n_boot=n_omnibus_boot,
                    seed=seed + 50_000 + pair_idx,
                )
            omni_stat, omni_p = omni_cache[okey]

            # Precompute target top-order vector once for fast decoy ranking.
            u_hat_tgt = _center_vec(
                np.log(t_x) if t_y is None else (np.log(t_x) - np.log(t_y)),
                order,
            )

            # Build unpooled decoy ranks (B3).
            obs_rstat = (
                abs(align)
                if rank_stat == "abs_cos"
                else (abs(theta) if rank_stat == "abs_theta" else abs(t_stat))
            )
            decoy_ranks: dict[str, DecoyFamilyRank] = {}

            # 1) permuted_source (mandatory)
            ps_stats: list[float] = []
            if entry.permuted_source_decoys is not None and entry.permuted_source_decoys.shape[0] > 0:
                for row in entry.permuted_source_decoys:
                    dv = _antisymmetric_part(row, order) if use_anti else row
                    du, dn = _normalize(dv)
                    if dn > 0.0:
                        sv = _stat_for_direction(
                            du, c_x, c_y, target_kind, rank_stat, u_hat=u_hat_tgt, target_norm=t_norm
                        )
                        if math.isfinite(sv):
                            ps_stats.append(sv)
            decoy_ranks["permuted_source"] = _rank_against_family(
                obs_rstat,
                np.asarray(ps_stats, dtype=np.float64),
                family="permuted_source",
                rank_stat=rank_stat,
                method=entry.decoy_method,
            )

            # 2) unrelated_assays (mandatory)
            ua_stats: list[float] = []
            for dsig in unrelated_decoys:
                try:
                    de = dsig.entry_for_mask(m)
                except KeyError:
                    continue
                if de.status != "tested":
                    continue
                dv_raw = de.antisymmetric_vector if use_anti else de.raw_vector
                if dv_raw is None:
                    continue
                du, dn = _normalize(dv_raw)
                if dn > 0.0:
                    sv = _stat_for_direction(
                        du, c_x, c_y, target_kind, rank_stat, u_hat=u_hat_tgt, target_norm=t_norm
                    )
                    if math.isfinite(sv):
                        ua_stats.append(sv)
            decoy_ranks["unrelated_assays"] = _rank_against_family(
                obs_rstat,
                np.asarray(ua_stats, dtype=np.float64),
                family="unrelated_assays",
                rank_stat=rank_stat,
                method="frozen_unrelated_signatures",
            )

            # 3) random_directions (reference only, never pooled)
            rkey = (order, eff_subspace)
            if rkey not in rand_cache:
                sub_code = {"full": 0, "antisymmetric": 1, "symmetric": 2}[eff_subspace]
                rand_cache[rkey] = _draw_random_unit_directions(
                    order,
                    False,
                    n_random_decoys,
                    seed + 90_000 + order * 10 + sub_code,
                    subspace=eff_subspace,
                )
            rand_vecs = rand_cache[rkey]
            rd_stats = np.array(
                [
                    _stat_for_direction(
                        rv, c_x, c_y, target_kind, rank_stat, u_hat=u_hat_tgt, target_norm=t_norm
                    )
                    for rv in rand_vecs
                ],
                dtype=np.float64,
            )
            rd_stats = rd_stats[np.isfinite(rd_stats)]
            decoy_ranks["random_directions"] = _rank_against_family(
                obs_rstat,
                rd_stats,
                family="random_directions",
                rank_stat=rank_stat,
                method="isotropic_subspace",
            )

            raw_results.append(
                {
                    "signature_name": sig.name,
                    "signature_kind": sig.kind,
                    "target_kind": target_kind,
                    "mask": m,
                    "status": "tested",
                    "untested_reason": None,
                    "used_antisymmetric": use_anti,
                    "theta": theta,
                    "se_theta": se,
                    "ci_low": ci_lo,
                    "ci_high": ci_hi,
                    "t_stat": t_stat,
                    "df": df_val,
                    "p_value": p_val,
                    "alignment_cos": align,
                    "target_norm": t_norm,
                    "n_units": n_u,
                    "effective_n_units": eff_u,
                    "max_unit_share": smax,
                    "omnibus_stat": omni_stat,
                    "omnibus_p": omni_p,
                    "decoy_ranks": decoy_ranks,
                    "transfer_claim_supported": False,
                    "transfer_claim_reasons": (),
                }
            )

    p_adj = _holm_adjust([r["p_value"] for r in raw_results])
    # Separate error budget for omnibus tests (deduplicated across (mask, antisymmetric)).
    omni_keys: list[tuple[Mask, bool]] = []
    omni_ps: list[float] = []
    for r in raw_results:
        k = (r["mask"], bool(r["used_antisymmetric"]))
        if r["status"] == "tested" and k not in omni_keys:
            omni_keys.append(k)
            omni_ps.append(r["omnibus_p"])
    omni_adj_map = dict(zip(omni_keys, _holm_adjust(omni_ps).tolist()))

    out: list[ProjectionResult] = []
    for i, r in enumerate(raw_results):
        pa = float(p_adj[i])
        k = (r["mask"], bool(r["used_antisymmetric"]))
        opa = float(omni_adj_map.get(k, float("nan")))
        if r["status"] != "tested":
            supported = False
            reasons = tuple(r["transfer_claim_reasons"])
        else:
            r_list: list[str] = []
            if not (math.isfinite(pa) and pa <= alpha):
                r_list.append(f"p_adj={pa:.4g} > alpha={alpha}")
            dr = r["decoy_ranks"]
            ps_r = dr.get("permuted_source")
            ua_r = dr.get("unrelated_assays")
            if ps_r is None or ps_r.n_decoys == 0:
                r_list.append("missing_mandatory_decoy_family:permuted_source")
            elif not (math.isfinite(ps_r.rank_p) and ps_r.rank_p <= decoy_alpha):
                r_list.append(
                    f"permuted_source_rank_p={ps_r.rank_p:.4g} (N={ps_r.n_decoys}) > decoy_alpha={decoy_alpha}"
                )
            if ua_r is None or ua_r.n_decoys == 0:
                r_list.append("missing_mandatory_decoy_family:unrelated_assays")
            elif not (math.isfinite(ua_r.rank_p) and ua_r.rank_p <= decoy_alpha):
                r_list.append(
                    f"unrelated_assays_rank_p={ua_r.rank_p:.4g} (N={ua_r.n_decoys}) > decoy_alpha={decoy_alpha}"
                )
            supported = len(r_list) == 0
            reasons = ("supported",) if supported else tuple(r_list)

        out.append(
            ProjectionResult(
                signature_name=r["signature_name"],
                signature_kind=r["signature_kind"],
                target_kind=r["target_kind"],
                mask=r["mask"],
                status=r["status"],
                untested_reason=r["untested_reason"],
                used_antisymmetric=r["used_antisymmetric"],
                theta=r["theta"],
                se_theta=r["se_theta"],
                ci_low=r["ci_low"],
                ci_high=r["ci_high"],
                t_stat=r["t_stat"],
                df=r["df"],
                p_value=r["p_value"],
                p_adj=pa,
                alignment_cos=r["alignment_cos"],
                target_norm=r["target_norm"],
                n_units=r["n_units"],
                effective_n_units=r["effective_n_units"],
                max_unit_share=r["max_unit_share"],
                omnibus_stat=r["omnibus_stat"],
                omnibus_p=r["omnibus_p"],
                omnibus_p_adj=opa,
                decoy_ranks=r["decoy_ranks"],
                transfer_claim_supported=supported,
                transfer_claim_reasons=reasons,
                alpha=alpha,
                decoy_alpha=decoy_alpha,
                rank_stat=rank_stat,
            )
        )
    return out


def project_signature(
    signature: FrozenSignature,
    target: Corpus,
    **kwargs: Any,
) -> list[ProjectionResult]:
    """Convenience wrapper projecting a single frozen signature onto ``target``."""
    return project_signatures([signature], target, **kwargs)


def format_signature_top_words(entry: SignatureMaskEntry, top_k: int = 8) -> list[tuple[str, float]]:
    """Return top-``k`` words by absolute value for descriptive inspection."""
    if entry.status != "tested":
        return []
    idx = np.argsort(-np.abs(entry.raw_vector))[:top_k]
    return [(format_sparse_word(entry.mask, int(c)), float(entry.raw_vector[c])) for c in idx.tolist()]


__all__ = [
    "DEFAULT_MAX_UNIT_SHARE",
    "DEFAULT_MIN_ANTISYM_REPRO",
    "DEFAULT_MIN_ANTISYM_SHARE",
    "DEFAULT_MIN_CELL_COUNT",
    "DEFAULT_MIN_EFFECTIVE_UNITS",
    "DEFAULT_MIN_UNITS",
    "SIGNATURE_SCHEMA_VERSION",
    "DecoyFamilyRank",
    "DecoyMethod",
    "FrozenSignature",
    "ProjectionResult",
    "RankStat",
    "SignatureKind",
    "SignatureMaskEntry",
    "build_signature",
    "format_signature_top_words",
    "load_signature",
    "project_signature",
    "project_signatures",
    "save_signature",
]
