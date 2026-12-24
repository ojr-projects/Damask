"""Frozen top-order signatures, decoy panels, and cluster-aware transfer projection.

Implements the repaired v2 signature mode (``damask.signature.v2``) addressing
``DMK-S29``–``DMK-S38``:

- :func:`build_signature`: computes per-mask pure top-order log-linear
  interaction vectors ``v = P_r(log p_X - log p_Y)`` (contrast),
  ``P_r(log p_fwd - log p_rc)`` (strand), or ``P_r(log p_X)`` (state, explicitly
  labelled as genome-wide dominated) using :func:`damask.ipf.top_interaction`.
  Handles shared units across classes in paired contrasts (``DMK-S31``),
  captures unit-level delete-one jackknife covariance and effective unit df,
  split-half cosine reproducibility (descriptive only; use
  :func:`reproducibility_cosine` for an independent-replicate confidence limit),
  strict no-pseudocount support flags, source-derived permutation decoys with
  independent ``SeedSequence`` seeds (``DMK-S38``), and SHA-256 content-hash
  provenance.
- :func:`reproducibility_cosine`: compares two **independent** frozen
  signatures (refusing shared ``input_hash`` or ``content_hash``) and returns
  their cosine similarity with a one-sided ``1 - alpha`` lower confidence limit
  on the ``atanh`` scale (for both the full vector and, on palindromic masks
  with ``order >= 3``, the antisymmetric part; ``DMK-S33``).
- :func:`save_signature` / :func:`load_signature`: strict RFC-8259 versioned
  JSON persistence with mandatory content-hash verification on load.
- :func:`project_signature` / :func:`project_signatures`: projects frozen unit
  directions ``w = v / ||v||`` (or ``v_- / ||v_-||`` onto strand targets) onto
  a target corpus after **short-window dinucleotide-shuffle correction**
  (``composition_window_bp=100`` default, ``n_composition_shuffles=5``):
  reports ``theta_raw``, ``theta_composition``, and the primary result
  ``theta_excess = theta_raw - theta_composition``, with paired unit delete-one
  jackknife inference (deleting each unit together with its own shuffles, and
  both classes simultaneously when units are shared), Satterthwaite df, a
  separately budgeted omnibus test on ``u_excess``, Holm FWER adjustment across
  tested ``(signature, mask)`` pairs, and unpooled, validated decoy rankings
  (``DMK-S29``, ``DMK-S30``, ``DMK-S32``).

Important statistical caveat (``DMK-S29``, ``DMK-S35``):
- Lower-order cancellation holds exactly for a **single homogeneous corpus**,
  NOT for a mixture of sequences or regions with different neighbour-base
  composition. The windowed dinucleotide-shuffle correction removes mixture
  effects at scales larger than ``composition_window_bp``, at a modest cost in
  power, but composition shifts **inside** a single window are not removed.
- Separate ``project_signatures`` calls are not adjusted together, and decoy
  ranks are not adjusted across signatures or masks.
- ``transfer_claim_supported`` was removed (``DMK-S30``): whether a transfer is
  supported must be decided by a pre-specified rule in the frozen analysis plan
  for one primary source, target, and mask.

Design invariants:
- No pseudocounts: centring couples every cell, so any cell below
  ``min_cell_count`` (or producing a zero delete-one total) marks the entire
  mask ``status="untested"`` (``untested_reason="sparse_support"``).
- ``min_cell_count`` default is ``15`` (from dev simulation on skewed
  ``0.44/0.40/0.08/0.08`` lower-order tables, 20 units, ``n=600`` replicates).
- Never whiten or rotate source and target separately.
- Never modify existing scan statistics or result schemas.
"""

from __future__ import annotations

import functools
import hashlib
import json
import math
import subprocess
import warnings
from collections.abc import Hashable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

import numpy as np
from scipy import stats as sp_stats

import damask
from damask import calibration, counting, io, ipf, surrogates
from damask.masks import build_rc_word_perm, format_sparse_word
from damask.types import ALPHABET_SIZE, BASE_CHARS, Corpus, Mask, StrandMode

SIGNATURE_SCHEMA_VERSION = "damask.signature.v2"
DEFAULT_MIN_CELL_COUNT = 15
DEFAULT_MIN_UNITS = 6
DEFAULT_MIN_EFFECTIVE_UNITS = 6.0
DEFAULT_MAX_UNIT_SHARE = 0.35
DEFAULT_MIN_ANTISYM_SHARE = 0.05
DEFAULT_MIN_ANTISYM_REPRO = 0.50
DEFAULT_COMPOSITION_WINDOW_BP = 100
DEFAULT_N_COMPOSITION_SHUFFLES = 5
_TIE_RTOL = 1e-12
_TIE_ATOL = 1e-15
_DECOY_REPRO_TOL = 0.05
_DUP_VEC_ATOL = 1e-12

SignatureKind = Literal["state", "contrast", "strand"]
RankStat = Literal["abs_cos", "abs_theta", "abs_t"]
DecoyMethod = Literal["column_permute_within_class", "within_seq_base_shuffle"]
TransferDirection = Literal["aligned", "reversed", "zero", "untested"]
SubspaceKind = Literal["full", "antisymmetric", "symmetric"]


# ---------------------------------------------------------------------------
# RNG derivation, provenance & strict JSON helpers
# ---------------------------------------------------------------------------
def _derive_seed(*parts: int) -> int:
    """Derive an independent uint64 seed via ``SeedSequence`` (DMK-S38)."""
    ss = np.random.SeedSequence([int(p) & 0xFFFFFFFFFFFFFFFF for p in parts])
    return int(ss.generate_state(1, dtype=np.uint64)[0])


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
    *,
    label_x: int | None = None,
    label_y: int | None = None,
) -> str:
    h = hashlib.sha256()
    h.update(corpus.concat_bases.tobytes())
    h.update(corpus.offsets.tobytes())
    h.update(corpus.strand_mode.encode("utf-8"))
    h.update(kind.encode("utf-8"))
    if kind == "contrast":
        h.update(f"lx={label_x};ly={label_y};".encode("utf-8"))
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
    rng = np.random.default_rng(_derive_seed(seed, 5, order))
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
    df_units: float
    df_units_x: float
    df_units_y: float
    paired_units: bool
    max_unit_share: float
    split_half_cosine_median: float
    split_half_cosine_iqr: float
    antisymmetric_split_half_cosine_median: float | None
    min_cell_count: int
    min_observed_cell: int
    support_mask: np.ndarray               # bool, shape (4^r,)
    decoy_method: DecoyMethod | None
    decoy_seed: int | None
    n_decoys_requested: int
    permuted_source_decoys: np.ndarray | None  # float64, shape (N_surviving, 4^r), unit-norm vectors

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
            "df_units": _sanitize_json(self.df_units),
            "df_units_x": _sanitize_json(self.df_units_x),
            "df_units_y": _sanitize_json(self.df_units_y),
            "paired_units": bool(self.paired_units),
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
            "n_decoys_requested": int(self.n_decoys_requested),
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
            df_units=float("nan") if d["df_units"] is None else float(d["df_units"]),
            df_units_x=float("nan") if d["df_units_x"] is None else float(d["df_units_x"]),
            df_units_y=float("nan") if d["df_units_y"] is None else float(d["df_units_y"]),
            paired_units=bool(d["paired_units"]),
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
            n_decoys_requested=int(d["n_decoys_requested"]),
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
    unit_mode: Literal["sequence", "block"]
    block_size: int | None
    n_splits: int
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
            "unit_mode": self.unit_mode,
            "block_size": None if self.block_size is None else int(self.block_size),
            "n_splits": int(self.n_splits),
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
            unit_mode=d["unit_mode"],
            block_size=None if d["block_size"] is None else int(d["block_size"]),
            n_splits=int(d["n_splits"]),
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
    """Unpooled rank statistic for one decoy family (DMK-S30, DMK-S32)."""

    family: Literal["permuted_source", "unrelated_assays", "random_directions"]
    rank_stat: RankStat
    n_decoys: int
    n_decoys_requested: int
    n_ge: int
    rank_p: float
    method: str | None = None
    observed_stat: float = float("nan")
    decoy_max_stat: float = float("nan")
    decoy_median_stat: float = float("nan")
    refused_reason: str | None = None
    decoy_quality_warning: str | None = None
    decoy_details: tuple[dict[str, Any], ...] = ()


@dataclass(frozen=True)
class ProjectionResult:
    """Projection evidence for one ``(signature, mask)`` pair on a target corpus.

    ``theta_excess = theta_raw - theta_composition`` is the primary result
    (``DMK-S29``). ``transfer_claim_supported`` was removed (``DMK-S30``):
    whether a transfer is supported is decided by a pre-specified rule written
    into the frozen analysis plan for one primary source, target, and mask.
    """

    signature_name: str
    signature_kind: SignatureKind
    target_kind: SignatureKind
    mask: Mask
    status: Literal["tested", "untested"]
    untested_reason: str | None
    used_antisymmetric: bool
    paired_units: bool
    theta_raw: float
    theta_composition: float
    theta_excess: float
    se_theta: float
    ci_low: float
    ci_high: float
    t_stat: float
    df: float
    p_value: float
    p_adj: float
    alignment_cos: float
    direction: TransferDirection
    target_norm: float
    n_units: int
    effective_n_units: float
    max_unit_share: float
    omnibus_stat: float
    omnibus_p: float
    omnibus_p_adj: float
    decoy_ranks: dict[str, DecoyFamilyRank]
    family_size: int
    signature_content_hash: str
    signature_input_hash: str
    target_input_hash: str
    seed: int
    composition_window_bp: int
    n_composition_shuffles: int
    unit_mode: Literal["sequence", "block"]
    block_size: int | None
    min_cell_count: int
    git_commit: str
    git_dirty: bool | None
    decoy_rank_note: str = "Decoy ranks are NOT adjusted across signatures or masks."
    multiplicity_note: str = "Holm adjusts across tested (signature, mask) pairs within this call only; separate project calls are not adjusted together."
    ci_note: str = "Interval reflects target sampling uncertainty for theta_excess only; source direction w is fixed."
    alignment_note: str = "Sample alignment cos(w, u_excess) is shrunk towards zero by target estimation noise."
    alpha: float = 0.05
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
                "paired_units": self.paired_units,
                "theta_raw": self.theta_raw,
                "theta_composition": self.theta_composition,
                "theta_excess": self.theta_excess,
                "se_theta": self.se_theta,
                "ci_low": self.ci_low,
                "ci_high": self.ci_high,
                "t_stat": self.t_stat,
                "df": self.df,
                "p_value": self.p_value,
                "p_adj": self.p_adj,
                "alignment_cos": self.alignment_cos,
                "direction": self.direction,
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
                        "n_decoys_requested": v.n_decoys_requested,
                        "n_ge": v.n_ge,
                        "rank_p": v.rank_p,
                        "method": v.method,
                        "observed_stat": v.observed_stat,
                        "decoy_max_stat": v.decoy_max_stat,
                        "decoy_median_stat": v.decoy_median_stat,
                        "refused_reason": v.refused_reason,
                        "decoy_quality_warning": v.decoy_quality_warning,
                        "decoy_details": list(v.decoy_details),
                    }
                    for k, v in self.decoy_ranks.items()
                },
                "family_size": self.family_size,
                "signature_content_hash": self.signature_content_hash,
                "signature_input_hash": self.signature_input_hash,
                "target_input_hash": self.target_input_hash,
                "seed": self.seed,
                "composition_window_bp": self.composition_window_bp,
                "n_composition_shuffles": self.n_composition_shuffles,
                "unit_mode": self.unit_mode,
                "block_size": self.block_size,
                "min_cell_count": self.min_cell_count,
                "git_commit": self.git_commit,
                "git_dirty": self.git_dirty,
                "decoy_rank_note": self.decoy_rank_note,
                "multiplicity_note": self.multiplicity_note,
                "ci_note": self.ci_note,
                "alignment_note": self.alignment_note,
                "alpha": self.alpha,
                "rank_stat": self.rank_stat,
            }
        )


@dataclass(frozen=True)
class ReproducibilityResult:
    """Independent-replicate signature cosine similarity and one-sided lower limit (DMK-S33)."""

    sig_a_name: str
    sig_b_name: str
    sig_a_content_hash: str
    sig_b_content_hash: str
    mask: Mask
    status: Literal["tested", "untested"]
    untested_reason: str | None
    alpha: float
    cosine: float
    lower_ci: float
    se_atanh: float
    df: float
    antisymmetric_cosine: float | None
    antisymmetric_lower_ci: float | None
    antisymmetric_se_atanh: float | None
    antisymmetric_df: float | None

    def to_dict(self) -> dict[str, Any]:
        return _sanitize_json(
            {
                "sig_a_name": self.sig_a_name,
                "sig_b_name": self.sig_b_name,
                "sig_a_content_hash": self.sig_a_content_hash,
                "sig_b_content_hash": self.sig_b_content_hash,
                "mask": list(self.mask.positions),
                "status": self.status,
                "untested_reason": self.untested_reason,
                "alpha": self.alpha,
                "cosine": self.cosine,
                "lower_ci": self.lower_ci,
                "se_atanh": self.se_atanh,
                "df": self.df,
                "antisymmetric_cosine": self.antisymmetric_cosine,
                "antisymmetric_lower_ci": self.antisymmetric_lower_ci,
                "antisymmetric_se_atanh": self.antisymmetric_se_atanh,
                "antisymmetric_df": self.antisymmetric_df,
            }
        )


# ---------------------------------------------------------------------------
# Unit-level counting helpers (strictly pairing strands & shared unit_ids)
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
) -> tuple[np.ndarray, np.ndarray | None, list[str], bool]:
    """Return ``(counts_x, counts_y_or_none, unit_labels, paired)``.

    For ``kind == 'strand'``, ``paired=True`` always (forward & RC share rows).
    For ``kind == 'contrast'`` with ``unit_ids`` (``DMK-S31``):
    - zero overlap -> ``paired=False``
    - complete overlap -> ``c_y`` reordered to match ``c_x`` and ``paired=True``
    - partial overlap -> raises ``ValueError``.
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
            return c_fwd, c_rc, u_labels, True
        seq_fwd = _count_per_seq_mask(corpus, mask)
        if mask.is_palindromic:
            seq_rc = seq_fwd[:, rc_perm]
        else:
            seq_rc = _count_per_seq_mask(corpus, mask.mirror())[:, rc_perm]
        c_fwd, u_labels = _aggregate_by_unit_ids(seq_fwd, unit_ids)
        c_rc, _ = _aggregate_by_unit_ids(seq_rc, unit_ids)
        return c_fwd, c_rc, u_labels, True

    if kind == "state":
        if unit_mode == "block":
            if unit_ids is not None:
                raise ValueError("Pass either unit_ids or unit_mode='block', not both")
            bt = counting.count_mask_blocks(
                corpus, mask, block_unit="chunk", block_size=block_size, max_blocks=max_blocks
            )
            c_x = bt.block_counts.reshape(bt.n_blocks, n_words).astype(np.float64)
            return c_x, None, [f"blk_{i}" for i in range(bt.n_blocks)], False
        seq_c = _count_per_seq_mask(corpus, mask)
        c_x, u_labels = _aggregate_by_unit_ids(seq_c, unit_ids)
        return c_x, None, u_labels, False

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
        return c_x, c_y, [f"x_{i}" for i in range(bt_x.n_blocks)] + [f"y_{i}" for i in range(bt_y.n_blocks)], False

    seq_c = _count_per_seq_mask(corpus, mask)
    uids_x = None if unit_ids is None else [unit_ids[i] for i in np.flatnonzero(mask_x).tolist()]
    uids_y = None if unit_ids is None else [unit_ids[i] for i in np.flatnonzero(mask_y).tolist()]
    c_x, lx = _aggregate_by_unit_ids(seq_c[mask_x], uids_x)
    c_y, ly = _aggregate_by_unit_ids(seq_c[mask_y], uids_y)

    if unit_ids is not None:
        set_x = set(lx)
        set_y = set(ly)
        shared = set_x & set_y
        if shared:
            if set_x != set_y:
                raise ValueError(
                    f"Partial unit_ids overlap between classes in contrast mode "
                    f"(n_shared={len(shared)}, n_x={len(set_x)}, n_y={len(set_y)}); "
                    "either share all units across both classes or keep them disjoint (DMK-S31)."
                )
            ly_pos = {u: idx for idx, u in enumerate(ly)}
            order_y = np.array([ly_pos[u] for u in lx], dtype=np.int64)
            return c_x, c_y[order_y], lx, True
    return c_x, c_y, lx + ly, False


def _prepare_windowed_corpus(
    target: Corpus,
    *,
    target_kind: SignatureKind,
    unit_ids: Sequence[Hashable] | None,
    unit_mode: Literal["sequence", "block"],
    block_size: int,
    max_blocks: int = 256,
    labels: np.ndarray | None,
    label_x: int,
    label_y: int,
    window_bp: int,
    min_span: int,
) -> tuple[Corpus, np.ndarray, np.ndarray, np.ndarray | None, list[str], bool]:
    """Build non-overlapping ``window_bp`` sub-windows mapped to macro-units (DMK-S29).

    Returns ``(windowed_corp, win_unit_idx, win_class, win_labels_or_none, unit_labels, paired)``
    where ``win_class`` is ``1`` for class X (or state/strand) and ``0`` for class Y.
    """
    if unit_mode == "block":
        if unit_ids is not None:
            raise ValueError("Pass either unit_ids or unit_mode='block', not both")
        cap = max(2, int(max_blocks))
        if target_kind == "contrast":
            lbl = target.labels if labels is None else np.asarray(labels, dtype=np.int32)
            if lbl is None:
                raise ValueError("target_kind='contrast' requires labels on corpus or labels=...")
            if lbl.shape != (target.n_seqs,):
                raise ValueError(f"labels shape {lbl.shape} != ({target.n_seqs},)")
            mx = np.flatnonzero(lbl == label_x)
            my = np.flatnonzero(lbl == label_y)
            if mx.size == 0 or my.size == 0:
                raise ValueError(f"target_kind='contrast' requires non-empty classes {label_x} and {label_y}")
            cx_c, _ = target.take(mx, keep_strata=False).chunk(int(block_size))
            cy_c, _ = target.take(my, keep_strata=False).chunk(int(block_size))
            nx_blk = min(cx_c.n_seqs, cap)
            ny_blk = min(cy_c.n_seqs, cap)
            macro_seqs = [cx_c.seq_view(i) for i in range(cx_c.n_seqs)] + [cy_c.seq_view(i) for i in range(cy_c.n_seqs)]
            macro_uids = [f"x_{(i * nx_blk) // max(cx_c.n_seqs, 1)}" for i in range(cx_c.n_seqs)] + [
                f"y_{(i * ny_blk) // max(cy_c.n_seqs, 1)}" for i in range(cy_c.n_seqs)
            ]
            macro_cls = np.array([1] * cx_c.n_seqs + [0] * cy_c.n_seqs, dtype=np.int32)
            paired = False
            x_names = [f"x_{b}" for b in range(nx_blk)]
            y_names = [f"y_{b}" for b in range(ny_blk)]
            uid_map_x = {u: i for i, u in enumerate(x_names)}
            uid_map_y = {u: i for i, u in enumerate(y_names)}
            unit_labels = x_names + y_names
        else:
            cc, _ = target.chunk(int(block_size))
            n_blk = min(cc.n_seqs, cap)
            macro_seqs = [cc.seq_view(i) for i in range(cc.n_seqs)]
            macro_uids = [f"blk_{(i * n_blk) // max(cc.n_seqs, 1)}" for i in range(cc.n_seqs)]
            macro_cls = np.ones(cc.n_seqs, dtype=np.int32)
            paired = (target_kind == "strand")
            x_names = [f"blk_{b}" for b in range(n_blk)]
            uid_map_x = {u: i for i, u in enumerate(x_names)}
            uid_map_y = {}
            unit_labels = x_names
    else:
        if unit_ids is not None and len(unit_ids) != target.n_seqs:
            raise ValueError(f"unit_ids length {len(unit_ids)} != corpus.n_seqs {target.n_seqs}")
        raw_uids = [str(i) for i in range(target.n_seqs)] if unit_ids is None else [str(u) for u in unit_ids]
        if target_kind == "contrast":
            lbl = target.labels if labels is None else np.asarray(labels, dtype=np.int32)
            if lbl is None:
                raise ValueError("target_kind='contrast' requires labels on corpus or labels=...")
            if lbl.shape != (target.n_seqs,):
                raise ValueError(f"labels shape {lbl.shape} != ({target.n_seqs},)")
            mx = lbl == label_x
            my = lbl == label_y
            if not np.any(mx) or not np.any(my):
                raise ValueError(f"target_kind='contrast' requires non-empty classes {label_x} and {label_y}")
            lx: list[str] = []
            seen_x: set[str] = set()
            for i in np.flatnonzero(mx).tolist():
                u = raw_uids[i]
                if u not in seen_x:
                    seen_x.add(u)
                    lx.append(u)
            ly: list[str] = []
            seen_y: set[str] = set()
            for i in np.flatnonzero(my).tolist():
                u = raw_uids[i]
                if u not in seen_y:
                    seen_y.add(u)
                    ly.append(u)
            set_x, set_y = seen_x, seen_y
            shared = set_x & set_y
            if unit_ids is not None and shared:
                if set_x != set_y:
                    raise ValueError(
                        f"Partial unit_ids overlap between classes in contrast mode "
                        f"(n_shared={len(shared)}, n_x={len(set_x)}, n_y={len(set_y)}); "
                        "either share all units across both classes or keep them disjoint (DMK-S31)."
                    )
                paired = True
                uid_map_x = {u: idx for idx, u in enumerate(lx)}
                uid_map_y = uid_map_x
                unit_labels = lx
            else:
                paired = False
                uid_map_x = {u: idx for idx, u in enumerate(lx)}
                uid_map_y = {u: idx for idx, u in enumerate(ly)}
                unit_labels = lx + ly
            keep_idx = np.flatnonzero(mx | my)
            macro_seqs = [target.seq_view(int(i)) for i in keep_idx]
            macro_uids = [raw_uids[int(i)] for i in keep_idx]
            macro_cls = np.array([1 if bool(mx[int(i)]) else 0 for i in keep_idx], dtype=np.int32)
        else:
            lx = []
            seen_u: set[str] = set()
            for u in raw_uids:
                if u not in seen_u:
                    seen_u.add(u)
                    lx.append(u)
            uid_map_x = {u: idx for idx, u in enumerate(lx)}
            uid_map_y = {}
            unit_labels = lx
            paired = (target_kind == "strand")
            macro_seqs = [target.seq_view(i) for i in range(target.n_seqs)]
            macro_uids = raw_uids
            macro_cls = np.ones(target.n_seqs, dtype=np.int32)

    # Split each macro sequence into non-overlapping sub-windows of length window_bp.
    w_len = int(window_bp)
    win_seqs: list[np.ndarray] = []
    win_uid_idx: list[int] = []
    win_cls: list[int] = []
    for seq, uid, cls_v in zip(macro_seqs, macro_uids, macro_cls.tolist()):
        u_i = uid_map_x[uid] if cls_v == 1 else uid_map_y[uid]
        n = int(seq.size)
        if n < min_span:
            continue
        if n <= w_len:
            win_seqs.append(np.ascontiguousarray(seq, dtype=np.uint8))
            win_uid_idx.append(u_i)
            win_cls.append(cls_v)
        else:
            for start in range(0, n, w_len):
                end = min(start + w_len, n)
                if end - start >= min_span:
                    win_seqs.append(np.ascontiguousarray(seq[start:end], dtype=np.uint8))
                    win_uid_idx.append(u_i)
                    win_cls.append(cls_v)

    w_corp = io.corpus_from_sequences(win_seqs, strand_mode=target.strand_mode)
    return (
        w_corp,
        np.asarray(win_uid_idx, dtype=np.int64),
        np.asarray(win_cls, dtype=np.int32),
        None,
        unit_labels,
        paired,
    )


def _aggregate_windowed_counts(
    w_corp: Corpus,
    mask: Mask,
    *,
    target_kind: SignatureKind,
    win_uid_idx: np.ndarray,
    win_cls: np.ndarray,
    n_x: int,
    n_y: int,
) -> tuple[np.ndarray, np.ndarray | None]:
    """Count ``mask`` on ``w_corp`` and aggregate windows into unit matrices."""
    n_words = ALPHABET_SIZE ** mask.order
    seq_fwd = _count_per_seq_mask(w_corp, mask)
    if target_kind == "state":
        c_x = np.zeros((n_x, n_words), dtype=np.float64)
        if seq_fwd.shape[0] > 0:
            np.add.at(c_x, win_uid_idx, seq_fwd)
        return c_x, None
    if target_kind == "strand":
        rc_perm = build_rc_word_perm(mask.order)
        seq_rc = seq_fwd[:, rc_perm] if mask.is_palindromic else _count_per_seq_mask(w_corp, mask.mirror())[:, rc_perm]
        c_x = np.zeros((n_x, n_words), dtype=np.float64)
        c_y = np.zeros((n_x, n_words), dtype=np.float64)
        if seq_fwd.shape[0] > 0:
            np.add.at(c_x, win_uid_idx, seq_fwd)
            np.add.at(c_y, win_uid_idx, seq_rc)
        return c_x, c_y
    # contrast
    c_x = np.zeros((n_x, n_words), dtype=np.float64)
    c_y = np.zeros((n_y, n_words), dtype=np.float64)
    mx = win_cls == 1
    my = win_cls == 0
    if np.any(mx):
        np.add.at(c_x, win_uid_idx[mx], seq_fwd[mx])
    if np.any(my):
        np.add.at(c_y, win_uid_idx[my], seq_fwd[my])
    return c_x, c_y


def _count_windowed_raw_and_shuffled(
    target: Corpus,
    mask: Mask,
    *,
    target_kind: SignatureKind,
    unit_ids: Sequence[Hashable] | None,
    unit_mode: Literal["sequence", "block"],
    block_size: int,
    max_blocks: int = 256,
    labels: np.ndarray | None,
    label_x: int,
    label_y: int,
    window_bp: int,
    n_shuffles: int,
    seed: int,
    mask_tag: int,
) -> tuple[np.ndarray, np.ndarray | None, list[np.ndarray], list[np.ndarray] | None, bool]:
    """Return raw & ``n_shuffles`` dinucleotide-shuffled unit count matrices on identical windows."""
    w_corp, w_uid, w_cls, _, u_labels, paired = _prepare_windowed_corpus(
        target,
        target_kind=target_kind,
        unit_ids=unit_ids,
        unit_mode=unit_mode,
        block_size=block_size,
        max_blocks=max_blocks,
        labels=labels,
        label_x=label_x,
        label_y=label_y,
        window_bp=window_bp,
        min_span=mask.span,
    )
    if target_kind == "contrast" and not paired:
        n_x = int(w_uid[w_cls == 1].max()) + 1 if np.any(w_cls == 1) else 0
        n_y = int(w_uid[w_cls == 0].max()) + 1 if np.any(w_cls == 0) else 0
    else:
        n_x = len(u_labels)
        n_y = n_x if (paired or target_kind == "strand") else 0

    cx_raw, cy_raw = _aggregate_windowed_counts(
        w_corp, mask, target_kind=target_kind, win_uid_idx=w_uid, win_cls=w_cls, n_x=n_x, n_y=n_y
    )
    cx_shufs: list[np.ndarray] = []
    cy_shufs: list[np.ndarray] | None = [] if cy_raw is not None else None
    for s_i in range(int(n_shuffles)):
        s_corp = surrogates.generate_dinucleotide_shuffle(
            w_corp, seed=_derive_seed(seed, 3, mask_tag, s_i)
        )
        cxs, cys = _aggregate_windowed_counts(
            s_corp, mask, target_kind=target_kind, win_uid_idx=w_uid, win_cls=w_cls, n_x=n_x, n_y=n_y
        )
        cx_shufs.append(cxs)
        if cy_shufs is not None and cys is not None:
            cy_shufs.append(cys)
    return cx_raw, cy_raw, cx_shufs, cy_shufs, paired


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
    warn_fallback: bool = False,
) -> tuple[Corpus, DecoyMethod]:
    lengths = corpus.lengths
    all_equal = bool(lengths.size > 0 and np.all(lengths == lengths[0]))
    if aligned and all_equal:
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

    if aligned and not all_equal and warn_fallback:
        warnings.warn(
            "aligned=True requested on unequal-length sequences; falling back to "
            "within_seq_base_shuffle for source-permuted decoys (DMK-S38).",
            UserWarning,
            stacklevel=3,
        )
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
    paired: bool = False,
    n_splits: int = 20,
    seed: int = 0,
) -> tuple[float, float, float | None]:
    rng = np.random.default_rng(seed)
    keep_together = (kind == "strand") or paired
    cos_all: list[float] = []
    cos_anti: list[float] = []

    gx = c_x.shape[0]
    gy = 0 if c_y is None else c_y.shape[0]
    if gx < 2 or (kind == "contrast" and not paired and gy < 2):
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
        elif keep_together:
            assert c_y is not None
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
    *,
    paired: bool = False,
) -> np.ndarray:
    """Exact delete-one jackknife covariance matrix of shape (4^r, 4^r)."""
    n_words = ALPHABET_SIZE ** order
    t_x = c_x.sum(axis=0)
    if kind == "strand" or (kind == "contrast" and paired):
        assert c_y is not None
        t_y = c_y.sum(axis=0)
        if c_x.shape[0] < 2:
            return np.full((n_words, n_words), np.nan, dtype=np.float64)
        loo = np.array(
            [_center_vec(np.log(t_x - c_x[g]) - np.log(t_y - c_y[g]), order) for g in range(c_x.shape[0])]
        )
        loo -= loo.mean(axis=0, keepdims=True)
        return loo.T @ loo
    if kind == "contrast":
        assert c_y is not None
        t_y = c_y.sum(axis=0)
        loo_x = np.array([_center_vec(np.log(t_x - c_x[g]), order) for g in range(c_x.shape[0])])
        loo_x -= loo_x.mean(axis=0, keepdims=True)
        loo_y = np.array([_center_vec(np.log(t_y - c_y[g]), order) for g in range(c_y.shape[0])])
        loo_y -= loo_y.mean(axis=0, keepdims=True)
        return (loo_x.T @ loo_x) + (loo_y.T @ loo_y)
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
    unit_kind: str | None = None,
    unit_ids: Sequence[Hashable] | None = None,
    unit_mode: Literal["sequence", "block"] = "sequence",
    block_size: int = 50_000,
    max_blocks: int = 256,
    labels: np.ndarray | Sequence[int] | None = None,
    label_x: int = 1,
    label_y: int = 0,
    min_cell_count: int = DEFAULT_MIN_CELL_COUNT,
    n_splits: int = 20,
    n_decoys: int = 99,
    aligned: bool = False,
    seed: int = 0,
) -> FrozenSignature:
    """Build a frozen, content-hashed top-order signature across ``masks``."""
    if kind not in ("state", "contrast", "strand"):
        raise ValueError(f"Invalid signature kind: {kind!r}")
    if unit_mode not in ("sequence", "block"):
        raise ValueError(f"Invalid unit_mode: {unit_mode!r}")
    if min_cell_count < 1:
        raise ValueError(f"min_cell_count must be >= 1, got {min_cell_count}")
    if len(masks) == 0:
        raise ValueError("masks must be non-empty")

    eff_unit_kind = ("block" if unit_mode == "block" else "sequence") if unit_kind is None else str(unit_kind)
    stored_block_size: int | None = int(block_size) if unit_mode == "block" else None

    mask_list = tuple(masks)
    lbl_arr: np.ndarray | None = None
    if kind == "contrast":
        lbl_arr = corpus.labels if labels is None else np.asarray(labels, dtype=np.int32)
        if lbl_arr is None:
            raise ValueError("kind='contrast' requires labels on corpus or labels=...")
        sign_conv = f"label({label_x}) - label({label_y})"
        label_note = "Contrast signature: shared homogeneous lower-order background cancels; mixtures of differing composition regimes do not."
    elif kind == "strand":
        sign_conv = "sense - rc"
        label_note = "Strand signature: sense minus reverse complement (R*u = -u on palindromic masks)."
    else:
        sign_conv = "X"
        label_note = (
            "State signature: single-corpus top-order vector, dominated by genome-wide "
            "structure (not suitable for within-genome functional comparisons; Plan §3)."
        )

    # Pre-generate source-derived permuted decoys once using independent SeedSequence seeds (DMK-S38).
    decoy_method: DecoyMethod | None = None
    decoy_corpora: list[Corpus] = []
    if n_decoys > 0:
        for d_i in range(n_decoys):
            d_seed = _derive_seed(seed, 1, d_i)
            dc, d_meth = _make_permuted_source_corpus(
                corpus,
                kind=kind,
                aligned=aligned,
                labels=lbl_arr,
                seed=d_seed,
                warn_fallback=(d_i == 0),
            )
            decoy_corpora.append(dc)
            decoy_method = d_meth

    entries: list[SignatureMaskEntry] = []
    for m_idx, m in enumerate(mask_list):
        order = m.order
        n_words = ALPHABET_SIZE ** order
        c_x, c_y, _, paired = _count_unit_matrices(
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
        df_x = _satterthwaite_df_from_shares(c_x.sum(axis=1))
        if kind == "strand" or (kind == "contrast" and paired):
            assert c_y is not None
            pair_sums = c_x.sum(axis=1) + c_y.sum(axis=1)
            n_u, eff_u, smax_u = _unit_stats(pair_sums[:, None])
            ny, eff_y = nx, eff_x
            df_u = _satterthwaite_df_from_shares(pair_sums)
            df_y = df_u
        elif kind == "contrast":
            assert c_y is not None
            ny, eff_y, smax_y = _unit_stats(c_y)
            df_y = _satterthwaite_df_from_shares(c_y.sum(axis=1))
            n_u = min(nx, ny)
            eff_u = min(eff_x, eff_y)
            smax_u = max(smax_x, smax_y)
            df_u = min(df_x, df_y)
        else:
            n_u, eff_u, smax_u = nx, eff_x, smax_x
            ny, eff_y, df_y = 0, 0.0, 0.0
            df_u = df_x

        support_x = t_x >= float(min_cell_count)
        if t_y is not None:
            support_all = support_x & (t_y >= float(min_cell_count))
            min_obs = int(min(np.min(t_x), np.min(t_y))) if t_x.size > 0 else 0
        else:
            support_all = support_x
            min_obs = int(np.min(t_x)) if t_x.size > 0 else 0

        loo_ok = bool(np.all((t_x[None, :] - c_x) > 0.0)) if c_x.shape[0] > 0 else False
        if c_y is not None:
            loo_ok = loo_ok and (bool(np.all((t_y[None, :] - c_y) > 0.0)) if c_y.shape[0] > 0 else False)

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
                    df_units=df_u,
                    df_units_x=df_x,
                    df_units_y=df_y,
                    paired_units=paired,
                    max_unit_share=smax_u,
                    split_half_cosine_median=float("nan"),
                    split_half_cosine_iqr=float("nan"),
                    antisymmetric_split_half_cosine_median=float("nan") if (m.is_palindromic and order >= 3) else None,
                    min_cell_count=int(min_cell_count),
                    min_observed_cell=min_obs,
                    support_mask=support_all,
                    decoy_method=decoy_method,
                    decoy_seed=_derive_seed(seed, 1, 0) if n_decoys > 0 else None,
                    n_decoys_requested=int(n_decoys),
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

        cov = _delete_one_cov_matrix(c_x, c_y, order, kind, paired=paired) if order <= 4 else None
        sh_med, sh_iqr, sh_anti = _split_half_reproducibility(
            c_x,
            c_y,
            order,
            kind,
            m.is_palindromic,
            paired=paired,
            n_splits=n_splits,
            seed=_derive_seed(seed, 2, m_idx),
        )

        decoy_vecs: list[np.ndarray] = []
        for dc in decoy_corpora:
            dx, dy, _, _ = _count_unit_matrices(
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
                df_units=df_u,
                df_units_x=df_x,
                df_units_y=df_y,
                paired_units=paired,
                max_unit_share=smax_u,
                split_half_cosine_median=sh_med,
                split_half_cosine_iqr=sh_iqr,
                antisymmetric_split_half_cosine_median=sh_anti,
                min_cell_count=int(min_cell_count),
                min_observed_cell=min_obs,
                support_mask=support_all,
                decoy_method=decoy_method,
                decoy_seed=_derive_seed(seed, 1, 0) if n_decoys > 0 else None,
                n_decoys_requested=int(n_decoys),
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
        unit_kind=eff_unit_kind,
        unit_mode=unit_mode,
        block_size=stored_block_size,
        n_splits=int(n_splits),
        entries=tuple(entries),
        input_hash=_sha256_inputs(corpus, unit_ids, lbl_arr, mask_list, kind, label_x=label_x, label_y=label_y),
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
        unit_mode=tmp.unit_mode,
        block_size=tmp.block_size,
        n_splits=tmp.n_splits,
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
# Independent-replicate reproducibility cosine + one-sided LCL (DMK-S33)
# ---------------------------------------------------------------------------
def _cosine_lcl_from_cov(
    va: np.ndarray,
    cov_a: np.ndarray,
    df_a: float,
    vb: np.ndarray,
    cov_b: np.ndarray,
    df_b: float,
    alpha: float,
) -> tuple[float, float, float, float]:
    """Return ``(cosine, lower_ci, se_atanh, df)`` using delta method on ``atanh(cos)``."""
    na = float(np.linalg.norm(va))
    nb = float(np.linalg.norm(vb))
    if not (math.isfinite(na) and math.isfinite(nb)) or na <= 0.0 or nb <= 0.0:
        return float("nan"), float("nan"), float("nan"), float("nan")
    r_hat = float(np.clip(np.dot(va, vb) / (na * nb), -1.0 + 1e-12, 1.0 - 1e-12))
    z_hat = math.atanh(r_hat)
    inv_one_m_r2 = 1.0 / (1.0 - r_hat * r_hat)
    ga = inv_one_m_r2 * (1.0 / na) * (vb / nb - r_hat * va / na)
    gb = inv_one_m_r2 * (1.0 / nb) * (va / na - r_hat * vb / nb)
    var_a = max(0.0, float(ga @ cov_a @ ga))
    var_b = max(0.0, float(gb @ cov_b @ gb))
    var_tot = var_a + var_b
    if not math.isfinite(var_tot) or var_tot <= 0.0:
        return float(np.dot(va, vb) / (na * nb)), float("nan"), float("nan"), float("nan")
    df_a_s = max(1.0, float(df_a))
    df_b_s = max(1.0, float(df_b))
    denom = (var_a * var_a) / df_a_s + (var_b * var_b) / df_b_s
    df_w = max(1.0, (var_tot * var_tot) / denom) if denom > 0.0 else min(df_a_s, df_b_s)
    se_z = math.sqrt(var_tot)
    t_crit = float(sp_stats.t.isf(alpha, df=df_w))
    lcl = float(math.tanh(z_hat - t_crit * se_z))
    return float(max(-1.0, min(1.0, np.dot(va, vb) / (na * nb)))), lcl, se_z, df_w


def reproducibility_cosine(
    sig_a: FrozenSignature,
    sig_b: FrozenSignature,
    *,
    masks: Sequence[Mask] | None = None,
    alpha: float = 0.05,
) -> list[ReproducibilityResult]:
    """Compute cosine similarity and one-sided ``1 - alpha`` lower limit between two independent signatures."""
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must be in (0, 1), got {alpha}")
    sig_a.verify_integrity()
    sig_b.verify_integrity()
    if sig_a.content_hash == sig_b.content_hash:
        raise ValueError("reproducibility_cosine refuses identical signatures (shared content_hash).")
    if sig_a.input_hash == sig_b.input_hash:
        raise ValueError("reproducibility_cosine refuses signatures sharing input_hash (not independent).")
    if sig_a.alphabet != sig_b.alphabet:
        raise ValueError(f"Alphabet mismatch: {sig_a.alphabet} != {sig_b.alphabet}")
    if sig_a.axis_order != sig_b.axis_order:
        raise ValueError(f"Axis-order mismatch: {sig_a.axis_order!r} != {sig_b.axis_order!r}")
    if sig_a.strand_mode != sig_b.strand_mode:
        raise ValueError(f"Strand-mode mismatch: {sig_a.strand_mode!r} != {sig_b.strand_mode!r}")
    if sig_a.kind != sig_b.kind:
        raise ValueError(f"Signature kind mismatch: {sig_a.kind!r} != {sig_b.kind!r}")

    map_a = {e.mask: e for e in sig_a.entries}
    map_b = {e.mask: e for e in sig_b.entries}
    if masks is None:
        mask_list = [e.mask for e in sig_a.entries if e.mask in map_b]
    else:
        mask_list = list(masks)

    out: list[ReproducibilityResult] = []
    for m in mask_list:
        if m not in map_a or m not in map_b:
            out.append(
                ReproducibilityResult(
                    sig_a_name=sig_a.name, sig_b_name=sig_b.name,
                    sig_a_content_hash=sig_a.content_hash, sig_b_content_hash=sig_b.content_hash,
                    mask=m, status="untested", untested_reason="mask_missing", alpha=alpha,
                    cosine=float("nan"), lower_ci=float("nan"), se_atanh=float("nan"), df=float("nan"),
                    antisymmetric_cosine=None, antisymmetric_lower_ci=None,
                    antisymmetric_se_atanh=None, antisymmetric_df=None,
                )
            )
            continue
        ea, eb = map_a[m], map_b[m]
        if ea.status != "tested" or eb.status != "tested":
            out.append(
                ReproducibilityResult(
                    sig_a_name=sig_a.name, sig_b_name=sig_b.name,
                    sig_a_content_hash=sig_a.content_hash, sig_b_content_hash=sig_b.content_hash,
                    mask=m, status="untested", untested_reason="source_untested", alpha=alpha,
                    cosine=float("nan"), lower_ci=float("nan"), se_atanh=float("nan"), df=float("nan"),
                    antisymmetric_cosine=None, antisymmetric_lower_ci=None,
                    antisymmetric_se_atanh=None, antisymmetric_df=None,
                )
            )
            continue
        if ea.covariance is None or eb.covariance is None:
            out.append(
                ReproducibilityResult(
                    sig_a_name=sig_a.name, sig_b_name=sig_b.name,
                    sig_a_content_hash=sig_a.content_hash, sig_b_content_hash=sig_b.content_hash,
                    mask=m, status="untested", untested_reason="missing_covariance", alpha=alpha,
                    cosine=float("nan"), lower_ci=float("nan"), se_atanh=float("nan"), df=float("nan"),
                    antisymmetric_cosine=None, antisymmetric_lower_ci=None,
                    antisymmetric_se_atanh=None, antisymmetric_df=None,
                )
            )
            continue
        cos_f, lcl_f, se_f, df_f = _cosine_lcl_from_cov(
            ea.raw_vector, ea.covariance, ea.df_units,
            eb.raw_vector, eb.covariance, eb.df_units,
            alpha,
        )
        anti_cos: float | None = None
        anti_lcl: float | None = None
        anti_se: float | None = None
        anti_df: float | None = None
        if m.is_palindromic and m.order >= 3 and ea.antisymmetric_vector is not None and eb.antisymmetric_vector is not None:
            n_words = ALPHABET_SIZE ** m.order
            rc_perm = build_rc_word_perm(m.order)
            a_mat = 0.5 * (np.eye(n_words, dtype=np.float64) - np.eye(n_words, dtype=np.float64)[rc_perm])
            cov_a_anti = a_mat @ ea.covariance @ a_mat.T
            cov_b_anti = a_mat @ eb.covariance @ a_mat.T
            anti_cos, anti_lcl, anti_se, anti_df = _cosine_lcl_from_cov(
                ea.antisymmetric_vector, cov_a_anti, ea.df_units,
                eb.antisymmetric_vector, cov_b_anti, eb.df_units,
                alpha,
            )
        if not math.isfinite(cos_f) or not math.isfinite(lcl_f):
            out.append(
                ReproducibilityResult(
                    sig_a_name=sig_a.name, sig_b_name=sig_b.name,
                    sig_a_content_hash=sig_a.content_hash, sig_b_content_hash=sig_b.content_hash,
                    mask=m, status="untested", untested_reason="degenerate_variance_or_norm", alpha=alpha,
                    cosine=cos_f, lower_ci=lcl_f, se_atanh=se_f, df=df_f,
                    antisymmetric_cosine=anti_cos, antisymmetric_lower_ci=anti_lcl,
                    antisymmetric_se_atanh=anti_se, antisymmetric_df=anti_df,
                )
            )
            continue
        out.append(
            ReproducibilityResult(
                sig_a_name=sig_a.name, sig_b_name=sig_b.name,
                sig_a_content_hash=sig_a.content_hash, sig_b_content_hash=sig_b.content_hash,
                mask=m, status="tested", untested_reason=None, alpha=alpha,
                cosine=cos_f, lower_ci=lcl_f, se_atanh=se_f, df=df_f,
                antisymmetric_cosine=anti_cos, antisymmetric_lower_ci=anti_lcl,
                antisymmetric_se_atanh=anti_se, antisymmetric_df=anti_df,
            )
        )
    return out


# ---------------------------------------------------------------------------
# Broad-null delete-one jackknife projection + excess correction + omnibus test
# ---------------------------------------------------------------------------
def _jackknife_theta_and_se(
    w: np.ndarray,
    c_x: np.ndarray,
    c_y: np.ndarray | None,
    target_kind: SignatureKind,
    *,
    paired: bool = False,
) -> tuple[float, float, float, float]:
    """Return ``(theta_hat, se_theta, df_satt, target_norm)`` for fixed unit vector ``w``."""
    t_x = c_x.sum(axis=0)
    order = int(round(math.log(w.size, ALPHABET_SIZE)))
    if target_kind == "state":
        u_hat = _center_vec(np.log(t_x), order)
        theta = float(np.dot(w, u_hat))
        loo = np.log(t_x[None, :] - c_x) @ w
        loo_c = loo - float(loo.mean())
        var_hat = float(np.dot(loo_c, loo_c))
        df_val = _satterthwaite_df_from_shares(c_x.sum(axis=1))
        return theta, math.sqrt(max(var_hat, 0.0)), df_val, float(np.linalg.norm(u_hat))

    assert c_y is not None
    t_y = c_y.sum(axis=0)
    u_hat = _center_vec(np.log(t_x) - np.log(t_y), order)
    theta = float(np.dot(w, u_hat))

    if target_kind == "strand" or (target_kind == "contrast" and paired):
        loo = (np.log(t_x[None, :] - c_x) - np.log(t_y[None, :] - c_y)) @ w
        loo_c = loo - float(loo.mean())
        var_hat = float(np.dot(loo_c, loo_c))
        df_val = _satterthwaite_df_from_shares(c_x.sum(axis=1) + c_y.sum(axis=1))
        return theta, math.sqrt(max(var_hat, 0.0)), df_val, float(np.linalg.norm(u_hat))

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
    return theta, math.sqrt(max(var_hat, 0.0)), max(1.0, df_val), float(np.linalg.norm(u_hat))


def _precompute_excess_loo(
    cx_raw: np.ndarray,
    cy_raw: np.ndarray | None,
    cx_shufs: Sequence[np.ndarray],
    cy_shufs: Sequence[np.ndarray] | None,
    order: int,
    target_kind: SignatureKind,
    *,
    paired: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray | None]:
    """Precompute ``(u_raw, u_comp, u_excess, loo_x_excess, loo_y_excess_or_none)``."""
    tx_r = cx_raw.sum(axis=0)
    S = len(cx_shufs)
    if target_kind == "state":
        u_raw = _center_vec(np.log(tx_r), order)
        u_shuf_acc = np.zeros_like(u_raw)
        loo_x_shuf = np.zeros_like(cx_raw, dtype=np.float64)
        for cxs in cx_shufs:
            txs = cxs.sum(axis=0)
            u_shuf_acc += _center_vec(np.log(txs), order)
            loo_x_shuf += np.log(txs[None, :] - cxs)
        u_comp = u_shuf_acc / float(S)
        u_exc = u_raw - u_comp
        loo_x_exc = np.log(tx_r[None, :] - cx_raw) - (loo_x_shuf / float(S))
        loo_x_exc -= loo_x_exc.mean(axis=0, keepdims=True)
        return u_raw, u_comp, u_exc, loo_x_exc, None

    assert cy_raw is not None and cy_shufs is not None
    ty_r = cy_raw.sum(axis=0)
    u_raw = _center_vec(np.log(tx_r) - np.log(ty_r), order)
    u_shuf_acc = np.zeros_like(u_raw)
    if target_kind == "strand" or paired:
        loo_shuf = np.zeros_like(cx_raw, dtype=np.float64)
        for cxs, cys in zip(cx_shufs, cy_shufs):
            txs, tys = cxs.sum(axis=0), cys.sum(axis=0)
            u_shuf_acc += _center_vec(np.log(txs) - np.log(tys), order)
            loo_shuf += np.log(txs[None, :] - cxs) - np.log(tys[None, :] - cys)
        u_comp = u_shuf_acc / float(S)
        u_exc = u_raw - u_comp
        loo_exc = (np.log(tx_r[None, :] - cx_raw) - np.log(ty_r[None, :] - cy_raw)) - (loo_shuf / float(S))
        loo_exc -= loo_exc.mean(axis=0, keepdims=True)
        return u_raw, u_comp, u_exc, loo_exc, None

    # Unpaired contrast: independent LOO differences per class.
    loo_x_shuf = np.zeros_like(cx_raw, dtype=np.float64)
    loo_y_shuf = np.zeros_like(cy_raw, dtype=np.float64)
    for cxs, cys in zip(cx_shufs, cy_shufs):
        txs, tys = cxs.sum(axis=0), cys.sum(axis=0)
        u_shuf_acc += _center_vec(np.log(txs) - np.log(tys), order)
        loo_x_shuf += np.log(txs[None, :] - cxs)
        loo_y_shuf += -np.log(tys[None, :] - cys)
    u_comp = u_shuf_acc / float(S)
    u_exc = u_raw - u_comp
    loo_x_exc = np.log(tx_r[None, :] - cx_raw) - (loo_x_shuf / float(S))
    loo_x_exc -= loo_x_exc.mean(axis=0, keepdims=True)
    loo_y_exc = -np.log(ty_r[None, :] - cy_raw) - (loo_y_shuf / float(S))
    loo_y_exc -= loo_y_exc.mean(axis=0, keepdims=True)
    return u_raw, u_comp, u_exc, loo_x_exc, loo_y_exc


def _excess_stat_from_loo(
    w: np.ndarray,
    u_exc: np.ndarray,
    loo_x_exc: np.ndarray,
    loo_y_exc: np.ndarray | None,
    df_x: float,
    df_y: float,
) -> tuple[float, float, float]:
    """Return ``(theta_excess, se_theta, df_satt)`` using precomputed excess LOO matrices."""
    theta_e = float(np.dot(w, u_exc))
    if loo_y_exc is None:
        lx = loo_x_exc @ w
        vx = float(np.dot(lx, lx))
        return theta_e, math.sqrt(max(vx, 0.0)), max(1.0, df_x)
    lx = loo_x_exc @ w
    ly = loo_y_exc @ w
    vx = float(np.dot(lx, lx))
    vy = float(np.dot(ly, ly))
    vt = vx + vy
    if vt <= 0.0:
        df_v = min(df_x, df_y)
    else:
        den = (vx * vx) / max(df_x, 1.0) + (vy * vy) / max(df_y, 1.0)
        df_v = float((vt * vt) / den) if den > 0.0 else min(df_x, df_y)
    return theta_e, math.sqrt(max(vt, 0.0)), max(1.0, df_v)


def _target_omnibus_wb(
    c_x: np.ndarray,
    c_y: np.ndarray | None,
    order: int,
    target_kind: SignatureKind,
    *,
    paired: bool = False,
    antisymmetric: bool = False,
    subspace: SubspaceKind | None = None,
    n_boot: int = 999,
    seed: int = 0,
) -> tuple[float, float]:
    """Cluster-aware top-order omnibus test on raw target units using studentized Rademacher WB."""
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
        z_c = (z_raw - z_raw.mean(axis=0, keepdims=True)).T
    elif target_kind == "strand" or paired:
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
        z_c = (z_raw - z_raw.mean(axis=0, keepdims=True)).T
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


def _target_excess_omnibus_wb(
    u_exc: np.ndarray,
    loo_x_exc: np.ndarray,
    loo_y_exc: np.ndarray | None,
    w_x: np.ndarray,
    w_y: np.ndarray | None,
    order: int,
    *,
    subspace: SubspaceKind,
    n_boot: int = 999,
    seed: int = 0,
) -> tuple[float, float]:
    """Cluster-aware omnibus WB test on ``u_excess`` using paired unit excess LOO scores."""
    q = _interaction_basis(order, subspace=subspace)
    u_use = _antisymmetric_part(u_exc, order) if subspace == "antisymmetric" else u_exc
    if loo_y_exc is None:
        wx_all = w_x.astype(np.float64)
        kx = wx_all > 0.0
        wx = wx_all[kx]
        wx = wx / float(wx.sum())
        z_raw = -(loo_x_exc[kx] @ q) * (1.0 - wx)[:, None]
        z_c = (z_raw - z_raw.mean(axis=0, keepdims=True)).T
        weights = wx
    else:
        assert w_y is not None
        wx_all = w_x.astype(np.float64)
        wy_all = w_y.astype(np.float64)
        kx = wx_all > 0.0
        ky = wy_all > 0.0
        wx = wx_all[kx] / float(wx_all[kx].sum())
        wy = wy_all[ky] / float(wy_all[ky].sum())
        zx = -(loo_x_exc[kx] @ q) * (1.0 - wx)[:, None]
        zx = zx - zx.mean(axis=0, keepdims=True)
        zy = -(loo_y_exc[ky] @ q) * (1.0 - wy)[:, None]
        zy = zy - zy.mean(axis=0, keepdims=True)
        z_c = np.hstack([zx.T, zy.T])
        weights = np.concatenate([0.5 * wx, 0.5 * wy])

    u_q = u_use @ q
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
    n_requested: int,
    required_n: int | None = None,
    method: str | None = None,
    decoy_quality_warning: str | None = None,
    decoy_details: tuple[dict[str, Any], ...] = (),
) -> DecoyFamilyRank:
    n_dec = int(decoy_stats.size)
    if required_n is not None and n_dec < int(required_n):
        reason = f"insufficient_decoys: {n_dec} < {int(required_n)}"
        warnings.warn(
            f"Decoy family {family!r} has only {n_dec} surviving decoys (< required {int(required_n)}); "
            "refusing to rank (DMK-S32).",
            UserWarning,
            stacklevel=3,
        )
        return DecoyFamilyRank(
            family=family,
            rank_stat=rank_stat,
            n_decoys=n_dec,
            n_decoys_requested=int(n_requested),
            n_ge=0,
            rank_p=float("nan"),
            method=method,
            observed_stat=obs_stat,
            refused_reason=reason,
            decoy_quality_warning=decoy_quality_warning,
            decoy_details=decoy_details,
        )
    if n_dec == 0 or not math.isfinite(obs_stat):
        return DecoyFamilyRank(
            family=family,
            rank_stat=rank_stat,
            n_decoys=n_dec,
            n_decoys_requested=int(n_requested),
            n_ge=0,
            rank_p=float("nan"),
            method=method,
            observed_stat=obs_stat,
            decoy_quality_warning=decoy_quality_warning,
            decoy_details=decoy_details,
        )
    tol = _TIE_ATOL + _TIE_RTOL * max(abs(obs_stat), 1.0)
    n_ge = int(np.count_nonzero(decoy_stats + tol >= obs_stat))
    return DecoyFamilyRank(
        family=family,
        rank_stat=rank_stat,
        n_decoys=n_dec,
        n_decoys_requested=int(n_requested),
        n_ge=n_ge,
        rank_p=float((1 + n_ge) / (1 + n_dec)),
        method=method,
        observed_stat=obs_stat,
        decoy_max_stat=float(np.max(decoy_stats)),
        decoy_median_stat=float(np.median(decoy_stats)),
        decoy_quality_warning=decoy_quality_warning,
        decoy_details=decoy_details,
    )


def _stat_for_excess_direction(
    w: np.ndarray,
    u_exc: np.ndarray,
    loo_x_exc: np.ndarray,
    loo_y_exc: np.ndarray | None,
    df_x: float,
    df_y: float,
    target_norm: float,
    rank_stat: RankStat,
) -> float:
    th = float(np.dot(w, u_exc))
    if rank_stat == "abs_theta":
        return abs(th)
    if rank_stat == "abs_cos":
        return abs(th / target_norm) if target_norm > 0.0 else float("nan")
    _, se, _ = _excess_stat_from_loo(w, u_exc, loo_x_exc, loo_y_exc, df_x, df_y)
    return abs(th / se) if se > 0.0 else float("nan")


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


def _validate_unrelated_decoys(
    signatures: Sequence[FrozenSignature],
    unrelated_decoys: Sequence[FrozenSignature],
) -> None:
    """Refuse duplicate or source-overlapping unrelated decoys (DMK-S32)."""
    src_content = {s.content_hash for s in signatures}
    src_input = {s.input_hash for s in signatures}
    seen_content: dict[str, str] = {}
    seen_input: dict[str, str] = {}
    seen_vecs: dict[Mask, list[tuple[str, np.ndarray]]] = {}

    for dsig in unrelated_decoys:
        if dsig.content_hash in src_content:
            raise ValueError(
                f"Unrelated decoy {dsig.name!r} shares content_hash with a source signature (DMK-S32)."
            )
        if dsig.input_hash in src_input:
            raise ValueError(
                f"Unrelated decoy {dsig.name!r} shares input_hash with a source signature (DMK-S32)."
            )
        if dsig.content_hash in seen_content:
            raise ValueError(
                f"Duplicate unrelated decoy {dsig.name!r} shares content_hash with "
                f"{seen_content[dsig.content_hash]!r} (DMK-S32)."
            )
        if dsig.input_hash in seen_input:
            raise ValueError(
                f"Duplicate unrelated decoy {dsig.name!r} shares input_hash with "
                f"{seen_input[dsig.input_hash]!r} (DMK-S32)."
            )
        seen_content[dsig.content_hash] = dsig.name
        seen_input[dsig.input_hash] = dsig.name
        for de in dsig.entries:
            if de.status != "tested":
                continue
            v = np.asarray(de.raw_vector, dtype=np.float64)
            prev_list = seen_vecs.setdefault(de.mask, [])
            for prev_name, prev_v in prev_list:
                if prev_v.shape == v.shape and np.allclose(prev_v, v, rtol=1e-12, atol=_DUP_VEC_ATOL):
                    raise ValueError(
                        f"Duplicate unrelated decoy vector: {dsig.name!r} matches "
                        f"{prev_name!r} on mask {de.mask.positions} (DMK-S32)."
                    )
            prev_list.append((dsig.name, v))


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
    required_n_permuted_decoys: int | None = None,
    required_n_unrelated_decoys: int | None = None,
    composition_window_bp: int = DEFAULT_COMPOSITION_WINDOW_BP,
    n_composition_shuffles: int = DEFAULT_N_COMPOSITION_SHUFFLES,
    rank_stat: RankStat = "abs_cos",
    alpha: float = 0.05,
    min_cell_count: int = DEFAULT_MIN_CELL_COUNT,
    min_units: int = DEFAULT_MIN_UNITS,
    min_effective_units: float = DEFAULT_MIN_EFFECTIVE_UNITS,
    max_unit_share: float = DEFAULT_MAX_UNIT_SHARE,
    min_antisym_share: float = DEFAULT_MIN_ANTISYM_SHARE,
    min_antisym_repro: float = DEFAULT_MIN_ANTISYM_REPRO,
    n_omnibus_boot: int = 999,
    seed: int = 0,
) -> list[ProjectionResult]:
    """Project frozen signature(s) onto ``target`` with windowed composition correction (DMK-S29..S38)."""
    if target_kind not in ("state", "contrast", "strand"):
        raise ValueError(f"Invalid target_kind: {target_kind!r}")
    if unit_mode not in ("sequence", "block"):
        raise ValueError(f"Invalid unit_mode: {unit_mode!r}")
    if rank_stat not in ("abs_cos", "abs_theta", "abs_t"):
        raise ValueError(f"Invalid rank_stat: {rank_stat!r}")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must be in (0, 1), got {alpha}")
    if min_cell_count < 1:
        raise ValueError(f"min_cell_count must be >= 1, got {min_cell_count}")
    if isinstance(composition_window_bp, bool) or int(composition_window_bp) < 2:
        raise ValueError(f"composition_window_bp must be >= 2, got {composition_window_bp!r}")
    if isinstance(n_composition_shuffles, bool) or int(n_composition_shuffles) < 1:
        raise ValueError(f"n_composition_shuffles must be >= 1, got {n_composition_shuffles!r}")
    if target_kind == "strand" and target.strand_mode != "single":
        raise ValueError("target_kind='strand' requires target.strand_mode == 'single'")

    for sig in signatures:
        sig.verify_integrity()
    for dsig in unrelated_decoys:
        dsig.verify_integrity()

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
    _validate_unrelated_decoys(signatures, unrelated_decoys)

    lbl_arr = (
        (target.labels if target_kind == "contrast" else None)
        if labels is None
        else np.asarray(labels, dtype=np.int32)
    )
    target_hash = _sha256_inputs(
        target,
        unit_ids,
        lbl_arr,
        sorted({e.mask for s in signatures for e in s.entries}, key=lambda mm: mm.positions),
        target_kind,
        label_x=label_x,
        label_y=label_y,
    )
    g_commit = _git_commit()
    g_dirty = _git_dirty()
    stored_bs: int | None = int(block_size) if unit_mode == "block" else None

    mask_cache: dict[Mask, tuple[np.ndarray, np.ndarray | None, list[np.ndarray], list[np.ndarray] | None, bool]] = {}
    pre_cache: dict[Mask, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray | None, float, float, np.ndarray, np.ndarray | None]] = {}
    omni_cache: dict[tuple[Mask, SubspaceKind], tuple[float, float]] = {}
    rand_cache: dict[tuple[int, SubspaceKind], np.ndarray] = {}

    raw_results: list[dict[str, Any]] = []
    pair_idx = 0
    for sig in signatures:
        for entry in sig.entries:
            m = entry.mask
            order = entry.order
            pair_idx += 1

            use_anti = target_kind == "strand"

            def _untested(reason: str, n_u: int = 0, eff_u: float = 0.0, smax: float = 1.0, paired_flag: bool = False) -> dict[str, Any]:
                return {
                    "signature_name": sig.name,
                    "signature_kind": sig.kind,
                    "target_kind": target_kind,
                    "mask": m,
                    "status": "untested",
                    "untested_reason": reason,
                    "used_antisymmetric": use_anti,
                    "paired_units": paired_flag,
                    "theta_raw": float("nan"),
                    "theta_composition": float("nan"),
                    "theta_excess": float("nan"),
                    "se_theta": float("nan"),
                    "ci_low": float("nan"),
                    "ci_high": float("nan"),
                    "t_stat": float("nan"),
                    "df": float("nan"),
                    "p_value": float("nan"),
                    "alignment_cos": float("nan"),
                    "direction": "untested",
                    "target_norm": float("nan"),
                    "n_units": n_u,
                    "effective_n_units": eff_u,
                    "max_unit_share": smax,
                    "omnibus_stat": float("nan"),
                    "omnibus_p": float("nan"),
                    "decoy_ranks": {},
                    "signature_content_hash": sig.content_hash,
                    "signature_input_hash": sig.input_hash,
                }

            if use_anti and not m.is_palindromic:
                raw_results.append(_untested("non_palindromic_mask"))
                continue
            if int(composition_window_bp) < m.span:
                raise ValueError(
                    f"composition_window_bp={composition_window_bp} must be >= mask.span={m.span} "
                    f"for mask {m.positions}"
                )
            if entry.status != "tested":
                raw_results.append(_untested(f"source_{entry.untested_reason or 'untested'}"))
                continue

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

            mask_tag = _derive_seed(300, *m.positions)
            if m not in mask_cache:
                mask_cache[m] = _count_windowed_raw_and_shuffled(
                    target,
                    m,
                    target_kind=target_kind,
                    unit_ids=unit_ids,
                    unit_mode=unit_mode,
                    block_size=block_size,
                    max_blocks=max_blocks,
                    labels=lbl_arr,
                    label_x=label_x,
                    label_y=label_y,
                    window_bp=int(composition_window_bp),
                    n_shuffles=int(n_composition_shuffles),
                    seed=seed,
                    mask_tag=mask_tag,
                )
            cx_r, cy_r, cx_sh, cy_sh, paired = mask_cache[m]

            if target_kind == "strand" or (target_kind == "contrast" and paired):
                assert cy_r is not None
                n_u, eff_u, smax = _unit_stats((cx_r.sum(axis=1) + cy_r.sum(axis=1))[:, None])
            elif target_kind == "contrast":
                assert cy_r is not None
                nx, ex, sx = _unit_stats(cx_r)
                ny, ey, sy = _unit_stats(cy_r)
                n_u, eff_u, smax = min(nx, ny), min(ex, ey), max(sx, sy)
            else:
                n_u, eff_u, smax = _unit_stats(cx_r)

            # Strict no-pseudocount support check on BOTH raw and EVERY shuffle!
            def _support_ok(cx_m: np.ndarray, cy_m: np.ndarray | None) -> bool:
                if cx_m.shape[0] < 2:
                    return False
                tx_m = cx_m.sum(axis=0)
                if np.any(tx_m < float(min_cell_count)) or not bool(np.all((tx_m[None, :] - cx_m) > 0.0)):
                    return False
                if cy_m is not None:
                    if cy_m.shape[0] < 2:
                        return False
                    ty_m = cy_m.sum(axis=0)
                    if np.any(ty_m < float(min_cell_count)) or not bool(np.all((ty_m[None, :] - cy_m) > 0.0)):
                        return False
                return True

            sup_ok = _support_ok(cx_r, cy_r)
            if sup_ok:
                for s_i, cxs in enumerate(cx_sh):
                    cys = None if cy_sh is None else cy_sh[s_i]
                    if not _support_ok(cxs, cys):
                        sup_ok = False
                        break
            if not sup_ok:
                raw_results.append(_untested("sparse_support", n_u, eff_u, smax, paired))
                continue
            if smax > max_unit_share:
                raw_results.append(_untested("dominant_unit", n_u, eff_u, smax, paired))
                continue
            if n_u < min_units or eff_u < min_effective_units:
                raw_results.append(_untested("insufficient_effective_units", n_u, eff_u, smax, paired))
                continue

            if m not in pre_cache:
                u_raw, u_comp, u_exc, loo_x_exc, loo_y_exc = _precompute_excess_loo(
                    cx_r, cy_r, cx_sh, cy_sh, order, target_kind, paired=paired
                )
                if target_kind == "strand" or (target_kind == "contrast" and paired):
                    assert cy_r is not None
                    wx_arr = cx_r.sum(axis=1) + cy_r.sum(axis=1)
                    wy_arr = None
                    df_x_v = _satterthwaite_df_from_shares(wx_arr)
                    df_y_v = df_x_v
                elif target_kind == "contrast":
                    assert cy_r is not None
                    wx_arr = cx_r.sum(axis=1)
                    wy_arr = cy_r.sum(axis=1)
                    df_x_v = _satterthwaite_df_from_shares(wx_arr)
                    df_y_v = _satterthwaite_df_from_shares(wy_arr)
                else:
                    wx_arr = cx_r.sum(axis=1)
                    wy_arr = None
                    df_x_v = _satterthwaite_df_from_shares(wx_arr)
                    df_y_v = df_x_v
                pre_cache[m] = (u_raw, u_comp, u_exc, loo_x_exc, loo_y_exc, df_x_v, df_y_v, wx_arr, wy_arr)

            u_raw, u_comp, u_exc, loo_x_exc, loo_y_exc, df_x_v, df_y_v, wx_arr, wy_arr = pre_cache[m]
            theta_raw = float(np.dot(w, u_raw))
            theta_comp = float(np.dot(w, u_comp))
            theta_exc, se, df_val = _excess_stat_from_loo(w, u_exc, loo_x_exc, loo_y_exc, df_x_v, df_y_v)
            u_exc_sub = _antisymmetric_part(u_exc, order) if use_anti else u_exc
            t_norm = float(np.linalg.norm(u_exc_sub))

            # Zero-variance guard (DMK-S36 / E9): refuse degenerate identical units instead of p ~ 1e-132.
            _, se_raw_chk, _, _ = _jackknife_theta_and_se(w, cx_r, cy_r, target_kind, paired=paired)
            se_floor = 1e-12 * max(1.0, abs(theta_exc), abs(theta_raw), float(np.max(np.abs(u_exc))))
            if (not math.isfinite(se)) or se <= se_floor or (not math.isfinite(se_raw_chk)) or se_raw_chk <= se_floor:
                raw_results.append(_untested("zero_unit_variance", n_u, eff_u, smax, paired))
                continue

            t_stat = float(theta_exc / se)
            p_val = float(2.0 * sp_stats.t.sf(abs(t_stat), df=df_val))
            t_crit = float(sp_stats.t.isf(0.5 * alpha, df=df_val))
            ci_lo = float(theta_exc - t_crit * se)
            ci_hi = float(theta_exc + t_crit * se)
            align = float(theta_exc / t_norm) if t_norm > 0.0 else float("nan")
            direction: TransferDirection = (
                "aligned" if theta_exc > 0.0 else ("reversed" if theta_exc < 0.0 else "zero")
            )

            eff_subspace: SubspaceKind = (
                "antisymmetric"
                if use_anti
                else ("symmetric" if (target.strand_mode == "both" and m.is_palindromic) else "full")
            )
            okey = (m, eff_subspace)
            if okey not in omni_cache:
                sub_code_o = {"full": 0, "antisymmetric": 1, "symmetric": 2}[eff_subspace]
                omni_cache[okey] = _target_excess_omnibus_wb(
                    u_exc,
                    loo_x_exc,
                    loo_y_exc,
                    wx_arr,
                    wy_arr,
                    order,
                    subspace=eff_subspace,
                    n_boot=n_omnibus_boot,
                    seed=_derive_seed(seed, 4, mask_tag, sub_code_o),
                )
            omni_stat, omni_p = omni_cache[okey]

            obs_rstat = (
                abs(align)
                if rank_stat == "abs_cos"
                else (abs(theta_exc) if rank_stat == "abs_theta" else abs(t_stat))
            )
            decoy_ranks: dict[str, DecoyFamilyRank] = {}

            # 1) permuted_source (mandatory)
            ps_stats: list[float] = []
            if entry.permuted_source_decoys is not None and entry.permuted_source_decoys.shape[0] > 0:
                for row in entry.permuted_source_decoys:
                    dv = _antisymmetric_part(row, order) if use_anti else row
                    du, dn = _normalize(dv)
                    if dn > 0.0:
                        sv = _stat_for_excess_direction(
                            du, u_exc, loo_x_exc, loo_y_exc, df_x_v, df_y_v, t_norm, rank_stat
                        )
                        if math.isfinite(sv):
                            ps_stats.append(sv)
            decoy_ranks["permuted_source"] = _rank_against_family(
                obs_rstat,
                np.asarray(ps_stats, dtype=np.float64),
                family="permuted_source",
                rank_stat=rank_stat,
                n_requested=entry.n_decoys_requested,
                required_n=required_n_permuted_decoys,
                method=entry.decoy_method,
            )

            # 2) unrelated_assays (mandatory, quality-checked; DMK-S32)
            ua_stats: list[float] = []
            ua_details: list[dict[str, Any]] = []
            ua_repros: list[float] = []
            ua_has_nonfinite_repro = False
            for dsig in unrelated_decoys:
                try:
                    de = dsig.entry_for_mask(m)
                except KeyError:
                    continue
                d_repro = (
                    de.antisymmetric_split_half_cosine_median
                    if (use_anti and order >= 3)
                    else de.split_half_cosine_median
                )
                ua_details.append(
                    {
                        "name": dsig.name,
                        "content_hash": dsig.content_hash,
                        "input_hash": dsig.input_hash,
                        "n_units": int(de.n_units),
                        "effective_n_units": float(de.effective_n_units) if math.isfinite(de.effective_n_units) else None,
                        "split_half_cosine_median": float(de.split_half_cosine_median) if math.isfinite(de.split_half_cosine_median) else None,
                        "antisymmetric_split_half_cosine_median": (
                            None
                            if de.antisymmetric_split_half_cosine_median is None or not math.isfinite(de.antisymmetric_split_half_cosine_median)
                            else float(de.antisymmetric_split_half_cosine_median)
                        ),
                        "status": de.status,
                    }
                )
                if de.status != "tested":
                    continue
                if d_repro is not None and math.isfinite(d_repro):
                    ua_repros.append(float(d_repro))
                else:
                    ua_has_nonfinite_repro = True
                dv_raw = de.antisymmetric_vector if use_anti else de.raw_vector
                if dv_raw is None:
                    continue
                du, dn = _normalize(dv_raw)
                if dn > 0.0:
                    sv = _stat_for_excess_direction(
                        du, u_exc, loo_x_exc, loo_y_exc, df_x_v, df_y_v, t_norm, rank_stat
                    )
                    if math.isfinite(sv):
                        ua_stats.append(sv)

            ua_warn: str | None = None
            src_repro = (
                entry.antisymmetric_split_half_cosine_median
                if (use_anti and order >= 3)
                else entry.split_half_cosine_median
            )
            if ua_stats:
                if ua_has_nonfinite_repro:
                    ua_warn = "One or more unrelated decoys have non-finite split-half reproducibility (DMK-S32)."
                elif src_repro is not None and math.isfinite(src_repro) and ua_repros:
                    med_d = float(np.median(np.asarray(ua_repros, dtype=np.float64)))
                    if med_d < float(src_repro) - _DECOY_REPRO_TOL:
                        ua_warn = (
                            f"Unrelated decoys are less reproducible than source {sig.name!r} "
                            f"(median decoy={med_d:.3f} vs source={float(src_repro):.3f}; DMK-S32)."
                        )
                if ua_warn is not None:
                    warnings.warn(ua_warn, UserWarning, stacklevel=2)

            decoy_ranks["unrelated_assays"] = _rank_against_family(
                obs_rstat,
                np.asarray(ua_stats, dtype=np.float64),
                family="unrelated_assays",
                rank_stat=rank_stat,
                n_requested=len(unrelated_decoys),
                required_n=required_n_unrelated_decoys,
                method="frozen_unrelated_signatures",
                decoy_quality_warning=ua_warn,
                decoy_details=tuple(ua_details),
            )

            # 3) random_directions (reference only, never pooled)
            rkey = (order, eff_subspace)
            if rkey not in rand_cache:
                sub_code = {"full": 0, "antisymmetric": 1, "symmetric": 2}[eff_subspace]
                rand_cache[rkey] = _draw_random_unit_directions(
                    order,
                    False,
                    n_random_decoys,
                    _derive_seed(seed, 5, order * 10 + sub_code),
                    subspace=eff_subspace,
                )
            rand_vecs = rand_cache[rkey]
            rd_stats = np.array(
                [
                    _stat_for_excess_direction(
                        rv, u_exc, loo_x_exc, loo_y_exc, df_x_v, df_y_v, t_norm, rank_stat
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
                n_requested=int(n_random_decoys),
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
                    "paired_units": paired,
                    "theta_raw": theta_raw,
                    "theta_composition": theta_comp,
                    "theta_excess": theta_exc,
                    "se_theta": se,
                    "ci_low": ci_lo,
                    "ci_high": ci_hi,
                    "t_stat": t_stat,
                    "df": df_val,
                    "p_value": p_val,
                    "alignment_cos": align,
                    "direction": direction,
                    "target_norm": t_norm,
                    "n_units": n_u,
                    "effective_n_units": eff_u,
                    "max_unit_share": smax,
                    "omnibus_stat": omni_stat,
                    "omnibus_p": omni_p,
                    "decoy_ranks": decoy_ranks,
                    "signature_content_hash": sig.content_hash,
                    "signature_input_hash": sig.input_hash,
                }
            )

    p_adj = _holm_adjust([r["p_value"] for r in raw_results])
    family_size = int(sum(1 for r in raw_results if r["status"] == "tested" and math.isfinite(r["p_value"])))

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
        k = (r["mask"], bool(r["used_antisymmetric"]))
        out.append(
            ProjectionResult(
                signature_name=r["signature_name"],
                signature_kind=r["signature_kind"],
                target_kind=r["target_kind"],
                mask=r["mask"],
                status=r["status"],
                untested_reason=r["untested_reason"],
                used_antisymmetric=r["used_antisymmetric"],
                paired_units=r["paired_units"],
                theta_raw=r["theta_raw"],
                theta_composition=r["theta_composition"],
                theta_excess=r["theta_excess"],
                se_theta=r["se_theta"],
                ci_low=r["ci_low"],
                ci_high=r["ci_high"],
                t_stat=r["t_stat"],
                df=r["df"],
                p_value=r["p_value"],
                p_adj=float(p_adj[i]),
                alignment_cos=r["alignment_cos"],
                direction=r["direction"],
                target_norm=r["target_norm"],
                n_units=r["n_units"],
                effective_n_units=r["effective_n_units"],
                max_unit_share=r["max_unit_share"],
                omnibus_stat=r["omnibus_stat"],
                omnibus_p=r["omnibus_p"],
                omnibus_p_adj=float(omni_adj_map.get(k, float("nan"))),
                decoy_ranks=r["decoy_ranks"],
                family_size=family_size,
                signature_content_hash=r["signature_content_hash"],
                signature_input_hash=r["signature_input_hash"],
                target_input_hash=target_hash,
                seed=int(seed),
                composition_window_bp=int(composition_window_bp),
                n_composition_shuffles=int(n_composition_shuffles),
                unit_mode=unit_mode,
                block_size=stored_bs,
                min_cell_count=int(min_cell_count),
                git_commit=g_commit,
                git_dirty=g_dirty,
                alpha=alpha,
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
    "DEFAULT_COMPOSITION_WINDOW_BP",
    "DEFAULT_MAX_UNIT_SHARE",
    "DEFAULT_MIN_ANTISYM_REPRO",
    "DEFAULT_MIN_ANTISYM_SHARE",
    "DEFAULT_MIN_CELL_COUNT",
    "DEFAULT_MIN_EFFECTIVE_UNITS",
    "DEFAULT_MIN_UNITS",
    "DEFAULT_N_COMPOSITION_SHUFFLES",
    "SIGNATURE_SCHEMA_VERSION",
    "DecoyFamilyRank",
    "DecoyMethod",
    "FrozenSignature",
    "ProjectionResult",
    "RankStat",
    "ReproducibilityResult",
    "SignatureKind",
    "SignatureMaskEntry",
    "TransferDirection",
    "build_signature",
    "format_signature_top_words",
    "load_signature",
    "project_signature",
    "project_signatures",
    "reproducibility_cosine",
    "save_signature",
]
