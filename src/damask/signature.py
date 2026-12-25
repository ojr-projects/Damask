"""Frozen top-order signatures, controls, calibrated detectors, and transfer projection.

Implements Damask v1.0 (``damask.signature.v3``) per ``docs/SIGNATURE_V1_SPEC.md``
and ``DMK-S29``–``DMK-S39``:

- **One control path everywhere (``DMK-S39``):** :func:`build_signature`,
  :func:`reproducibility_cosine`, split-half reproducibility, permuted-source
  decoys, :func:`project_signatures`, :func:`detect_strand`, and
  :func:`detect_activity` all flow through the same control-subtraction engine
  (:func:`_estimate_dataset_mask`). Excess (``raw - control``) is the default
  everywhere; raw and control vectors are stored alongside it.
- **Bring your own control (Spec §2):** ``"builtin"`` (dinucleotide shuffle in
  100-nt non-overlapping windows, ``S=5`` shuffles averaged, paired unit+shuffle
  deletion), ``"matched"`` (user controls matched to units, paired deletion),
  ``"unmatched"`` (independent control corpus, control uncertainty added), or
  ``"none"`` (raw readout labelled ``"no control"``). Sequences shorter than one
  window use the whole sequence and record it. Composition match (1-mer & 2-mer)
  is always reported and warns when far off.
- **Two calibrated detectors (Spec §3):**
  :func:`detect_strand` (``sense - rc``) and :func:`detect_activity`
  (``(sense - rc)_X - (sense - rc)_Y``), for either a frozen signature or an
  omnibus test, with a 1,000-flip strand-flip self-check (``> 8%`` rejection ->
  ``"failed self-check"``) and explicit scope labels (``"calibrated"``,
  ``"outside calibrated scope"``, ``"untested"``, ``"failed self-check"``,
  ``"no control"``).
- **Warn, do not block:** Damask raises ``ValueError`` only when no answer can
  be computed, inputs are incompatible, or a content hash fails integrity
  verification. Repeated decoys, shared inputs, duplicate sequences across
  families, and out-of-scope designs warn and label the result.
- **Batch table:** :func:`batch_project` projects many signatures onto many
  datasets in one call with both Holm FWER (``confirm``) and BH FDR
  (``explore``).

Important pooled-composition statement (Spec §1):
    The readouts describe the pooled sequences supplied. If one dataset mixes
    sequences of different composition, the mixture itself creates top-order
    signal, and the core reports it. That is a true property of the data and not
    necessarily shared biology. In simulation, a mixture in one group gave a
    signal in 400 of 400 runs although no gene had one.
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
from damask import calibration, counting, io, ipf, multiplicity, surrogates
from damask.masks import build_rc_word_perm, format_sparse_word
from damask.types import ALPHABET_SIZE, BASE_CHARS, Corpus, Mask, StrandMode

SIGNATURE_SCHEMA_VERSION = "damask.signature.v3"
EXPLORATION_CAUTION = (
    "Leads, not findings. Trying several masks, controls or groupings makes the "
    "p-values optimistic. Confirm on data you have not used."
)

DEFAULT_MIN_CELL_COUNT = 15
DEFAULT_MIN_UNITS = 6
DEFAULT_MIN_EFFECTIVE_UNITS = 6.0
DEFAULT_MAX_UNIT_SHARE = 0.35

DEFAULT_CALIBRATED_MIN_UNITS = 30
DEFAULT_CALIBRATED_MIN_EFFECTIVE_UNITS = 20.0
DEFAULT_CALIBRATED_MAX_UNIT_SHARE = 0.20

DEFAULT_MIN_ANTISYM_SHARE = 0.05
DEFAULT_MIN_ANTISYM_REPRO = 0.50

DEFAULT_COMPOSITION_WINDOW_BP = 100
DEFAULT_N_COMPOSITION_SHUFFLES = 5

DEFAULT_N_STRAND_FLIPS = 1000
DEFAULT_STRAND_FLIP_THRESHOLD = 0.08

DEFAULT_CONTROL_BASE_MAX_DIFF = 0.05
DEFAULT_CONTROL_DINUC_MAX_DIFF = 0.02
DEFAULT_CONTROL_DINUC_L1_DIFF = 0.10

_TIE_RTOL = 1e-12
_TIE_ATOL = 1e-15
_DECOY_REPRO_TOL = 0.05
_DUP_VEC_ATOL = 1e-12

SignatureKind = Literal["state", "contrast", "strand", "activity"]
ControlKind = Literal["builtin", "matched", "unmatched", "none"]
CalibrationLabel = Literal[
    "calibrated",
    "outside calibrated scope",
    "untested",
    "failed self-check",
    "no control",
]
RankStat = Literal["abs_cos", "abs_theta", "abs_t"]
DecoyMethod = Literal["column_permute_within_class", "within_seq_base_shuffle"]
TransferDirection = Literal["aligned", "reversed", "zero", "untested"]
SubspaceKind = Literal["full", "antisymmetric", "symmetric"]
BatchMode = Literal["explore", "confirm"]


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
    if kind in ("contrast", "activity"):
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


def _sha256_control(ctrl: ControlSpec) -> str | None:
    if ctrl.kind in ("builtin", "none"):
        return None
    assert ctrl.corpus is not None
    h = hashlib.sha256()
    h.update(ctrl.kind.encode("utf-8"))
    h.update(ctrl.corpus.concat_bases.tobytes())
    h.update(ctrl.corpus.offsets.tobytes())
    h.update(ctrl.corpus.strand_mode.encode("utf-8"))
    lbl = ctrl.corpus.labels if ctrl.labels is None else np.asarray(ctrl.labels, dtype=np.int32)
    if lbl is not None:
        h.update(lbl.tobytes())
    if ctrl.unit_ids is not None:
        for uid in ctrl.unit_ids:
            h.update(str(uid).encode("utf-8"))
            h.update(b"\x00")
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Subspace geometry helpers (P_r, antisymmetric projection, random directions)
# ---------------------------------------------------------------------------
def _center_vec(raw_vec: np.ndarray, order: int) -> np.ndarray:
    return ipf.top_interaction(raw_vec.reshape((ALPHABET_SIZE,) * order)).ravel()


def _center_mat(raw_mat: np.ndarray, order: int) -> np.ndarray:
    """Apply ``P_r`` row-wise to a ``(N, 4^r)`` matrix."""
    if raw_mat.shape[0] == 0:
        return raw_mat.copy()
    arr = raw_mat.reshape((raw_mat.shape[0],) + (ALPHABET_SIZE,) * order).copy()
    for ax in range(1, order + 1):
        arr -= arr.mean(axis=ax, keepdims=True)
    return arr.reshape(raw_mat.shape[0], -1)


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
# Public dataclasses
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class ControlSpec:
    """Specification of a control used to subtract lower-order/nuisance structure (Spec §2)."""

    kind: ControlKind = "builtin"
    corpus: Corpus | None = None
    unit_ids: Sequence[Hashable] | None = None
    labels: np.ndarray | Sequence[int] | None = None
    window_bp: int = DEFAULT_COMPOSITION_WINDOW_BP
    n_shuffles: int = DEFAULT_N_COMPOSITION_SHUFFLES

    def __post_init__(self) -> None:
        if self.kind not in ("builtin", "matched", "unmatched", "none"):
            raise ValueError(f"Invalid control kind: {self.kind!r}")
        if self.kind in ("matched", "unmatched") and self.corpus is None:
            raise ValueError(f"control kind={self.kind!r} requires a non-None control corpus")
        if self.kind in ("builtin", "none") and self.corpus is not None:
            raise ValueError(f"control kind={self.kind!r} must not pass a control corpus")
        if isinstance(self.window_bp, bool) or int(self.window_bp) < 2:
            raise ValueError(f"window_bp must be >= 2, got {self.window_bp!r}")
        if isinstance(self.n_shuffles, bool) or int(self.n_shuffles) < 1:
            raise ValueError(f"n_shuffles must be >= 1, got {self.n_shuffles!r}")


def _resolve_control(
    control: ControlSpec | ControlKind | None,
    window_bp: int = DEFAULT_COMPOSITION_WINDOW_BP,
    n_shuffles: int = DEFAULT_N_COMPOSITION_SHUFFLES,
) -> ControlSpec:
    if control is None:
        return ControlSpec(kind="none", window_bp=int(window_bp), n_shuffles=int(n_shuffles))
    if isinstance(control, ControlSpec):
        return control
    if isinstance(control, str):
        return ControlSpec(kind=control, window_bp=int(window_bp), n_shuffles=int(n_shuffles))  # type: ignore[arg-type]
    raise TypeError(f"Invalid control specification type: {type(control).__name__}")


@dataclass(frozen=True)
class CompositionMatch:
    """Base and dinucleotide content match between target and control (Spec §2)."""

    control_kind: ControlKind
    base_max_abs_diff: float
    base_l1_diff: float
    dinuc_max_abs_diff: float
    dinuc_l1_diff: float
    far_off: bool
    warning: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return _sanitize_json(
            {
                "control_kind": self.control_kind,
                "base_max_abs_diff": self.base_max_abs_diff,
                "base_l1_diff": self.base_l1_diff,
                "dinuc_max_abs_diff": self.dinuc_max_abs_diff,
                "dinuc_l1_diff": self.dinuc_l1_diff,
                "far_off": self.far_off,
                "warning": self.warning,
            }
        )

    @classmethod
    def from_dict(cls, d: dict[str, Any] | None) -> CompositionMatch | None:
        if d is None:
            return None
        return cls(
            control_kind=d["control_kind"],
            base_max_abs_diff=float("nan") if d["base_max_abs_diff"] is None else float(d["base_max_abs_diff"]),
            base_l1_diff=float("nan") if d["base_l1_diff"] is None else float(d["base_l1_diff"]),
            dinuc_max_abs_diff=float("nan") if d["dinuc_max_abs_diff"] is None else float(d["dinuc_max_abs_diff"]),
            dinuc_l1_diff=float("nan") if d["dinuc_l1_diff"] is None else float(d["dinuc_l1_diff"]),
            far_off=bool(d["far_off"]),
            warning=d.get("warning"),
        )


@dataclass(frozen=True)
class StrandFlipCheck:
    """Result of the 1,000-flip strand-flip self-check (Spec §3).

    In omnibus mode this check detects only mislabelled families (labelled copies
    not grouped by unit/family ID); neither form (omnibus nor frozen-signature)
    detects unlabelled copies or composition bias.
    """

    n_flips: int
    n_valid_flips: int
    n_rejected: int
    reject_rate: float
    threshold: float
    passed: bool
    note: str = (
        "Omnibus strand-flip check detects only mislabelled families; neither form "
        "(omnibus nor frozen-signature) detects unlabelled copies or composition bias."
    )

    def to_dict(self) -> dict[str, Any]:
        return _sanitize_json(
            {
                "n_flips": self.n_flips,
                "n_valid_flips": self.n_valid_flips,
                "n_rejected": self.n_rejected,
                "reject_rate": self.reject_rate,
                "threshold": self.threshold,
                "passed": self.passed,
                "note": self.note,
            }
        )

    @classmethod
    def from_dict(cls, d: dict[str, Any] | None) -> StrandFlipCheck | None:
        if d is None:
            return None
        return cls(
            n_flips=int(d["n_flips"]),
            n_valid_flips=int(d["n_valid_flips"]),
            n_rejected=int(d["n_rejected"]),
            reject_rate=float("nan") if d["reject_rate"] is None else float(d["reject_rate"]),
            threshold=float(d["threshold"]),
            passed=bool(d["passed"]),
            note=str(
                d.get(
                    "note",
                    "Omnibus strand-flip check detects only mislabelled families; neither form "
                    "(omnibus nor frozen-signature) detects unlabelled copies or composition bias.",
                )
            ),
        )


@dataclass(frozen=True)
class SignatureMaskEntry:
    """Per-mask frozen top-order signature (raw, control, excess, excess covariance & decoys)."""

    mask: Mask
    order: int
    is_palindromic: bool
    status: Literal["tested", "untested"]
    untested_reason: str | None
    raw_vector: np.ndarray                 # float64, shape (4^r,)
    control_vector: np.ndarray             # float64, shape (4^r,)
    excess_vector: np.ndarray              # float64, shape (4^r,) = raw - control (PRIMARY)
    norm: float                            # ||excess_vector||
    raw_norm: float                        # ||raw_vector||
    control_norm: float                    # ||control_vector||
    antisymmetric_vector: np.ndarray | None      # antisym(excess_vector) when palindromic
    antisymmetric_raw_vector: np.ndarray | None  # antisym(raw_vector) when palindromic
    antisymmetric_norm: float | None             # ||antisym(excess_vector)||
    antisymmetric_share: float | None            # ||antisym(excess)||^2 / ||excess||^2
    covariance: np.ndarray | None          # excess covariance, shape (4^r, 4^r) when order <= 4
    omnibus_stat: float
    omnibus_p: float
    raw_omnibus_stat: float
    raw_omnibus_p: float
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
    max_unit_share_x: float
    max_unit_share_y: float
    split_half_cosine_median: float        # excess
    split_half_cosine_iqr: float           # excess
    raw_split_half_cosine_median: float    # raw
    antisymmetric_split_half_cosine_median: float | None  # excess
    min_cell_count: int
    min_observed_cell: int
    support_mask: np.ndarray               # bool, shape (4^r,)
    short_sequence_used_whole: bool
    n_short_sequences: int
    composition_match: CompositionMatch | None
    calibration_label: CalibrationLabel
    scope_reasons: tuple[str, ...]
    decoy_method: DecoyMethod | None
    decoy_seed: int | None
    n_decoys_requested: int
    permuted_source_decoys: np.ndarray | None  # float64, shape (N_surviving, 4^r), excess unit vectors

    def to_payload(self) -> dict[str, Any]:
        return {
            "mask": list(self.mask.positions),
            "order": int(self.order),
            "is_palindromic": bool(self.is_palindromic),
            "status": self.status,
            "untested_reason": self.untested_reason,
            "raw_vector": _sanitize_json(self.raw_vector),
            "control_vector": _sanitize_json(self.control_vector),
            "excess_vector": _sanitize_json(self.excess_vector),
            "norm": _sanitize_json(self.norm),
            "raw_norm": _sanitize_json(self.raw_norm),
            "control_norm": _sanitize_json(self.control_norm),
            "antisymmetric_vector": (
                None if self.antisymmetric_vector is None else _sanitize_json(self.antisymmetric_vector)
            ),
            "antisymmetric_raw_vector": (
                None if self.antisymmetric_raw_vector is None else _sanitize_json(self.antisymmetric_raw_vector)
            ),
            "antisymmetric_norm": (
                None if self.antisymmetric_norm is None else _sanitize_json(self.antisymmetric_norm)
            ),
            "antisymmetric_share": (
                None if self.antisymmetric_share is None else _sanitize_json(self.antisymmetric_share)
            ),
            "covariance": None if self.covariance is None else _sanitize_json(self.covariance),
            "omnibus_stat": _sanitize_json(self.omnibus_stat),
            "omnibus_p": _sanitize_json(self.omnibus_p),
            "raw_omnibus_stat": _sanitize_json(self.raw_omnibus_stat),
            "raw_omnibus_p": _sanitize_json(self.raw_omnibus_p),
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
            "max_unit_share_x": _sanitize_json(self.max_unit_share_x),
            "max_unit_share_y": _sanitize_json(self.max_unit_share_y),
            "split_half_cosine_median": _sanitize_json(self.split_half_cosine_median),
            "split_half_cosine_iqr": _sanitize_json(self.split_half_cosine_iqr),
            "raw_split_half_cosine_median": _sanitize_json(self.raw_split_half_cosine_median),
            "antisymmetric_split_half_cosine_median": (
                None
                if self.antisymmetric_split_half_cosine_median is None
                else _sanitize_json(self.antisymmetric_split_half_cosine_median)
            ),
            "min_cell_count": int(self.min_cell_count),
            "min_observed_cell": int(self.min_observed_cell),
            "support_mask": [bool(x) for x in self.support_mask.tolist()],
            "short_sequence_used_whole": bool(self.short_sequence_used_whole),
            "n_short_sequences": int(self.n_short_sequences),
            "composition_match": (
                None if self.composition_match is None else self.composition_match.to_dict()
            ),
            "calibration_label": self.calibration_label,
            "scope_reasons": list(self.scope_reasons),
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

        def _f(key: str) -> float:
            v = d[key]
            return float("nan") if v is None else float(v)

        def _fo(key: str) -> float | None:
            v = d.get(key)
            return None if v is None else float(v)

        return cls(
            mask=Mask(tuple(int(p) for p in d["mask"])),
            order=order,
            is_palindromic=bool(d["is_palindromic"]),
            status=d["status"],
            untested_reason=d["untested_reason"],
            raw_vector=_restore_float_array(d["raw_vector"], (n_words,)),
            control_vector=_restore_float_array(d["control_vector"], (n_words,)),
            excess_vector=_restore_float_array(d["excess_vector"], (n_words,)),
            norm=_f("norm"),
            raw_norm=_f("raw_norm"),
            control_norm=_f("control_norm"),
            antisymmetric_vector=(
                None
                if d["antisymmetric_vector"] is None
                else _restore_float_array(d["antisymmetric_vector"], (n_words,))
            ),
            antisymmetric_raw_vector=(
                None
                if d.get("antisymmetric_raw_vector") is None
                else _restore_float_array(d["antisymmetric_raw_vector"], (n_words,))
            ),
            antisymmetric_norm=_fo("antisymmetric_norm"),
            antisymmetric_share=_fo("antisymmetric_share"),
            covariance=(
                None
                if d["covariance"] is None
                else _restore_float_array(d["covariance"], (n_words, n_words))
            ),
            omnibus_stat=_f("omnibus_stat"),
            omnibus_p=_f("omnibus_p"),
            raw_omnibus_stat=_f("raw_omnibus_stat"),
            raw_omnibus_p=_f("raw_omnibus_p"),
            n_units=int(d["n_units"]),
            n_units_x=int(d["n_units_x"]),
            n_units_y=int(d["n_units_y"]),
            effective_n_units=_f("effective_n_units"),
            effective_n_units_x=_f("effective_n_units_x"),
            effective_n_units_y=_f("effective_n_units_y"),
            df_units=_f("df_units"),
            df_units_x=_f("df_units_x"),
            df_units_y=_f("df_units_y"),
            paired_units=bool(d["paired_units"]),
            max_unit_share=_f("max_unit_share"),
            max_unit_share_x=_f("max_unit_share_x"),
            max_unit_share_y=_f("max_unit_share_y"),
            split_half_cosine_median=_f("split_half_cosine_median"),
            split_half_cosine_iqr=_f("split_half_cosine_iqr"),
            raw_split_half_cosine_median=_f("raw_split_half_cosine_median"),
            antisymmetric_split_half_cosine_median=_fo("antisymmetric_split_half_cosine_median"),
            min_cell_count=int(d["min_cell_count"]),
            min_observed_cell=int(d["min_observed_cell"]),
            support_mask=np.asarray(d["support_mask"], dtype=bool),
            short_sequence_used_whole=bool(d["short_sequence_used_whole"]),
            n_short_sequences=int(d["n_short_sequences"]),
            composition_match=CompositionMatch.from_dict(d.get("composition_match")),
            calibration_label=d["calibration_label"],
            scope_reasons=tuple(str(r) for r in d.get("scope_reasons", ())),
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
    unit_ids_supplied: bool
    block_size: int | None
    n_splits: int
    control_kind: ControlKind
    composition_window_bp: int
    n_composition_shuffles: int
    control_input_hash: str | None
    calibration_label: CalibrationLabel
    scope_reasons: tuple[str, ...]
    warnings: tuple[str, ...]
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
            "unit_ids_supplied": bool(self.unit_ids_supplied),
            "block_size": None if self.block_size is None else int(self.block_size),
            "n_splits": int(self.n_splits),
            "control_kind": self.control_kind,
            "composition_window_bp": int(self.composition_window_bp),
            "n_composition_shuffles": int(self.n_composition_shuffles),
            "control_input_hash": self.control_input_hash,
            "calibration_label": self.calibration_label,
            "scope_reasons": list(self.scope_reasons),
            "warnings": list(self.warnings),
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
            unit_ids_supplied=bool(d["unit_ids_supplied"]),
            block_size=None if d["block_size"] is None else int(d["block_size"]),
            n_splits=int(d["n_splits"]),
            control_kind=d["control_kind"],
            composition_window_bp=int(d["composition_window_bp"]),
            n_composition_shuffles=int(d["n_composition_shuffles"]),
            control_input_hash=d.get("control_input_hash"),
            calibration_label=d["calibration_label"],
            scope_reasons=tuple(str(r) for r in d.get("scope_reasons", ())),
            warnings=tuple(str(w) for w in d.get("warnings", ())),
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


def _serialize_decoy_ranks(decoy_ranks: dict[str, DecoyFamilyRank]) -> dict[str, Any]:
    return {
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
        for k, v in decoy_ranks.items()
    }


@dataclass(frozen=True)
class ProjectionResult:
    """Projection evidence for one ``(signature, mask)`` pair on a target corpus."""

    signature_name: str
    signature_kind: SignatureKind
    target_kind: SignatureKind
    mask: Mask
    status: Literal["tested", "untested"]
    untested_reason: str | None
    calibration_label: CalibrationLabel
    scope_reasons: tuple[str, ...]
    warnings: tuple[str, ...]
    used_antisymmetric: bool
    paired_units: bool
    control_kind: ControlKind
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
    min_observed_cell: int
    omnibus_stat: float
    omnibus_p: float
    omnibus_p_adj: float
    raw_omnibus_stat: float
    raw_omnibus_p: float
    composition_match: CompositionMatch | None
    short_sequence_used_whole: bool
    n_short_sequences: int
    strand_flip_check: StrandFlipCheck | None
    decoy_ranks: dict[str, DecoyFamilyRank]
    family_size: int
    signature_content_hash: str
    signature_input_hash: str
    target_input_hash: str
    control_input_hash: str | None
    seed: int
    composition_window_bp: int
    n_composition_shuffles: int
    unit_mode: Literal["sequence", "block"]
    block_size: int | None
    min_cell_count: int
    git_commit: str
    git_dirty: bool | None
    decoy_rank_note: str = "Decoy ranks are NOT adjusted across signatures or masks."
    multiplicity_note: str = (
        "Holm adjusts across tested (signature, mask) pairs within this call only; "
        "separate project calls are not adjusted together."
    )
    ci_note: str = (
        "Interval reflects target (and unmatched control, if any) sampling uncertainty "
        "for theta_excess only; source direction w is fixed."
    )
    alignment_note: str = (
        "Sample alignment cos(w, u_excess) is shrunk towards zero by target estimation noise."
    )
    alpha: float = 0.05
    rank_stat: RankStat = "abs_cos"
    raw_norm: float = float("nan")
    control_norm: float = float("nan")
    n_units_x: int = 0
    n_units_y: int = 0
    effective_n_units_x: float = 0.0
    effective_n_units_y: float = 0.0
    max_unit_share_x: float = 1.0
    max_unit_share_y: float = 1.0

    def to_dict(self) -> dict[str, Any]:
        return _sanitize_json(
            {
                "signature_name": self.signature_name,
                "signature_kind": self.signature_kind,
                "target_kind": self.target_kind,
                "mask": list(self.mask.positions),
                "status": self.status,
                "untested_reason": self.untested_reason,
                "calibration_label": self.calibration_label,
                "scope_reasons": list(self.scope_reasons),
                "warnings": list(self.warnings),
                "used_antisymmetric": self.used_antisymmetric,
                "paired_units": self.paired_units,
                "control_kind": self.control_kind,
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
                "min_observed_cell": self.min_observed_cell,
                "omnibus_stat": self.omnibus_stat,
                "omnibus_p": self.omnibus_p,
                "omnibus_p_adj": self.omnibus_p_adj,
                "raw_omnibus_stat": self.raw_omnibus_stat,
                "raw_omnibus_p": self.raw_omnibus_p,
                "composition_match": (
                    None if self.composition_match is None else self.composition_match.to_dict()
                ),
                "short_sequence_used_whole": self.short_sequence_used_whole,
                "n_short_sequences": self.n_short_sequences,
                "strand_flip_check": (
                    None if self.strand_flip_check is None else self.strand_flip_check.to_dict()
                ),
                "decoy_ranks": _serialize_decoy_ranks(self.decoy_ranks),
                "family_size": self.family_size,
                "signature_content_hash": self.signature_content_hash,
                "signature_input_hash": self.signature_input_hash,
                "target_input_hash": self.target_input_hash,
                "control_input_hash": self.control_input_hash,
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
    """Independent-replicate signature cosine similarity and one-sided lower limit (DMK-S33, DMK-S39)."""

    sig_a_name: str
    sig_b_name: str
    sig_a_content_hash: str
    sig_b_content_hash: str
    mask: Mask
    status: Literal["tested", "untested"]
    untested_reason: str | None
    calibration_label: CalibrationLabel
    scope_reasons: tuple[str, ...]
    warnings: tuple[str, ...]
    use_raw: bool
    control_kind_a: ControlKind
    control_kind_b: ControlKind
    alpha: float
    cosine: float
    lower_ci: float
    se_atanh: float
    df: float
    raw_cosine: float
    antisymmetric_cosine: float | None
    antisymmetric_lower_ci: float | None
    antisymmetric_se_atanh: float | None
    antisymmetric_df: float | None
    raw_antisymmetric_cosine: float | None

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
                "calibration_label": self.calibration_label,
                "scope_reasons": list(self.scope_reasons),
                "warnings": list(self.warnings),
                "use_raw": self.use_raw,
                "control_kind_a": self.control_kind_a,
                "control_kind_b": self.control_kind_b,
                "alpha": self.alpha,
                "cosine": self.cosine,
                "lower_ci": self.lower_ci,
                "se_atanh": self.se_atanh,
                "df": self.df,
                "raw_cosine": self.raw_cosine,
                "antisymmetric_cosine": self.antisymmetric_cosine,
                "antisymmetric_lower_ci": self.antisymmetric_lower_ci,
                "antisymmetric_se_atanh": self.antisymmetric_se_atanh,
                "antisymmetric_df": self.antisymmetric_df,
                "raw_antisymmetric_cosine": self.raw_antisymmetric_cosine,
            }
        )


@dataclass(frozen=True)
class DetectorResult:
    """Unified output of :func:`detect_strand` and :func:`detect_activity` (Spec §3)."""

    detector_kind: Literal["strand", "activity"]
    mode: Literal["omnibus", "signature"]
    signature_name: str | None
    mask: Mask
    status: Literal["tested", "untested"]
    untested_reason: str | None
    calibration_label: CalibrationLabel
    scope_reasons: tuple[str, ...]
    warnings: tuple[str, ...]
    control_kind: ControlKind
    paired_units: bool
    raw_norm: float
    control_norm: float
    excess_norm: float
    stat: float
    raw_stat: float
    control_stat: float
    se: float
    ci_low: float
    ci_high: float
    df: float
    p_value: float
    p_adj: float
    rejected: bool
    alignment_cos: float
    direction: TransferDirection
    n_units: int
    n_units_x: int
    n_units_y: int
    effective_n_units: float
    effective_n_units_x: float
    effective_n_units_y: float
    max_unit_share: float
    max_unit_share_x: float
    max_unit_share_y: float
    min_observed_cell: int
    composition_match: CompositionMatch | None
    short_sequence_used_whole: bool
    n_short_sequences: int
    strand_flip_check: StrandFlipCheck | None
    decoy_ranks: dict[str, DecoyFamilyRank]
    family_size: int
    target_input_hash: str
    control_input_hash: str | None
    signature_content_hash: str | None
    seed: int
    composition_window_bp: int
    n_composition_shuffles: int
    min_cell_count: int
    git_commit: str
    git_dirty: bool | None
    alpha: float = 0.05

    def to_dict(self) -> dict[str, Any]:
        return _sanitize_json(
            {
                "detector_kind": self.detector_kind,
                "mode": self.mode,
                "signature_name": self.signature_name,
                "mask": list(self.mask.positions),
                "status": self.status,
                "untested_reason": self.untested_reason,
                "calibration_label": self.calibration_label,
                "scope_reasons": list(self.scope_reasons),
                "warnings": list(self.warnings),
                "control_kind": self.control_kind,
                "paired_units": self.paired_units,
                "raw_norm": self.raw_norm,
                "control_norm": self.control_norm,
                "excess_norm": self.excess_norm,
                "stat": self.stat,
                "raw_stat": self.raw_stat,
                "control_stat": self.control_stat,
                "se": self.se,
                "ci_low": self.ci_low,
                "ci_high": self.ci_high,
                "df": self.df,
                "p_value": self.p_value,
                "p_adj": self.p_adj,
                "rejected": self.rejected,
                "alignment_cos": self.alignment_cos,
                "direction": self.direction,
                "n_units": self.n_units,
                "n_units_x": self.n_units_x,
                "n_units_y": self.n_units_y,
                "effective_n_units": self.effective_n_units,
                "effective_n_units_x": self.effective_n_units_x,
                "effective_n_units_y": self.effective_n_units_y,
                "max_unit_share": self.max_unit_share,
                "max_unit_share_x": self.max_unit_share_x,
                "max_unit_share_y": self.max_unit_share_y,
                "min_observed_cell": self.min_observed_cell,
                "composition_match": (
                    None if self.composition_match is None else self.composition_match.to_dict()
                ),
                "short_sequence_used_whole": self.short_sequence_used_whole,
                "n_short_sequences": self.n_short_sequences,
                "strand_flip_check": (
                    None if self.strand_flip_check is None else self.strand_flip_check.to_dict()
                ),
                "decoy_ranks": _serialize_decoy_ranks(self.decoy_ranks),
                "family_size": self.family_size,
                "target_input_hash": self.target_input_hash,
                "control_input_hash": self.control_input_hash,
                "signature_content_hash": self.signature_content_hash,
                "seed": self.seed,
                "composition_window_bp": self.composition_window_bp,
                "n_composition_shuffles": self.n_composition_shuffles,
                "min_cell_count": self.min_cell_count,
                "git_commit": self.git_commit,
                "git_dirty": self.git_dirty,
                "alpha": self.alpha,
            }
        )


@dataclass(frozen=True)
class TargetSpec:
    """One target dataset entry for :func:`batch_project`."""

    name: str
    corpus: Corpus
    target_kind: SignatureKind
    unit_ids: Sequence[Hashable] | None = None
    unit_mode: Literal["sequence", "block"] = "sequence"
    block_size: int = 50_000
    labels: np.ndarray | Sequence[int] | None = None
    label_x: int = 1
    label_y: int = 0
    control: ControlSpec | ControlKind | None = "builtin"
    unrelated_decoys: Sequence[FrozenSignature] = ()


@dataclass(frozen=True)
class BatchProjectionTable:
    """Batch projection across many signatures and many datasets (Holm + BH)."""

    mode: BatchMode
    alpha: float
    family_size: int
    rows: tuple[dict[str, Any], ...]
    caution: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return _sanitize_json(
            {
                "mode": self.mode,
                "alpha": self.alpha,
                "family_size": self.family_size,
                "caution": self.caution,
                "rows": list(self.rows),
            }
        )


# ---------------------------------------------------------------------------
# Internal unit/window/control/LOO structures
# ---------------------------------------------------------------------------
@dataclass
class _LOOGroup:
    loo: np.ndarray       # shape (G_k, 4^r), column-centered and projected onto V_r
    weights: np.ndarray   # shape (G_k,), non-negative unit weights
    df: float


@dataclass
class _DatasetWindowBundle:
    w_corp: Corpus
    win_uid: np.ndarray
    win_cls: np.ndarray
    unit_labels: list[str]
    paired: bool
    n_x: int
    n_y: int
    n_short_sequences: int
    n_total_sequences: int
    short_sequence_used_whole: bool
    raw_unit_labels_x: list[str]
    raw_unit_labels_y: list[str]


@dataclass
class _RawGroupCounts:
    """Per-unit count matrices for one dataset kind (before control subtraction)."""

    kind: SignatureKind
    paired: bool
    # state: (c_x,)
    # strand: (c_xf, c_xr)
    # contrast: (c_x, c_y)
    # activity: (c_xf, c_xr, c_yf, c_yr)
    arrays: tuple[np.ndarray, ...]


@dataclass
class _DatasetMaskEstimate:
    mask: Mask
    order: int
    kind: SignatureKind
    control_kind: ControlKind
    status: Literal["tested", "untested"]
    untested_reason: str | None
    paired_units: bool
    u_raw: np.ndarray
    u_ctrl: np.ndarray
    u_excess: np.ndarray
    groups: list[_LOOGroup]
    raw_groups: list[_LOOGroup]
    covariance: np.ndarray | None
    n_units: int
    n_units_x: int
    n_units_y: int
    effective_n_units: float
    effective_n_units_x: float
    effective_n_units_y: float
    df_units: float
    df_units_x: float
    df_units_y: float
    max_unit_share: float
    max_unit_share_x: float
    max_unit_share_y: float
    min_observed_cell: int
    support_mask: np.ndarray
    omnibus_stat: float
    omnibus_p: float
    raw_omnibus_stat: float
    raw_omnibus_p: float
    short_sequence_used_whole: bool
    n_short_sequences: int
    composition_match: CompositionMatch
    # Retained raw/control unit counts for split-half & strand-flip checks:
    target_counts: _RawGroupCounts | None = None
    shuf_counts: list[_RawGroupCounts] | None = None
    ctrl_counts: _RawGroupCounts | None = None


# ---------------------------------------------------------------------------
# Low-level counting, composition match & duplicate detection helpers
# ---------------------------------------------------------------------------
def _unit_stats(counts: np.ndarray) -> tuple[int, float, float]:
    row_sums = counts.sum(axis=1).astype(np.float64) if counts.ndim == 2 else np.asarray(counts, dtype=np.float64)
    row_sums = row_sums[row_sums > 0.0]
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


def _df_from_groups(groups: Sequence[_LOOGroup], proj_fn: Any) -> float:
    """Welch-Satterthwaite df across independent LOO groups for a linear scalar readout."""
    if not groups:
        return 1.0
    if len(groups) == 1:
        return max(1.0, float(groups[0].df))
    vs = [max(0.0, float(proj_fn(g.loo))) for g in groups]
    vt = sum(vs)
    if vt <= 0.0:
        return min(max(1.0, float(g.df)) for g in groups)
    denom = sum((v * v) / max(1.0, float(g.df)) for v, g in zip(vs, groups))
    return max(1.0, (vt * vt) / denom) if denom > 0.0 else min(max(1.0, float(g.df)) for g in groups)


def _count_per_seq_mask(corpus: Corpus, mask: Mask) -> np.ndarray:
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


def _aggregate_by_unit_ids(
    seq_counts: np.ndarray,
    unit_ids: Sequence[Hashable] | None,
) -> tuple[np.ndarray, list[str]]:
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
    out = np.zeros((len(ordered_labels), n_words), dtype=np.float64)
    np.add.at(out, idx_map, seq_counts.astype(np.float64, copy=False))
    return out, ordered_labels


def _base_and_dinuc_freqs(
    corpus: Corpus,
    seq_mask: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute pooled valid 1-mer (4,) and contiguous valid 2-mer (16,) frequencies."""
    b_cnt = np.zeros(ALPHABET_SIZE, dtype=np.int64)
    d_cnt = np.zeros(ALPHABET_SIZE * ALPHABET_SIZE, dtype=np.int64)
    if corpus.n_seqs == 0:
        return np.full(4, np.nan), np.full(16, np.nan)
    idx_iter = range(corpus.n_seqs) if seq_mask is None else np.flatnonzero(seq_mask).tolist()
    cb = corpus.concat_bases
    offs = corpus.offsets
    for i in idx_iter:
        s = cb[int(offs[i]) : int(offs[i + 1])]
        if s.size == 0:
            continue
        valid = s < ALPHABET_SIZE
        if np.any(valid):
            b_cnt += np.bincount(s[valid], minlength=ALPHABET_SIZE)
        if s.size >= 2:
            v2 = valid[:-1] & valid[1:]
            if np.any(v2):
                codes = (s[:-1][v2].astype(np.int64) << 2) | s[1:][v2].astype(np.int64)
                d_cnt += np.bincount(codes, minlength=16)
    bt = float(b_cnt.sum())
    dt = float(d_cnt.sum())
    bf = (b_cnt / bt) if bt > 0 else np.full(4, np.nan)
    df = (d_cnt / dt) if dt > 0 else np.full(16, np.nan)
    return bf, df


def _compute_composition_match(
    control_kind: ControlKind,
    tgt_bundle: _DatasetWindowBundle,
    ctrl_corpora: Sequence[Corpus],
    ctrl_cls_list: Sequence[np.ndarray | None],
    *,
    kind: SignatureKind,
    warn_far_off: bool = True,
) -> CompositionMatch:
    if control_kind == "none" or not ctrl_corpora:
        return CompositionMatch(
            control_kind=control_kind,
            base_max_abs_diff=float("nan"),
            base_l1_diff=float("nan"),
            dinuc_max_abs_diff=float("nan"),
            dinuc_l1_diff=float("nan"),
            far_off=False,
            warning=None,
        )
    group_vals = (1, 0) if kind in ("contrast", "activity") else (1,)
    b_max = 0.0
    b_l1 = 0.0
    d_max = 0.0
    d_l1 = 0.0
    for gv in group_vals:
        t_mask = (tgt_bundle.win_cls == gv) if kind in ("contrast", "activity") else None
        tb, td = _base_and_dinuc_freqs(tgt_bundle.w_corp, t_mask)
        cbs: list[np.ndarray] = []
        cds: list[np.ndarray] = []
        for cc, ccls in zip(ctrl_corpora, ctrl_cls_list):
            c_mask = (ccls == gv) if (kind in ("contrast", "activity") and ccls is not None) else None
            cb_f, cd_f = _base_and_dinuc_freqs(cc, c_mask)
            if np.all(np.isfinite(cb_f)):
                cbs.append(cb_f)
            if np.all(np.isfinite(cd_f)):
                cds.append(cd_f)
        if not cbs or not cds or not np.all(np.isfinite(tb)) or not np.all(np.isfinite(td)):
            return CompositionMatch(
                control_kind=control_kind,
                base_max_abs_diff=float("nan"),
                base_l1_diff=float("nan"),
                dinuc_max_abs_diff=float("nan"),
                dinuc_l1_diff=float("nan"),
                far_off=False,
                warning=None,
            )
        cb_m = np.mean(cbs, axis=0)
        cd_m = np.mean(cds, axis=0)
        b_diff = np.abs(tb - cb_m)
        d_diff = np.abs(td - cd_m)
        b_max = max(b_max, float(np.max(b_diff)))
        b_l1 = max(b_l1, float(np.sum(b_diff)))
        d_max = max(d_max, float(np.max(d_diff)))
        d_l1 = max(d_l1, float(np.sum(d_diff)))

    far_off = (
        b_max > DEFAULT_CONTROL_BASE_MAX_DIFF
        or d_max > DEFAULT_CONTROL_DINUC_MAX_DIFF
        or d_l1 > DEFAULT_CONTROL_DINUC_L1_DIFF
    )
    msg: str | None = None
    if far_off:
        msg = (
            f"Control ({control_kind}) composition is far from target "
            f"(base_max={b_max:.4f}, dinuc_max={d_max:.4f}, dinuc_l1={d_l1:.4f})."
        )
        if warn_far_off:
            warnings.warn(msg, UserWarning, stacklevel=3)
    return CompositionMatch(
        control_kind=control_kind,
        base_max_abs_diff=b_max,
        base_l1_diff=b_l1,
        dinuc_max_abs_diff=d_max,
        dinuc_l1_diff=d_l1,
        far_off=far_off,
        warning=msg,
    )


def _find_duplicate_seqs_across_families(
    corpus: Corpus,
    unit_ids: Sequence[Hashable] | None,
    *,
    min_len: int = 3,
) -> int:
    """Count distinct sequence contents appearing in >= 2 distinct units."""
    if corpus.n_seqs < 2:
        return 0
    seen: dict[bytes, set[str]] = {}
    cb = corpus.concat_bases
    offs = corpus.offsets
    for i in range(corpus.n_seqs):
        o0, o1 = int(offs[i]), int(offs[i + 1])
        if o1 - o0 < min_len:
            continue
        digest = hashlib.sha256(cb[o0:o1].tobytes()).digest()
        uid = str(i) if unit_ids is None else str(unit_ids[i])
        seen.setdefault(digest, set()).add(uid)
    return sum(1 for uids in seen.values() if len(uids) >= 2)


def _check_strong_local_skew(
    corpus: Corpus,
    *,
    window_bp: int = 300,
    skew_thresh: float = 0.25,
    frac_seqs_thresh: float = 0.15,
    min_gc: int = 165,
) -> tuple[bool, float]:
    """Detect strong local GC strand skew in non-overlapping ``window_bp`` windows (Spec §3 known limit)."""
    if corpus.n_seqs == 0:
        return False, 0.0
    cb = corpus.concat_bases
    offs = corpus.offsets
    n_checked = 0
    n_flagged = 0
    w = int(window_bp)
    for i in range(corpus.n_seqs):
        o0, o1 = int(offs[i]), int(offs[i + 1])
        ln = o1 - o0
        if ln < w:
            continue
        n_checked += 1
        seq = cb[o0:o1]
        n_win = ln // w
        blocks = seq[: n_win * w].reshape(n_win, w)
        g_cnt = np.sum(blocks == 2, axis=1)
        c_cnt = np.sum(blocks == 1, axis=1)
        gc_tot = g_cnt + c_cnt
        ok = gc_tot >= min_gc
        if np.any(ok):
            skew = np.abs(g_cnt[ok] - c_cnt[ok]) / gc_tot[ok]
            if bool(np.any(skew >= skew_thresh)):
                n_flagged += 1
    if n_checked == 0:
        return False, 0.0
    frac = float(n_flagged / n_checked)
    return (frac >= frac_seqs_thresh), frac


# ---------------------------------------------------------------------------
# Unified windowing & counting
# ---------------------------------------------------------------------------
def _prepare_windowed_bundle(
    corpus: Corpus,
    *,
    kind: SignatureKind,
    unit_ids: Sequence[Hashable] | None,
    unit_mode: Literal["sequence", "block"],
    block_size: int,
    max_blocks: int = 256,
    labels: np.ndarray | None,
    label_x: int,
    label_y: int,
    window_bp: int | None,
    min_span: int,
) -> _DatasetWindowBundle:
    """Build non-overlapping ``window_bp`` sub-windows (or whole seqs when ``window_bp is None``)."""
    if kind in ("strand", "activity") and corpus.strand_mode != "single":
        raise ValueError(f"kind={kind!r} requires corpus.strand_mode == 'single'")

    if unit_mode == "block":
        if unit_ids is not None:
            raise ValueError("Pass either unit_ids or unit_mode='block', not both")
        cap = max(2, int(max_blocks))
        if kind in ("contrast", "activity"):
            lbl = corpus.labels if labels is None else np.asarray(labels, dtype=np.int32)
            if lbl is None:
                raise ValueError(f"kind={kind!r} requires labels on corpus or labels=...")
            if lbl.shape != (corpus.n_seqs,):
                raise ValueError(f"labels shape {lbl.shape} != ({corpus.n_seqs},)")
            mx = np.flatnonzero(lbl == label_x)
            my = np.flatnonzero(lbl == label_y)
            if mx.size == 0 or my.size == 0:
                raise ValueError(f"kind={kind!r} requires non-empty classes {label_x} and {label_y}")
            cx_c, _ = corpus.take(mx, keep_strata=False).chunk(int(block_size))
            cy_c, _ = corpus.take(my, keep_strata=False).chunk(int(block_size))
            nx_blk = min(cx_c.n_seqs, cap)
            ny_blk = min(cy_c.n_seqs, cap)
            macro_seqs = [cx_c.seq_view(i) for i in range(cx_c.n_seqs)] + [cy_c.seq_view(i) for i in range(cy_c.n_seqs)]
            macro_uids = [f"x_{(i * nx_blk) // max(cx_c.n_seqs, 1)}" for i in range(cx_c.n_seqs)] + [
                f"y_{(i * ny_blk) // max(cy_c.n_seqs, 1)}" for i in range(cy_c.n_seqs)
            ]
            macro_cls = np.array([1] * cx_c.n_seqs + [0] * cy_c.n_seqs, dtype=np.int32)
            paired = False
            lx = [f"x_{b}" for b in range(nx_blk)]
            ly = [f"y_{b}" for b in range(ny_blk)]
            uid_map_x = {u: i for i, u in enumerate(lx)}
            uid_map_y = {u: i for i, u in enumerate(ly)}
            unit_labels = lx + ly
        else:
            cc, _ = corpus.chunk(int(block_size))
            n_blk = min(cc.n_seqs, cap)
            macro_seqs = [cc.seq_view(i) for i in range(cc.n_seqs)]
            macro_uids = [f"blk_{(i * n_blk) // max(cc.n_seqs, 1)}" for i in range(cc.n_seqs)]
            macro_cls = np.ones(cc.n_seqs, dtype=np.int32)
            paired = (kind == "strand")
            lx = [f"blk_{b}" for b in range(n_blk)]
            ly = []
            uid_map_x = {u: i for i, u in enumerate(lx)}
            uid_map_y = {}
            unit_labels = lx
    else:
        if unit_ids is not None and len(unit_ids) != corpus.n_seqs:
            raise ValueError(f"unit_ids length {len(unit_ids)} != corpus.n_seqs {corpus.n_seqs}")
        raw_uids = [str(i) for i in range(corpus.n_seqs)] if unit_ids is None else [str(u) for u in unit_ids]
        if kind in ("contrast", "activity"):
            lbl = corpus.labels if labels is None else np.asarray(labels, dtype=np.int32)
            if lbl is None:
                raise ValueError(f"kind={kind!r} requires labels on corpus or labels=...")
            if lbl.shape != (corpus.n_seqs,):
                raise ValueError(f"labels shape {lbl.shape} != ({corpus.n_seqs},)")
            mx = lbl == label_x
            my = lbl == label_y
            if not np.any(mx) or not np.any(my):
                raise ValueError(f"kind={kind!r} requires non-empty classes {label_x} and {label_y}")
            lx = []
            seen_x: set[str] = set()
            for i in np.flatnonzero(mx).tolist():
                u = raw_uids[i]
                if u not in seen_x:
                    seen_x.add(u)
                    lx.append(u)
            ly = []
            seen_y: set[str] = set()
            for i in np.flatnonzero(my).tolist():
                u = raw_uids[i]
                if u not in seen_y:
                    seen_y.add(u)
                    ly.append(u)
            shared = seen_x & seen_y
            if unit_ids is not None and shared:
                if seen_x != seen_y:
                    raise ValueError(
                        f"Partial unit_ids overlap between classes in {kind} mode "
                        f"(n_shared={len(shared)}, n_x={len(seen_x)}, n_y={len(seen_y)}); "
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
            macro_seqs = [corpus.seq_view(int(i)) for i in keep_idx]
            macro_uids = [raw_uids[int(i)] for i in keep_idx]
            macro_cls = np.array([1 if bool(mx[int(i)]) else 0 for i in keep_idx], dtype=np.int32)
        else:
            lx = []
            seen_u: set[str] = set()
            for u in raw_uids:
                if u not in seen_u:
                    seen_u.add(u)
                    lx.append(u)
            ly = []
            uid_map_x = {u: idx for idx, u in enumerate(lx)}
            uid_map_y = {}
            unit_labels = lx
            paired = (kind == "strand")
            macro_seqs = [corpus.seq_view(i) for i in range(corpus.n_seqs)]
            macro_uids = raw_uids
            macro_cls = np.ones(corpus.n_seqs, dtype=np.int32)

    n_x = len(lx)
    n_y = n_x if (paired or kind == "strand") else len(ly)

    win_seqs: list[np.ndarray] = []
    win_uid_idx: list[int] = []
    win_cls: list[int] = []
    n_short = 0
    n_total = 0
    for seq, uid, cls_v in zip(macro_seqs, macro_uids, macro_cls.tolist()):
        u_i = uid_map_x[uid] if cls_v == 1 else uid_map_y[uid]
        n = int(seq.size)
        if n < min_span:
            continue
        n_total += 1
        if window_bp is None:
            win_seqs.append(np.ascontiguousarray(seq, dtype=np.uint8))
            win_uid_idx.append(u_i)
            win_cls.append(cls_v)
            continue
        w_len = int(window_bp)
        if n < w_len:
            n_short += 1
            win_seqs.append(np.ascontiguousarray(seq, dtype=np.uint8))
            win_uid_idx.append(u_i)
            win_cls.append(cls_v)
        elif n == w_len:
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

    w_corp = io.corpus_from_sequences(win_seqs, strand_mode=corpus.strand_mode)
    return _DatasetWindowBundle(
        w_corp=w_corp,
        win_uid=np.asarray(win_uid_idx, dtype=np.int64),
        win_cls=np.asarray(win_cls, dtype=np.int32),
        unit_labels=unit_labels,
        paired=paired,
        n_x=n_x,
        n_y=n_y,
        n_short_sequences=n_short,
        n_total_sequences=n_total,
        short_sequence_used_whole=(window_bp is not None and n_short > 0),
        raw_unit_labels_x=lx,
        raw_unit_labels_y=ly,
    )


def _count_bundle_mask(
    w_corp: Corpus,
    bundle: _DatasetWindowBundle,
    mask: Mask,
    kind: SignatureKind,
) -> _RawGroupCounts:
    n_words = ALPHABET_SIZE ** mask.order
    seq_fwd = _count_per_seq_mask(w_corp, mask)
    n_x, n_y = bundle.n_x, bundle.n_y
    if kind == "state":
        cx = np.zeros((n_x, n_words), dtype=np.float64)
        if seq_fwd.shape[0] > 0:
            np.add.at(cx, bundle.win_uid, seq_fwd)
        return _RawGroupCounts(kind=kind, paired=False, arrays=(cx,))

    rc_perm = build_rc_word_perm(mask.order)
    if kind == "strand":
        seq_rc = seq_fwd[:, rc_perm] if mask.is_palindromic else _count_per_seq_mask(w_corp, mask.mirror())[:, rc_perm]
        cf = np.zeros((n_x, n_words), dtype=np.float64)
        cr = np.zeros((n_x, n_words), dtype=np.float64)
        if seq_fwd.shape[0] > 0:
            np.add.at(cf, bundle.win_uid, seq_fwd)
            np.add.at(cr, bundle.win_uid, seq_rc)
        return _RawGroupCounts(kind=kind, paired=True, arrays=(cf, cr))

    if kind == "contrast":
        cx = np.zeros((n_x, n_words), dtype=np.float64)
        cy = np.zeros((n_y, n_words), dtype=np.float64)
        mx = bundle.win_cls == 1
        my = bundle.win_cls == 0
        if np.any(mx):
            np.add.at(cx, bundle.win_uid[mx], seq_fwd[mx])
        if np.any(my):
            np.add.at(cy, bundle.win_uid[my], seq_fwd[my])
        return _RawGroupCounts(kind=kind, paired=bundle.paired, arrays=(cx, cy))

    # kind == "activity"
    seq_rc = seq_fwd[:, rc_perm] if mask.is_palindromic else _count_per_seq_mask(w_corp, mask.mirror())[:, rc_perm]
    cxf = np.zeros((n_x, n_words), dtype=np.float64)
    cxr = np.zeros((n_x, n_words), dtype=np.float64)
    cyf = np.zeros((n_y, n_words), dtype=np.float64)
    cyr = np.zeros((n_y, n_words), dtype=np.float64)
    mx = bundle.win_cls == 1
    my = bundle.win_cls == 0
    if np.any(mx):
        np.add.at(cxf, bundle.win_uid[mx], seq_fwd[mx])
        np.add.at(cxr, bundle.win_uid[mx], seq_rc[mx])
    if np.any(my):
        np.add.at(cyf, bundle.win_uid[my], seq_fwd[my])
        np.add.at(cyr, bundle.win_uid[my], seq_rc[my])
    return _RawGroupCounts(kind=kind, paired=bundle.paired, arrays=(cxf, cxr, cyf, cyr))


def _align_matched_control_counts(
    tgt_bundle: _DatasetWindowBundle,
    ctrl_bundle: _DatasetWindowBundle,
    ctrl_counts: _RawGroupCounts,
) -> _RawGroupCounts:
    """Reorder matched control count rows to match target unit IDs (raising on mismatch)."""
    kind = ctrl_counts.kind
    if kind in ("state", "strand"):
        if set(tgt_bundle.raw_unit_labels_x) != set(ctrl_bundle.raw_unit_labels_x):
            raise ValueError(
                "Matched control unit_ids do not match target unit_ids "
                f"(n_target={len(tgt_bundle.raw_unit_labels_x)}, n_control={len(ctrl_bundle.raw_unit_labels_x)})."
            )
        pos = {u: i for i, u in enumerate(ctrl_bundle.raw_unit_labels_x)}
        idx = np.array([pos[u] for u in tgt_bundle.raw_unit_labels_x], dtype=np.int64)
        return _RawGroupCounts(kind=kind, paired=ctrl_counts.paired, arrays=tuple(a[idx] for a in ctrl_counts.arrays))

    # contrast or activity
    if set(tgt_bundle.raw_unit_labels_x) != set(ctrl_bundle.raw_unit_labels_x):
        raise ValueError("Matched control class-X unit_ids do not match target class-X unit_ids.")
    if set(tgt_bundle.raw_unit_labels_y) != set(ctrl_bundle.raw_unit_labels_y):
        raise ValueError("Matched control class-Y unit_ids do not match target class-Y unit_ids.")
    if tgt_bundle.paired != ctrl_bundle.paired:
        raise ValueError("Matched control pairing structure does not match target.")
    px = {u: i for i, u in enumerate(ctrl_bundle.raw_unit_labels_x)}
    ix = np.array([px[u] for u in tgt_bundle.raw_unit_labels_x], dtype=np.int64)
    if tgt_bundle.paired:
        iy = ix
    else:
        py = {u: i for i, u in enumerate(ctrl_bundle.raw_unit_labels_y)}
        iy = np.array([py[u] for u in tgt_bundle.raw_unit_labels_y], dtype=np.int64)
    if kind == "contrast":
        return _RawGroupCounts(kind=kind, paired=tgt_bundle.paired, arrays=(ctrl_counts.arrays[0][ix], ctrl_counts.arrays[1][iy]))
    return _RawGroupCounts(
        kind=kind,
        paired=tgt_bundle.paired,
        arrays=(
            ctrl_counts.arrays[0][ix],
            ctrl_counts.arrays[1][ix],
            ctrl_counts.arrays[2][iy],
            ctrl_counts.arrays[3][iy],
        ),
    )


def _counts_support_ok(rc: _RawGroupCounts, min_cell_count: int) -> bool:
    for arr in rc.arrays:
        if arr.shape[0] < 2:
            return False
        tot = arr.sum(axis=0)
        if np.any(tot < float(min_cell_count)):
            return False
        if not bool(np.all((tot[None, :] - arr) > 0.0)):
            return False
    return True


def _counts_min_cell(rc: _RawGroupCounts) -> int:
    vals = [int(np.min(arr.sum(axis=0))) if arr.shape[0] > 0 else 0 for arr in rc.arrays]
    return min(vals) if vals else 0


def _counts_unit_metrics(
    rc: _RawGroupCounts,
) -> tuple[int, int, int, float, float, float, float, float, float, float, float, float]:
    """Return (n_u, nx, ny, eff_u, eff_x, eff_y, smax, smax_x, smax_y, df_u, df_x, df_y)."""
    if rc.kind == "state":
        cx = rc.arrays[0]
        nx, ex, sx = _unit_stats(cx)
        dfx = _satterthwaite_df_from_shares(cx.sum(axis=1))
        return nx, nx, 0, ex, ex, 0.0, sx, sx, 0.0, dfx, dfx, 0.0
    if rc.kind == "strand":
        cf, cr = rc.arrays
        ps = cf.sum(axis=1) + cr.sum(axis=1)
        nx, ex, sx = _unit_stats(ps)
        dfx = _satterthwaite_df_from_shares(ps)
        return nx, nx, nx, ex, ex, ex, sx, sx, sx, dfx, dfx, dfx
    if rc.kind == "contrast":
        cx, cy = rc.arrays
        if rc.paired:
            ps = cx.sum(axis=1) + cy.sum(axis=1)
            nu, eu, su = _unit_stats(ps)
            dfu = _satterthwaite_df_from_shares(ps)
            return nu, nu, nu, eu, eu, eu, su, su, su, dfu, dfu, dfu
        nx, ex, sx = _unit_stats(cx)
        ny, ey, sy = _unit_stats(cy)
        dfx = _satterthwaite_df_from_shares(cx.sum(axis=1))
        dfy = _satterthwaite_df_from_shares(cy.sum(axis=1))
        return min(nx, ny), nx, ny, min(ex, ey), ex, ey, max(sx, sy), sx, sy, min(dfx, dfy), dfx, dfy
    # activity
    cxf, cxr, cyf, cyr = rc.arrays
    sx_row = cxf.sum(axis=1) + cxr.sum(axis=1)
    sy_row = cyf.sum(axis=1) + cyr.sum(axis=1)
    if rc.paired:
        ps = sx_row + sy_row
        nu, eu, su = _unit_stats(ps)
        dfu = _satterthwaite_df_from_shares(ps)
        return nu, nu, nu, eu, eu, eu, su, su, su, dfu, dfu, dfu
    nx, ex, sx = _unit_stats(sx_row)
    ny, ey, sy = _unit_stats(sy_row)
    dfx = _satterthwaite_df_from_shares(sx_row)
    dfy = _satterthwaite_df_from_shares(sy_row)
    return min(nx, ny), nx, ny, min(ex, ey), ex, ey, max(sx, sy), sx, sy, min(dfx, dfy), dfx, dfy


def _vector_from_counts(rc: _RawGroupCounts, order: int) -> np.ndarray:
    if rc.kind == "state":
        return _center_vec(np.log(rc.arrays[0].sum(axis=0)), order)
    if rc.kind in ("strand", "contrast"):
        return _center_vec(np.log(rc.arrays[0].sum(axis=0)) - np.log(rc.arrays[1].sum(axis=0)), order)
    cxf, cxr, cyf, cyr = rc.arrays
    raw = (
        np.log(cxf.sum(axis=0))
        - np.log(cxr.sum(axis=0))
        - np.log(cyf.sum(axis=0))
        + np.log(cyr.sum(axis=0))
    )
    return _center_vec(raw, order)


def _raw_loo_per_group(rc: _RawGroupCounts) -> tuple[list[np.ndarray], list[np.ndarray]]:
    """Return uncentered, unprojected per-group LOO log matrices & positive unit row sums."""
    if rc.kind == "state":
        cx = rc.arrays[0]
        tx = cx.sum(axis=0)
        return [np.log(tx[None, :] - cx)], [cx.sum(axis=1)]
    if rc.kind == "strand":
        cf, cr = rc.arrays
        tf, tr = cf.sum(axis=0), cr.sum(axis=0)
        return [np.log(tf[None, :] - cf) - np.log(tr[None, :] - cr)], [cf.sum(axis=1) + cr.sum(axis=1)]
    if rc.kind == "contrast":
        cx, cy = rc.arrays
        tx, ty = cx.sum(axis=0), cy.sum(axis=0)
        if rc.paired:
            return [np.log(tx[None, :] - cx) - np.log(ty[None, :] - cy)], [cx.sum(axis=1) + cy.sum(axis=1)]
        return [np.log(tx[None, :] - cx), -np.log(ty[None, :] - cy)], [cx.sum(axis=1), cy.sum(axis=1)]
    # activity
    cxf, cxr, cyf, cyr = rc.arrays
    txf, txr, tyf, tyr = cxf.sum(axis=0), cxr.sum(axis=0), cyf.sum(axis=0), cyr.sum(axis=0)
    wx = cxf.sum(axis=1) + cxr.sum(axis=1)
    wy = cyf.sum(axis=1) + cyr.sum(axis=1)
    gx = np.log(txf[None, :] - cxf) - np.log(txr[None, :] - cxr)
    gy = -(np.log(tyf[None, :] - cyf) - np.log(tyr[None, :] - cyr))
    if rc.paired:
        return [gx + gy], [wx + wy]
    return [gx, gy], [wx, wy]


def _center_project_loo(mat: np.ndarray, order: int) -> np.ndarray:
    """Subtract column means and project each row onto ``V_r``."""
    out = _center_mat(mat, order)
    out -= out.mean(axis=0, keepdims=True)
    return out


def _omnibus_wb_from_loo_groups(
    u_vec: np.ndarray,
    groups: Sequence[_LOOGroup],
    order: int,
    *,
    subspace: SubspaceKind,
    n_boot: int = 999,
    seed: int = 0,
    se_scale: float = 1.0,
) -> tuple[float, float]:
    """Generalized cluster-aware studentized Rademacher WB omnibus test across K >= 1 groups."""
    q = _interaction_basis(order, subspace=subspace)
    u_use = _antisymmetric_part(u_vec, order) if subspace == "antisymmetric" else u_vec
    k_grp = len(groups)
    z_parts: list[np.ndarray] = []
    w_parts: list[np.ndarray] = []
    for g in groups:
        wa = g.weights.astype(np.float64)
        keep = wa > 0.0
        if int(np.count_nonzero(keep)) < 2:
            continue
        wk = wa[keep] / float(wa[keep].sum())
        zk = -(g.loo[keep] @ q) * (1.0 - wk)[:, None]
        zk -= zk.mean(axis=0, keepdims=True)
        z_parts.append(zk.T)
        w_parts.append(wk / float(k_grp))
    if not z_parts:
        return float("nan"), float("nan")
    z_c = np.hstack(z_parts)
    weights = np.concatenate(w_parts)
    # Renormalize weights in case a degenerate group was skipped.
    weights = weights / float(weights.sum())
    u_q = u_use @ q
    q_obs = float(np.dot(u_q, u_q))
    if se_scale != 1.0:
        q_obs_eff = q_obs / (float(se_scale) ** 2)
    else:
        q_obs_eff = q_obs
    p_val = calibration._studentized_rademacher_wb_p(
        z_c,
        weights,
        q_obs_eff,
        n_boot=n_boot,
        max_boot=min(50_000, max(n_boot, 9_999)),
        seed=seed,
    )
    return q_obs, float(p_val)


# ---------------------------------------------------------------------------
# THE unified dataset + control estimation path (DMK-S39, Spec §§1–2)
# ---------------------------------------------------------------------------
@dataclass
class _PreparedSpanCache:
    """Cached windowed target & control/shuffled corpora for one mask span."""

    tgt_bundle: _DatasetWindowBundle
    shuf_corpora: list[Corpus]
    ctrl_bundle: _DatasetWindowBundle | None
    comp_match: CompositionMatch


def _prepare_span_cache(
    corpus: Corpus,
    *,
    kind: SignatureKind,
    ctrl: ControlSpec,
    unit_ids: Sequence[Hashable] | None,
    unit_mode: Literal["sequence", "block"],
    block_size: int,
    max_blocks: int,
    labels: np.ndarray | None,
    label_x: int,
    label_y: int,
    min_span: int,
    seed: int,
    span_tag: int,
    warn_comp: bool = True,
) -> _PreparedSpanCache:
    win_bp = None if ctrl.kind == "none" else int(ctrl.window_bp)
    tgt_bundle = _prepare_windowed_bundle(
        corpus,
        kind=kind,
        unit_ids=unit_ids,
        unit_mode=unit_mode,
        block_size=block_size,
        max_blocks=max_blocks,
        labels=labels,
        label_x=label_x,
        label_y=label_y,
        window_bp=win_bp,
        min_span=min_span,
    )
    shuf_corpora: list[Corpus] = []
    ctrl_bundle: _DatasetWindowBundle | None = None
    if ctrl.kind == "builtin":
        for s_i in range(int(ctrl.n_shuffles)):
            shuf_corpora.append(
                surrogates.generate_dinucleotide_shuffle(
                    tgt_bundle.w_corp, seed=_derive_seed(seed, 3, span_tag, s_i)
                )
            )
        comp_match = _compute_composition_match(
            "builtin",
            tgt_bundle,
            shuf_corpora,
            [tgt_bundle.win_cls] * len(shuf_corpora),
            kind=kind,
            warn_far_off=warn_comp,
        )
    elif ctrl.kind in ("matched", "unmatched"):
        assert ctrl.corpus is not None
        if ctrl.corpus.strand_mode != corpus.strand_mode:
            raise ValueError(
                f"Control corpus strand_mode={ctrl.corpus.strand_mode!r} does not match "
                f"target strand_mode={corpus.strand_mode!r}."
            )
        if ctrl.kind == "matched":
            c_uids = ctrl.unit_ids
            c_lbls = ctrl.labels
            if c_uids is None:
                if ctrl.corpus.n_seqs != corpus.n_seqs:
                    raise ValueError(
                        f"Matched control without unit_ids must match target.n_seqs "
                        f"({ctrl.corpus.n_seqs} != {corpus.n_seqs})."
                    )
                c_uids = unit_ids
            if c_lbls is None and kind in ("contrast", "activity"):
                if ctrl.corpus.labels is not None:
                    c_lbls = ctrl.corpus.labels
                elif ctrl.corpus.n_seqs == corpus.n_seqs:
                    c_lbls = corpus.labels if labels is None else labels
            c_lbl_arr = None if c_lbls is None else np.asarray(c_lbls, dtype=np.int32)
            ctrl_bundle = _prepare_windowed_bundle(
                ctrl.corpus,
                kind=kind,
                unit_ids=c_uids,
                unit_mode=unit_mode,
                block_size=block_size,
                max_blocks=max_blocks,
                labels=c_lbl_arr,
                label_x=label_x,
                label_y=label_y,
                window_bp=win_bp,
                min_span=min_span,
            )
        else:
            c_lbl_arr = (
                (ctrl.corpus.labels if kind in ("contrast", "activity") else None)
                if ctrl.labels is None
                else np.asarray(ctrl.labels, dtype=np.int32)
            )
            ctrl_bundle = _prepare_windowed_bundle(
                ctrl.corpus,
                kind=kind,
                unit_ids=ctrl.unit_ids,
                unit_mode=unit_mode,
                block_size=block_size,
                max_blocks=max_blocks,
                labels=c_lbl_arr,
                label_x=label_x,
                label_y=label_y,
                window_bp=win_bp,
                min_span=min_span,
            )
        comp_match = _compute_composition_match(
            ctrl.kind,
            tgt_bundle,
            [ctrl_bundle.w_corp],
            [ctrl_bundle.win_cls],
            kind=kind,
            warn_far_off=warn_comp,
        )
    else:
        comp_match = _compute_composition_match(
            "none", tgt_bundle, [], [], kind=kind, warn_far_off=False
        )
    return _PreparedSpanCache(
        tgt_bundle=tgt_bundle,
        shuf_corpora=shuf_corpora,
        ctrl_bundle=ctrl_bundle,
        comp_match=comp_match,
    )


def _bundle_cache_key(tgt_bundle: _DatasetWindowBundle) -> tuple[int, int, bytes]:
    wc = tgt_bundle.w_corp
    h = hashlib.sha256()
    h.update(wc.offsets.tobytes())
    h.update(wc.concat_bases.tobytes())
    return (wc.n_seqs, wc.total_bases, h.digest())


def _get_or_prepare_span_cache(
    cache_map: dict[tuple[int, int, bytes], _PreparedSpanCache],
    corpus: Corpus,
    *,
    kind: SignatureKind,
    ctrl: ControlSpec,
    unit_ids: Sequence[Hashable] | None,
    unit_mode: Literal["sequence", "block"],
    block_size: int,
    max_blocks: int,
    labels: np.ndarray | None,
    label_x: int,
    label_y: int,
    min_span: int,
    seed: int,
    warn_comp: bool = True,
) -> _PreparedSpanCache:
    """Reuse shuffled/control caches whenever windowed sequences are identical (order-invariant)."""
    win_bp = None if ctrl.kind == "none" else int(ctrl.window_bp)
    tgt_bundle = _prepare_windowed_bundle(
        corpus, kind=kind, unit_ids=unit_ids, unit_mode=unit_mode,
        block_size=block_size, max_blocks=max_blocks, labels=labels,
        label_x=label_x, label_y=label_y, window_bp=win_bp, min_span=min_span,
    )
    key = _bundle_cache_key(tgt_bundle)
    existing = cache_map.get(key)
    if existing is not None:
        return existing
    span_tag = _derive_seed(301, tgt_bundle.w_corp.n_seqs, tgt_bundle.w_corp.total_bases)
    sc = _prepare_span_cache(
        corpus, kind=kind, ctrl=ctrl, unit_ids=unit_ids, unit_mode=unit_mode,
        block_size=block_size, max_blocks=max_blocks, labels=labels,
        label_x=label_x, label_y=label_y, min_span=min_span, seed=seed,
        span_tag=span_tag, warn_comp=warn_comp,
    )
    cache_map[key] = sc
    return sc


def _estimate_dataset_mask(
    span_cache: _PreparedSpanCache,
    mask: Mask,
    *,
    kind: SignatureKind,
    ctrl: ControlSpec,
    min_cell_count: int = DEFAULT_MIN_CELL_COUNT,
    compute_cov: bool = True,
    compute_omnibus: bool = True,
    n_omnibus_boot: int = 999,
    omnibus_subspace: SubspaceKind | None = None,
    seed: int = 0,
    mask_tag: int = 0,
) -> _DatasetMaskEstimate:
    """Single unified path computing raw, control, excess, excess cov & omnibus."""
    order = mask.order
    n_words = ALPHABET_SIZE ** order
    if kind in ("strand", "activity") and not mask.is_palindromic:
        nan_v = np.full(n_words, np.nan, dtype=np.float64)
        return _DatasetMaskEstimate(
            mask=mask, order=order, kind=kind, control_kind=ctrl.kind,
            status="untested", untested_reason="asymmetric_gap_not_supported_in_strand_mode",
            paired_units=(kind == "strand"),
            u_raw=nan_v.copy(), u_ctrl=nan_v.copy(), u_excess=nan_v.copy(),
            groups=[], raw_groups=[], covariance=None,
            n_units=0, n_units_x=0, n_units_y=0,
            effective_n_units=0.0, effective_n_units_x=0.0, effective_n_units_y=0.0,
            df_units=0.0, df_units_x=0.0, df_units_y=0.0,
            max_unit_share=1.0, max_unit_share_x=1.0, max_unit_share_y=1.0,
            min_observed_cell=0, support_mask=np.zeros(n_words, dtype=bool),
            omnibus_stat=float("nan"), omnibus_p=float("nan"),
            raw_omnibus_stat=float("nan"), raw_omnibus_p=float("nan"),
            short_sequence_used_whole=span_cache.tgt_bundle.short_sequence_used_whole,
            n_short_sequences=span_cache.tgt_bundle.n_short_sequences,
            composition_match=span_cache.comp_match,
        )
    tgt_rc = _count_bundle_mask(span_cache.tgt_bundle.w_corp, span_cache.tgt_bundle, mask, kind)

    nu, nx, ny, eu, ex, ey, smax, smax_x, smax_y, dfu, dfx, dfy = _counts_unit_metrics(tgt_rc)
    min_obs = _counts_min_cell(tgt_rc)
    support_ok = _counts_support_ok(tgt_rc, min_cell_count)
    sup_mask = np.ones(n_words, dtype=bool)
    for arr in tgt_rc.arrays:
        if arr.shape[0] > 0:
            sup_mask &= arr.sum(axis=0) >= float(min_cell_count)
        else:
            sup_mask[:] = False

    shuf_rcs: list[_RawGroupCounts] | None = None
    ctrl_rc: _RawGroupCounts | None = None
    if ctrl.kind == "builtin":
        shuf_rcs = [
            _count_bundle_mask(sc, span_cache.tgt_bundle, mask, kind)
            for sc in span_cache.shuf_corpora
        ]
        for src in shuf_rcs:
            min_obs = min(min_obs, _counts_min_cell(src))
            for arr in src.arrays:
                if arr.shape[0] > 0:
                    sup_mask &= arr.sum(axis=0) >= float(min_cell_count)
            if not _counts_support_ok(src, min_cell_count):
                support_ok = False
    elif ctrl.kind in ("matched", "unmatched"):
        assert span_cache.ctrl_bundle is not None
        raw_ctrl_rc = _count_bundle_mask(span_cache.ctrl_bundle.w_corp, span_cache.ctrl_bundle, mask, kind)
        if ctrl.kind == "matched":
            ctrl_rc = _align_matched_control_counts(span_cache.tgt_bundle, span_cache.ctrl_bundle, raw_ctrl_rc)
        else:
            ctrl_rc = raw_ctrl_rc
        min_obs = min(min_obs, _counts_min_cell(ctrl_rc))
        for arr in ctrl_rc.arrays:
            if arr.shape[0] > 0:
                sup_mask &= arr.sum(axis=0) >= float(min_cell_count)
        if not _counts_support_ok(ctrl_rc, min_cell_count):
            support_ok = False

    def _make_untested(reason: str) -> _DatasetMaskEstimate:
        nan_v = np.full(n_words, np.nan, dtype=np.float64)
        return _DatasetMaskEstimate(
            mask=mask, order=order, kind=kind, control_kind=ctrl.kind,
            status="untested", untested_reason=reason, paired_units=tgt_rc.paired,
            u_raw=nan_v.copy(), u_ctrl=nan_v.copy(), u_excess=nan_v.copy(),
            groups=[], raw_groups=[], covariance=None,
            n_units=nu, n_units_x=nx, n_units_y=ny,
            effective_n_units=eu, effective_n_units_x=ex, effective_n_units_y=ey,
            df_units=dfu, df_units_x=dfx, df_units_y=dfy,
            max_unit_share=smax, max_unit_share_x=smax_x, max_unit_share_y=smax_y,
            min_observed_cell=min_obs, support_mask=sup_mask,
            omnibus_stat=float("nan"), omnibus_p=float("nan"),
            raw_omnibus_stat=float("nan"), raw_omnibus_p=float("nan"),
            short_sequence_used_whole=span_cache.tgt_bundle.short_sequence_used_whole,
            n_short_sequences=span_cache.tgt_bundle.n_short_sequences,
            composition_match=span_cache.comp_match,
            target_counts=tgt_rc, shuf_counts=shuf_rcs, ctrl_counts=ctrl_rc,
        )

    if not support_ok:
        return _make_untested("sparse_support")

    u_raw = _vector_from_counts(tgt_rc, order)
    raw_loos, raw_ws = _raw_loo_per_group(tgt_rc)
    raw_groups = [
        _LOOGroup(
            loo=_center_project_loo(lm, order),
            weights=wm,
            df=_satterthwaite_df_from_shares(wm),
        )
        for lm, wm in zip(raw_loos, raw_ws)
    ]

    if ctrl.kind == "none":
        u_ctrl = np.zeros(n_words, dtype=np.float64)
        u_exc = u_raw.copy()
        groups = raw_groups
    elif ctrl.kind == "builtin":
        assert shuf_rcs is not None
        S = len(shuf_rcs)
        u_ctrl = np.mean([_vector_from_counts(src, order) for src in shuf_rcs], axis=0)
        u_exc = u_raw - u_ctrl
        shuf_loo_acc = [np.zeros_like(lm) for lm in raw_loos]
        for src in shuf_rcs:
            s_loos, _ = _raw_loo_per_group(src)
            for k in range(len(raw_loos)):
                shuf_loo_acc[k] += s_loos[k]
        groups = [
            _LOOGroup(
                loo=_center_project_loo(raw_loos[k] - (shuf_loo_acc[k] / float(S)), order),
                weights=raw_ws[k],
                df=_satterthwaite_df_from_shares(raw_ws[k]),
            )
            for k in range(len(raw_loos))
        ]
    elif ctrl.kind == "matched":
        assert ctrl_rc is not None
        u_ctrl = _vector_from_counts(ctrl_rc, order)
        u_exc = u_raw - u_ctrl
        c_loos, _ = _raw_loo_per_group(ctrl_rc)
        groups = [
            _LOOGroup(
                loo=_center_project_loo(raw_loos[k] - c_loos[k], order),
                weights=raw_ws[k],
                df=_satterthwaite_df_from_shares(raw_ws[k]),
            )
            for k in range(len(raw_loos))
        ]
    else:
        # unmatched: independent control uncertainty added (negated LOO groups).
        assert ctrl_rc is not None
        u_ctrl = _vector_from_counts(ctrl_rc, order)
        u_exc = u_raw - u_ctrl
        c_loos, c_ws = _raw_loo_per_group(ctrl_rc)
        groups = list(raw_groups) + [
            _LOOGroup(
                loo=_center_project_loo(-cm, order),
                weights=cw,
                df=_satterthwaite_df_from_shares(cw),
            )
            for cm, cw in zip(c_loos, c_ws)
        ]

    # Zero-variance guard: identical units across groups produce zero LOO variance.
    var_exc_tot = sum(float(np.sum(g.loo * g.loo)) for g in groups)
    var_raw_tot = sum(float(np.sum(g.loo * g.loo)) for g in raw_groups)
    floor_v = (1e-12 * max(1.0, float(np.max(np.abs(u_exc))), float(np.max(np.abs(u_raw))))) ** 2
    if (not math.isfinite(var_exc_tot)) or var_exc_tot <= floor_v or (not math.isfinite(var_raw_tot)) or var_raw_tot <= floor_v:
        return _make_untested("zero_unit_variance")

    cov: np.ndarray | None = None
    if compute_cov and order <= 4:
        cov = np.zeros((n_words, n_words), dtype=np.float64)
        for g in groups:
            cov += g.loo.T @ g.loo

    if omnibus_subspace is None:
        if kind in ("strand", "activity"):
            eff_sub: SubspaceKind = "antisymmetric" if mask.is_palindromic else "full"
        elif span_cache.tgt_bundle.w_corp.strand_mode == "both" and mask.is_palindromic:
            eff_sub = "symmetric"
        else:
            eff_sub = "full"
    else:
        eff_sub = omnibus_subspace

    if compute_omnibus:
        sub_code = {"full": 0, "antisymmetric": 1, "symmetric": 2}[eff_sub]
        o_seed = _derive_seed(seed, 4, mask_tag, sub_code)
        omni_stat, omni_p = _omnibus_wb_from_loo_groups(
            u_exc, groups, order, subspace=eff_sub, n_boot=n_omnibus_boot, seed=o_seed
        )
        raw_omni_stat, raw_omni_p = _omnibus_wb_from_loo_groups(
            u_raw, raw_groups, order, subspace=eff_sub, n_boot=n_omnibus_boot, seed=o_seed
        )
    else:
        omni_stat = omni_p = raw_omni_stat = raw_omni_p = float("nan")

    return _DatasetMaskEstimate(
        mask=mask, order=order, kind=kind, control_kind=ctrl.kind,
        status="tested", untested_reason=None, paired_units=tgt_rc.paired,
        u_raw=u_raw, u_ctrl=u_ctrl, u_excess=u_exc,
        groups=groups, raw_groups=raw_groups, covariance=cov,
        n_units=nu, n_units_x=nx, n_units_y=ny,
        effective_n_units=eu, effective_n_units_x=ex, effective_n_units_y=ey,
        df_units=dfu, df_units_x=dfx, df_units_y=dfy,
        max_unit_share=smax, max_unit_share_x=smax_x, max_unit_share_y=smax_y,
        min_observed_cell=min_obs, support_mask=sup_mask,
        omnibus_stat=omni_stat, omnibus_p=omni_p,
        raw_omnibus_stat=raw_omni_stat, raw_omnibus_p=raw_omni_p,
        short_sequence_used_whole=span_cache.tgt_bundle.short_sequence_used_whole,
        n_short_sequences=span_cache.tgt_bundle.n_short_sequences,
        composition_match=span_cache.comp_match,
        target_counts=tgt_rc, shuf_counts=shuf_rcs, ctrl_counts=ctrl_rc,
    )


# ---------------------------------------------------------------------------
# Calibrated scope evaluation (Spec §3)
# ---------------------------------------------------------------------------
def _evaluate_scope(
    *,
    status: Literal["tested", "untested"],
    kind: SignatureKind,
    order: int,
    control_kind: ControlKind,
    unit_ids_supplied: bool,
    n_units: int,
    n_units_x: int,
    n_units_y: int,
    effective_n_units: float,
    effective_n_units_x: float,
    effective_n_units_y: float,
    max_unit_share: float,
    max_unit_share_x: float,
    max_unit_share_y: float,
    paired_units: bool,
    strand_flip_check: StrandFlipCheck | None = None,
    extra_reasons: Sequence[str] = (),
    control_window_bp: int = DEFAULT_COMPOSITION_WINDOW_BP,
    n_composition_shuffles: int = DEFAULT_N_COMPOSITION_SHUFFLES,
    min_observed_cell: int | None = None,
    n_omnibus_boot: int | None = None,
    require_strand_flips: bool = False,
    n_strand_flips_run: int | None = None,
) -> tuple[CalibrationLabel, tuple[str, ...]]:
    reasons: list[str] = []
    if kind not in ("strand", "activity"):
        reasons.append("non_detector_kind")
    if order not in (3, 4):
        reasons.append("order_outside_3_4")
    if control_kind != "builtin":
        reasons.append("custom_control" if control_kind in ("matched", "unmatched") else "no_control")
    if control_kind != "none" and int(control_window_bp) != DEFAULT_COMPOSITION_WINDOW_BP:
        reasons.append("control_window_bp_ne_100")
    if control_kind == "builtin" and int(n_composition_shuffles) < DEFAULT_N_COMPOSITION_SHUFFLES:
        reasons.append("n_composition_shuffles_lt_5")
    if status == "tested" and min_observed_cell is not None and int(min_observed_cell) < DEFAULT_MIN_CELL_COUNT:
        reasons.append("min_observed_cell_lt_15")
    if n_omnibus_boot is not None and int(n_omnibus_boot) < 999:
        reasons.append("n_omnibus_boot_lt_999")
    if require_strand_flips and (n_strand_flips_run is None or int(n_strand_flips_run) < DEFAULT_N_STRAND_FLIPS):
        reasons.append("n_strand_flips_lt_1000")
    if not unit_ids_supplied:
        reasons.append("unit_ids_missing")
    if kind == "activity" and not paired_units:
        if n_units_x < DEFAULT_CALIBRATED_MIN_UNITS or n_units_y < DEFAULT_CALIBRATED_MIN_UNITS:
            reasons.append("n_units_lt_30")
        if (
            effective_n_units_x < DEFAULT_CALIBRATED_MIN_EFFECTIVE_UNITS
            or effective_n_units_y < DEFAULT_CALIBRATED_MIN_EFFECTIVE_UNITS
        ):
            reasons.append("effective_n_units_lt_20")
        if (
            max_unit_share_x > DEFAULT_CALIBRATED_MAX_UNIT_SHARE
            or max_unit_share_y > DEFAULT_CALIBRATED_MAX_UNIT_SHARE
        ):
            reasons.append("max_unit_share_gt_0.20")
    else:
        if n_units < DEFAULT_CALIBRATED_MIN_UNITS:
            reasons.append("n_units_lt_30")
        if effective_n_units < DEFAULT_CALIBRATED_MIN_EFFECTIVE_UNITS:
            reasons.append("effective_n_units_lt_20")
        if max_unit_share > DEFAULT_CALIBRATED_MAX_UNIT_SHARE:
            reasons.append("max_unit_share_gt_0.20")
    for r in extra_reasons:
        if r not in reasons:
            reasons.append(r)

    if status == "untested":
        return "untested", tuple(reasons)
    if control_kind == "none":
        return "no control", tuple(reasons)
    if strand_flip_check is not None and not strand_flip_check.passed:
        return "failed self-check", tuple(reasons)
    if reasons:
        return "outside calibrated scope", tuple(reasons)
    return "calibrated", ()


# ---------------------------------------------------------------------------
# Strand-flip self-check (Spec §3, vectorized over 1,000 flips)
# ---------------------------------------------------------------------------
def _flip_pair_totals(
    cf: np.ndarray,
    cr: np.ndarray,
    signs: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute flipped ``(T_fwd, T_rc)`` of shape ``(F, K)`` for Rademacher ``signs`` ``(F, G)``."""
    s_tot = (cf + cr).sum(axis=0)        # (K,)
    d_mat = cf - cr                      # (G, K)
    d_flip = signs @ d_mat               # (F, K)
    return 0.5 * (s_tot[None, :] + d_flip), 0.5 * (s_tot[None, :] - d_flip)


def _group_counts_by_flip_ids(
    rc: _RawGroupCounts,
    orig_labels_x: list[str],
    orig_labels_y: list[str],
    flip_unit_ids: Sequence[Hashable] | None,
    corpus_labels: np.ndarray | None,
    label_x: int,
    label_y: int,
) -> tuple[np.ndarray, np.ndarray | None, np.ndarray | None, np.ndarray | None]:
    """Return index maps mapping estimator unit rows into flip groups (supports ungrouped-copy check)."""
    if flip_unit_ids is None:
        return (
            np.arange(rc.arrays[0].shape[0], dtype=np.int64),
            None,
            None,
            None,
        )
    # Build flip-group index per estimator unit row (first seen mapping).
    if rc.kind == "strand":
        f_uids = [str(u) for u in flip_unit_ids]
        grp_map: dict[str, int] = {}
        row_to_grp = np.empty(len(orig_labels_x), dtype=np.int64)
        for i, uid in enumerate(orig_labels_x):
            fk = f_uids[i] if i < len(f_uids) else uid
            if fk not in grp_map:
                grp_map[fk] = len(grp_map)
            row_to_grp[i] = grp_map[fk]
        return row_to_grp, None, None, None
    # activity: map each class's unit rows by flip_unit_ids
    assert corpus_labels is not None
    f_uids = [str(u) for u in flip_unit_ids]
    mx_idx = np.flatnonzero(corpus_labels == label_x)
    my_idx = np.flatnonzero(corpus_labels == label_y)
    # Map estimator unit index -> flip key using first sequence in that class.
    grp_map_x: dict[str, int] = {}
    rx = np.array([grp_map_x.setdefault(f_uids[int(mx_idx[i])], len(grp_map_x)) for i in range(rc.arrays[0].shape[0])], dtype=np.int64) if len(mx_idx) == rc.arrays[0].shape[0] else np.arange(rc.arrays[0].shape[0], dtype=np.int64)
    grp_map_y: dict[str, int] = {}
    ry = np.array([grp_map_y.setdefault(f_uids[int(my_idx[i])], len(grp_map_y)) for i in range(rc.arrays[2].shape[0])], dtype=np.int64) if len(my_idx) == rc.arrays[2].shape[0] else np.arange(rc.arrays[2].shape[0], dtype=np.int64)
    return rx, ry, None, None


def _run_strand_flip_check(
    est: _DatasetMaskEstimate,
    *,
    w: np.ndarray | None = None,
    se_ref: float | None = None,
    df_ref: float | None = None,
    subspace: SubspaceKind = "antisymmetric",
    alpha: float = 0.05,
    n_flips: int = DEFAULT_N_STRAND_FLIPS,
    threshold: float = DEFAULT_STRAND_FLIP_THRESHOLD,
    seed: int = 0,
    se_scale: float = 1.0,
    flip_unit_ids: Sequence[Hashable] | None = None,
    orig_unit_labels_x: list[str] | None = None,
    orig_unit_labels_y: list[str] | None = None,
    corpus_labels: np.ndarray | None = None,
    label_x: int = 1,
    label_y: int = 0,
) -> StrandFlipCheck:
    """Vectorized 1,000-flip strand-flip self-check (Spec §3).

    In omnibus mode, compares random sign flips against random sign flips of the
    same scores, so it detects only mislabelled families (labelled copies not
    grouped by unit/family ID). Neither form (omnibus nor frozen-signature)
    detects unlabelled copies or composition bias.
    """
    if est.status != "tested" or est.target_counts is None or est.kind not in ("strand", "activity"):
        return StrandFlipCheck(
            n_flips=int(n_flips), n_valid_flips=0, n_rejected=0,
            reject_rate=float("nan"), threshold=float(threshold), passed=True,
        )
    tc = est.target_counts
    order = est.order
    rng = np.random.default_rng(_derive_seed(seed, 9, int(mask_code_hash(est.mask))))

    # Determine flip sign matrices per group (supporting flip_unit_ids grouping).
    if tc.kind == "strand":
        g_x = tc.arrays[0].shape[0]
        if flip_unit_ids is not None and orig_unit_labels_x is not None and len(flip_unit_ids) == g_x:
            row_to_grp, _, _, _ = _group_counts_by_flip_ids(
                tc, orig_unit_labels_x, [], flip_unit_ids, None, label_x, label_y
            )
            n_fg = int(row_to_grp.max()) + 1
            fg_signs = rng.choice([-1.0, 1.0], size=(n_flips, n_fg))
            signs_x = fg_signs[:, row_to_grp]
        else:
            signs_x = rng.choice([-1.0, 1.0], size=(n_flips, g_x))
        signs_y = None
    else:
        g_x = tc.arrays[0].shape[0]
        g_y = tc.arrays[2].shape[0]
        if tc.paired:
            if flip_unit_ids is not None and orig_unit_labels_x is not None and len(flip_unit_ids) == g_x:
                row_to_grp, _, _, _ = _group_counts_by_flip_ids(
                    _RawGroupCounts("strand", True, (tc.arrays[0], tc.arrays[1])),
                    orig_unit_labels_x, [], flip_unit_ids, None, label_x, label_y
                )
                n_fg = int(row_to_grp.max()) + 1
                fg_signs = rng.choice([-1.0, 1.0], size=(n_flips, n_fg))
                signs_x = fg_signs[:, row_to_grp]
            else:
                signs_x = rng.choice([-1.0, 1.0], size=(n_flips, g_x))
            signs_y = signs_x
        else:
            if (
                flip_unit_ids is not None
                and orig_unit_labels_x is not None
                and orig_unit_labels_y is not None
                and corpus_labels is not None
            ):
                rx, ry, _, _ = _group_counts_by_flip_ids(
                    tc, orig_unit_labels_x, orig_unit_labels_y, flip_unit_ids, corpus_labels, label_x, label_y
                )
                assert ry is not None
                n_fx = int(rx.max()) + 1
                n_fy = int(ry.max()) + 1
                signs_x = rng.choice([-1.0, 1.0], size=(n_flips, n_fx))[:, rx]
                signs_y = rng.choice([-1.0, 1.0], size=(n_flips, n_fy))[:, ry]
            else:
                signs_x = rng.choice([-1.0, 1.0], size=(n_flips, g_x))
                signs_y = rng.choice([-1.0, 1.0], size=(n_flips, g_y))

    # Compute exact first-order flipped per-unit scores (symmetric denominator S_tot/2)
    # so the flipped-dataset SE includes any real signal's mean^2 term instead of falsely
    # triggering "failed self-check" on genuine strong hits, while still catching halved
    # SE (~32%) and labelled-but-ungrouped copies (~16-40%).
    def _unit_sym_scores_pair(cf: np.ndarray, cr: np.ndarray) -> np.ndarray:
        s_avg = np.maximum(0.5 * (cf + cr).sum(axis=0), 1e-12)
        return _center_mat((cf - cr) / s_avg[None, :], order)

    def _pair_exc_scores(t_pair: tuple[np.ndarray, np.ndarray], sh_list: list[tuple[np.ndarray, np.ndarray]] | None, c_pair: tuple[np.ndarray, np.ndarray] | None) -> np.ndarray:
        a = _unit_sym_scores_pair(t_pair[0], t_pair[1])
        if est.control_kind == "builtin" and sh_list:
            ctrl_a = np.mean([_unit_sym_scores_pair(sf, sr) for sf, sr in sh_list], axis=0)
            a = a - ctrl_a
        elif est.control_kind == "matched" and c_pair is not None:
            a = a - _unit_sym_scores_pair(c_pair[0], c_pair[1])
        return a

    if tc.kind == "strand":
        a_x = _pair_exc_scores(
            (tc.arrays[0], tc.arrays[1]),
            None if not est.shuf_counts else [(sc.arrays[0], sc.arrays[1]) for sc in est.shuf_counts],
            None if est.ctrl_counts is None else (est.ctrl_counts.arrays[0], est.ctrl_counts.arrays[1]),
        )
        flip_score_groups: list[tuple[np.ndarray, np.ndarray]] = [(a_x, signs_x)]
        if est.control_kind == "unmatched" and est.ctrl_counts is not None:
            gc = est.ctrl_counts.arrays[0].shape[0]
            cs = rng.choice([-1.0, 1.0], size=(n_flips, gc))
            a_c = -_unit_sym_scores_pair(est.ctrl_counts.arrays[0], est.ctrl_counts.arrays[1])
            flip_score_groups.append((a_c, cs))
    else:
        assert signs_y is not None
        a_x = _pair_exc_scores(
            (tc.arrays[0], tc.arrays[1]),
            None if not est.shuf_counts else [(sc.arrays[0], sc.arrays[1]) for sc in est.shuf_counts],
            None if est.ctrl_counts is None else (est.ctrl_counts.arrays[0], est.ctrl_counts.arrays[1]),
        )
        a_y = -_pair_exc_scores(
            (tc.arrays[2], tc.arrays[3]),
            None if not est.shuf_counts else [(sc.arrays[2], sc.arrays[3]) for sc in est.shuf_counts],
            None if est.ctrl_counts is None else (est.ctrl_counts.arrays[2], est.ctrl_counts.arrays[3]),
        )
        if tc.paired:
            flip_score_groups = [(a_x + a_y, signs_x)]
        else:
            flip_score_groups = [(a_x, signs_x), (a_y, signs_y)]
        if est.control_kind == "unmatched" and est.ctrl_counts is not None:
            gcx = est.ctrl_counts.arrays[0].shape[0]
            gcy = est.ctrl_counts.arrays[2].shape[0]
            csx = rng.choice([-1.0, 1.0], size=(n_flips, gcx))
            csy = csx if est.ctrl_counts.paired else rng.choice([-1.0, 1.0], size=(n_flips, gcy))
            acx = -_unit_sym_scores_pair(est.ctrl_counts.arrays[0], est.ctrl_counts.arrays[1])
            acy = _unit_sym_scores_pair(est.ctrl_counts.arrays[2], est.ctrl_counts.arrays[3])
            if est.ctrl_counts.paired:
                flip_score_groups.append((acx + acy, csx))
            else:
                flip_score_groups.extend([(acx, csx), (acy, csy)])

    if w is not None and se_ref is not None and df_ref is not None:
        # Projection flip check: exact flipped theta vs flipped-dataset jackknife SE.
        theta_f = np.zeros(n_flips, dtype=np.float64)
        var_f = np.zeros(n_flips, dtype=np.float64)
        for a_mat, s_mat in flip_score_groups:
            aw = a_mat @ w                      # (G,)
            saw = s_mat * aw[None, :]           # (F, G)
            g_sum = saw.sum(axis=1)             # (F,)
            theta_f += g_sum
            n_g = max(1, aw.size)
            if n_g >= 2:
                # Recomputed delete-one jackknife variance on the flipped dataset:
                # sum_g (saw_g - mean(saw))^2
                centered = saw - (g_sum / float(n_g))[:, None]
                var_f += np.sum(centered * centered, axis=1)
        eff_se = np.maximum(np.sqrt(np.maximum(var_f, 0.0)) * float(se_scale), 1e-30)
        t_crit = float(sp_stats.t.isf(0.5 * alpha, df=max(1.0, float(df_ref))))
        n_rej = int(np.count_nonzero(np.abs(theta_f) >= t_crit * eff_se))
    else:
        # Omnibus flip check: flipped Q_obs / (se_scale^2 * tr_k^(sigma)) vs WB critical quantile.
        # Compute wb_stats with the EXACT same uncentered per-group formula as t_f so shared
        # real signal (mu mu^T) enters both numerator and null distribution identically and
        # does not trigger false "failed self-check" on strong hits or equal-planted pairs.
        q = _interaction_basis(order, subspace=subspace)
        d_sub = q.shape[1]
        n_wb = 1999
        wb_rng = np.random.default_rng(_derive_seed(seed, 91, int(mask_code_hash(est.mask))))
        u_q_f = np.zeros((n_flips, d_sub), dtype=np.float64)
        tr_k_f = np.zeros(n_flips, dtype=np.float64)
        u_q_wb = np.zeros((n_wb, d_sub), dtype=np.float64)
        tr_k_wb = np.zeros(n_wb, dtype=np.float64)
        for a_mat, s_mat in flip_score_groups:
            aq = a_mat @ q                      # (G, d)
            n_g = aq.shape[0]
            grp_sum = s_mat @ aq                # (F, d)
            u_q_f += grp_sum
            r_k = wb_rng.choice([-1.0, 1.0], size=(n_wb, n_g))
            grp_wb = r_k @ aq                   # (B, d)
            u_q_wb += grp_wb
            if n_g >= 2:
                sum_sq = float(np.sum(aq * aq))
                c_g = 1.0 / max(1.0 - 1.0 / float(n_g), 1e-12)
                tr_k_f += c_g * np.maximum(sum_sq - np.sum(grp_sum * grp_sum, axis=1) / float(n_g), 1e-30)
                tr_k_wb += c_g * np.maximum(sum_sq - np.sum(grp_wb * grp_wb, axis=1) / float(n_g), 1e-30)
        q_f = np.sum(u_q_f * u_q_f, axis=1)
        t_f = q_f / np.maximum(tr_k_f * (float(se_scale) ** 2), 1e-30)
        wb_stats = np.sum(u_q_wb * u_q_wb, axis=1) / np.maximum(tr_k_wb, 1e-30)
        wb_crit = float(np.quantile(wb_stats, 1.0 - alpha))
        n_rej = int(np.count_nonzero(t_f >= wb_crit))

    rate = float(n_rej / n_flips)
    passed = rate <= float(threshold)
    return StrandFlipCheck(
        n_flips=int(n_flips),
        n_valid_flips=int(n_flips),
        n_rejected=n_rej,
        reject_rate=rate,
        threshold=float(threshold),
        passed=passed,
    )


def mask_code_hash(mask: Mask) -> int:
    return _derive_seed(777, *mask.positions)


# ---------------------------------------------------------------------------
# Excess split-half reproducibility (DMK-S39)
# ---------------------------------------------------------------------------
def _subset_raw_counts(rc: _RawGroupCounts, ix: np.ndarray, iy: np.ndarray | None = None) -> _RawGroupCounts:
    if rc.kind == "state":
        return _RawGroupCounts(rc.kind, rc.paired, (rc.arrays[0][ix],))
    if rc.kind == "strand":
        return _RawGroupCounts(rc.kind, rc.paired, (rc.arrays[0][ix], rc.arrays[1][ix]))
    if rc.kind == "contrast":
        assert iy is not None
        return _RawGroupCounts(rc.kind, rc.paired, (rc.arrays[0][ix], rc.arrays[1][iy]))
    assert iy is not None
    return _RawGroupCounts(
        rc.kind,
        rc.paired,
        (rc.arrays[0][ix], rc.arrays[1][ix], rc.arrays[2][iy], rc.arrays[3][iy]),
    )


def _split_half_excess_reproducibility(
    est: _DatasetMaskEstimate,
    *,
    n_splits: int = 20,
    seed: int = 0,
) -> tuple[float, float, float, float | None]:
    """Return ``(exc_med, exc_iqr, raw_med, exc_anti_med)`` keeping paired units & controls together."""
    assert est.target_counts is not None
    tc = est.target_counts
    order = est.order
    is_pal = est.mask.is_palindromic
    keep_together = (tc.kind == "strand") or tc.paired
    gx = tc.arrays[0].shape[0]
    gy = 0 if tc.kind in ("state", "strand") else tc.arrays[2 if tc.kind == "activity" else 1].shape[0]
    anti_none = float("nan") if (is_pal and order >= 3) else None
    if gx < 2 or (tc.kind in ("contrast", "activity") and not tc.paired and gy < 2):
        return float("nan"), float("nan"), float("nan"), anti_none

    rng = np.random.default_rng(seed)
    cos_exc: list[float] = []
    cos_raw: list[float] = []
    cos_anti: list[float] = []

    def _valid_rc(r: _RawGroupCounts) -> bool:
        return all(bool(np.all(a.sum(axis=0) > 0.0)) for a in r.arrays)

    def _half_vec(ix: np.ndarray, iy: np.ndarray | None, cix: np.ndarray | None, ciy: np.ndarray | None) -> tuple[np.ndarray, np.ndarray] | None:
        tr = _subset_raw_counts(tc, ix, iy)
        if not _valid_rc(tr):
            return None
        vr = _vector_from_counts(tr, order)
        if est.control_kind == "none":
            return vr, vr
        if est.control_kind == "builtin":
            assert est.shuf_counts is not None
            svs = []
            for sc in est.shuf_counts:
                sr = _subset_raw_counts(sc, ix, iy)
                if not _valid_rc(sr):
                    return None
                svs.append(_vector_from_counts(sr, order))
            return vr, vr - np.mean(svs, axis=0)
        if est.control_kind == "matched":
            assert est.ctrl_counts is not None
            cr = _subset_raw_counts(est.ctrl_counts, ix, iy)
            if not _valid_rc(cr):
                return None
            return vr, vr - _vector_from_counts(cr, order)
        # unmatched: split control halves independently
        assert est.ctrl_counts is not None and cix is not None
        cr = _subset_raw_counts(est.ctrl_counts, cix, ciy)
        if not _valid_rc(cr):
            return None
        return vr, vr - _vector_from_counts(cr, order)

    gcx = 0 if (est.control_kind != "unmatched" or est.ctrl_counts is None) else est.ctrl_counts.arrays[0].shape[0]
    gcy = (
        0
        if (est.control_kind != "unmatched" or est.ctrl_counts is None or tc.kind in ("state", "strand"))
        else est.ctrl_counts.arrays[2 if tc.kind == "activity" else 1].shape[0]
    )
    if est.control_kind == "unmatched" and (gcx < 2 or (tc.kind in ("contrast", "activity") and not est.ctrl_counts.paired and gcy < 2)):
        return float("nan"), float("nan"), float("nan"), anti_none

    for _ in range(int(n_splits)):
        px = rng.permutation(gx)
        hx = gx // 2
        ix1, ix2 = px[:hx], px[hx:]
        if tc.kind in ("state", "strand"):
            iy1 = iy2 = None
        elif keep_together:
            iy1, iy2 = ix1, ix2
        else:
            py = rng.permutation(gy)
            hy = gy // 2
            iy1, iy2 = py[:hy], py[hy:]

        if est.control_kind == "unmatched" and est.ctrl_counts is not None:
            pcx = rng.permutation(gcx)
            hcx = gcx // 2
            cix1, cix2 = pcx[:hcx], pcx[hcx:]
            if tc.kind in ("state", "strand"):
                ciy1 = ciy2 = None
            elif est.ctrl_counts.paired:
                ciy1, ciy2 = cix1, cix2
            else:
                pcy = rng.permutation(gcy)
                hcy = gcy // 2
                ciy1, ciy2 = pcy[:hcy], pcy[hcy:]
        else:
            cix1 = cix2 = ciy1 = ciy2 = None

        h1 = _half_vec(ix1, iy1, cix1, ciy1)
        h2 = _half_vec(ix2, iy2, cix2, ciy2)
        if h1 is None or h2 is None:
            continue
        r1, e1 = h1
        r2, e2 = h2
        ce = _cosine(e1, e2)
        cr_v = _cosine(r1, r2)
        if math.isfinite(ce):
            cos_exc.append(ce)
        if math.isfinite(cr_v):
            cos_raw.append(cr_v)
        if is_pal and order >= 3:
            ca = _cosine(_antisymmetric_part(e1, order), _antisymmetric_part(e2, order))
            if math.isfinite(ca):
                cos_anti.append(ca)

    if not cos_exc:
        e_med, e_iqr = float("nan"), float("nan")
    else:
        arr = np.asarray(cos_exc, dtype=np.float64)
        e_med = float(np.median(arr))
        e_iqr = float(np.percentile(arr, 75) - np.percentile(arr, 25))
    r_med = float(np.median(np.asarray(cos_raw, dtype=np.float64))) if cos_raw else float("nan")
    a_med: float | None = None
    if is_pal and order >= 3:
        a_med = float(np.median(np.asarray(cos_anti, dtype=np.float64))) if cos_anti else float("nan")
    return e_med, e_iqr, r_med, a_med


# ---------------------------------------------------------------------------
# Source decoys (computed through the SAME control path, DMK-S39)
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
        if kind in ("contrast", "activity") and labels is not None:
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
# Public API: build_signature, save_signature, load_signature
# ---------------------------------------------------------------------------
def build_signature(
    corpus: Corpus,
    masks: Sequence[Mask],
    *,
    name: str,
    kind: SignatureKind,
    control: ControlSpec | ControlKind | None = "builtin",
    composition_window_bp: int = DEFAULT_COMPOSITION_WINDOW_BP,
    n_composition_shuffles: int = DEFAULT_N_COMPOSITION_SHUFFLES,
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
    n_omnibus_boot: int = 999,
    aligned: bool = False,
    seed: int = 0,
) -> FrozenSignature:
    """Build a frozen, content-hashed excess signature across ``masks`` (DMK-S39, v3)."""
    if kind not in ("state", "contrast", "strand", "activity"):
        raise ValueError(f"Invalid signature kind: {kind!r}")
    if unit_mode not in ("sequence", "block"):
        raise ValueError(f"Invalid unit_mode: {unit_mode!r}")
    if min_cell_count < 1:
        raise ValueError(f"min_cell_count must be >= 1, got {min_cell_count}")
    if len(masks) == 0:
        raise ValueError("masks must be non-empty")

    ctrl = _resolve_control(control, composition_window_bp, n_composition_shuffles)
    eff_unit_kind = ("block" if unit_mode == "block" else "sequence") if unit_kind is None else str(unit_kind)
    stored_block_size: int | None = int(block_size) if unit_mode == "block" else None
    unit_ids_supplied = unit_ids is not None

    mask_list = tuple(masks)
    lbl_arr: np.ndarray | None = None
    if kind in ("contrast", "activity"):
        lbl_arr = corpus.labels if labels is None else np.asarray(labels, dtype=np.int32)
        if lbl_arr is None:
            raise ValueError(f"kind={kind!r} requires labels on corpus or labels=...")
    if kind == "contrast":
        sign_conv = f"label({label_x}) - label({label_y})"
        label_note = (
            "Contrast signature (excess over control): shared homogeneous lower-order "
            "background cancels; mixtures of differing composition regimes do not."
        )
    elif kind == "activity":
        sign_conv = f"(sense - rc)[label({label_x})] - (sense - rc)[label({label_y})]"
        label_note = (
            "Activity signature (excess over control): difference of strand signatures "
            "between two groups."
        )
    elif kind == "strand":
        sign_conv = "sense - rc"
        label_note = (
            "Strand signature (excess over control): sense minus reverse complement "
            "(R*u = -u on palindromic masks)."
        )
    else:
        sign_conv = "X"
        label_note = (
            "State signature (excess over control): single-corpus top-order vector, "
            "dominated by genome-wide structure."
        )

    sig_warnings: list[str] = []
    n_dup = _find_duplicate_seqs_across_families(corpus, unit_ids, min_len=min(m.span for m in mask_list))
    if n_dup > 0:
        msg = f"Detected {n_dup} duplicate sequence(s) across distinct units/families."
        warnings.warn(msg, UserWarning, stacklevel=2)
        sig_warnings.append("duplicate_sequences_across_families")
    if kind in ("strand", "activity"):
        has_skew, skew_frac = _check_strong_local_skew(corpus)
        if has_skew:
            warnings.warn(
                f"Strong local GC strand skew (|G-C|/(G+C) >= 0.25 with G+C >= 165 in 300-bp windows) "
                f"found in {100.0 * skew_frac:.1f}% of sequences (Spec §3 known limit).",
                UserWarning,
                stacklevel=2,
            )
            sig_warnings.append("strong_local_strand_skew")

    # Cache windowed/shuffled/control corpora by exact windowed sequence content (order-invariant).
    sc_content_map: dict[tuple[int, int, bytes], _PreparedSpanCache] = {}
    span_caches: dict[int, _PreparedSpanCache] = {}
    for m in mask_list:
        if m.span not in span_caches:
            span_caches[m.span] = _get_or_prepare_span_cache(
                sc_content_map,
                corpus,
                kind=kind,
                ctrl=ctrl,
                unit_ids=unit_ids,
                unit_mode=unit_mode,
                block_size=block_size,
                max_blocks=max_blocks,
                labels=lbl_arr,
                label_x=label_x,
                label_y=label_y,
                min_span=m.span,
                seed=seed,
                warn_comp=True,
            )

    # Pre-generate source-derived permuted decoys once (SeedSequence independent seeds).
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

    # Precompute decoy span caches (reusing identical windowed corpora across masks).
    decoy_span_caches: dict[tuple[int, int], _PreparedSpanCache] = {}
    if decoy_corpora:
        unique_spans = sorted(span_caches.keys())
        for d_i, dc in enumerate(decoy_corpora):
            d_cmap: dict[tuple[int, int, bytes], _PreparedSpanCache] = {}
            for sp in unique_spans:
                decoy_span_caches[(d_i, sp)] = _get_or_prepare_span_cache(
                    d_cmap,
                    dc,
                    kind=kind,
                    ctrl=ctrl,
                    unit_ids=unit_ids,
                    unit_mode=unit_mode,
                    block_size=block_size,
                    max_blocks=max_blocks,
                    labels=lbl_arr,
                    label_x=label_x,
                    label_y=label_y,
                    min_span=sp,
                    seed=_derive_seed(seed, 10, d_i),
                    warn_comp=False,
                )

    entries: list[SignatureMaskEntry] = []
    all_scope_reasons: list[str] = []
    for m_idx, m in enumerate(mask_list):
        order = m.order
        n_words = ALPHABET_SIZE ** order
        sc = span_caches[m.span]
        m_tag = _derive_seed(300, *m.positions)
        est = _estimate_dataset_mask(
            sc,
            m,
            kind=kind,
            ctrl=ctrl,
            min_cell_count=min_cell_count,
            compute_cov=True,
            compute_omnibus=True,
            n_omnibus_boot=n_omnibus_boot,
            seed=seed,
            mask_tag=m_tag,
        )
        if est.composition_match.far_off and "control_composition_far_off" not in sig_warnings:
            sig_warnings.append("control_composition_far_off")

        cal_label, scope_reasons = _evaluate_scope(
            status=est.status,
            kind=kind,
            order=order,
            control_kind=ctrl.kind,
            unit_ids_supplied=unit_ids_supplied,
            n_units=est.n_units,
            n_units_x=est.n_units_x,
            n_units_y=est.n_units_y,
            effective_n_units=est.effective_n_units,
            effective_n_units_x=est.effective_n_units_x,
            effective_n_units_y=est.effective_n_units_y,
            max_unit_share=est.max_unit_share,
            max_unit_share_x=est.max_unit_share_x,
            max_unit_share_y=est.max_unit_share_y,
            paired_units=est.paired_units,
            control_window_bp=ctrl.window_bp,
            n_composition_shuffles=ctrl.n_shuffles,
            min_observed_cell=est.min_observed_cell,
        )
        for sr in scope_reasons:
            if sr not in all_scope_reasons:
                all_scope_reasons.append(sr)

        if est.status != "tested":
            entries.append(
                SignatureMaskEntry(
                    mask=m, order=order, is_palindromic=m.is_palindromic,
                    status="untested", untested_reason=est.untested_reason,
                    raw_vector=np.full(n_words, np.nan, dtype=np.float64),
                    control_vector=np.full(n_words, np.nan, dtype=np.float64),
                    excess_vector=np.full(n_words, np.nan, dtype=np.float64),
                    norm=float("nan"), raw_norm=float("nan"), control_norm=float("nan"),
                    antisymmetric_vector=np.full(n_words, np.nan, dtype=np.float64) if m.is_palindromic else None,
                    antisymmetric_raw_vector=np.full(n_words, np.nan, dtype=np.float64) if m.is_palindromic else None,
                    antisymmetric_norm=float("nan") if m.is_palindromic else None,
                    antisymmetric_share=float("nan") if m.is_palindromic else None,
                    covariance=None,
                    omnibus_stat=float("nan"), omnibus_p=float("nan"),
                    raw_omnibus_stat=float("nan"), raw_omnibus_p=float("nan"),
                    n_units=est.n_units, n_units_x=est.n_units_x, n_units_y=est.n_units_y,
                    effective_n_units=est.effective_n_units,
                    effective_n_units_x=est.effective_n_units_x,
                    effective_n_units_y=est.effective_n_units_y,
                    df_units=est.df_units, df_units_x=est.df_units_x, df_units_y=est.df_units_y,
                    paired_units=est.paired_units,
                    max_unit_share=est.max_unit_share,
                    max_unit_share_x=est.max_unit_share_x,
                    max_unit_share_y=est.max_unit_share_y,
                    split_half_cosine_median=float("nan"),
                    split_half_cosine_iqr=float("nan"),
                    raw_split_half_cosine_median=float("nan"),
                    antisymmetric_split_half_cosine_median=float("nan") if (m.is_palindromic and order >= 3) else None,
                    min_cell_count=int(min_cell_count),
                    min_observed_cell=est.min_observed_cell,
                    support_mask=est.support_mask,
                    short_sequence_used_whole=est.short_sequence_used_whole,
                    n_short_sequences=est.n_short_sequences,
                    composition_match=est.composition_match,
                    calibration_label=cal_label,
                    scope_reasons=scope_reasons,
                    decoy_method=decoy_method,
                    decoy_seed=_derive_seed(seed, 1, 0) if n_decoys > 0 else None,
                    n_decoys_requested=int(n_decoys),
                    permuted_source_decoys=None,
                )
            )
            continue

        _, exc_norm = _normalize(est.u_excess)
        _, raw_norm = _normalize(est.u_raw)
        _, ctrl_norm = _normalize(est.u_ctrl)
        if m.is_palindromic:
            anti_v = _antisymmetric_part(est.u_excess, order)
            anti_raw_v = _antisymmetric_part(est.u_raw, order)
            _, anti_norm = _normalize(anti_v)
            anti_share = float((anti_norm * anti_norm) / (exc_norm * exc_norm)) if exc_norm > 0.0 else 0.0
        else:
            anti_v = None
            anti_raw_v = None
            anti_norm = None
            anti_share = None

        sh_med, sh_iqr, sh_raw_med, sh_anti = _split_half_excess_reproducibility(
            est, n_splits=n_splits, seed=_derive_seed(seed, 2, m_idx)
        )

        # Permuted-source decoys run through the EXACT same control engine (DMK-S39).
        decoy_vecs: list[np.ndarray] = []
        for d_i in range(len(decoy_corpora)):
            d_est = _estimate_dataset_mask(
                decoy_span_caches[(d_i, m.span)],
                m,
                kind=kind,
                ctrl=ctrl,
                min_cell_count=1,
                compute_cov=False,
                compute_omnibus=False,
                seed=_derive_seed(seed, 10, d_i),
                mask_tag=m_tag,
            )
            if d_est.status != "tested":
                continue
            ud, nrm_d = _normalize(d_est.u_excess)
            if nrm_d > 0.0:
                decoy_vecs.append(ud)
        decoy_arr = np.vstack(decoy_vecs) if decoy_vecs else np.empty((0, n_words), dtype=np.float64)

        entries.append(
            SignatureMaskEntry(
                mask=m, order=order, is_palindromic=m.is_palindromic,
                status="tested", untested_reason=None,
                raw_vector=est.u_raw,
                control_vector=est.u_ctrl,
                excess_vector=est.u_excess,
                norm=exc_norm, raw_norm=raw_norm, control_norm=ctrl_norm,
                antisymmetric_vector=anti_v,
                antisymmetric_raw_vector=anti_raw_v,
                antisymmetric_norm=anti_norm,
                antisymmetric_share=anti_share,
                covariance=est.covariance,
                omnibus_stat=est.omnibus_stat,
                omnibus_p=est.omnibus_p,
                raw_omnibus_stat=est.raw_omnibus_stat,
                raw_omnibus_p=est.raw_omnibus_p,
                n_units=est.n_units, n_units_x=est.n_units_x, n_units_y=est.n_units_y,
                effective_n_units=est.effective_n_units,
                effective_n_units_x=est.effective_n_units_x,
                effective_n_units_y=est.effective_n_units_y,
                df_units=est.df_units, df_units_x=est.df_units_x, df_units_y=est.df_units_y,
                paired_units=est.paired_units,
                max_unit_share=est.max_unit_share,
                max_unit_share_x=est.max_unit_share_x,
                max_unit_share_y=est.max_unit_share_y,
                split_half_cosine_median=sh_med,
                split_half_cosine_iqr=sh_iqr,
                raw_split_half_cosine_median=sh_raw_med,
                antisymmetric_split_half_cosine_median=sh_anti,
                min_cell_count=int(min_cell_count),
                min_observed_cell=est.min_observed_cell,
                support_mask=est.support_mask,
                short_sequence_used_whole=est.short_sequence_used_whole,
                n_short_sequences=est.n_short_sequences,
                composition_match=est.composition_match,
                calibration_label=cal_label,
                scope_reasons=scope_reasons,
                decoy_method=decoy_method,
                decoy_seed=_derive_seed(seed, 1, 0) if n_decoys > 0 else None,
                n_decoys_requested=int(n_decoys),
                permuted_source_decoys=decoy_arr if n_decoys > 0 else None,
            )
        )

    # Top-level calibration label summarizes entries.
    e_labels = {e.calibration_label for e in entries}
    if all(e.status == "untested" for e in entries):
        top_label: CalibrationLabel = "untested"
    elif ctrl.kind == "none":
        top_label = "no control"
    elif "outside calibrated scope" in e_labels or "untested" in e_labels:
        top_label = "outside calibrated scope"
    else:
        top_label = "calibrated"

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
        unit_ids_supplied=unit_ids_supplied,
        block_size=stored_block_size,
        n_splits=int(n_splits),
        control_kind=ctrl.kind,
        composition_window_bp=int(ctrl.window_bp),
        n_composition_shuffles=int(ctrl.n_shuffles),
        control_input_hash=_sha256_control(ctrl),
        calibration_label=top_label,
        scope_reasons=tuple(all_scope_reasons),
        warnings=tuple(sig_warnings),
        entries=tuple(entries),
        input_hash=_sha256_inputs(corpus, unit_ids, lbl_arr, mask_list, kind, label_x=label_x, label_y=label_y),
        git_commit=_git_commit(),
        git_dirty=_git_dirty(),
        seed=int(seed),
        damask_version=damask.__version__,
        content_hash="",
    )
    chash = tmp.compute_content_hash()
    return FrozenSignature(**{**tmp.__dict__, "content_hash": chash})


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
# Independent-replicate reproducibility cosine + one-sided LCL (DMK-S33, S39)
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
    na = float(np.linalg.norm(va))
    nb = float(np.linalg.norm(vb))
    if not (math.isfinite(na) and math.isfinite(nb)) or na <= 0.0 or nb <= 0.0:
        return float("nan"), float("nan"), float("nan"), float("nan")
    cos_raw = float(np.dot(va, vb) / (na * nb))
    r_hat = float(np.clip(cos_raw, -1.0 + 1e-12, 1.0 - 1e-12))
    z_hat = math.atanh(r_hat)
    inv_one_m_r2 = 1.0 / (1.0 - r_hat * r_hat)
    ga = inv_one_m_r2 * (1.0 / na) * (vb / nb - r_hat * va / na)
    gb = inv_one_m_r2 * (1.0 / nb) * (va / na - r_hat * vb / nb)
    var_a = max(0.0, float(ga @ cov_a @ ga))
    var_b = max(0.0, float(gb @ cov_b @ gb))
    var_tot = var_a + var_b
    if not math.isfinite(var_tot) or var_tot <= 0.0:
        return float(max(-1.0, min(1.0, cos_raw))), float("nan"), float("nan"), float("nan")
    df_a_s = max(1.0, float(df_a))
    df_b_s = max(1.0, float(df_b))
    denom = (var_a * var_a) / df_a_s + (var_b * var_b) / df_b_s
    df_w = max(1.0, (var_tot * var_tot) / denom) if denom > 0.0 else min(df_a_s, df_b_s)
    se_z = math.sqrt(var_tot)
    t_crit = float(sp_stats.t.isf(alpha, df=df_w))
    lcl = float(math.tanh(z_hat - t_crit * se_z))
    return float(max(-1.0, min(1.0, cos_raw))), lcl, se_z, df_w


def reproducibility_cosine(
    sig_a: FrozenSignature,
    sig_b: FrozenSignature,
    *,
    masks: Sequence[Mask] | None = None,
    alpha: float = 0.05,
    use_raw: bool = False,
) -> list[ReproducibilityResult]:
    """Compare two frozen signatures using **excess** vectors and covariances by default (DMK-S39).

    Warn, do not block (Spec §1): shared ``input_hash`` or ``content_hash`` emits
    a ``UserWarning`` and labels ``"outside calibrated scope"`` with
    ``scope_reasons=("shared_input",)``. Tampered hashes or mismatched
    coordinates raise ``ValueError``.
    """
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must be in (0, 1), got {alpha}")
    sig_a.verify_integrity()
    sig_b.verify_integrity()
    if sig_a.alphabet != sig_b.alphabet:
        raise ValueError(f"Alphabet mismatch: {sig_a.alphabet} != {sig_b.alphabet}")
    if sig_a.axis_order != sig_b.axis_order:
        raise ValueError(f"Axis-order mismatch: {sig_a.axis_order!r} != {sig_b.axis_order!r}")
    if sig_a.strand_mode != sig_b.strand_mode:
        raise ValueError(f"Strand-mode mismatch: {sig_a.strand_mode!r} != {sig_b.strand_mode!r}")
    if sig_a.kind != sig_b.kind:
        raise ValueError(f"Signature kind mismatch: {sig_a.kind!r} != {sig_b.kind!r}")

    rep_warnings: list[str] = []
    rep_reasons: list[str] = []
    if sig_a.content_hash == sig_b.content_hash or sig_a.input_hash == sig_b.input_hash:
        msg = (
            f"reproducibility_cosine: signatures {sig_a.name!r} and {sig_b.name!r} share "
            "input_hash or content_hash (not independent replicates)."
        )
        warnings.warn(msg, UserWarning, stacklevel=2)
        rep_warnings.append("shared_input")
        rep_reasons.append("shared_input")
    if sig_a.control_kind != sig_b.control_kind:
        msg = (
            f"reproducibility_cosine: control kinds differ "
            f"({sig_a.control_kind!r} vs {sig_b.control_kind!r})."
        )
        warnings.warn(msg, UserWarning, stacklevel=2)
        rep_warnings.append("different_control_kinds")
        rep_reasons.append("different_control_kinds")
    if use_raw:
        rep_reasons.append("uncorrected_raw")
    elif sig_a.control_kind == "none" or sig_b.control_kind == "none":
        rep_reasons.append("no_control")

    map_a = {e.mask: e for e in sig_a.entries}
    map_b = {e.mask: e for e in sig_b.entries}
    mask_list = [e.mask for e in sig_a.entries if e.mask in map_b] if masks is None else list(masks)

    out: list[ReproducibilityResult] = []
    for m in mask_list:
        def _untested_r(reason: str) -> ReproducibilityResult:
            return ReproducibilityResult(
                sig_a_name=sig_a.name, sig_b_name=sig_b.name,
                sig_a_content_hash=sig_a.content_hash, sig_b_content_hash=sig_b.content_hash,
                mask=m, status="untested", untested_reason=reason,
                calibration_label="untested", scope_reasons=tuple(rep_reasons), warnings=tuple(rep_warnings),
                use_raw=use_raw, control_kind_a=sig_a.control_kind, control_kind_b=sig_b.control_kind,
                alpha=alpha, cosine=float("nan"), lower_ci=float("nan"), se_atanh=float("nan"), df=float("nan"),
                raw_cosine=float("nan"), antisymmetric_cosine=None, antisymmetric_lower_ci=None,
                antisymmetric_se_atanh=None, antisymmetric_df=None, raw_antisymmetric_cosine=None,
            )

        if m not in map_a or m not in map_b:
            out.append(_untested_r("mask_missing"))
            continue
        ea, eb = map_a[m], map_b[m]
        if ea.status != "tested" or eb.status != "tested":
            out.append(_untested_r("source_untested"))
            continue
        if ea.covariance is None or eb.covariance is None:
            out.append(_untested_r("missing_covariance"))
            continue

        va = ea.raw_vector if use_raw else ea.excess_vector
        vb = eb.raw_vector if use_raw else eb.excess_vector
        raw_cos = _cosine(ea.raw_vector, eb.raw_vector)
        cos_f, lcl_f, se_f, df_f = _cosine_lcl_from_cov(
            va, ea.covariance, ea.df_units,
            vb, eb.covariance, eb.df_units,
            alpha,
        )
        anti_cos = anti_lcl = anti_se = anti_df = raw_anti_cos = None
        if m.is_palindromic and m.order >= 3 and ea.antisymmetric_vector is not None and eb.antisymmetric_vector is not None:
            aa = ea.antisymmetric_raw_vector if (use_raw and ea.antisymmetric_raw_vector is not None) else ea.antisymmetric_vector
            ab = eb.antisymmetric_raw_vector if (use_raw and eb.antisymmetric_raw_vector is not None) else eb.antisymmetric_vector
            if ea.antisymmetric_raw_vector is not None and eb.antisymmetric_raw_vector is not None:
                raw_anti_cos = _cosine(ea.antisymmetric_raw_vector, eb.antisymmetric_raw_vector)
            n_words = ALPHABET_SIZE ** m.order
            rc_perm = build_rc_word_perm(m.order)
            a_mat = 0.5 * (np.eye(n_words, dtype=np.float64) - np.eye(n_words, dtype=np.float64)[rc_perm])
            cov_a_anti = a_mat @ ea.covariance @ a_mat.T
            cov_b_anti = a_mat @ eb.covariance @ a_mat.T
            anti_cos, anti_lcl, anti_se, anti_df = _cosine_lcl_from_cov(
                aa, cov_a_anti, ea.df_units,
                ab, cov_b_anti, eb.df_units,
                alpha,
            )

        if not math.isfinite(cos_f) or not math.isfinite(lcl_f):
            out.append(_untested_r("degenerate_variance_or_norm"))
            continue

        e_reasons = list(rep_reasons)
        for src_r in (ea.scope_reasons, eb.scope_reasons):
            for sr in src_r:
                if sr not in e_reasons:
                    e_reasons.append(sr)
        if use_raw or sig_a.control_kind == "none" or sig_b.control_kind == "none":
            cal_lbl: CalibrationLabel = "no control"
        elif e_reasons:
            cal_lbl = "outside calibrated scope"
        else:
            cal_lbl = "calibrated"

        out.append(
            ReproducibilityResult(
                sig_a_name=sig_a.name, sig_b_name=sig_b.name,
                sig_a_content_hash=sig_a.content_hash, sig_b_content_hash=sig_b.content_hash,
                mask=m, status="tested", untested_reason=None,
                calibration_label=cal_lbl, scope_reasons=tuple(e_reasons), warnings=tuple(rep_warnings),
                use_raw=use_raw, control_kind_a=sig_a.control_kind, control_kind_b=sig_b.control_kind,
                alpha=alpha, cosine=cos_f, lower_ci=lcl_f, se_atanh=se_f, df=df_f,
                raw_cosine=raw_cos,
                antisymmetric_cosine=anti_cos, antisymmetric_lower_ci=anti_lcl,
                antisymmetric_se_atanh=anti_se, antisymmetric_df=anti_df,
                raw_antisymmetric_cosine=raw_anti_cos,
            )
        )
    return out


# ---------------------------------------------------------------------------
# Projection helpers (decoy ranking, Holm, LOO projection)
# ---------------------------------------------------------------------------
def _excess_stat_from_groups(
    w: np.ndarray,
    u_exc: np.ndarray,
    groups: Sequence[_LOOGroup],
) -> tuple[float, float, float]:
    theta_e = float(np.dot(w, u_exc))
    vs: list[float] = []
    dfs: list[float] = []
    for g in groups:
        proj = g.loo @ w
        vs.append(max(0.0, float(np.dot(proj, proj))))
        dfs.append(max(1.0, float(g.df)))
    vt = sum(vs)
    if vt <= 0.0:
        df_v = min(dfs) if dfs else 1.0
    else:
        den = sum((v * v) / d for v, d in zip(vs, dfs))
        df_v = float((vt * vt) / den) if den > 0.0 else (min(dfs) if dfs else 1.0)
    return theta_e, math.sqrt(max(vt, 0.0)), max(1.0, df_v)


def _stat_for_excess_direction(
    w: np.ndarray,
    u_exc: np.ndarray,
    groups: Sequence[_LOOGroup],
    target_norm: float,
    rank_stat: RankStat,
) -> float:
    th = float(np.dot(w, u_exc))
    if rank_stat == "abs_theta":
        return abs(th)
    if rank_stat == "abs_cos":
        return abs(th / target_norm) if target_norm > 0.0 else float("nan")
    _, se, _ = _excess_stat_from_groups(w, u_exc, groups)
    return abs(th / se) if se > 0.0 else float("nan")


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
            "cannot rank (DMK-S32).",
            UserWarning,
            stacklevel=3,
        )
        return DecoyFamilyRank(
            family=family, rank_stat=rank_stat, n_decoys=n_dec, n_decoys_requested=int(n_requested),
            n_ge=0, rank_p=float("nan"), method=method, observed_stat=obs_stat,
            refused_reason=reason, decoy_quality_warning=decoy_quality_warning, decoy_details=decoy_details,
        )
    if n_dec == 0 or not math.isfinite(obs_stat):
        return DecoyFamilyRank(
            family=family, rank_stat=rank_stat, n_decoys=n_dec, n_decoys_requested=int(n_requested),
            n_ge=0, rank_p=float("nan"), method=method, observed_stat=obs_stat,
            decoy_quality_warning=decoy_quality_warning, decoy_details=decoy_details,
        )
    tol = _TIE_ATOL + _TIE_RTOL * max(abs(obs_stat), 1.0)
    n_ge = int(np.count_nonzero(decoy_stats + tol >= obs_stat))
    return DecoyFamilyRank(
        family=family, rank_stat=rank_stat, n_decoys=n_dec, n_decoys_requested=int(n_requested),
        n_ge=n_ge, rank_p=float((1 + n_ge) / (1 + n_dec)), method=method,
        observed_stat=obs_stat,
        decoy_max_stat=float(np.max(decoy_stats)),
        decoy_median_stat=float(np.median(decoy_stats)),
        decoy_quality_warning=decoy_quality_warning,
        decoy_details=decoy_details,
    )


def _holm_adjust(p_vals: Sequence[float]) -> np.ndarray:
    p_adj, _, _ = multiplicity.holm_adjust(np.asarray(p_vals, dtype=np.float64), alpha=0.05)
    return p_adj


def _check_unrelated_decoys(
    signatures: Sequence[FrozenSignature],
    unrelated_decoys: Sequence[FrozenSignature],
    target_hash: str,
) -> tuple[list[str], list[str]]:
    """Warn (do not block) on repeated or shared-input decoys (Spec §3)."""
    warns: list[str] = []
    reasons: list[str] = []
    src_content = {s.content_hash for s in signatures}
    src_input = {s.input_hash for s in signatures}
    seen_content: dict[str, str] = {}
    seen_input: dict[str, str] = {}
    seen_vecs: dict[Mask, list[tuple[str, np.ndarray]]] = {}

    for dsig in unrelated_decoys:
        if dsig.content_hash in src_content or dsig.input_hash in src_input or dsig.input_hash == target_hash:
            msg = (
                f"Unrelated decoy {dsig.name!r} shares content_hash or input_hash with "
                "a source signature or target."
            )
            warnings.warn(msg, UserWarning, stacklevel=3)
            if "shared_input" not in warns:
                warns.append("shared_input")
            if "shared_input" not in reasons:
                reasons.append("shared_input")
        if dsig.content_hash in seen_content or dsig.input_hash in seen_input:
            msg = f"Duplicate unrelated decoy {dsig.name!r} shares hash with another decoy."
            warnings.warn(msg, UserWarning, stacklevel=3)
            if "repeated_decoys" not in warns:
                warns.append("repeated_decoys")
            if "repeated_decoys" not in reasons:
                reasons.append("repeated_decoys")
        seen_content[dsig.content_hash] = dsig.name
        seen_input[dsig.input_hash] = dsig.name
        for de in dsig.entries:
            if de.status != "tested":
                continue
            v = np.asarray(de.excess_vector, dtype=np.float64)
            prev_list = seen_vecs.setdefault(de.mask, [])
            for prev_name, prev_v in prev_list:
                if prev_v.shape == v.shape and np.allclose(prev_v, v, rtol=1e-12, atol=_DUP_VEC_ATOL):
                    msg = (
                        f"Duplicate unrelated decoy vector: {dsig.name!r} matches "
                        f"{prev_name!r} on mask {de.mask.positions}."
                    )
                    warnings.warn(msg, UserWarning, stacklevel=3)
                    if "repeated_decoys" not in warns:
                        warns.append("repeated_decoys")
                    if "repeated_decoys" not in reasons:
                        reasons.append("repeated_decoys")
                    break
            prev_list.append((dsig.name, v))
    return warns, reasons


# ---------------------------------------------------------------------------
# Public API: project_signatures / project_signature
# ---------------------------------------------------------------------------
def project_signatures(
    signatures: Sequence[FrozenSignature],
    target: Corpus,
    *,
    target_kind: SignatureKind,
    masks: Sequence[Mask] | None = None,
    control: ControlSpec | ControlKind | None = "builtin",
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
    n_strand_flips: int = 0,
    seed: int = 0,
    _se_scale: float = 1.0,
    _flip_unit_ids: Sequence[Hashable] | None = None,
    _require_strand_flips: bool = False,
) -> list[ProjectionResult]:
    """Project frozen signature(s) onto ``target`` using the unified control engine."""
    if target_kind not in ("state", "contrast", "strand", "activity"):
        raise ValueError(f"Invalid target_kind: {target_kind!r}")
    if unit_mode not in ("sequence", "block"):
        raise ValueError(f"Invalid unit_mode: {unit_mode!r}")
    if rank_stat not in ("abs_cos", "abs_theta", "abs_t"):
        raise ValueError(f"Invalid rank_stat: {rank_stat!r}")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must be in (0, 1), got {alpha}")
    if min_cell_count < 1:
        raise ValueError(f"min_cell_count must be >= 1, got {min_cell_count}")
    if target_kind in ("strand", "activity") and target.strand_mode != "single":
        raise ValueError(f"target_kind={target_kind!r} requires target.strand_mode == 'single'")

    ctrl = _resolve_control(control, composition_window_bp, n_composition_shuffles)
    unit_ids_supplied = unit_ids is not None

    for sig in signatures:
        sig.verify_integrity()
    for dsig in unrelated_decoys:
        dsig.verify_integrity()

    def _validate_sig_coords(s: FrozenSignature, role: str) -> None:
        if s.alphabet != BASE_CHARS:
            raise ValueError(f"Alphabet mismatch in {role} {s.name!r}: {s.alphabet}")
        if s.axis_order != "msb_c_order":
            raise ValueError(f"Axis-order mismatch in {role} {s.name!r}: {s.axis_order!r}")
        if target_kind in ("strand", "activity"):
            if s.strand_mode != "single":
                raise ValueError(
                    f"{role} {s.name!r} has strand_mode={s.strand_mode!r}; "
                    f"cannot project onto {target_kind} target."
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

    lbl_arr = (
        (target.labels if target_kind in ("contrast", "activity") else None)
        if labels is None
        else np.asarray(labels, dtype=np.int32)
    )
    mask_filter: set[Mask] | None = None if masks is None else set(masks)
    all_masks = sorted(
        {e.mask for s in signatures for e in s.entries if mask_filter is None or e.mask in mask_filter},
        key=lambda mm: mm.positions,
    )
    target_hash = _sha256_inputs(
        target, unit_ids, lbl_arr, all_masks, target_kind, label_x=label_x, label_y=label_y
    )
    ctrl_hash = _sha256_control(ctrl)
    g_commit = _git_commit()
    g_dirty = _git_dirty()
    stored_bs: int | None = int(block_size) if unit_mode == "block" else None

    base_warnings, base_reasons = _check_unrelated_decoys(signatures, unrelated_decoys, target_hash)
    if all_masks:
        n_dup = _find_duplicate_seqs_across_families(target, unit_ids, min_len=min(m.span for m in all_masks))
        if n_dup > 0:
            msg = f"Detected {n_dup} duplicate sequence(s) across distinct units/families in target."
            warnings.warn(msg, UserWarning, stacklevel=2)
            if "duplicate_sequences_across_families" not in base_warnings:
                base_warnings.append("duplicate_sequences_across_families")
    if target_kind in ("strand", "activity"):
        has_skew, skew_frac = _check_strong_local_skew(target)
        if has_skew:
            warnings.warn(
                f"Strong local GC strand skew (|G-C|/(G+C) >= 0.25 with G+C >= 165 in 300-bp windows) "
                f"found in {100.0 * skew_frac:.1f}% of target sequences (Spec §3 known limit).",
                UserWarning,
                stacklevel=2,
            )
            if "strong_local_strand_skew" not in base_warnings:
                base_warnings.append("strong_local_strand_skew")

    sc_content_map: dict[tuple[int, int, bytes], _PreparedSpanCache] = {}
    span_caches: dict[int, _PreparedSpanCache] = {}
    est_cache: dict[Mask, _DatasetMaskEstimate] = {}
    rand_cache: dict[tuple[int, SubspaceKind], np.ndarray] = {}

    raw_results: list[dict[str, Any]] = []
    for sig in signatures:
        sig_shared_input = sig.input_hash == target_hash
        if sig_shared_input:
            warnings.warn(
                f"Signature {sig.name!r} shares input_hash with target corpus.",
                UserWarning,
                stacklevel=2,
            )
        for entry in sig.entries:
            m = entry.mask
            if mask_filter is not None and m not in mask_filter:
                continue
            order = entry.order
            use_anti = target_kind in ("strand", "activity")
            pair_warns = list(base_warnings)
            pair_reasons = list(base_reasons)
            if sig_shared_input:
                if "shared_input" not in pair_warns:
                    pair_warns.append("shared_input")
                if "shared_input" not in pair_reasons:
                    pair_reasons.append("shared_input")

            def _untested(reason: str, est_opt: _DatasetMaskEstimate | None = None) -> dict[str, Any]:
                return {
                    "signature_name": sig.name,
                    "signature_kind": sig.kind,
                    "target_kind": target_kind,
                    "mask": m,
                    "status": "untested",
                    "untested_reason": reason,
                    "calibration_label": "untested",
                    "scope_reasons": tuple(pair_reasons),
                    "warnings": tuple(pair_warns),
                    "used_antisymmetric": use_anti,
                    "paired_units": False if est_opt is None else est_opt.paired_units,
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
                    "raw_norm": float("nan"),
                    "control_norm": float("nan"),
                    "n_units": 0 if est_opt is None else est_opt.n_units,
                    "n_units_x": 0 if est_opt is None else est_opt.n_units_x,
                    "n_units_y": 0 if est_opt is None else est_opt.n_units_y,
                    "effective_n_units": 0.0 if est_opt is None else est_opt.effective_n_units,
                    "effective_n_units_x": 0.0 if est_opt is None else est_opt.effective_n_units_x,
                    "effective_n_units_y": 0.0 if est_opt is None else est_opt.effective_n_units_y,
                    "max_unit_share": 1.0 if est_opt is None else est_opt.max_unit_share,
                    "max_unit_share_x": 1.0 if est_opt is None else est_opt.max_unit_share_x,
                    "max_unit_share_y": 1.0 if est_opt is None else est_opt.max_unit_share_y,
                    "min_observed_cell": 0 if est_opt is None else est_opt.min_observed_cell,
                    "omnibus_stat": float("nan"),
                    "omnibus_p": float("nan"),
                    "raw_omnibus_stat": float("nan"),
                    "raw_omnibus_p": float("nan"),
                    "composition_match": None if est_opt is None else est_opt.composition_match,
                    "short_sequence_used_whole": False if est_opt is None else est_opt.short_sequence_used_whole,
                    "n_short_sequences": 0 if est_opt is None else est_opt.n_short_sequences,
                    "strand_flip_check": None,
                    "decoy_ranks": {},
                    "signature_content_hash": sig.content_hash,
                    "signature_input_hash": sig.input_hash,
                }

            if use_anti and not m.is_palindromic:
                raw_results.append(_untested("asymmetric_gap_not_supported_in_strand_mode"))
                continue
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
                    msg = (
                        f"Signature {sig.name!r} mask {m.positions} has negligible or "
                        "unreproducible antisymmetric part (continuing, labelled outside calibrated scope)."
                    )
                    warnings.warn(msg, UserWarning, stacklevel=2)
                    pair_warns.append("low_antisym_share_or_repro")
                    pair_reasons.append("low_antisym_share_or_repro")
                if entry.antisymmetric_vector is None:
                    raw_results.append(_untested("zero_antisymmetric_norm"))
                    continue
                w, w_norm = _normalize(entry.antisymmetric_vector)
                if w_norm <= 0.0:
                    raw_results.append(_untested("zero_antisymmetric_norm"))
                    continue
            else:
                w, w_norm = _normalize(entry.excess_vector)
                if w_norm <= 0.0:
                    raw_results.append(_untested("zero_source_norm"))
                    continue

            if m.span not in span_caches:
                span_caches[m.span] = _get_or_prepare_span_cache(
                    sc_content_map,
                    target,
                    kind=target_kind,
                    ctrl=ctrl,
                    unit_ids=unit_ids,
                    unit_mode=unit_mode,
                    block_size=block_size,
                    max_blocks=max_blocks,
                    labels=lbl_arr,
                    label_x=label_x,
                    label_y=label_y,
                    min_span=m.span,
                    seed=seed,
                    warn_comp=True,
                )
            sc = span_caches[m.span]
            if m not in est_cache:
                est_cache[m] = _estimate_dataset_mask(
                    sc,
                    m,
                    kind=target_kind,
                    ctrl=ctrl,
                    min_cell_count=min_cell_count,
                    compute_cov=False,
                    compute_omnibus=True,
                    n_omnibus_boot=n_omnibus_boot,
                    omnibus_subspace=(
                        "antisymmetric"
                        if use_anti
                        else ("symmetric" if (target.strand_mode == "both" and m.is_palindromic) else "full")
                    ),
                    seed=seed,
                    mask_tag=_derive_seed(300, *m.positions),
                )
            est = est_cache[m]
            if est.composition_match.far_off and "control_composition_far_off" not in pair_warns:
                pair_warns.append("control_composition_far_off")
            if est.status != "tested":
                raw_results.append(_untested(est.untested_reason or "untested", est))
                continue

            # Warn, do not block on soft unit-balance thresholds.
            if est.max_unit_share > max_unit_share:
                pair_warns.append("dominant_unit")
                pair_reasons.append("dominant_unit")
                warnings.warn(
                    f"Dominant unit share {est.max_unit_share:.3f} > {max_unit_share:.3f} on mask {m.positions}.",
                    UserWarning,
                    stacklevel=2,
                )
            if est.n_units < min_units or est.effective_n_units < min_effective_units:
                pair_warns.append("insufficient_effective_units")
                pair_reasons.append("insufficient_effective_units")
                warnings.warn(
                    f"Low unit count n={est.n_units}, n_eff={est.effective_n_units:.1f} on mask {m.positions}.",
                    UserWarning,
                    stacklevel=2,
                )

            theta_raw = float(np.dot(w, est.u_raw))
            theta_comp = float(np.dot(w, est.u_ctrl))
            theta_exc, se_raw_val, df_val = _excess_stat_from_groups(w, est.u_excess, est.groups)
            se = float(se_raw_val) * float(_se_scale)
            u_exc_sub = _antisymmetric_part(est.u_excess, order) if use_anti else est.u_excess
            t_norm = float(np.linalg.norm(u_exc_sub))
            se_floor = 1e-12 * max(1.0, abs(theta_exc), abs(theta_raw), float(np.max(np.abs(est.u_excess))))
            if (not math.isfinite(se)) or se <= se_floor:
                raw_results.append(_untested("zero_unit_variance", est))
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
            flip_res: StrandFlipCheck | None = None
            if int(n_strand_flips) > 0 and target_kind in ("strand", "activity"):
                flip_res = _run_strand_flip_check(
                    est,
                    w=w,
                    se_ref=se_raw_val,
                    df_ref=df_val,
                    subspace=eff_subspace,
                    alpha=alpha,
                    n_flips=int(n_strand_flips),
                    seed=seed,
                    se_scale=_se_scale,
                    flip_unit_ids=_flip_unit_ids,
                    orig_unit_labels_x=sc.tgt_bundle.raw_unit_labels_x,
                    orig_unit_labels_y=sc.tgt_bundle.raw_unit_labels_y,
                    corpus_labels=lbl_arr,
                    label_x=label_x,
                    label_y=label_y,
                )

            cal_label, scope_reasons = _evaluate_scope(
                status="tested",
                kind=target_kind,
                order=order,
                control_kind=ctrl.kind,
                unit_ids_supplied=unit_ids_supplied,
                n_units=est.n_units,
                n_units_x=est.n_units_x,
                n_units_y=est.n_units_y,
                effective_n_units=est.effective_n_units,
                effective_n_units_x=est.effective_n_units_x,
                effective_n_units_y=est.effective_n_units_y,
                max_unit_share=est.max_unit_share,
                max_unit_share_x=est.max_unit_share_x,
                max_unit_share_y=est.max_unit_share_y,
                paired_units=est.paired_units,
                strand_flip_check=flip_res,
                extra_reasons=pair_reasons,
                control_window_bp=ctrl.window_bp,
                n_composition_shuffles=ctrl.n_shuffles,
                min_observed_cell=est.min_observed_cell,
                require_strand_flips=_require_strand_flips,
                n_strand_flips_run=int(n_strand_flips),
            )

            obs_rstat = (
                abs(align)
                if rank_stat == "abs_cos"
                else (abs(theta_exc) if rank_stat == "abs_theta" else abs(t_stat))
            )
            decoy_ranks: dict[str, DecoyFamilyRank] = {}

            # 1) permuted_source (excess decoys, DMK-S39)
            ps_stats: list[float] = []
            if entry.permuted_source_decoys is not None and entry.permuted_source_decoys.shape[0] > 0:
                for row in entry.permuted_source_decoys:
                    dv = _antisymmetric_part(row, order) if use_anti else row
                    du, dn = _normalize(dv)
                    if dn > 0.0:
                        sv = _stat_for_excess_direction(du, est.u_excess, est.groups, t_norm, rank_stat)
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

            # 2) unrelated_assays (excess vectors, quality-checked)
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
                dv_raw = de.antisymmetric_vector if use_anti else de.excess_vector
                if dv_raw is None:
                    continue
                du, dn = _normalize(dv_raw)
                if dn > 0.0:
                    sv = _stat_for_excess_direction(du, est.u_excess, est.groups, t_norm, rank_stat)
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

            # 3) random_directions (reference only)
            rkey = (order, eff_subspace)
            if rkey not in rand_cache:
                sub_code = {"full": 0, "antisymmetric": 1, "symmetric": 2}[eff_subspace]
                rand_cache[rkey] = _draw_random_unit_directions(
                    order, False, n_random_decoys, _derive_seed(seed, 5, order * 10 + sub_code), subspace=eff_subspace
                )
            rand_vecs = rand_cache[rkey]
            rd_stats = np.array(
                [_stat_for_excess_direction(rv, est.u_excess, est.groups, t_norm, rank_stat) for rv in rand_vecs],
                dtype=np.float64,
            )
            rd_stats = rd_stats[np.isfinite(rd_stats)]
            decoy_ranks["random_directions"] = _rank_against_family(
                obs_rstat, rd_stats, family="random_directions", rank_stat=rank_stat,
                n_requested=int(n_random_decoys), method="isotropic_subspace",
            )

            raw_results.append(
                {
                    "signature_name": sig.name,
                    "signature_kind": sig.kind,
                    "target_kind": target_kind,
                    "mask": m,
                    "status": "tested",
                    "untested_reason": None,
                    "calibration_label": cal_label,
                    "scope_reasons": scope_reasons,
                    "warnings": tuple(pair_warns),
                    "used_antisymmetric": use_anti,
                    "paired_units": est.paired_units,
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
                    "raw_norm": float(np.linalg.norm(_antisymmetric_part(est.u_raw, order) if use_anti else est.u_raw)),
                    "control_norm": float(np.linalg.norm(_antisymmetric_part(est.u_ctrl, order) if use_anti else est.u_ctrl)),
                    "n_units": est.n_units,
                    "n_units_x": est.n_units_x,
                    "n_units_y": est.n_units_y,
                    "effective_n_units": est.effective_n_units,
                    "effective_n_units_x": est.effective_n_units_x,
                    "effective_n_units_y": est.effective_n_units_y,
                    "max_unit_share": est.max_unit_share,
                    "max_unit_share_x": est.max_unit_share_x,
                    "max_unit_share_y": est.max_unit_share_y,
                    "min_observed_cell": est.min_observed_cell,
                    "omnibus_stat": est.omnibus_stat,
                    "omnibus_p": est.omnibus_p,
                    "raw_omnibus_stat": est.raw_omnibus_stat,
                    "raw_omnibus_p": est.raw_omnibus_p,
                    "composition_match": est.composition_match,
                    "short_sequence_used_whole": est.short_sequence_used_whole,
                    "n_short_sequences": est.n_short_sequences,
                    "strand_flip_check": flip_res,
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
                calibration_label=r["calibration_label"],
                scope_reasons=r["scope_reasons"],
                warnings=r["warnings"],
                used_antisymmetric=r["used_antisymmetric"],
                paired_units=r["paired_units"],
                control_kind=ctrl.kind,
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
                min_observed_cell=r["min_observed_cell"],
                omnibus_stat=r["omnibus_stat"],
                omnibus_p=r["omnibus_p"],
                omnibus_p_adj=float(omni_adj_map.get(k, float("nan"))),
                raw_omnibus_stat=r["raw_omnibus_stat"],
                raw_omnibus_p=r["raw_omnibus_p"],
                composition_match=r["composition_match"],
                short_sequence_used_whole=r["short_sequence_used_whole"],
                n_short_sequences=r["n_short_sequences"],
                strand_flip_check=r["strand_flip_check"],
                decoy_ranks=r["decoy_ranks"],
                family_size=family_size,
                signature_content_hash=r["signature_content_hash"],
                signature_input_hash=r["signature_input_hash"],
                target_input_hash=target_hash,
                control_input_hash=ctrl_hash,
                seed=int(seed),
                composition_window_bp=int(ctrl.window_bp),
                n_composition_shuffles=int(ctrl.n_shuffles),
                unit_mode=unit_mode,
                block_size=stored_bs,
                min_cell_count=int(min_cell_count),
                git_commit=g_commit,
                git_dirty=g_dirty,
                alpha=alpha,
                rank_stat=rank_stat,
                raw_norm=r["raw_norm"],
                control_norm=r["control_norm"],
                n_units_x=r["n_units_x"],
                n_units_y=r["n_units_y"],
                effective_n_units_x=r["effective_n_units_x"],
                effective_n_units_y=r["effective_n_units_y"],
                max_unit_share_x=r["max_unit_share_x"],
                max_unit_share_y=r["max_unit_share_y"],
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


# ---------------------------------------------------------------------------
# Calibrated detectors: detect_strand & detect_activity (Spec §3)
# ---------------------------------------------------------------------------
def _run_detector(
    detector_kind: Literal["strand", "activity"],
    corpus: Corpus,
    masks: Sequence[Mask],
    *,
    signature: FrozenSignature | None = None,
    unit_ids: Sequence[Hashable] | None = None,
    unit_mode: Literal["sequence", "block"] = "sequence",
    block_size: int = 50_000,
    max_blocks: int = 256,
    labels: np.ndarray | Sequence[int] | None = None,
    label_x: int = 1,
    label_y: int = 0,
    control: ControlSpec | ControlKind | None = "builtin",
    composition_window_bp: int = DEFAULT_COMPOSITION_WINDOW_BP,
    n_composition_shuffles: int = DEFAULT_N_COMPOSITION_SHUFFLES,
    min_cell_count: int = DEFAULT_MIN_CELL_COUNT,
    n_omnibus_boot: int = 999,
    n_strand_flips: int = DEFAULT_N_STRAND_FLIPS,
    unrelated_decoys: Sequence[FrozenSignature] = (),
    n_random_decoys: int = 1_000,
    alpha: float = 0.05,
    seed: int = 0,
    _se_scale: float = 1.0,
    _flip_unit_ids: Sequence[Hashable] | None = None,
) -> list[DetectorResult]:
    if corpus.strand_mode != "single":
        raise ValueError(f"detect_{detector_kind} requires corpus.strand_mode == 'single'")
    if len(masks) == 0:
        raise ValueError("masks must be non-empty")
    ctrl = _resolve_control(control, composition_window_bp, n_composition_shuffles)
    unit_ids_supplied = unit_ids is not None
    lbl_arr = (
        (corpus.labels if detector_kind == "activity" else None)
        if labels is None
        else np.asarray(labels, dtype=np.int32)
    )
    mask_list = tuple(masks)
    target_hash = _sha256_inputs(
        corpus, unit_ids, lbl_arr, mask_list, detector_kind, label_x=label_x, label_y=label_y
    )
    ctrl_hash = _sha256_control(ctrl)
    g_commit = _git_commit()
    g_dirty = _git_dirty()

    if signature is not None:
        # Delegate frozen-signature mode to project_signatures (filtered to requested masks).
        sig_subset = signature
        proj_res = project_signatures(
            [sig_subset],
            corpus,
            target_kind=detector_kind,
            masks=mask_list,
            control=ctrl,
            unit_ids=unit_ids,
            unit_mode=unit_mode,
            block_size=block_size,
            max_blocks=max_blocks,
            labels=lbl_arr,
            label_x=label_x,
            label_y=label_y,
            unrelated_decoys=unrelated_decoys,
            n_random_decoys=n_random_decoys,
            composition_window_bp=ctrl.window_bp,
            n_composition_shuffles=ctrl.n_shuffles,
            alpha=alpha,
            min_cell_count=min_cell_count,
            n_omnibus_boot=n_omnibus_boot,
            n_strand_flips=n_strand_flips,
            seed=seed,
            _se_scale=_se_scale,
            _flip_unit_ids=_flip_unit_ids,
            _require_strand_flips=True,
        )
        by_mask = {r.mask: r for r in proj_res}
        out_sig: list[DetectorResult] = []
        for m in mask_list:
            if m not in by_mask:
                out_sig.append(
                    DetectorResult(
                        detector_kind=detector_kind, mode="signature", signature_name=signature.name,
                        mask=m, status="untested", untested_reason="mask_missing",
                        calibration_label="untested", scope_reasons=(), warnings=(),
                        control_kind=ctrl.kind, paired_units=False,
                        raw_norm=float("nan"), control_norm=float("nan"), excess_norm=float("nan"),
                        stat=float("nan"), raw_stat=float("nan"), control_stat=float("nan"),
                        se=float("nan"), ci_low=float("nan"), ci_high=float("nan"), df=float("nan"),
                        p_value=float("nan"), p_adj=float("nan"), rejected=False,
                        alignment_cos=float("nan"), direction="untested",
                        n_units=0, n_units_x=0, n_units_y=0,
                        effective_n_units=0.0, effective_n_units_x=0.0, effective_n_units_y=0.0,
                        max_unit_share=1.0, max_unit_share_x=1.0, max_unit_share_y=1.0,
                        min_observed_cell=0, composition_match=None,
                        short_sequence_used_whole=False, n_short_sequences=0,
                        strand_flip_check=None, decoy_ranks={}, family_size=0,
                        target_input_hash=target_hash, control_input_hash=ctrl_hash,
                        signature_content_hash=signature.content_hash, seed=int(seed),
                        composition_window_bp=int(ctrl.window_bp), n_composition_shuffles=int(ctrl.n_shuffles),
                        min_cell_count=int(min_cell_count), git_commit=g_commit, git_dirty=g_dirty, alpha=alpha,
                    )
                )
                continue
            r = by_mask[m]
            rej = bool(r.status == "tested" and math.isfinite(r.p_adj) and r.p_adj <= alpha)
            out_sig.append(
                DetectorResult(
                    detector_kind=detector_kind, mode="signature", signature_name=r.signature_name,
                    mask=r.mask, status=r.status, untested_reason=r.untested_reason,
                    calibration_label=r.calibration_label, scope_reasons=r.scope_reasons, warnings=r.warnings,
                    control_kind=r.control_kind, paired_units=r.paired_units,
                    raw_norm=r.raw_norm, control_norm=r.control_norm, excess_norm=r.target_norm,
                    stat=r.theta_excess, raw_stat=r.theta_raw, control_stat=r.theta_composition,
                    se=r.se_theta, ci_low=r.ci_low, ci_high=r.ci_high, df=r.df,
                    p_value=r.p_value, p_adj=r.p_adj, rejected=rej,
                    alignment_cos=r.alignment_cos, direction=r.direction,
                    n_units=r.n_units, n_units_x=r.n_units_x, n_units_y=r.n_units_y,
                    effective_n_units=r.effective_n_units, effective_n_units_x=r.effective_n_units_x, effective_n_units_y=r.effective_n_units_y,
                    max_unit_share=r.max_unit_share, max_unit_share_x=r.max_unit_share_x, max_unit_share_y=r.max_unit_share_y,
                    min_observed_cell=r.min_observed_cell, composition_match=r.composition_match,
                    short_sequence_used_whole=r.short_sequence_used_whole, n_short_sequences=r.n_short_sequences,
                    strand_flip_check=r.strand_flip_check, decoy_ranks=r.decoy_ranks, family_size=r.family_size,
                    target_input_hash=r.target_input_hash, control_input_hash=r.control_input_hash,
                    signature_content_hash=r.signature_content_hash, seed=r.seed,
                    composition_window_bp=r.composition_window_bp, n_composition_shuffles=r.n_composition_shuffles,
                    min_cell_count=r.min_cell_count, git_commit=r.git_commit, git_dirty=r.git_dirty, alpha=alpha,
                )
            )
        return out_sig

    # Omnibus mode: test H_0: u_excess = 0 per mask with Holm across masks.
    base_warns: list[str] = []
    n_dup = _find_duplicate_seqs_across_families(corpus, unit_ids, min_len=min(m.span for m in mask_list))
    if n_dup > 0:
        msg = f"Detected {n_dup} duplicate sequence(s) across distinct units/families."
        warnings.warn(msg, UserWarning, stacklevel=2)
        base_warns.append("duplicate_sequences_across_families")
    has_skew, skew_frac = _check_strong_local_skew(corpus)
    if has_skew:
        warnings.warn(
            f"Strong local GC strand skew (|G-C|/(G+C) >= 0.25 with G+C >= 165 in 300-bp windows) "
            f"found in {100.0 * skew_frac:.1f}% of sequences (Spec §3 known limit).",
            UserWarning,
            stacklevel=2,
        )
        base_warns.append("strong_local_strand_skew")

    sc_content_map: dict[tuple[int, int, bytes], _PreparedSpanCache] = {}
    span_caches: dict[int, _PreparedSpanCache] = {}
    est_rows: list[tuple[Mask, _DatasetMaskEstimate, StrandFlipCheck | None, CalibrationLabel, tuple[str, ...], tuple[str, ...]]] = []
    for m in mask_list:
        if m.span not in span_caches:
            span_caches[m.span] = _get_or_prepare_span_cache(
                sc_content_map,
                corpus, kind=detector_kind, ctrl=ctrl, unit_ids=unit_ids,
                unit_mode=unit_mode, block_size=block_size, max_blocks=max_blocks,
                labels=lbl_arr, label_x=label_x, label_y=label_y,
                min_span=m.span, seed=seed, warn_comp=True,
            )
        sc = span_caches[m.span]
        eff_sub: SubspaceKind = "antisymmetric" if m.is_palindromic else "full"
        est = _estimate_dataset_mask(
            sc, m, kind=detector_kind, ctrl=ctrl, min_cell_count=min_cell_count,
            compute_cov=False, compute_omnibus=True, n_omnibus_boot=n_omnibus_boot,
            omnibus_subspace=eff_sub, seed=seed, mask_tag=_derive_seed(300, *m.positions),
        )
        m_warns = list(base_warns)
        if est.composition_match.far_off and "control_composition_far_off" not in m_warns:
            m_warns.append("control_composition_far_off")
        flip_res: StrandFlipCheck | None = None
        if est.status == "tested" and int(n_strand_flips) > 0:
            flip_res = _run_strand_flip_check(
                est, w=None, subspace=eff_sub, alpha=alpha, n_flips=int(n_strand_flips),
                seed=seed, se_scale=_se_scale, flip_unit_ids=_flip_unit_ids,
                orig_unit_labels_x=sc.tgt_bundle.raw_unit_labels_x,
                orig_unit_labels_y=sc.tgt_bundle.raw_unit_labels_y,
                corpus_labels=lbl_arr, label_x=label_x, label_y=label_y,
            )
        cal_lbl, s_reasons = _evaluate_scope(
            status=est.status, kind=detector_kind, order=m.order, control_kind=ctrl.kind,
            unit_ids_supplied=unit_ids_supplied,
            n_units=est.n_units, n_units_x=est.n_units_x, n_units_y=est.n_units_y,
            effective_n_units=est.effective_n_units,
            effective_n_units_x=est.effective_n_units_x,
            effective_n_units_y=est.effective_n_units_y,
            max_unit_share=est.max_unit_share,
            max_unit_share_x=est.max_unit_share_x,
            max_unit_share_y=est.max_unit_share_y,
            paired_units=est.paired_units,
            strand_flip_check=flip_res,
            control_window_bp=ctrl.window_bp,
            n_composition_shuffles=ctrl.n_shuffles,
            min_observed_cell=est.min_observed_cell,
            n_omnibus_boot=int(n_omnibus_boot),
            require_strand_flips=True,
            n_strand_flips_run=int(n_strand_flips),
        )
        est_rows.append((m, est, flip_res, cal_lbl, s_reasons, tuple(m_warns)))

    p_raw = [est.omnibus_p if est.status == "tested" else float("nan") for _, est, *_ in est_rows]
    p_adj = _holm_adjust(p_raw)
    fam = int(sum(1 for p in p_raw if math.isfinite(p)))
    out: list[DetectorResult] = []
    for i, (m, est, flip_res, cal_lbl, s_reasons, m_warns) in enumerate(est_rows):
        rn = float(np.linalg.norm(est.u_raw)) if est.status == "tested" else float("nan")
        cn = float(np.linalg.norm(est.u_ctrl)) if est.status == "tested" else float("nan")
        en = float(np.linalg.norm(est.u_excess)) if est.status == "tested" else float("nan")
        pa = float(p_adj[i])
        out.append(
            DetectorResult(
                detector_kind=detector_kind, mode="omnibus", signature_name=None,
                mask=m, status=est.status, untested_reason=est.untested_reason,
                calibration_label=cal_lbl, scope_reasons=s_reasons, warnings=m_warns,
                control_kind=ctrl.kind, paired_units=est.paired_units,
                raw_norm=rn, control_norm=cn, excess_norm=en,
                stat=est.omnibus_stat, raw_stat=est.raw_omnibus_stat, control_stat=float("nan"),
                se=float("nan"), ci_low=float("nan"), ci_high=float("nan"), df=est.df_units,
                p_value=est.omnibus_p, p_adj=pa,
                rejected=bool(est.status == "tested" and math.isfinite(pa) and pa <= alpha),
                alignment_cos=float("nan"),
                direction="untested" if est.status != "tested" else ("zero" if en <= 0.0 else "aligned"),
                n_units=est.n_units, n_units_x=est.n_units_x, n_units_y=est.n_units_y,
                effective_n_units=est.effective_n_units,
                effective_n_units_x=est.effective_n_units_x,
                effective_n_units_y=est.effective_n_units_y,
                max_unit_share=est.max_unit_share,
                max_unit_share_x=est.max_unit_share_x,
                max_unit_share_y=est.max_unit_share_y,
                min_observed_cell=est.min_observed_cell,
                composition_match=est.composition_match,
                short_sequence_used_whole=est.short_sequence_used_whole,
                n_short_sequences=est.n_short_sequences,
                strand_flip_check=flip_res,
                decoy_ranks={}, family_size=fam,
                target_input_hash=target_hash, control_input_hash=ctrl_hash,
                signature_content_hash=None, seed=int(seed),
                composition_window_bp=int(ctrl.window_bp), n_composition_shuffles=int(ctrl.n_shuffles),
                min_cell_count=int(min_cell_count), git_commit=g_commit, git_dirty=g_dirty, alpha=alpha,
            )
        )
    return out


def detect_strand(
    corpus: Corpus,
    masks: Sequence[Mask],
    *,
    signature: FrozenSignature | None = None,
    unit_ids: Sequence[Hashable] | None = None,
    unit_mode: Literal["sequence", "block"] = "sequence",
    block_size: int = 50_000,
    max_blocks: int = 256,
    control: ControlSpec | ControlKind | None = "builtin",
    composition_window_bp: int = DEFAULT_COMPOSITION_WINDOW_BP,
    n_composition_shuffles: int = DEFAULT_N_COMPOSITION_SHUFFLES,
    min_cell_count: int = DEFAULT_MIN_CELL_COUNT,
    n_omnibus_boot: int = 999,
    n_strand_flips: int = DEFAULT_N_STRAND_FLIPS,
    unrelated_decoys: Sequence[FrozenSignature] = (),
    n_random_decoys: int = 1_000,
    alpha: float = 0.05,
    seed: int = 0,
    _se_scale: float = 1.0,
    _flip_unit_ids: Sequence[Hashable] | None = None,
) -> list[DetectorResult]:
    """Calibrated strand detector (``sense - rc``), omnibus or frozen-signature mode.

    In omnibus mode the strand-flip self-check detects only mislabelled families;
    neither form (omnibus nor frozen-signature) detects unlabelled copies or
    composition bias.
    """
    return _run_detector(
        "strand", corpus, masks, signature=signature, unit_ids=unit_ids,
        unit_mode=unit_mode, block_size=block_size, max_blocks=max_blocks,
        control=control, composition_window_bp=composition_window_bp,
        n_composition_shuffles=n_composition_shuffles, min_cell_count=min_cell_count,
        n_omnibus_boot=n_omnibus_boot, n_strand_flips=n_strand_flips,
        unrelated_decoys=unrelated_decoys, n_random_decoys=n_random_decoys,
        alpha=alpha, seed=seed, _se_scale=_se_scale, _flip_unit_ids=_flip_unit_ids,
    )


def detect_activity(
    corpus: Corpus,
    masks: Sequence[Mask],
    *,
    labels: np.ndarray | Sequence[int] | None = None,
    label_x: int = 1,
    label_y: int = 0,
    signature: FrozenSignature | None = None,
    unit_ids: Sequence[Hashable] | None = None,
    unit_mode: Literal["sequence", "block"] = "sequence",
    block_size: int = 50_000,
    max_blocks: int = 256,
    control: ControlSpec | ControlKind | None = "builtin",
    composition_window_bp: int = DEFAULT_COMPOSITION_WINDOW_BP,
    n_composition_shuffles: int = DEFAULT_N_COMPOSITION_SHUFFLES,
    min_cell_count: int = DEFAULT_MIN_CELL_COUNT,
    n_omnibus_boot: int = 999,
    n_strand_flips: int = DEFAULT_N_STRAND_FLIPS,
    unrelated_decoys: Sequence[FrozenSignature] = (),
    n_random_decoys: int = 1_000,
    alpha: float = 0.05,
    seed: int = 0,
    _se_scale: float = 1.0,
    _flip_unit_ids: Sequence[Hashable] | None = None,
) -> list[DetectorResult]:
    """Calibrated activity detector: ``(sense - rc)_X - (sense - rc)_Y`` (Spec §3).

    In omnibus mode the strand-flip self-check detects only mislabelled families;
    neither form (omnibus nor frozen-signature) detects unlabelled copies or
    composition bias.
    """
    return _run_detector(
        "activity", corpus, masks, signature=signature, unit_ids=unit_ids,
        unit_mode=unit_mode, block_size=block_size, max_blocks=max_blocks,
        labels=labels, label_x=label_x, label_y=label_y,
        control=control, composition_window_bp=composition_window_bp,
        n_composition_shuffles=n_composition_shuffles, min_cell_count=min_cell_count,
        n_omnibus_boot=n_omnibus_boot, n_strand_flips=n_strand_flips,
        unrelated_decoys=unrelated_decoys, n_random_decoys=n_random_decoys,
        alpha=alpha, seed=seed, _se_scale=_se_scale, _flip_unit_ids=_flip_unit_ids,
    )


# ---------------------------------------------------------------------------
# Batch table: many signatures x many datasets (Holm + BH)
# ---------------------------------------------------------------------------
def batch_project(
    signatures: Sequence[FrozenSignature],
    targets: Sequence[TargetSpec],
    *,
    mode: BatchMode = "confirm",
    alpha: float = 0.05,
    min_cell_count: int = DEFAULT_MIN_CELL_COUNT,
    composition_window_bp: int = DEFAULT_COMPOSITION_WINDOW_BP,
    n_composition_shuffles: int = DEFAULT_N_COMPOSITION_SHUFFLES,
    n_random_decoys: int = 200,
    n_omnibus_boot: int = 499,
    n_strand_flips: int = 0,
    seed: int = 0,
) -> BatchProjectionTable:
    """Project many signatures onto many datasets in one call (Holm for confirm, BH for explore)."""
    if mode not in ("explore", "confirm"):
        raise ValueError(f"Invalid batch mode: {mode!r}; expected 'explore' or 'confirm'")
    raw_rows: list[dict[str, Any]] = []
    for t_idx, ts in enumerate(targets):
        res_list = project_signatures(
            signatures,
            ts.corpus,
            target_kind=ts.target_kind,
            control=ts.control,
            unit_ids=ts.unit_ids,
            unit_mode=ts.unit_mode,
            block_size=ts.block_size,
            labels=ts.labels,
            label_x=ts.label_x,
            label_y=ts.label_y,
            unrelated_decoys=ts.unrelated_decoys,
            n_random_decoys=n_random_decoys,
            composition_window_bp=composition_window_bp,
            n_composition_shuffles=n_composition_shuffles,
            alpha=alpha,
            min_cell_count=min_cell_count,
            n_omnibus_boot=n_omnibus_boot,
            n_strand_flips=n_strand_flips,
            seed=_derive_seed(seed, 50, t_idx),
        )
        for r in res_list:
            d = r.to_dict()
            d["target_name"] = ts.name
            raw_rows.append(d)

    p_vals = np.array(
        [float("nan") if r["p_value"] is None else float(r["p_value"]) for r in raw_rows],
        dtype=np.float64,
    )
    p_holm, rej_holm, _ = multiplicity.holm_adjust(p_vals, alpha=alpha)
    p_bh, rej_bh, _ = multiplicity.bh_adjust(p_vals, alpha=alpha)
    fam = int(np.count_nonzero(np.isfinite(p_vals)))

    final_rows: list[dict[str, Any]] = []
    for i, r in enumerate(raw_rows):
        ph = float(p_holm[i])
        pb = float(p_bh[i])
        r["batch_family_size"] = fam
        r["p_adj_holm"] = ph if math.isfinite(ph) else None
        r["p_adj_bh"] = pb if math.isfinite(pb) else None
        r["p_adj"] = (pb if mode == "explore" else ph)
        if not math.isfinite(r["p_adj"]):
            r["p_adj"] = None
        r["rejected_holm"] = bool(rej_holm[i])
        r["rejected_bh"] = bool(rej_bh[i])
        r["rejected"] = bool(rej_bh[i]) if mode == "explore" else bool(rej_holm[i])
        if mode == "explore":
            r["caution"] = EXPLORATION_CAUTION
        final_rows.append(r)

    return BatchProjectionTable(
        mode=mode,
        alpha=float(alpha),
        family_size=fam,
        rows=tuple(final_rows),
        caution=EXPLORATION_CAUTION if mode == "explore" else None,
    )


def format_signature_top_words(entry: SignatureMaskEntry, top_k: int = 8) -> list[tuple[str, float]]:
    """Return top-``k`` words by absolute **excess** value for descriptive inspection."""
    if entry.status != "tested":
        return []
    idx = np.argsort(-np.abs(entry.excess_vector))[:top_k]
    return [(format_sparse_word(entry.mask, int(c)), float(entry.excess_vector[c])) for c in idx.tolist()]


__all__ = [
    "DEFAULT_CALIBRATED_MAX_UNIT_SHARE",
    "DEFAULT_CALIBRATED_MIN_EFFECTIVE_UNITS",
    "DEFAULT_CALIBRATED_MIN_UNITS",
    "DEFAULT_COMPOSITION_WINDOW_BP",
    "DEFAULT_CONTROL_BASE_MAX_DIFF",
    "DEFAULT_CONTROL_DINUC_L1_DIFF",
    "DEFAULT_CONTROL_DINUC_MAX_DIFF",
    "DEFAULT_MAX_UNIT_SHARE",
    "DEFAULT_MIN_ANTISYM_REPRO",
    "DEFAULT_MIN_ANTISYM_SHARE",
    "DEFAULT_MIN_CELL_COUNT",
    "DEFAULT_MIN_EFFECTIVE_UNITS",
    "DEFAULT_MIN_UNITS",
    "DEFAULT_N_COMPOSITION_SHUFFLES",
    "DEFAULT_N_STRAND_FLIPS",
    "DEFAULT_STRAND_FLIP_THRESHOLD",
    "EXPLORATION_CAUTION",
    "SIGNATURE_SCHEMA_VERSION",
    "BatchMode",
    "BatchProjectionTable",
    "CalibrationLabel",
    "CompositionMatch",
    "ControlKind",
    "ControlSpec",
    "DecoyFamilyRank",
    "DecoyMethod",
    "DetectorResult",
    "FrozenSignature",
    "ProjectionResult",
    "RankStat",
    "ReproducibilityResult",
    "SignatureKind",
    "SignatureMaskEntry",
    "StrandFlipCheck",
    "TargetSpec",
    "TransferDirection",
    "batch_project",
    "build_signature",
    "detect_activity",
    "detect_strand",
    "format_signature_top_words",
    "load_signature",
    "project_signature",
    "project_signatures",
    "reproducibility_cosine",
    "save_signature",
]
