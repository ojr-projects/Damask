"""Frozen Phase-0 data contracts for Damask.

All Phase 1–3 modules build against these immutable dataclasses and encoding
conventions. Any breaking change here requires updating docs/IMPLEMENTATION_PLAN.md
and logging a fresh-context review in docs/REVIEW_LOG.md.

Bit-order convention (MSB-first, C-order NumPy compatible):
    When shifting a base b in {0, 1, 2, 3} into a sliding register via
        w_bits = (w_bits << 2) | b,
    at window end t + span - 1 the base x[t + s_j] occupies bits
        2 * (span - 1 - s_j) .. 2 * (span - 1 - s_j) + 1.
    Therefore ``_pext_u64(w_bits, mask.bitmask_2bit)`` extracts the word code
        a_0 * 4^(r-1) + a_1 * 4^(r-2) + ... + a_{r-1},
    which equals the C-order flat index of a shape-(4,)*r NumPy array.
    The matching 1-bit invalid-base mask places offset s_j at bit
        (span - 1 - s_j).

Frozen N-in-gap validity rule:
    - For E1-E3, window start t (0 <= t <= L - span) is valid iff x[t + s_j] < 4
      for every mask offset s_j in S (i.e. (n_bits & mask.bitmask_1bit) == 0).
    - For E4, all bases in [t, t + span) must be < 4.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Literal

import numpy as np

# ---------------------------------------------------------------------------
# Alphabet constants
# ---------------------------------------------------------------------------
BASE_A: int = 0
BASE_C: int = 1
BASE_G: int = 2
BASE_T: int = 3
BASE_INVALID: int = 255
ALPHABET_SIZE: int = 4
BASE_CHARS: tuple[str, str, str, str] = ("A", "C", "G", "T")

StrandMode = Literal["single", "both"]
ExplainerMode = Literal["E1", "E2", "E3", "E4"]
LowercasePolicy = Literal["upper", "mask"]
BlockUnit = Literal["chunk", "sequence", "macro_block"]


# ---------------------------------------------------------------------------
# Mask & canonical orbit contracts
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Mask:
    """Anchored sparse k-mer position mask S = {s_0 = 0 < s_1 < ... < s_{r-1}}."""

    positions: tuple[int, ...]

    def __post_init__(self) -> None:
        if len(self.positions) < 2:
            raise ValueError(f"Mask order must be >= 2, got positions={self.positions}")
        if any(isinstance(p, bool) or not isinstance(p, (int, np.integer)) for p in self.positions):
            raise TypeError(f"Mask positions must be integers, got {self.positions}")
        pos = tuple(int(p) for p in self.positions)
        if pos[0] != 0:
            raise ValueError(f"Mask must be anchored at position 0, got {pos}")
        if any(b <= a for a, b in zip(pos, pos[1:])):
            raise ValueError(f"Mask positions must be strictly increasing, got {pos}")
        object.__setattr__(self, "positions", pos)

    @property
    def order(self) -> int:
        return len(self.positions)

    @property
    def span(self) -> int:
        return self.positions[-1] + 1

    @property
    def gaps(self) -> int:
        return self.span - self.order

    def mirror(self) -> Mask:
        """Return reverse-complement mirrored mask anchored at 0."""
        last = self.positions[-1]
        return Mask(tuple(last - p for p in reversed(self.positions)))

    @property
    def is_palindromic(self) -> bool:
        """True iff S == mirror(S) (can hold for BOTH odd and even order r)."""
        return self.positions == self.mirror().positions

    @property
    def bitmask_2bit(self) -> int:
        """MSB-first 2-bit extraction mask for BMI2 ``_pext_u64`` (requires span <= 32)."""
        if self.span > 32:
            raise ValueError(f"span={self.span} exceeds 64-bit 2-bit register capacity (32)")
        last = self.positions[-1]
        out = 0
        for p in self.positions:
            out |= 0b11 << (2 * (last - p))
        return out

    @property
    def bitmask_1bit(self) -> int:
        """MSB-first 1-bit validity mask aligned with rolling invalid-base register."""
        if self.span > 64:
            raise ValueError(f"span={self.span} exceeds 64-bit invalid-base register capacity (64)")
        last = self.positions[-1]
        out = 0
        for p in self.positions:
            out |= 1 << (last - p)
        return out

    def to_pattern(self) -> str:
        """Render mask shape as e.g. 'X..X.XX'."""
        pos_set = set(self.positions)
        return "".join("X" if i in pos_set else "." for i in range(self.span))


@dataclass(frozen=True)
class CanonicalMaskMap:
    """Canonical mask and reverse-complement word-orbit metadata for one order r."""

    max_span: int
    order: int
    strand_mode: StrandMode
    all_masks: tuple[Mask, ...]
    canonical_masks: tuple[Mask, ...]
    mask_to_canonical_idx: np.ndarray   # int32, shape (len(all_masks),)
    mask_is_mirrored: np.ndarray        # bool,  shape (len(all_masks),)
    mask_is_palindromic: np.ndarray     # bool,  shape (len(canonical_masks),)
    rc_word_perm: np.ndarray            # uint16 (or uint32 if r>8), shape (4**r,)
    canonical_word_indices: np.ndarray  # uint16 (or uint32 if r>8), shape (n_orbits,)
    word_to_orbit_id: np.ndarray        # uint16 (or uint32 if r>8), shape (4**r,)
    orbit_sizes: np.ndarray             # uint8,  shape (n_orbits,) — 1 (self-conj) or 2
    is_self_conjugate: np.ndarray       # bool,   shape (4**r,) — rc(a) == a
    palindromic_sym_df: int             # d_+(r) for palindromic both-strand T1

    @property
    def n_words_per_mask(self) -> int:
        return ALPHABET_SIZE ** self.order

    @property
    def n_orbits_per_palindromic_mask(self) -> int:
        return int(len(self.canonical_word_indices))


# ---------------------------------------------------------------------------
# Sequence corpus & count-table contracts
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Corpus:
    """Contiguous CSR-packed encoded sequence corpus (zero Python list overhead)."""

    concat_bases: np.ndarray              # uint8, 1D C-contiguous (0..3 or 255)
    offsets: np.ndarray                   # int64, shape (n_seqs + 1,)
    seq_ids: tuple[str, ...]
    strand_mode: StrandMode = "both"
    labels: np.ndarray | None = None      # int32/int64, shape (n_seqs,)
    covariates: np.ndarray | None = None  # float64, shape (n_seqs,)
    strata: np.ndarray | None = None      # int32/int64, shape (n_seqs,)

    def __post_init__(self) -> None:
        if self.concat_bases.ndim != 1 or self.concat_bases.dtype != np.uint8:
            raise ValueError("Corpus.concat_bases must be 1D uint8")
        if not self.concat_bases.flags.c_contiguous:
            raise ValueError("Corpus.concat_bases must be C-contiguous")
        if self.offsets.ndim != 1 or self.offsets.dtype != np.int64:
            raise ValueError("Corpus.offsets must be 1D int64")
        if not self.offsets.flags.c_contiguous:
            raise ValueError("Corpus.offsets must be C-contiguous")
        if len(self.offsets) != len(self.seq_ids) + 1:
            raise ValueError("len(offsets) must equal len(seq_ids) + 1")
        if len(self.offsets) == 0 or self.offsets[0] != 0:
            raise ValueError("offsets[0] must be 0")
        if self.offsets[-1] != len(self.concat_bases):
            raise ValueError("offsets[-1] must equal len(concat_bases)")
        if np.any(np.diff(self.offsets) < 0):
            raise ValueError("offsets must be non-decreasing")
        if self.strand_mode not in ("single", "both"):
            raise ValueError(f"Invalid strand_mode: {self.strand_mode}")
        n = len(self.seq_ids)
        for name, arr in (
            ("labels", self.labels),
            ("covariates", self.covariates),
            ("strata", self.strata),
        ):
            if arr is not None and (arr.ndim != 1 or len(arr) != n):
                raise ValueError(f"Corpus.{name} must be 1D with length n_seqs={n}")

    @property
    def n_seqs(self) -> int:
        return len(self.seq_ids)

    @property
    def total_bases(self) -> int:
        return int(len(self.concat_bases))

    @property
    def lengths(self) -> np.ndarray:
        return np.diff(self.offsets)

    def seq_view(self, i: int) -> np.ndarray:
        if i < 0 or i >= self.n_seqs:
            raise IndexError(f"Sequence index {i} out of range [0, {self.n_seqs})")
        return self.concat_bases[self.offsets[i] : self.offsets[i + 1]]

    def take(self, indices: np.ndarray | Sequence[int], *, keep_strata: bool = True) -> "Corpus":
        """Return a new contiguous ``Corpus`` containing the selected sequences."""
        idx_arr = np.asarray(indices, dtype=np.int64).ravel()
        if idx_arr.size == 0:
            return Corpus(
                concat_bases=np.empty(0, dtype=np.uint8),
                offsets=np.zeros(1, dtype=np.int64),
                seq_ids=(),
                strand_mode=self.strand_mode,
                labels=None if self.labels is None else np.empty(0, dtype=self.labels.dtype),
                covariates=None if self.covariates is None else np.empty(0, dtype=self.covariates.dtype),
                strata=(
                    None
                    if (not keep_strata or self.strata is None)
                    else np.empty(0, dtype=self.strata.dtype)
                ),
            )
        parts = [
            self.concat_bases[int(self.offsets[i]) : int(self.offsets[i + 1])]
            for i in idx_arr.tolist()
        ]
        offs = np.zeros(len(parts) + 1, dtype=np.int64)
        offs[1:] = np.cumsum([int(p.size) for p in parts], dtype=np.int64)
        concat = np.ascontiguousarray(np.concatenate(parts), dtype=np.uint8)
        return Corpus(
            concat_bases=concat,
            offsets=offs,
            seq_ids=tuple(self.seq_ids[i] for i in idx_arr.tolist()),
            strand_mode=self.strand_mode,
            labels=None if self.labels is None else self.labels[idx_arr].copy(),
            covariates=None if self.covariates is None else self.covariates[idx_arr].copy(),
            strata=(
                None
                if (not keep_strata or self.strata is None)
                else self.strata[idx_arr].copy()
            ),
        )

    def chunk(self, window_bp: int) -> tuple["Corpus", np.ndarray]:
        """Split sequences longer than ``window_bp`` into non-overlapping chunks.

        Returns ``(chunked_corpus, parent_seq_indices)`` where
        ``parent_seq_indices[c]`` is the original sequence index of chunk ``c``.
        """
        win = int(window_bp)
        if win < 1:
            raise ValueError(f"window_bp must be >= 1, got {window_bp}")
        parts: list[np.ndarray] = []
        ids: list[str] = []
        parent_idx: list[int] = []
        labels_out: list[int] = []
        cov_out: list[float] = []
        strata_out: list[int] = []
        for i in range(self.n_seqs):
            s = int(self.offsets[i])
            e = int(self.offsets[i + 1])
            length = e - s
            if length <= win:
                parts.append(self.concat_bases[s:e])
                ids.append(self.seq_ids[i])
                parent_idx.append(i)
                if self.labels is not None:
                    labels_out.append(self.labels[i])
                if self.covariates is not None:
                    cov_out.append(self.covariates[i])
                if self.strata is not None:
                    strata_out.append(self.strata[i])
            else:
                k = 0
                for pos in range(s, e, win):
                    end = min(pos + win, e)
                    parts.append(self.concat_bases[pos:end])
                    ids.append(f"{self.seq_ids[i]}__c{k}")
                    parent_idx.append(i)
                    if self.labels is not None:
                        labels_out.append(self.labels[i])
                    if self.covariates is not None:
                        cov_out.append(self.covariates[i])
                    if self.strata is not None:
                        strata_out.append(self.strata[i])
                    k += 1
        offs = np.zeros(len(parts) + 1, dtype=np.int64)
        if parts:
            offs[1:] = np.cumsum([int(p.size) for p in parts], dtype=np.int64)
            concat = np.ascontiguousarray(np.concatenate(parts), dtype=np.uint8)
        else:
            concat = np.empty(0, dtype=np.uint8)
        chunked = Corpus(
            concat_bases=concat,
            offsets=offs,
            seq_ids=tuple(ids),
            strand_mode=self.strand_mode,
            labels=(
                None
                if self.labels is None
                else np.asarray(labels_out, dtype=self.labels.dtype)
            ),
            covariates=(
                None
                if self.covariates is None
                else np.asarray(cov_out, dtype=self.covariates.dtype)
            ),
            strata=(
                None
                if self.strata is None
                else np.asarray(strata_out, dtype=self.strata.dtype)
            ),
        )
        return chunked, np.asarray(parent_idx, dtype=np.int64)


@dataclass(frozen=True)
class MaskCountTable:
    """Count tensor on a single mask S: shape (4,)*r or (4,)*r + (K,) for contrasts.

    ``n_windows`` is the total number of valid counted windows (== ``counts.sum()``,
    so in ``both``-strand mode ``n_windows == 2 * n_loci``). ``n_loci`` is the
    number of distinct valid genomic window start positions.
    """

    mask: Mask
    counts: np.ndarray
    n_windows: int
    n_loci: int
    strand_mode: StrandMode
    label_levels: tuple[str, ...] | None = None

    def __post_init__(self) -> None:
        expected_base = (ALPHABET_SIZE,) * self.mask.order
        if self.label_levels is None:
            if self.counts.shape != expected_base:
                raise ValueError(
                    f"Expected counts shape {expected_base}, got {self.counts.shape}"
                )
        else:
            if len(self.label_levels) < 2:
                raise ValueError(
                    f"label_levels must have length >= 2, got {self.label_levels}"
                )
            expected_contrast = expected_base + (len(self.label_levels),)
            if self.counts.shape != expected_contrast:
                raise ValueError(
                    f"Expected contrast counts shape {expected_contrast}, got {self.counts.shape}"
                )
        if np.any(self.counts < 0):
            raise ValueError("MaskCountTable.counts must be non-negative")
        if self.strand_mode not in ("single", "both"):
            raise ValueError(f"Invalid strand_mode: {self.strand_mode}")
        if self.n_windows < 0 or self.n_loci < 0:
            raise ValueError("n_windows and n_loci must be non-negative")


@dataclass(frozen=True)
class BlockCountTables:
    """Macro-blocked count tensor for jackknife and Rao-Scott calibration.

    Invariant: ``block_counts.sum(axis=0)`` equals the full ``MaskCountTable.counts``.
    ``block_windows[b]`` is the number of valid counted windows in block ``b``
    (== ``block_counts[b].sum()``; cast ``block_counts`` to int64/float64 before
    subtraction to avoid uint32 underflow).
    Stored in int32/uint32 (capped at ``max_blocks=256``) to bound RAM cleanly.
    """

    mask: Mask
    block_counts: np.ndarray     # int32 or uint32, shape (B,) + (4,)*r
    block_windows: np.ndarray    # int64, shape (B,)
    block_unit: BlockUnit
    n_loci: int
    strand_mode: StrandMode

    def __post_init__(self) -> None:
        if self.block_counts.dtype not in (np.int32, np.uint32, np.int64):
            raise ValueError(
                f"block_counts must be int32/uint32/int64, got {self.block_counts.dtype}"
            )
        expected_tail = (ALPHABET_SIZE,) * self.mask.order
        if self.block_counts.ndim != self.mask.order + 1 or self.block_counts.shape[1:] != expected_tail:
            raise ValueError(
                f"Expected block_counts shape (B,) + {expected_tail}, got {self.block_counts.shape}"
            )
        n_blocks = self.block_counts.shape[0]
        if self.block_windows.shape != (n_blocks,) or self.block_windows.dtype != np.int64:
            raise ValueError("block_windows must be int64 with length block_counts.shape[0]")
        if np.any(self.block_windows < 0):
            raise ValueError("block_windows must be non-negative")
        if self.block_unit not in ("chunk", "sequence", "macro_block"):
            raise ValueError(f"Invalid block_unit: {self.block_unit}")
        if self.n_loci < 0:
            raise ValueError("n_loci must be non-negative")
        if self.strand_mode not in ("single", "both"):
            raise ValueError(f"Invalid strand_mode: {self.strand_mode}")

    @property
    def n_blocks(self) -> int:
        return int(self.block_counts.shape[0])

    def total_counts(self) -> np.ndarray:
        return self.block_counts.sum(axis=0, dtype=np.int64)


# ---------------------------------------------------------------------------
# IPF, Fisher null-space, test & scan-table contracts
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class IPFResult:
    """Result of prior-initialised I-projection (IPF) with dual log-potentials."""

    expected: np.ndarray                        # zero on blanked/structural-zero cells
    extrapolated_expected: np.ndarray           # q * exp(sum_i alpha_i) even on blanked cells
    log_potentials: tuple[np.ndarray, ...] | None
    converged: bool
    n_iter: int
    max_margin_err: float
    max_rel_change: float
    has_boundary_zeros: bool
    disconnected: bool
    effective_df: int
    top_u_diff: float | None = None


@dataclass(frozen=True)
class NullSpaceFisher:
    """Dual null-space Fisher operator shared by stats, calibration, and contrasts.

    For zero/blanked cells S_0, ``eff_basis = B[S_+] @ N_0`` where N_0 spans
    ker(B[S_0, :]). On palindromic both-strand tables, ``diag_var`` already
    incorporates ``Sigma_{a,a} + Sigma_{a, rc(a)}`` and ``effective_df`` is
    restricted to the tau-symmetric subspace V_+.

    Exact contract:
    - ``active_mask``: bool, shape ``(prod(table_shape),)`` (``4**r`` for
      background tables, ``4**r * K`` for flattened contrast tables).
    - ``eff_basis``: float64, shape ``(|S_+|, effective_df)``.
    - ``chol_inv_fisher``: float64 lower-triangular Cholesky factor ``L`` of
      the information matrix ``F = B_+^T W_+^{-1} B_+`` (so solving
      ``F v = rhs`` uses ``scipy.linalg.cho_solve((L, True), rhs)`` and
      ``inv(F)`` is obtained via ``cho_solve`` against ``I``).
    - ``diag_var``: float64, shape ``(prod(table_shape),)`` (0 on inactive cells).
    """

    active_mask: np.ndarray           # bool, shape (prod(table_shape),)
    eff_basis: np.ndarray             # float64, shape (|S_+|, effective_df)
    chol_inv_fisher: np.ndarray       # float64, lower Cholesky L of F = B+^T W+^-1 B+
    diag_var: np.ndarray              # float64, shape (prod(table_shape),)
    effective_df: int
    is_palindromic_both_strand: bool


@dataclass(frozen=True)
class MaskTestResult:
    """Mask-level T1 goodness-of-fit result."""

    mask: Mask
    g2: float
    df: int
    p_value: float
    rs_scale: float | None
    df_eff: float | None
    ipf: IPFResult


@dataclass(frozen=True)
class WordTestResult:
    """Scalar view of one tested sparse word."""

    mask: Mask
    word: tuple[int, ...]
    obs: float
    exp: float
    delta_hat: float
    delta_is_boundary: bool
    se_delta: float | None
    kirkwood_log_ratio: float
    z_score: float
    g2_1: float | None
    deviance_bound: float
    leverage_1_minus_h: float
    p_value: float
    p_min_tarone: float | None
    peel_step: int
    is_self_conjugate: bool
    test_kind: str
    alias_group: int = -1
    alias_group_rejected: bool = False


@dataclass(frozen=True)
class ContrastResult:
    """Scalar view of one tested contrast word across Rungs 1–3."""

    mask: Mask
    word: tuple[int, ...]
    rung1_p: float
    rung2_p: float
    rung3_p: float
    delta_fg: float
    delta_bg: float
    joint_delta_diff: float
    quick_delta_diff: float
    se_diff: float
    g2_contrast: float
    df: int
    irreducible_rung: int


@dataclass
class WordScanTable:
    """Vectorised struct-of-arrays table for full-family background scans."""

    mask_idx: np.ndarray              # int32
    order: np.ndarray                 # uint8
    word_code: np.ndarray             # uint16 (or uint32 if r>8; MSB-first C-order)
    obs: np.ndarray                   # float64
    exp: np.ndarray                   # float64
    delta_hat: np.ndarray             # float64
    delta_is_boundary: np.ndarray     # bool
    se_delta: np.ndarray              # float64 (NaN when unavailable)
    kirkwood_log_ratio: np.ndarray    # float64
    z_score: np.ndarray               # float64
    g2_1: np.ndarray                  # float64 (NaN when skipped by screen)
    deviance_bound: np.ndarray        # float64
    leverage_1_minus_h: np.ndarray    # float64
    p_value: np.ndarray               # float64
    p_min_tarone: np.ndarray          # float64 (NaN when not computed)
    peel_step: np.ndarray             # int16
    is_self_conjugate: np.ndarray     # bool
    test_kind: np.ndarray             # object/str array
    alias_group: np.ndarray | None = None  # int32 (-1 unaliased, >=0 alias class ID)
    suppressed_diffuse_mask: np.ndarray | None = None  # bool (DC-F4 diffuse-mask word suppression)
    unpeeled_delta_hat: np.ndarray | None = None  # float64 (step-0 unpeeled descriptive delta_hat)
    unpeeled_z_score: np.ndarray | None = None  # float64 (step-0 unpeeled descriptive z/t score)
    alias_group_z: np.ndarray | None = None  # float64 (descriptive signed 2-vs-2 / alias group z; unadjusted)
    alias_group_p: np.ndarray | None = None  # float64 (descriptive 2-vs-2 / alias group p; no family-wise adjustment)
    alias_group_rejected: np.ndarray | None = None  # bool (True for all members of a 2-vs-2 group w/ >=1 rejected member)

    def __len__(self) -> int:
        return int(len(self.word_code))

    def to_dict(self) -> dict[str, np.ndarray]:
        """Zero-copy dict view suitable for pyarrow.table(...) export."""
        d = {
            "mask_idx": self.mask_idx,
            "order": self.order,
            "word_code": self.word_code,
            "obs": self.obs,
            "exp": self.exp,
            "delta_hat": self.delta_hat,
            "delta_is_boundary": self.delta_is_boundary,
            "se_delta": self.se_delta,
            "kirkwood_log_ratio": self.kirkwood_log_ratio,
            "z_score": self.z_score,
            "g2_1": self.g2_1,
            "deviance_bound": self.deviance_bound,
            "leverage_1_minus_h": self.leverage_1_minus_h,
            "p_value": self.p_value,
            "p_min_tarone": self.p_min_tarone,
            "peel_step": self.peel_step,
            "is_self_conjugate": self.is_self_conjugate,
            "test_kind": self.test_kind,
        }
        if self.alias_group is not None:
            d["alias_group"] = self.alias_group
        if self.suppressed_diffuse_mask is not None:
            d["suppressed_diffuse_mask"] = self.suppressed_diffuse_mask
        if self.unpeeled_delta_hat is not None:
            d["unpeeled_delta_hat"] = self.unpeeled_delta_hat
        if self.unpeeled_z_score is not None:
            d["unpeeled_z_score"] = self.unpeeled_z_score
        if self.alias_group_z is not None:
            d["alias_group_z"] = self.alias_group_z
        if self.alias_group_p is not None:
            d["alias_group_p"] = self.alias_group_p
        if self.alias_group_rejected is not None:
            d["alias_group_rejected"] = self.alias_group_rejected
        return d

    def row(self, i: int, mask: Mask) -> WordTestResult:
        """Materialise scalar WordTestResult for row i given its Mask."""
        r = int(self.order[i])
        code = int(self.word_code[i])
        word = tuple((code >> (2 * (r - 1 - j))) & 0b11 for j in range(r))
        se = float(self.se_delta[i])
        g21 = float(self.g2_1[i])
        pmin = float(self.p_min_tarone[i])
        return WordTestResult(
            mask=mask,
            word=word,
            obs=float(self.obs[i]),
            exp=float(self.exp[i]),
            delta_hat=float(self.delta_hat[i]),
            delta_is_boundary=bool(self.delta_is_boundary[i]),
            se_delta=None if np.isnan(se) else se,
            kirkwood_log_ratio=float(self.kirkwood_log_ratio[i]),
            z_score=float(self.z_score[i]),
            g2_1=None if np.isnan(g21) else g21,
            deviance_bound=float(self.deviance_bound[i]),
            leverage_1_minus_h=float(self.leverage_1_minus_h[i]),
            p_value=float(self.p_value[i]),
            p_min_tarone=None if np.isnan(pmin) else pmin,
            peel_step=int(self.peel_step[i]),
            is_self_conjugate=bool(self.is_self_conjugate[i]),
            test_kind=str(self.test_kind[i]),
            alias_group=-1 if self.alias_group is None else int(self.alias_group[i]),
            alias_group_rejected=(
                False if self.alias_group_rejected is None else bool(self.alias_group_rejected[i])
            ),
        )


@dataclass
class ContrastScanTable:
    """Vectorised struct-of-arrays table for full-family contrast scans."""

    mask_idx: np.ndarray            # int32
    order: np.ndarray               # uint8
    word_code: np.ndarray           # uint16 (or uint32 if r>8)
    rung1_p: np.ndarray             # float64
    rung2_p: np.ndarray             # float64
    rung3_p: np.ndarray             # float64
    delta_fg: np.ndarray            # float64
    delta_bg: np.ndarray            # float64
    joint_delta_diff: np.ndarray    # float64
    quick_delta_diff: np.ndarray    # float64
    se_diff: np.ndarray             # float64
    g2_contrast: np.ndarray         # float64
    df: np.ndarray                  # int16
    irreducible_rung: np.ndarray    # int8 (0 = none rejected)
    suppressed_diffuse_mask: np.ndarray | None = None  # bool (DC-F4)

    def __len__(self) -> int:
        return int(len(self.word_code))

    def to_dict(self) -> dict[str, np.ndarray]:
        d = {
            "mask_idx": self.mask_idx,
            "order": self.order,
            "word_code": self.word_code,
            "rung1_p": self.rung1_p,
            "rung2_p": self.rung2_p,
            "rung3_p": self.rung3_p,
            "delta_fg": self.delta_fg,
            "delta_bg": self.delta_bg,
            "joint_delta_diff": self.joint_delta_diff,
            "quick_delta_diff": self.quick_delta_diff,
            "se_diff": self.se_diff,
            "g2_contrast": self.g2_contrast,
            "df": self.df,
            "irreducible_rung": self.irreducible_rung,
        }
        if self.suppressed_diffuse_mask is not None:
            d["suppressed_diffuse_mask"] = self.suppressed_diffuse_mask
        return d

    def row(self, i: int, mask: Mask) -> ContrastResult:
        r = int(self.order[i])
        code = int(self.word_code[i])
        word = tuple((code >> (2 * (r - 1 - j))) & 0b11 for j in range(r))
        return ContrastResult(
            mask=mask,
            word=word,
            rung1_p=float(self.rung1_p[i]),
            rung2_p=float(self.rung2_p[i]),
            rung3_p=float(self.rung3_p[i]),
            delta_fg=float(self.delta_fg[i]),
            delta_bg=float(self.delta_bg[i]),
            joint_delta_diff=float(self.joint_delta_diff[i]),
            quick_delta_diff=float(self.quick_delta_diff[i]),
            se_diff=float(self.se_diff[i]),
            g2_contrast=float(self.g2_contrast[i]),
            df=int(self.df[i]),
            irreducible_rung=int(self.irreducible_rung[i]),
        )


class MaxTAccumulator:
    """Streaming accumulator for Westfall-Young max-T permutation/bootstrap nulls."""

    def __init__(self, n_perm: int) -> None:
        if n_perm < 1:
            raise ValueError(f"n_perm must be >= 1, got {n_perm}")
        self.max_stats: np.ndarray = np.full(n_perm, -np.inf, dtype=np.float64)
        self.n_updates: int = 0

    @property
    def n_perm(self) -> int:
        return int(len(self.max_stats))

    def update(self, perm_stats: np.ndarray) -> None:
        """Element-wise max update with shape (n_perm,) statistics for one mask/word.

        NaN values are rejected to prevent permanently poisoning ``max_stats``;
        callers should map invalid/skipped statistics to ``-np.inf``.
        """
        arr = np.asarray(perm_stats, dtype=np.float64)
        if arr.shape != self.max_stats.shape:
            raise ValueError(
                f"Expected perm_stats shape {self.max_stats.shape}, got {arr.shape}"
            )
        if np.isnan(arr).any():
            raise ValueError("MaxTAccumulator.update received NaN; map invalid stats to -np.inf")
        np.maximum(self.max_stats, arr, out=self.max_stats)
        self.n_updates += 1

    def empirical_p(self, obs_stats: np.ndarray) -> np.ndarray:
        """Phipson-Smyth (2010) valid permutation p-values: (count >= obs + 1) / (n_perm + 1)."""
        if self.n_updates == 0:
            raise RuntimeError("MaxTAccumulator.empirical_p called before any update()")
        obs = np.asarray(obs_stats, dtype=np.float64)
        is_nan = np.isnan(obs)
        safe_obs = np.where(is_nan, 0.0, obs)
        sorted_null = np.sort(self.max_stats)
        # Number of null values strictly less than obs
        idx_left = np.searchsorted(sorted_null, safe_obs, side="left")
        ge_count = self.n_perm - idx_left
        p = (ge_count + 1.0) / (self.n_perm + 1.0)
        return np.where(is_nan, np.nan, p)


@dataclass(frozen=True)
class MultiplicitySummary:
    """Summary thresholds returned alongside adjusted p-values for exploration plots."""

    family_size_raw: int
    family_size_tarone: int | None
    bonferroni_p: float
    holm_cutoff_p: float
    bh_cutoff_p: float | None
    order_budgets: dict[int, float] | None = None


@dataclass(frozen=True)
class ScanConfig:
    """Hardened configuration contract for Damask scans (Plan v1.2 §2.3)."""

    max_span: int = 12
    orders: tuple[int, ...] = (2, 3, 4, 5)
    explainer: ExplainerMode = "E3"
    strand_mode: StrandMode | None = None
    prior_pseudocount: float = 0.5
    t2a_screen_z: float = 2.5
    max_blocks: int = 256
    e4_max_span: int = 8
    block_size: int = 50_000
    ipf_tol: float = 1e-10
    ipf_max_iter: int = 2000
    peel_alpha: float = 1e-4
    min_effect_delta0: float = 0.0
    min_expected_cell: float = 5.0
    sparse_policy: Literal["none", "mask_nan"] = "mask_nan"
    seed: int = 0

    def __post_init__(self) -> None:
        if len(self.orders) == 0:
            raise ValueError("orders must be non-empty")
        if any(isinstance(r, bool) or not isinstance(r, (int, np.integer)) for r in self.orders):
            raise TypeError(f"All orders must be integers, got {self.orders}")
        if len(set(int(r) for r in self.orders)) != len(self.orders):
            raise ValueError(f"Duplicate entries in orders: {self.orders}")
        if min(self.orders) < 2:
            raise ValueError(f"All orders must be >= 2, got {self.orders}")
        if self.max_span < max(self.orders):
            raise ValueError(
                f"max_span={self.max_span} must be >= max(orders)={max(self.orders)}"
            )
        if self.max_span > 32:
            raise ValueError(f"max_span={self.max_span} exceeds 64-bit 2-bit register capacity (32)")
        if self.explainer not in ("E1", "E2", "E3", "E4"):
            raise ValueError(f"Invalid explainer: {self.explainer}")
        if self.strand_mode is not None and self.strand_mode not in ("single", "both"):
            raise ValueError(f"Invalid strand_mode: {self.strand_mode}")
        for name, val in (
            ("prior_pseudocount", self.prior_pseudocount),
            ("t2a_screen_z", self.t2a_screen_z),
            ("ipf_tol", self.ipf_tol),
            ("peel_alpha", self.peel_alpha),
            ("min_effect_delta0", self.min_effect_delta0),
            ("min_expected_cell", self.min_expected_cell),
        ):
            if not math.isfinite(val):
                raise ValueError(f"{name} must be finite, got {val}")
        if self.prior_pseudocount < 0.0:
            raise ValueError("prior_pseudocount must be >= 0")
        if self.t2a_screen_z < 0.0:
            raise ValueError("t2a_screen_z must be >= 0")
        if self.max_blocks < 2:
            raise ValueError("max_blocks must be >= 2")
        if not (2 <= self.e4_max_span <= 10):
            raise ValueError("e4_max_span must lie in [2, 10] to avoid OOM")
        if self.block_size < 1:
            raise ValueError("block_size must be >= 1")
        if self.ipf_tol <= 0.0:
            raise ValueError("ipf_tol must be > 0")
        if self.ipf_max_iter < 1:
            raise ValueError("ipf_max_iter must be >= 1")
        if not (0.0 < self.peel_alpha < 1.0):
            raise ValueError("peel_alpha must lie in (0, 1)")
        if self.min_effect_delta0 < 0.0:
            raise ValueError("min_effect_delta0 must be >= 0")
        if self.min_expected_cell < 0.0:
            raise ValueError("min_expected_cell must be >= 0")
        if self.sparse_policy not in ("none", "mask_nan"):
            raise ValueError(
                f"Invalid sparse_policy={self.sparse_policy!r}; expected 'none' or 'mask_nan'"
            )


# ---------------------------------------------------------------------------
# Phase 4A — Diffuse Higher-Order Outcome Contracts (Proposal v0.3 §3.5)
# ---------------------------------------------------------------------------
RegimeLabel = Literal[
    "untested",
    "null",
    "below_min_effect",
    "compositional_domain",
    "concentrated",
    "diffuse",
    "uncalibrated",
]

DiffuseSubtype = Literal[
    "none",
    "degenerate_iupac",
    "structured_low_rank",
    "isotropic_cloud",
]


@dataclass(frozen=True)
class PostPeelState:
    """Post-peeling M_0 fit, Fisher operator, and telescoping residual trace."""

    cur_m0: IPFResult
    cur_fisher: NullSpaceFisher
    blank_mask: np.ndarray        # bool, shape (4,)*r or (4,)*r + (K,)
    g2_init: float
    g2_res_trace: np.ndarray      # float64, shape (n_steps,)
    peel_g2_trace: np.ndarray     # float64, shape (n_steps,)
    n_aliased_peels: int
    df_init: int


@dataclass(frozen=True)
class DecompositionConfig:
    """Configuration for mask-level diffuse/focal decomposition (Opus 5.6 P4-X1).

    ``suppress_diffuse_words`` is **flag-only** (P4-B17): it annotates
    ``suppressed_diffuse_mask`` without ever mutating ``rejected``.
    """

    min_effect_mask_delta0: float = 0.0
    peel_alpha_decomp: float = 1e-4
    k_max_cap: int = 8
    joint_fwer_split: tuple[float, float] | None = None
    suppress_diffuse_words: bool = True

    def __post_init__(self) -> None:
        if not math.isfinite(self.min_effect_mask_delta0) or self.min_effect_mask_delta0 < 0.0:
            raise ValueError(
                f"min_effect_mask_delta0 must be finite and >= 0, got {self.min_effect_mask_delta0}"
            )
        if not math.isfinite(self.peel_alpha_decomp) or not (0.0 < self.peel_alpha_decomp < 1.0):
            raise ValueError(
                f"peel_alpha_decomp must lie in (0, 1), got {self.peel_alpha_decomp}"
            )
        if isinstance(self.k_max_cap, bool) or not isinstance(self.k_max_cap, (int, np.integer)):
            raise TypeError(f"k_max_cap must be an integer, got {self.k_max_cap!r}")
        if int(self.k_max_cap) < 1:
            raise ValueError(f"k_max_cap must be >= 1, got {self.k_max_cap}")
        if self.joint_fwer_split is not None:
            if len(self.joint_fwer_split) != 2:
                raise ValueError("joint_fwer_split must be a 2-tuple (w_word, w_decomp)")
            w0, w1 = float(self.joint_fwer_split[0]), float(self.joint_fwer_split[1])
            if not (math.isfinite(w0) and math.isfinite(w1) and w0 > 0.0 and w1 > 0.0):
                raise ValueError(
                    f"joint_fwer_split entries must be finite and > 0, got {self.joint_fwer_split}"
                )
            if abs((w0 + w1) - 1.0) > 1e-9:
                raise ValueError(
                    f"joint_fwer_split must sum to 1.0, got {w0 + w1}"
                )


@dataclass(frozen=True)
class MaskDecompositionCard:
    """FWER-safe mask-level four-label report card (Opus 5.6 P4-X1)."""

    mask: Mask
    order: int
    span: int
    gaps: int
    geometry_family: str
    g2_init: float
    df_eff: float
    cal_scale: float
    p_mask_cal: float
    p_mask_adj: float
    epsilon_rms: float
    p_min_effect: float
    delta0_mask: float
    amari_order_kl: tuple[float, ...]
    f_peel_star_1: float
    f_peel_star_kmax: float
    k_peeled: int
    n_aliased_peels: int
    alias_flag: bool
    g2_res_kmax: float
    p_res_cal: float
    k_max_used: int
    sw_all_share: float
    sw_all_sign: float
    top_phys_axis: str | None
    top_phys_share: float
    regime: RegimeLabel
    diffuse_subtype: DiffuseSubtype
    geometry_concentration: float
    admissibility_flags: dict[str, bool | None]

    def to_dict(self) -> dict[str, object]:
        """JSON-friendly flat dictionary representation (quantitative metrics first)."""
        return {
            "mask": list(self.mask.positions),
            "order": int(self.order),
            "span": int(self.span),
            "gaps": int(self.gaps),
            "geometry_family": self.geometry_family,
            "epsilon_rms": float(self.epsilon_rms),
            "f_peel_star_1": float(self.f_peel_star_1),
            "f_peel_star_kmax": float(self.f_peel_star_kmax),
            "k_peeled": int(self.k_peeled),
            "p_mask_adj": float(self.p_mask_adj),
            "regime": self.regime,
            "diffuse_subtype": self.diffuse_subtype,
            "g2_init": float(self.g2_init),
            "df_eff": float(self.df_eff),
            "cal_scale": float(self.cal_scale),
            "p_mask_cal": float(self.p_mask_cal),
            "p_min_effect": float(self.p_min_effect),
            "delta0_mask": float(self.delta0_mask),
            "amari_order_kl": [float(x) for x in self.amari_order_kl],
            "n_aliased_peels": int(self.n_aliased_peels),
            "alias_flag": bool(self.alias_flag),
            "g2_res_kmax": float(self.g2_res_kmax),
            "p_res_cal": float(self.p_res_cal),
            "k_max_used": int(self.k_max_used),
            "sw_all_share": float(self.sw_all_share),
            "sw_all_sign": float(self.sw_all_sign),
            "top_phys_axis": self.top_phys_axis,
            "top_phys_share": float(self.top_phys_share),
            "geometry_concentration": float(self.geometry_concentration),
            "admissibility_flags": dict(self.admissibility_flags),
        }


@dataclass(frozen=True)
class GeometryFamilySummary:
    """Aggregated second-axis geometry-family report (DC-A6)."""

    family: str
    n_masks: int
    n_rejected: int
    n_diffuse: int
    max_epsilon_rms: float
    median_excess_e: float
    concentration_ratio: float
