"""Calibration, variance-scaling, stratification, and bootstrap methods for Damask.

Implements Phase-2 statistical calibration on top of ``damask.stats``:

- Linearised block-jackknife per-word variance via a single BLAS ``dgemm`` per
  mask with exact unequal-block-length weighting ``c_w = 1 / (1 - sum(w_b^2))``
  and automatic double-strand palindromic covariance consistency.
- Leave-one-block-out ``E3`` IPF variance diagnostic (``loo_ipf_e3_variance``)
  quantifying Pierce (1982) in-sample estimated-prior deflation for ``S2``.
- Wishart-safe Rao–Scott scaling for mask-level ``T1`` (1st-order whenever
  ``nu < 2 * d``, unbiased Wishart U-statistic 2nd-order Satterthwaite with
  Cauchy–Schwarz floor otherwise; exact factor-of-2 handling on palindromic
  double-strand tables).
- Compositional (GC) stratified Cochran–Mantel–Haenszel (CMH) score scans
  supporting both pre-assigned ``Corpus.strata`` and automatic GC quantile
  binning (including chunking of single/few long contigs).
- ``E4`` gap-stratified CMH scans via a single contiguous ``mask.span``-mer
  table reshape gated by ``e4_max_span`` (default 8), with exact conjugate
  gap-pair covariance under palindromic double-strand counting.
- Boundary-safe minimum-effect testing ``H_0: |delta| <= delta0`` (zero ``NaN``s).
- Deterministic parametric Poisson bootstrap Westfall–Young ``MaxTAccumulator``
  preserving exact double-strand involution on palindromic masks.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np
from scipy import linalg as la
from scipy import special
from scipy import stats as sp_stats

from damask import counting, ipf, priors, stats
from damask.masks import build_rc_word_perm
from damask.types import (
    ALPHABET_SIZE,
    BASE_C,
    BASE_G,
    BlockCountTables,
    Corpus,
    IPFResult,
    Mask,
    MaskCountTable,
    MaskTestResult,
    MaxTAccumulator,
    NullSpaceFisher,
    WordScanTable,
)

_LEVERAGE_GUARD: float = 1e-10
_BLOCK_WEIGHT_TOL: float = 1e-12


# ---------------------------------------------------------------------------
# Block-variance result dataclass
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class BlockVarianceResult:
    """Per-word block-jackknife variance and calibrated z/p statistics."""

    var_emp: np.ndarray        # float64, shape (4**r,)
    var_nom: np.ndarray        # float64, shape (4**r,)
    design_effect: np.ndarray  # float64, shape (4**r,)
    z_calibrated: np.ndarray   # float64, shape (4**r,)
    p_calibrated: np.ndarray   # float64, shape (4**r,)
    n_blocks: int
    effective_blocks: float
    df_t: float | None = None
    v_mat: np.ndarray | None = None  # float64, shape (d_eff, B) for O(d_eff*B) template JK


# ---------------------------------------------------------------------------
# Internal validation & shared math helpers
# ---------------------------------------------------------------------------
def _norm_two_sided_p(z: np.ndarray) -> np.ndarray:
    """Accurate two-sided normal p-value 2 * Phi(-|z|) = erfc(|z| / sqrt(2))."""
    return np.asarray(special.erfc(np.abs(z) / math.sqrt(2.0)), dtype=np.float64)


def _t_two_sided_p(t_vals: np.ndarray, df: float) -> np.ndarray:
    """Two-sided Student-t p-value 2 * P(T_{df} >= |t|) with finite df >= 1."""
    df_safe = max(float(df), 1.0)
    return np.asarray(2.0 * sp_stats.t.sf(np.abs(t_vals), df=df_safe), dtype=np.float64)


def _cell_deviance(obs: np.ndarray, exp: np.ndarray, active: np.ndarray) -> np.ndarray:
    """Element-wise single-cell Poisson deviance 2[n log(n/m) - (n - m)] >= 0."""
    out = np.zeros_like(obs, dtype=np.float64)
    pos_act = active & (obs > 0.0)
    zero_act = active & (obs <= 0.0)
    out[zero_act] = np.maximum(0.0, 2.0 * exp[zero_act])
    bad = pos_act & (exp <= 0.0)
    out[bad] = np.inf
    good = pos_act & (exp > 0.0)
    if np.any(good):
        o = obs[good]
        e = exp[good]
        out[good] = np.maximum(0.0, 2.0 * (o * np.log(o / e) - (o - e)))
    return out


def _validate_block_inputs(
    table: MaskCountTable,
    block_tables: BlockCountTables,
    expected: np.ndarray,
    fisher: NullSpaceFisher | None = None,
) -> tuple[np.ndarray, float, float, bool]:
    """Validate table/block/IPF/Fisher compatibility and compute block weights.

    Returns ``(weights, c_w, effective_blocks, is_pal_both)``.
    """
    if table.label_levels is not None:
        raise ValueError("Expected a background MaskCountTable (label_levels=None)")
    if block_tables.mask != table.mask:
        raise ValueError(
            f"block_tables.mask {block_tables.mask.positions} != table.mask {table.mask.positions}"
        )
    if block_tables.strand_mode != table.strand_mode:
        raise ValueError(
            f"block_tables.strand_mode {block_tables.strand_mode!r} != "
            f"table.strand_mode {table.strand_mode!r}"
        )
    if expected.shape != table.counts.shape:
        raise ValueError(
            f"expected shape {expected.shape} != table.counts shape {table.counts.shape}"
        )

    is_pal_both = bool(table.mask.is_palindromic and table.strand_mode == "both")
    if fisher is not None:
        if fisher.is_palindromic_both_strand != is_pal_both:
            raise ValueError(
                "fisher.is_palindromic_both_strand does not match "
                "(table.mask.is_palindromic and table.strand_mode == 'both')"
            )
        if fisher.active_mask.size != table.counts.size:
            raise ValueError(
                f"fisher.active_mask size {fisher.active_mask.size} != {table.counts.size}"
            )

    n_blocks = block_tables.n_blocks
    if n_blocks < 2:
        raise ValueError(f"Block calibration requires at least 2 blocks, got {n_blocks}")

    bw = np.asarray(block_tables.block_windows, dtype=np.float64)
    total_w = float(bw.sum())
    if total_w <= 0.0 or not math.isfinite(total_w):
        raise ValueError(f"block_windows must have positive finite sum, got {total_w}")

    weights = bw / total_w
    sum_w2 = float(np.dot(weights, weights))
    one_minus_sum_w2 = 1.0 - sum_w2
    if one_minus_sum_w2 <= _BLOCK_WEIGHT_TOL:
        raise ValueError(
            f"Degenerate block weights (1 - sum(w_b^2) = {one_minus_sum_w2:.3e} <= 0); "
            "need at least 2 non-empty blocks"
        )

    c_w = 1.0 / one_minus_sum_w2
    effective_blocks = 1.0 / sum_w2
    return weights, c_w, effective_blocks, is_pal_both


def _compute_centered_block_scores(
    block_tables: BlockCountTables,
    expected: np.ndarray,
    fisher: NullSpaceFisher,
    weights: np.ndarray,
) -> np.ndarray:
    """Project block counts onto dual null-space scores ``U_tilde`` in one BLAS ``dgemm``.

    Computes ``u_b = B_+^T W_+^{-1} n_b^+`` (casting ``block_counts`` to ``float64``
    first so ``uint32`` subtraction never occurs) and centres across blocks as
    ``u_tilde_b = u_b - w_b * sum_j u_j`` (exact row sums equal to zero).

    Returns ``U_tilde`` of shape ``(effective_df, n_blocks)``.
    """
    n_blocks = block_tables.n_blocks
    n_cells = int(expected.size)
    active = fisher.active_mask
    m_pos = np.asarray(expected, dtype=np.float64).ravel()[active]
    if np.any(m_pos <= 0.0):
        raise ValueError("Active cells in fisher.active_mask must have strictly positive expected counts")

    # Cast int32/uint32 block counts to float64 before any arithmetic.
    bc_pos = np.asarray(block_tables.block_counts, dtype=np.float64).reshape(n_blocks, n_cells)[
        :, active
    ]
    weighted_basis = np.ascontiguousarray(fisher.eff_basis / m_pos[:, None], dtype=np.float64)

    # Single BLAS dgemm: (d, |S_+|) @ (|S_+|, B) -> (d, B)
    u_mat = weighted_basis.T @ bc_pos.T
    u_tot = np.sum(u_mat, axis=1)
    u_tilde = u_mat - np.outer(u_tot, weights)
    return u_tilde


def _build_word_scan_table_from_cmh(
    mask: Mask,
    strand_mode: Literal["single", "both"],
    obs_sum: np.ndarray,
    exp_sum: np.ndarray,
    resid_sum: np.ndarray,
    var_sum: np.ndarray,
    *,
    mask_idx: int,
    test_kind: str,
) -> WordScanTable:
    """Assemble a ``WordScanTable`` from accumulated CMH residuals and variances."""
    r = mask.order
    n_cells = ALPHABET_SIZE ** r
    is_pal_both = bool(mask.is_palindromic and strand_mode == "both")
    rc_perm = build_rc_word_perm(r).astype(np.intp)
    codes_all = np.arange(n_cells, dtype=np.intp)
    is_self_conj_all = rc_perm == codes_all
    sel = np.flatnonzero(codes_all <= rc_perm) if is_pal_both else codes_all

    pos_exp = exp_sum > 0.0
    lev_all = np.zeros(n_cells, dtype=np.float64)
    lev_all[pos_exp] = var_sum[pos_exp] / exp_sum[pos_exp]

    identifiable = pos_exp & (var_sum > 0.0) & (lev_all > _LEVERAGE_GUARD)

    z_all = np.full(n_cells, np.nan, dtype=np.float64)
    z_all[identifiable] = resid_sum[identifiable] / np.sqrt(var_sum[identifiable])
    p_all = np.full(n_cells, np.nan, dtype=np.float64)
    p_all[identifiable] = _norm_two_sided_p(z_all[identifiable])

    score_scale = np.where(is_pal_both & is_self_conj_all, 2.0, 1.0)
    delta_all = np.full(n_cells, np.nan, dtype=np.float64)
    se_all = np.full(n_cells, np.nan, dtype=np.float64)
    delta_all[identifiable] = (
        score_scale[identifiable] * resid_sum[identifiable] / var_sum[identifiable]
    )
    se_all[identifiable] = score_scale[identifiable] / np.sqrt(var_sum[identifiable])
    delta_boundary_all = (~identifiable) | (obs_sum <= 0.0)

    d_cell = _cell_deviance(obs_sum, exp_sum, pos_exp)
    if is_pal_both:
        d_bound_all = np.where(
            is_self_conj_all,
            0.5 * d_cell,
            0.5 * (d_cell + d_cell[rc_perm]),
        )
    else:
        d_bound_all = d_cell

    kirkwood_sel = (
        stats.kirkwood_log_ratio_all(obs_sum.reshape((ALPHABET_SIZE,) * r), pseudocount=0.5)
        .ravel()[sel]
        .copy()
    )

    n_rows = int(sel.size)
    word_dtype = np.uint16 if r <= 8 else np.uint32
    test_kind_arr = np.full(n_rows, test_kind, dtype=object)
    test_kind_arr[~identifiable[sel]] = "non_identifiable"
    return WordScanTable(
        mask_idx=np.full(n_rows, int(mask_idx), dtype=np.int32),
        order=np.full(n_rows, r, dtype=np.uint8),
        word_code=sel.astype(word_dtype),
        obs=obs_sum[sel].copy(),
        exp=exp_sum[sel].copy(),
        delta_hat=delta_all[sel].copy(),
        delta_is_boundary=delta_boundary_all[sel].copy(),
        se_delta=se_all[sel].copy(),
        kirkwood_log_ratio=kirkwood_sel,
        z_score=z_all[sel].copy(),
        g2_1=np.full(n_rows, np.nan, dtype=np.float64),
        deviance_bound=d_bound_all[sel].copy(),
        leverage_1_minus_h=lev_all[sel].copy(),
        p_value=p_all[sel].copy(),
        p_min_tarone=np.full(n_rows, np.nan, dtype=np.float64),
        peel_step=np.zeros(n_rows, dtype=np.int16),
        is_self_conjugate=is_self_conj_all[sel].copy(),
        test_kind=test_kind_arr,
        alias_group=np.full(n_rows, -1, dtype=np.int32),
    )


# ---------------------------------------------------------------------------
# 1. Linearised Block-Jackknife Variance
# ---------------------------------------------------------------------------
def block_jackknife_variance(
    table: MaskCountTable,
    block_tables: BlockCountTables,
    ipf_res: IPFResult,
    fisher: NullSpaceFisher,
    *,
    rc_word_perm: np.ndarray | None = None,
    min_blocks_warn: int = 20,
) -> BlockVarianceResult:
    """Compute linearised block-jackknife per-word variance in one BLAS ``dgemm``.

    Uses exact unequal-block-length weights ``w_b = N_b / N`` with unbiased
    scaling ``c_w = 1 / (1 - sum(w_b^2))`` (reducing to ``B / (B - 1)`` for
    equal-length blocks). Calibrated p-values use the finite-sample Student-t
    reference ``t_{df_t}`` with ``df_t = max(effective_blocks - 1, 1)`` rather
    than ``N(0, 1)`` to prevent severe Holm-scale tail inflation (``P3-C1``).
    Non-identifiable cells emit ``NaN``.

    On palindromic double-strand tables (``fisher.is_palindromic_both_strand``),
    ``n_both`` already satisfies ``Cov(n_both) = W_both (I + P_tau)`` while
    ``fisher.eff_basis`` lies in ``V_+``, so ``Cov(u_tot) = 2 F`` and
    ``c_w * sum_b R_b^2`` directly estimates ``2 diag(B_+ F^{-1} B_+^T) ==
    fisher.diag_var`` with no extra factor of 2.
    """
    expected = np.asarray(ipf_res.expected, dtype=np.float64)
    weights, c_w, eff_blocks, _ = _validate_block_inputs(table, block_tables, expected, fisher)

    n_cells = int(table.counts.size)
    if rc_word_perm is not None:
        rc_arr = np.asarray(rc_word_perm, dtype=np.intp).ravel()
        if rc_arr.size != n_cells:
            raise ValueError(f"rc_word_perm length {rc_arr.size} != {n_cells}")

    obs_flat = np.asarray(table.counts, dtype=np.float64).ravel()
    exp_flat = expected.ravel()
    var_nom = np.asarray(fisher.diag_var, dtype=np.float64).copy()
    var_emp = np.zeros(n_cells, dtype=np.float64)
    v_mat_out: np.ndarray | None = None

    if fisher.effective_df > 0 and np.any(fisher.active_mask):
        u_tilde = _compute_centered_block_scores(block_tables, expected, fisher, weights)
        v_mat = la.cho_solve((fisher.chol_inv_fisher, True), u_tilde, check_finite=False)
        v_mat_out = v_mat
        r_mat = fisher.eff_basis @ v_mat
        var_emp[fisher.active_mask] = c_w * np.einsum("ij,ij->i", r_mat, r_mat)

    design_effect = np.ones(n_cells, dtype=np.float64)
    pos_exp = fisher.active_mask & (exp_flat > 0.0)
    lev = np.zeros(n_cells, dtype=np.float64)
    lev[pos_exp] = var_nom[pos_exp] / exp_flat[pos_exp]
    pos_nom = pos_exp & (var_nom > 0.0) & (lev > _LEVERAGE_GUARD)
    design_effect[pos_nom] = var_emp[pos_nom] / var_nom[pos_nom]

    df_t = max(float(eff_blocks) - 1.0, 1.0)
    if eff_blocks < float(min_blocks_warn) - 1e-9:
        warnings.warn(
            f"Block jackknife has only effective_blocks={eff_blocks:.1f} (< {min_blocks_warn}); "
            f"tail p-values use t_{df_t:.1f} and may have low power or high variance.",
            UserWarning,
            stacklevel=2,
        )

    z_cal = np.full(n_cells, np.nan, dtype=np.float64)
    p_cal = np.full(n_cells, np.nan, dtype=np.float64)
    identifiable = pos_nom & (var_emp > 0.0)
    if np.any(identifiable):
        z_cal[identifiable] = (obs_flat[identifiable] - exp_flat[identifiable]) / np.sqrt(
            var_emp[identifiable]
        )
        p_cal[identifiable] = _t_two_sided_p(z_cal[identifiable], df=df_t)

    return BlockVarianceResult(
        var_emp=var_emp,
        var_nom=var_nom,
        design_effect=design_effect,
        z_calibrated=z_cal,
        p_calibrated=p_cal,
        n_blocks=block_tables.n_blocks,
        effective_blocks=eff_blocks,
        df_t=df_t,
        v_mat=v_mat_out,
    )


# ---------------------------------------------------------------------------
# 2. Leave-One-Block-Out E3 IPF Variance Diagnostic (S2 / Pierce 1982)
# ---------------------------------------------------------------------------
def loo_ipf_e3_variance(
    table: MaskCountTable,
    block_tables: BlockCountTables,
    kmer_blocks: np.ndarray,
    *,
    pseudocount: float = 0.5,
    use_stationary: bool = True,
) -> dict[str, Any]:
    """Compare fixed-``q_hat`` vs LOO-``q^{(-b)}`` residual variance for ``E3`` (Pierce 1982).

    Leaves out each block ``b`` in turn from both ``block_tables`` and
    ``kmer_blocks``, fits ``IPF(n^{(-b)}; q_hat)`` (fixed prior) and
    ``IPF(n^{(-b)}; q^{(-b)})`` (re-estimated Markov prior) via ``ipf.ipf_batch``,
    and computes exact weighted leave-one-block-out jackknife variances and
    expected ``G^2`` traces.
    """
    if pseudocount < 0.0 or not math.isfinite(pseudocount):
        raise ValueError(f"pseudocount must be finite and >= 0, got {pseudocount}")

    mask = table.mask
    r = mask.order
    n_cells = ALPHABET_SIZE ** r
    n_blocks = block_tables.n_blocks

    # Validate table/block compatibility via dummy expected shape.
    weights, c_w, eff_blocks, is_pal_both = _validate_block_inputs(
        table, block_tables, np.asarray(table.counts, dtype=np.float64), fisher=None
    )

    m_ord = priors.markov_order_for_mask(mask)
    kb_f64 = np.asarray(kmer_blocks, dtype=np.float64)
    if kb_f64.ndim < 1 or kb_f64.shape[0] != n_blocks:
        raise ValueError(
            f"kmer_blocks leading dimension {kb_f64.shape[0] if kb_f64.ndim >= 1 else 0} "
            f"must match n_blocks={n_blocks}"
        )
    if m_ord >= 1:
        expected_kshape = (n_blocks,) + (ALPHABET_SIZE,) * (m_ord + 1)
        if kb_f64.shape != expected_kshape:
            raise ValueError(
                f"Expected kmer_blocks shape {expected_kshape} for Markov order m={m_ord}, "
                f"got {kb_f64.shape}"
            )
    if not np.all(np.isfinite(kb_f64)) or np.any(kb_f64 < 0.0):
        raise ValueError("kmer_blocks must be finite and non-negative")

    bc_f64 = np.asarray(block_tables.block_counts, dtype=np.float64)
    n_tot = bc_f64.sum(axis=0)
    n_loo = n_tot[None, ...] - bc_f64  # shape (B,) + (4,)*r, strictly >= 0

    if m_ord == 0:
        q_full = priors.uniform_prior(r, ALPHABET_SIZE)
        q_loo_batch: np.ndarray | None = None
    else:
        k_tot = kb_f64.sum(axis=0)
        q_full = priors.markov_prior_for_mask(
            mask,
            k_tot,
            pseudocount=pseudocount,
            strand_mode=table.strand_mode,
            use_stationary=use_stationary,
        )
        q_loo_batch = np.empty((n_blocks,) + (ALPHABET_SIZE,) * r, dtype=np.float64)
        for b in range(n_blocks):
            q_loo_batch[b] = priors.markov_prior_for_mask(
                mask,
                k_tot - kb_f64[b],
                pseudocount=pseudocount,
                strand_mode=table.strand_mode,
                use_stationary=use_stationary,
            )

    ipf_full = ipf.ipf(
        n_tot,
        prior=q_full,
        compute_diagnostics=False,
        return_log_potentials=False,
    )
    total_n = float(n_tot.sum())
    zero_tol = (
        1e-11 * total_n / n_cells
        if (ipf_full.has_boundary_zeros and total_n > 0.0)
        else 0.0
    )
    fisher_full = stats.build_null_space_fisher(
        ipf_full.expected,
        is_palindromic_both_strand=is_pal_both,
        zero_tol=zero_tol,
    )
    t1_full = stats.test_mask_t1(table, ipf_full, fisher=fisher_full)

    exp_fixed_loo, _, conv_fixed, _ = ipf.ipf_batch(n_loo, priors_batch=q_full)
    if m_ord == 0:
        exp_reest_loo = exp_fixed_loo
        conv_loo = conv_fixed
    else:
        exp_reest_loo, _, conv_loo, _ = ipf.ipf_batch(n_loo, priors_batch=q_loo_batch)

    r_full = (n_tot - ipf_full.expected).ravel()
    r_fixed_loo = (n_loo - exp_fixed_loo).reshape(n_blocks, n_cells)
    r_reest_loo = (n_loo - exp_reest_loo).reshape(n_blocks, n_cells)

    # Exact degree-1 / degree-0 LOO jackknife influence vectors:
    # psi_b = (1 - w_b) * r_full - r^{(-b)}, then weight-centred to zero sum.
    psi_fixed = (1.0 - weights[:, None]) * r_full[None, :] - r_fixed_loo
    psi_loo = (1.0 - weights[:, None]) * r_full[None, :] - r_reest_loo
    psi_fixed = psi_fixed - np.outer(weights, np.sum(psi_fixed, axis=0))
    psi_loo = psi_loo - np.outer(weights, np.sum(psi_loo, axis=0))

    active = fisher_full.active_mask
    var_fixed = np.zeros(n_cells, dtype=np.float64)
    var_loo = np.zeros(n_cells, dtype=np.float64)
    var_fixed[active] = c_w * np.sum(psi_fixed[:, active] ** 2, axis=0)
    var_loo[active] = c_w * np.sum(psi_loo[:, active] ** 2, axis=0)

    ratio_loo_to_fixed = np.ones(n_cells, dtype=np.float64)
    pos_vf = active & (var_fixed > 0.0)
    ratio_loo_to_fixed[pos_vf] = var_loo[pos_vf] / var_fixed[pos_vf]

    mean_ratio = float(np.mean(ratio_loo_to_fixed[pos_vf])) if np.any(pos_vf) else 1.0

    # Jackknife-estimated E[G^2] under fixed-q_hat vs LOO-q^{(-b)}.
    if np.any(active):
        m_pos = ipf_full.expected.ravel()[active]
        scale_g2 = 0.5 * c_w if is_pal_both else c_w
        mean_g2_fixed = float(scale_g2 * np.sum((psi_fixed[:, active] ** 2) / m_pos[None, :]))
        mean_g2_loo = float(scale_g2 * np.sum((psi_loo[:, active] ** 2) / m_pos[None, :]))
    else:
        mean_g2_fixed = 0.0
        mean_g2_loo = 0.0

    g2_ratio = float(mean_g2_loo / mean_g2_fixed) if mean_g2_fixed > 0.0 else 1.0

    return {
        "var_fixed": var_fixed,
        "var_loo": var_loo,
        "var_nom": fisher_full.diag_var.copy(),
        "ratio_loo_to_fixed": ratio_loo_to_fixed,
        "mean_ratio_loo_to_fixed": mean_ratio,
        "mean_g2_fixed": mean_g2_fixed,
        "mean_g2_loo": mean_g2_loo,
        "g2_ratio_loo_to_fixed": g2_ratio,
        "g2_full": float(t1_full.g2),
        "df": int(t1_full.df),
        "markov_order": int(m_ord),
        "n_blocks": int(n_blocks),
        "effective_blocks": float(eff_blocks),
        "all_converged": bool(ipf_full.converged and np.all(conv_fixed) and np.all(conv_loo)),
    }


# ---------------------------------------------------------------------------
# 3. Wishart-Safe Rao-Scott Scaling for T1
# ---------------------------------------------------------------------------
def rao_scott_scale_t1(
    t1_res: MaskTestResult,
    table: MaskCountTable,
    block_tables: BlockCountTables,
    fisher: NullSpaceFisher,
    *,
    order: Literal["auto", 1, 2] = "auto",
    min_nu_second_order: float = 10.0,
) -> MaskTestResult:
    """Apply Wishart-safe 1st- or 2nd-order Rao–Scott variance scaling to ``T1``.

    - Centres block dual scores with unequal-block weights ``w_b = N_b / N``
      and unbiased scaling ``c_w = 1 / (1 - sum(w_b^2))``.
    - On palindromic double-strand tables, divides ``M`` by ``2.0`` because
      ``Cov(u_tot) = 2 F`` on ``V_+`` while ``t1_res.g2`` is already halved
      (so ``E[M] = I_{d_+(r)}`` under i.i.d. data).
    - Uses **1st-order Rao–Scott** (``c = tr(M) / d``, ``df_eff = d``) when
      ``order == 1``, or when ``order == "auto"`` and ``nu = B_eff - 1 < min_nu_second_order``
      (default ``10.0``), or when ``nu <= 1``.
    - Uses **2nd-order Satterthwaite with unbiased Wishart U-statistic** when
      ``order == 2`` (with ``nu > 1``) or (``order == "auto"`` and ``nu >= min_nu_second_order``):
      ``tr_L2 = (nu^2 / ((nu - 1) * (nu + 2))) * (tr(M^2) - tr(M)^2 / nu)``,
      floored at the Cauchy–Schwarz bound ``tr(M)^2 / d`` so ``df_eff <= d``.
    """
    if order not in ("auto", 1, 2):
        raise ValueError(f"order must be 'auto', 1, or 2; got {order!r}")
    if t1_res.mask != table.mask:
        raise ValueError(
            f"t1_res.mask {t1_res.mask.positions} != table.mask {table.mask.positions}"
        )

    expected = np.asarray(t1_res.ipf.expected, dtype=np.float64)
    weights, c_w, eff_blocks, is_pal_both = _validate_block_inputs(
        table, block_tables, expected, fisher
    )

    d = int(fisher.effective_df)
    if t1_res.df <= 0 or d <= 0 or not math.isfinite(t1_res.g2):
        return MaskTestResult(
            mask=t1_res.mask,
            g2=t1_res.g2,
            df=t1_res.df,
            p_value=t1_res.p_value,
            rs_scale=1.0,
            df_eff=float(t1_res.df),
            ipf=t1_res.ipf,
        )

    u_tilde = _compute_centered_block_scores(block_tables, expected, fisher, weights)
    # Solve L Z = U_tilde so Z Z^T = L^{-1} U_tilde U_tilde^T L^{-T}.
    z_mat = la.solve_triangular(fisher.chol_inv_fisher, u_tilde, lower=True, check_finite=False)

    # On palindromic double-strand tables, E[c_w Z Z^T] = 2 I_{d_+} under i.i.d.
    # while t1_res.g2 is already halved by test_mask_t1 -> divide M by 2.0.
    scale = (0.5 * c_w) if is_pal_both else c_w
    m_mat = scale * (z_mat @ z_mat.T)

    tr_m = float(np.trace(m_mat))
    if not math.isfinite(tr_m) or tr_m <= 0.0:
        return MaskTestResult(
            mask=t1_res.mask,
            g2=t1_res.g2,
            df=t1_res.df,
            p_value=t1_res.p_value,
            rs_scale=1.0,
            df_eff=float(d),
            ipf=t1_res.ipf,
        )

    nu = eff_blocks - 1.0
    use_first_order = (
        (order == 1)
        or (order == "auto" and nu < float(min_nu_second_order))
        or (nu <= 1.0)
    )

    if use_first_order:
        c = tr_m / float(d)
        df_eff = float(d)
    else:
        tr_m2 = float(np.sum(m_mat * m_mat))
        u_factor = (nu * nu) / ((nu - 1.0) * (nu + 2.0))
        tr_l2_raw = u_factor * (tr_m2 - (tr_m * tr_m) / nu)
        tr_l2_floor = (tr_m * tr_m) / float(d)
        tr_l2 = max(tr_l2_raw, tr_l2_floor)
        c = tr_l2 / tr_m
        df_eff = (tr_m * tr_m) / tr_l2

    if not math.isfinite(c) or c <= 0.0 or not math.isfinite(df_eff) or df_eff <= 0.0:
        return MaskTestResult(
            mask=t1_res.mask,
            g2=t1_res.g2,
            df=t1_res.df,
            p_value=t1_res.p_value,
            rs_scale=1.0,
            df_eff=float(d),
            ipf=t1_res.ipf,
        )

    p_val = float(sp_stats.chi2.sf(max(0.0, t1_res.g2 / c), df_eff))
    return MaskTestResult(
        mask=t1_res.mask,
        g2=t1_res.g2,
        df=t1_res.df,
        p_value=p_val,
        rs_scale=float(c),
        df_eff=float(df_eff),
        ipf=t1_res.ipf,
    )


# ---------------------------------------------------------------------------
# 4. Compositional (GC) Stratified CMH Scan
# ---------------------------------------------------------------------------
def _subset_corpus_by_seq_indices(corpus: Corpus, seq_indices: np.ndarray) -> Corpus:
    """Build a contiguous CSR sub-``Corpus`` containing the selected sequences."""
    idx_list = [int(i) for i in seq_indices]
    if not idx_list:
        return Corpus(
            concat_bases=np.empty(0, dtype=np.uint8),
            offsets=np.zeros(1, dtype=np.int64),
            seq_ids=(),
            strand_mode=corpus.strand_mode,
        )
    parts = [corpus.seq_view(i) for i in idx_list]
    lengths = np.array([len(p) for p in parts], dtype=np.int64)
    offsets = np.empty(len(parts) + 1, dtype=np.int64)
    offsets[0] = 0
    np.cumsum(lengths, out=offsets[1:])
    concat = np.ascontiguousarray(np.concatenate(parts), dtype=np.uint8)
    seq_ids = tuple(corpus.seq_ids[i] for i in idx_list)
    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=seq_ids,
        strand_mode=corpus.strand_mode,
    )


def _chunk_corpus_for_gc(corpus: Corpus, n_strata: int, min_span: int) -> Corpus:
    """Split a corpus with few long contigs into fixed-size chunks for GC binning."""
    total_valid_len = int(corpus.total_bases)
    target_chunks = max(8 * n_strata, 32)
    chunk_len = max(min_span * 4, min(10_000, max(100, total_valid_len // target_chunks)))

    parts: list[np.ndarray] = []
    ids: list[str] = []
    for i in range(corpus.n_seqs):
        seq = corpus.seq_view(i)
        seq_len = len(seq)
        if seq_len < min_span:
            continue
        if seq_len <= chunk_len:
            parts.append(seq)
            ids.append(f"{corpus.seq_ids[i]}_c0")
            continue
        start = 0
        c_idx = 0
        while start < seq_len:
            end = start + chunk_len
            if seq_len - end < min_span:
                end = seq_len
            parts.append(seq[start:end])
            ids.append(f"{corpus.seq_ids[i]}_c{c_idx}")
            c_idx += 1
            start = end

    if not parts:
        return Corpus(
            concat_bases=np.empty(0, dtype=np.uint8),
            offsets=np.zeros(1, dtype=np.int64),
            seq_ids=(),
            strand_mode=corpus.strand_mode,
        )

    lengths = np.array([len(p) for p in parts], dtype=np.int64)
    offsets = np.empty(len(parts) + 1, dtype=np.int64)
    offsets[0] = 0
    np.cumsum(lengths, out=offsets[1:])
    concat = np.ascontiguousarray(np.concatenate(parts), dtype=np.uint8)
    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=tuple(ids),
        strand_mode=corpus.strand_mode,
    )


def _sequence_gc_fractions(corpus: Corpus) -> np.ndarray:
    """Compute per-sequence GC fraction among valid ``{A, C, G, T}`` bases."""
    n = corpus.n_seqs
    gc = np.full(n, 0.5, dtype=np.float64)
    for i in range(n):
        seq = corpus.seq_view(i)
        valid = seq < ALPHABET_SIZE
        n_val = int(np.count_nonzero(valid))
        if n_val > 0:
            n_gc = int(np.count_nonzero((seq == BASE_C) | (seq == BASE_G)))
            gc[i] = float(n_gc) / float(n_val)
    return gc


def _chunk_corpus_to_window(corpus: Corpus, window_bp: int, min_span: int) -> Corpus:
    """Split any sequence longer than ``window_bp`` into non-overlapping GC windows."""
    chunk_len = max(int(min_span) * 4, int(window_bp))
    parts: list[np.ndarray] = []
    ids: list[str] = []
    for i in range(corpus.n_seqs):
        seq = corpus.seq_view(i)
        seq_len = len(seq)
        if seq_len < min_span:
            continue
        if seq_len <= chunk_len:
            parts.append(seq)
            ids.append(corpus.seq_ids[i])
            continue
        start = 0
        c_idx = 0
        while start < seq_len:
            end = start + chunk_len
            if seq_len - end < min_span:
                end = seq_len
            parts.append(seq[start:end])
            ids.append(f"{corpus.seq_ids[i]}_c{c_idx}")
            c_idx += 1
            start = end

    if not parts:
        return Corpus(
            concat_bases=np.empty(0, dtype=np.uint8),
            offsets=np.zeros(1, dtype=np.int64),
            seq_ids=(),
            strand_mode=corpus.strand_mode,
        )

    lengths = np.array([len(p) for p in parts], dtype=np.int64)
    offsets = np.empty(len(parts) + 1, dtype=np.int64)
    offsets[0] = 0
    np.cumsum(lengths, out=offsets[1:])
    concat = np.ascontiguousarray(np.concatenate(parts), dtype=np.uint8)
    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=tuple(ids),
        strand_mode=corpus.strand_mode,
    )


def _equal_width_gc_bins(values: np.ndarray, n_strata: int) -> np.ndarray:
    """Assign each entry in ``values`` to a bounded-width GC stratum ``0 .. K-1``.

    Uses outlier-resistant ``[q_01, q_99]`` range bounds (or ``[min, max]`` for
    small corpora) partitioned into ``n_strata`` equal-width intervals. Bounding
    within-stratum GC width limits ``Var(GC | stratum)`` and cleanly separates
    bimodal GC mixtures even under imbalanced mixture weights.
    """
    if n_strata <= 1 or values.size == 0:
        return np.zeros(values.size, dtype=np.int32)
    v_min = float(np.min(values))
    v_max = float(np.max(values))
    if v_max <= v_min:
        return np.zeros(values.size, dtype=np.int32)

    if values.size >= 20:
        lo, hi = (float(x) for x in np.quantile(values, [0.01, 0.99]))
        if hi <= lo:
            lo, hi = v_min, v_max
    else:
        lo, hi = v_min, v_max

    inner_edges = np.linspace(lo, hi, n_strata + 1, dtype=np.float64)[1:-1]
    inner_edges = np.unique(inner_edges)
    inner_edges = inner_edges[(inner_edges > v_min) & (inner_edges < v_max)]
    if inner_edges.size == 0:
        mid = 0.5 * (v_min + v_max)
        return (values > mid).astype(np.int32)
    return np.searchsorted(inner_edges, values, side="right").astype(np.int32)


# Backwards-compatible alias for earlier callers/tests.
_quantile_bin_indices = _equal_width_gc_bins


def stratified_cmh_scan(
    corpus: Corpus,
    mask: Mask,
    *,
    n_strata: int = 8,
    gc_window_bp: int | None = 5_000,
    use_existing_strata: bool = True,
    prior_mode: Literal["E2", "E3"] = "E2",
    pseudocount: float = 0.5,
    min_stratum_windows: int = 32,
    mask_idx: int = 0,
) -> WordScanTable:
    """Run a composition-stratified Cochran–Mantel–Haenszel (CMH) score scan.

    Uses ``corpus.strata`` when present and ``use_existing_strata=True``;
    otherwise automatically chunks sequences longer than ``gc_window_bp``
    (default ``5_000`` bp, ``P3-M1``) before assigning equal-width GC bins on
    ``[q_01, q_99]``. For ``prior_mode="E3"`` under ``strand_mode="both"``,
    uses the strand-mixture-aware prior (``P3-M2``).
    """
    if isinstance(n_strata, bool) or not isinstance(n_strata, (int, np.integer)) or n_strata < 1:
        raise ValueError(f"n_strata must be an integer >= 1, got {n_strata!r}")
    if prior_mode not in ("E2", "E3"):
        raise ValueError(f"prior_mode must be 'E2' or 'E3', got {prior_mode!r}")
    if pseudocount < 0.0 or not math.isfinite(pseudocount):
        raise ValueError(f"pseudocount must be finite and >= 0, got {pseudocount}")
    if (
        isinstance(min_stratum_windows, bool)
        or not isinstance(min_stratum_windows, (int, np.integer))
        or min_stratum_windows < 1
    ):
        raise ValueError(
            f"min_stratum_windows must be an integer >= 1, got {min_stratum_windows!r}"
        )

    n_strata_i = int(n_strata)
    r = mask.order
    n_cells = ALPHABET_SIZE ** r
    is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
    rc_perm = build_rc_word_perm(r).astype(np.intp)

    # Partition corpus into sub-corpora by stratum.
    strata_corpora: list[Corpus] = []
    if use_existing_strata and corpus.strata is not None:
        unique_strata = np.unique(corpus.strata)
        for s_val in unique_strata:
            idx = np.flatnonzero(corpus.strata == s_val)
            strata_corpora.append(_subset_corpus_by_seq_indices(corpus, idx))
    elif n_strata_i == 1:
        strata_corpora.append(corpus)
    else:
        if gc_window_bp is not None and int(gc_window_bp) >= 1:
            work_corpus = _chunk_corpus_to_window(corpus, int(gc_window_bp), mask.span)
        elif corpus.n_seqs < n_strata_i:
            work_corpus = _chunk_corpus_for_gc(corpus, n_strata_i, mask.span)
        else:
            work_corpus = corpus
        if work_corpus.n_seqs > 0:
            gc_vals = _sequence_gc_fractions(work_corpus)
            bin_ids = _equal_width_gc_bins(gc_vals, n_strata_i)
            for b_id in np.unique(bin_ids):
                idx = np.flatnonzero(bin_ids == b_id)
                strata_corpora.append(_subset_corpus_by_seq_indices(work_corpus, idx))

    obs_sum = np.zeros(n_cells, dtype=np.float64)
    exp_sum = np.zeros(n_cells, dtype=np.float64)
    resid_sum = np.zeros(n_cells, dtype=np.float64)
    var_sum = np.zeros(n_cells, dtype=np.float64)

    m_ord = priors.markov_order_for_mask(mask) if prior_mode == "E3" else 0

    for sub_corpus in strata_corpora:
        tbl_g = counting.count_mask(sub_corpus, mask)
        if tbl_g.n_windows < int(min_stratum_windows):
            continue

        if prior_mode == "E3" and m_ord >= 1:
            sub_single = (
                sub_corpus
                if sub_corpus.strand_mode == "single"
                else Corpus(
                    concat_bases=sub_corpus.concat_bases,
                    offsets=sub_corpus.offsets,
                    seq_ids=sub_corpus.seq_ids,
                    strand_mode="single",
                )
            )
            kmer_g_single = counting.count_contiguous_kmers(sub_single, m_ord + 1)
            q_g: np.ndarray | None = priors.markov_mixture_prior_for_mask(
                mask,
                kmer_g_single,
                pseudocount=pseudocount,
                strand_mode=corpus.strand_mode,
            )
        else:
            q_g = None

        ipf_g = ipf.ipf(
            tbl_g.counts,
            prior=q_g,
            compute_diagnostics=False,
            return_log_potentials=False,
        )
        total_g = float(tbl_g.n_windows)
        zero_tol_g = (
            1e-11 * total_g / n_cells if (ipf_g.has_boundary_zeros and total_g > 0.0) else 0.0
        )
        fisher_g = stats.build_null_space_fisher(
            ipf_g.expected,
            is_palindromic_both_strand=is_pal_both,
            rc_word_perm=rc_perm,
            zero_tol=zero_tol_g,
        )

        obs_g = np.asarray(tbl_g.counts, dtype=np.float64).ravel()
        exp_g = np.asarray(ipf_g.expected, dtype=np.float64).ravel()
        obs_sum += obs_g
        exp_sum += exp_g
        resid_sum += np.where(fisher_g.active_mask, obs_g - exp_g, 0.0)
        var_sum += fisher_g.diag_var

    return _build_word_scan_table_from_cmh(
        mask,
        corpus.strand_mode,
        obs_sum,
        exp_sum,
        resid_sum,
        var_sum,
        mask_idx=mask_idx,
        test_kind=f"CMH_{prior_mode}",
    )


# ---------------------------------------------------------------------------
# 5. E4 Gap-Stratified CMH Scan
# ---------------------------------------------------------------------------
def e4_gap_stratified_scan(
    corpus: Corpus,
    mask: Mask,
    *,
    e4_max_span: int = 8,
    min_stratum_count: int = 16,
    gc_strata_n: int | None = None,
    gc_window_bp: int | None = 5_000,
    mask_idx: int = 0,
) -> WordScanTable:
    """Run an ``E4`` gap-stratified CMH scan from one contiguous ``span``-mer table.

    Raises ``ValueError`` if ``mask.span > e4_max_span`` (preventing ``4**span``
    OOM). Counts one span-wide ``N``-free contiguous ``mask.span``-mer tensor via
    ``counting.count_contiguous_kmers``, reshapes to ``(4**gaps, 4, ..., 4)``,
    fits all strata with total count ``>= min_stratum_count`` via ``ipf.ipf_batch``,
    and combines scores via CMH (including exact conjugate gap-pair covariance
    under palindromic double-strand counting).

    When ``gc_strata_n`` is an integer ``>= 2`` (or ``corpus.strata`` is set),
    performs **GC × gap** stratified CMH combining across both GC strata and
    gap contexts (``P3-M6``).
    """
    if (
        isinstance(e4_max_span, bool)
        or not isinstance(e4_max_span, (int, np.integer))
        or e4_max_span < 2
    ):
        raise ValueError(f"e4_max_span must be an integer >= 2, got {e4_max_span!r}")
    if (
        isinstance(min_stratum_count, bool)
        or not isinstance(min_stratum_count, (int, np.integer))
        or min_stratum_count < 1
    ):
        raise ValueError(
            f"min_stratum_count must be an integer >= 1, got {min_stratum_count!r}"
        )
    if mask.span > int(e4_max_span):
        raise ValueError(
            f"mask.span={mask.span} exceeds e4_max_span={int(e4_max_span)}; "
            "use E3 Markov prior for larger spans to avoid 4^span memory blowup"
        )

    r = mask.order
    g = mask.gaps
    n_cells = ALPHABET_SIZE ** r
    is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
    rc_perm = build_rc_word_perm(r).astype(np.intp)

    # Build GC sub-corpora when gc_strata_n is requested (P3-M6 composability).
    if gc_strata_n is not None and int(gc_strata_n) >= 2:
        if corpus.strata is not None:
            gc_subs = [
                _subset_corpus_by_seq_indices(corpus, np.flatnonzero(corpus.strata == s_val))
                for s_val in np.unique(corpus.strata)
            ]
        else:
            w_corp = (
                _chunk_corpus_to_window(corpus, int(gc_window_bp), mask.span)
                if (gc_window_bp is not None and int(gc_window_bp) >= 1)
                else corpus
            )
            if w_corp.n_seqs > 0:
                gc_vals = _sequence_gc_fractions(w_corp)
                bin_ids = _equal_width_gc_bins(gc_vals, int(gc_strata_n))
                gc_subs = [
                    _subset_corpus_by_seq_indices(w_corp, np.flatnonzero(bin_ids == b_id))
                    for b_id in np.unique(bin_ids)
                ]
            else:
                gc_subs = []
    else:
        gc_subs = [corpus]

    obs_sum = np.zeros(n_cells, dtype=np.float64)
    exp_sum = np.zeros(n_cells, dtype=np.float64)
    resid_sum = np.zeros(n_cells, dtype=np.float64)
    var_sum = np.zeros(n_cells, dtype=np.float64)

    for sub_c in gc_subs:
        span_counts = counting.count_contiguous_kmers(sub_c, mask.span)
        if g == 0:
            strat_counts = span_counts.reshape((1,) + (ALPHABET_SIZE,) * r)
        else:
            mask_axes = mask.positions
            pos_set = set(mask_axes)
            gap_axes = tuple(ax for ax in range(mask.span) if ax not in pos_set)
            strat_counts = np.ascontiguousarray(
                np.transpose(span_counts, gap_axes + mask_axes).reshape(
                    (ALPHABET_SIZE ** g,) + (ALPHABET_SIZE,) * r
                )
            )

        n_strata_total = strat_counts.shape[0]
        totals = strat_counts.reshape(n_strata_total, n_cells).sum(axis=1)

        if is_pal_both and g > 0:
            rc_gap_perm = build_rc_word_perm(g).astype(np.intp)
            keep_mask = (totals >= int(min_stratum_count)) & (
                np.arange(n_strata_total, dtype=np.intp) <= rc_gap_perm
            )
        else:
            rc_gap_perm = np.arange(n_strata_total, dtype=np.intp)
            keep_mask = totals >= int(min_stratum_count)

        kept_idx = np.flatnonzero(keep_mask)
        if kept_idx.size == 0:
            continue

        batch_counts = strat_counts[kept_idx].astype(np.float64, copy=False)
        exp_batch, _, _, _ = ipf.ipf_batch(batch_counts)

        for local_i, gamma in enumerate(kept_idx.tolist()):
            obs_i = batch_counts[local_i].ravel()
            exp_i = exp_batch[local_i].ravel()
            tot_i = float(obs_i.sum())
            zero_tol_i = 1e-11 * tot_i / n_cells if tot_i > 0.0 else 0.0

            if is_pal_both and g > 0 and int(rc_gap_perm[gamma]) != gamma:
                fisher_i = stats.build_null_space_fisher(
                    exp_batch[local_i],
                    is_palindromic_both_strand=False,
                    zero_tol=zero_tol_i,
                )
                r_i = np.where(fisher_i.active_mask, obs_i - exp_i, 0.0)
                obs_sum += obs_i + obs_i[rc_perm]
                exp_sum += exp_i + exp_i[rc_perm]
                resid_sum += r_i + r_i[rc_perm]

                if fisher_i.effective_df > 0 and np.any(fisher_i.active_mask):
                    z_pos = la.solve_triangular(
                        fisher_i.chol_inv_fisher,
                        fisher_i.eff_basis.T,
                        lower=True,
                        check_finite=False,
                    )
                    z_full = np.zeros((fisher_i.effective_df, n_cells), dtype=np.float64)
                    z_full[:, fisher_i.active_mask] = z_pos
                    z_pair = z_full + z_full[:, rc_perm]
                    var_sum += np.einsum("ij,ij->j", z_pair, z_pair)
            else:
                fisher_i = stats.build_null_space_fisher(
                    exp_batch[local_i],
                    is_palindromic_both_strand=is_pal_both,
                    rc_word_perm=rc_perm if is_pal_both else None,
                    zero_tol=zero_tol_i,
                )
                obs_sum += obs_i
                exp_sum += exp_i
                resid_sum += np.where(fisher_i.active_mask, obs_i - exp_i, 0.0)
                var_sum += fisher_i.diag_var

    return _build_word_scan_table_from_cmh(
        mask,
        corpus.strand_mode,
        obs_sum,
        exp_sum,
        resid_sum,
        var_sum,
        mask_idx=mask_idx,
        test_kind="E4_GC_CMH" if (gc_strata_n is not None and int(gc_strata_n) >= 2) else "E4_CMH",
    )


# ---------------------------------------------------------------------------
# 5b. Stratified Omnibus Mantel-Haenszel Null-Space Quadratic Form (Q_CMH)
# ---------------------------------------------------------------------------
def stratified_q_cmh(
    corpus: Corpus,
    mask: Mask,
    *,
    mode: Literal["gc_cmh", "e4", "e4_gc_cmh"] = "gc_cmh",
    n_strata: int = 8,
    gc_window_bp: int | None = 5_000,
    explainer: Literal["E2", "E3"] = "E2",
    prior_pseudocount: float = 0.5,
    e4_max_span: int = 8,
    min_stratum_count: int = 16,
    block_size: int | None = None,
    max_blocks: int = 256,
    min_nu_second_order: float = 10.0,
    tol: float = 1e-10,
    max_iter: int = 2000,
) -> MaskTestResult:
    """Compute stratified omnibus ``Q_CMH = u_CMH^T Sigma_CMH^+ u_CMH`` (Proposal v0.2 [Q2]).

    Combines mean-zero stratum score vectors ``u_g = B_0^T (n^(g) - m^(g))`` on the
    fixed global canonical basis ``B_0`` (``V_+`` of dimension ``d_+(r)`` on
    palindromic double-strand masks, ``C^{otimes r}`` otherwise) BEFORE squaring,
    avoiding the ``G * d`` df inflation of summing stratum-level ``G^2_g`` tests.

    Optionally applies 2nd-order Wishart-safe Rao-Scott scaling across genomic
    macro-blocks when ``block_size`` is provided (solving ``P3-M6`` composability).
    """
    if mode not in ("gc_cmh", "e4", "e4_gc_cmh"):
        raise ValueError(f"mode must be 'gc_cmh', 'e4', or 'e4_gc_cmh'; got {mode!r}")
    if explainer not in ("E2", "E3"):
        raise ValueError(f"explainer must be 'E2' or 'E3'; got {explainer!r}")
    if mode in ("e4", "e4_gc_cmh") and mask.span > int(e4_max_span):
        raise ValueError(
            f"mask.span={mask.span} exceeds e4_max_span={int(e4_max_span)} in stratified_q_cmh"
        )

    r = mask.order
    g = mask.gaps
    n_cells = ALPHABET_SIZE ** r
    is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
    rc_perm = build_rc_word_perm(r).astype(np.intp)

    if is_pal_both:
        b0 = np.asarray(
            stats._cached_default_symmetric_basis((ALPHABET_SIZE,) * r), dtype=np.float64
        )
    else:
        b0 = np.asarray(stats.contrast_basis(r), dtype=np.float64)
    d0 = int(b0.shape[1])

    def _build_gc_subcorpora(src_corpus: Corpus) -> list[Corpus]:
        if mode == "e4":
            return [src_corpus]
        if src_corpus.strata is not None:
            return [
                _subset_corpus_by_seq_indices(src_corpus, np.flatnonzero(src_corpus.strata == sv))
                for sv in np.unique(src_corpus.strata)
            ]
        w_corp = (
            _chunk_corpus_to_window(src_corpus, int(gc_window_bp), mask.span)
            if (gc_window_bp is not None and int(gc_window_bp) >= 1)
            else src_corpus
        )
        if w_corp.n_seqs == 0:
            return []
        gc_vals = _sequence_gc_fractions(w_corp)
        bin_ids = _equal_width_gc_bins(gc_vals, int(n_strata))
        return [
            _subset_corpus_by_seq_indices(w_corp, np.flatnonzero(bin_ids == bid))
            for bid in np.unique(bin_ids)
        ]

    # Pre-fit strata once; optionally keep (stratum_key, exp, active_mask) for block RS.
    u_cmh = np.zeros(d0, dtype=np.float64)
    sigma_cmh = np.zeros((d0, d0), dtype=np.float64)
    gc_subs = _build_gc_subcorpora(corpus)

    # Track per-GC-stratum expecteds/masks/fisher if block-level RS is requested.
    saved_gc_fits: list[tuple[int, np.ndarray, np.ndarray, NullSpaceFisher]] = []
    kappa_pal = 2.0 if is_pal_both else 1.0

    if mode == "gc_cmh":
        k_markov = min(r - 1, mask.span - 2)
        for s_idx, sub_c in enumerate(gc_subs):
            tbl_s = counting.count_mask(sub_c, mask)
            tot_s = float(np.sum(tbl_s.counts))
            if tot_s < float(min_stratum_count):
                continue
            prior_s: np.ndarray | None = None
            if explainer == "E3" and k_markov >= 1:
                if sub_c.strand_mode == "both":
                    sub_single = Corpus(
                        concat_bases=sub_c.concat_bases,
                        offsets=sub_c.offsets,
                        seq_ids=sub_c.seq_ids,
                        strand_mode="single",
                    )
                    kc = counting.count_contiguous_kmers(sub_single, k_markov + 1)
                    prior_s = priors.markov_mixture_prior_for_mask(
                        mask, kc, pseudocount=prior_pseudocount
                    )
                else:
                    kc = counting.count_contiguous_kmers(sub_c, k_markov + 1)
                    prior_s = priors.markov_prior_for_mask(
                        mask, kc, pseudocount=prior_pseudocount, strand_mode=sub_c.strand_mode
                    )
            ipf_s = ipf.ipf(tbl_s.counts, prior=prior_s, tol=tol, max_iter=max_iter)
            zero_tol_s = (
                1e-11 * tot_s / n_cells if (ipf_s.has_boundary_zeros and tot_s > 0.0) else 0.0
            )
            fisher_s = stats.build_null_space_fisher(
                ipf_s.expected,
                is_palindromic_both_strand=is_pal_both,
                rc_word_perm=rc_perm if is_pal_both else None,
                zero_tol=zero_tol_s,
            )
            if fisher_s.effective_df <= 0 or not np.any(fisher_s.active_mask):
                continue
            obs_f = np.asarray(tbl_s.counts, dtype=np.float64).ravel()
            exp_f = np.asarray(ipf_s.expected, dtype=np.float64).ravel()
            act = fisher_s.active_mask
            r_s = obs_f[act] - exp_f[act]
            u_cmh += b0[act].T @ r_s
            p_s = la.solve_triangular(
                fisher_s.chol_inv_fisher,
                fisher_s.eff_basis.T @ b0[act],
                lower=True,
                check_finite=False,
            )
            sigma_cmh += kappa_pal * (p_s.T @ p_s)
            if block_size is not None:
                saved_gc_fits.append((s_idx, exp_f, act, fisher_s))
    else:
        rc_gap_perm = build_rc_word_perm(g).astype(np.intp) if (is_pal_both and g > 0) else None
        for sub_c in gc_subs:
            span_counts = counting.count_contiguous_kmers(sub_c, mask.span)
            if g == 0:
                strat_counts = span_counts.reshape((1,) + (ALPHABET_SIZE,) * r)
            else:
                mask_axes = mask.positions
                pos_set = set(mask_axes)
                gap_axes = tuple(ax for ax in range(mask.span) if ax not in pos_set)
                strat_counts = np.ascontiguousarray(
                    np.transpose(span_counts, gap_axes + mask_axes).reshape(
                        (ALPHABET_SIZE ** g,) + (ALPHABET_SIZE,) * r
                    )
                )
            n_st = strat_counts.shape[0]
            totals = strat_counts.reshape(n_st, n_cells).sum(axis=1)
            if is_pal_both and g > 0 and rc_gap_perm is not None:
                keep_mask = (totals >= int(min_stratum_count)) & (
                    np.arange(n_st, dtype=np.intp) <= rc_gap_perm
                )
            else:
                keep_mask = totals >= int(min_stratum_count)
            kept_idx = np.flatnonzero(keep_mask)
            if kept_idx.size == 0:
                continue
            batch_counts = strat_counts[kept_idx].astype(np.float64, copy=False)
            exp_batch, _, _, _ = ipf.ipf_batch(batch_counts, tol=tol, max_iter=max_iter)
            for local_i, gamma in enumerate(kept_idx.tolist()):
                obs_i = batch_counts[local_i].ravel()
                exp_i = exp_batch[local_i].ravel()
                tot_i = float(obs_i.sum())
                zero_tol_i = 1e-11 * tot_i / n_cells if tot_i > 0.0 else 0.0
                is_pair = bool(
                    is_pal_both and g > 0 and rc_gap_perm is not None and int(rc_gap_perm[gamma]) != gamma
                )
                fisher_i = stats.build_null_space_fisher(
                    exp_batch[local_i],
                    is_palindromic_both_strand=False if is_pair else is_pal_both,
                    rc_word_perm=None if is_pair else (rc_perm if is_pal_both else None),
                    zero_tol=zero_tol_i,
                )
                if fisher_i.effective_df <= 0 or not np.any(fisher_i.active_mask):
                    continue
                act = fisher_i.active_mask
                r_i = obs_i[act] - exp_i[act]
                if is_pair:
                    # B_0 is in V_+, so B_0[rc(x)] == B_0[x] => factor 2 on paired residuals.
                    b_sym_act = b0[act] + b0[rc_perm[act]]
                    u_cmh += b_sym_act.T @ r_i
                    p_i = la.solve_triangular(
                        fisher_i.chol_inv_fisher,
                        fisher_i.eff_basis.T @ b_sym_act,
                        lower=True,
                        check_finite=False,
                    )
                    sigma_cmh += p_i.T @ p_i
                else:
                    u_cmh += b0[act].T @ r_i
                    p_i = la.solve_triangular(
                        fisher_i.chol_inv_fisher,
                        fisher_i.eff_basis.T @ b0[act],
                        lower=True,
                        check_finite=False,
                    )
                    sigma_cmh += kappa_pal * (p_i.T @ p_i)

    evals, evecs = la.eigh(0.5 * (sigma_cmh + sigma_cmh.T))
    max_ev = float(np.max(evals)) if evals.size > 0 else 0.0
    if max_ev <= 0.0:
        return MaskTestResult(
            mask=mask, g2=0.0, df=0, p_value=1.0, rs_scale=1.0, df_eff=0.0, ipf=None
        )
    keep = evals > 1e-10 * max(1.0, max_ev)
    evals_k = evals[keep]
    evecs_k = evecs[:, keep]
    df_cmh = int(evals_k.size)
    proj = evecs_k.T @ u_cmh
    q_cmh = float(np.sum((proj * proj) / evals_k))
    rs_scale = 1.0
    df_eff = float(df_cmh)

    # Optional macro-block Wishart-safe Rao-Scott scaling for gc_cmh mode.
    if block_size is not None and mode == "gc_cmh" and saved_gc_fits:
        # Build per-stratum margin-projected centered block scores, then combine
        # covariance matrices with per-stratum B_s / (B_s - 1) scaling.
        inv_sqrt_ev = 1.0 / np.sqrt(evals_k)
        m_mat = np.zeros((df_cmh, df_cmh), dtype=np.float64)
        eff_nu_terms: list[float] = []
        used_any = False
        for s_idx, exp_f, act, fisher_s in saved_gc_fits:
            sub_c = gc_subs[s_idx]
            blk_s = counting.count_mask_blocks(
                sub_c, mask, block_size=int(block_size), max_blocks=int(max_blocks)
            )
            if blk_s.n_blocks < 2:
                continue
            bc_2d = blk_s.block_counts.reshape(blk_s.n_blocks, n_cells).astype(np.float64)
            bw = np.asarray(blk_s.block_windows, dtype=np.float64)
            bw_sum = float(bw.sum())
            if bw_sum <= 0.0:
                continue
            w_b = bw / bw_sum
            denom_s = 1.0 - float(np.sum(w_b * w_b))
            if denom_s <= 0.0:
                continue
            c_ws = 1.0 / denom_s
            # Centered stratum residual projected through within-stratum IPF operator
            # Sigma_+^(s) W_{+,s}^{-1} = B_+ F_s^{-1} B_+^T W_{+,s}^{-1}.
            res_b = bc_2d[:, act] - np.outer(w_b, exp_f[act])
            inv_exp_act = 1.0 / np.maximum(exp_f[act], 1e-300)
            v_b = fisher_s.eff_basis.T @ (res_b.T * inv_exp_act[:, None])
            r_proj_b = fisher_s.eff_basis @ la.cho_solve(
                (fisher_s.chol_inv_fisher, True), v_b, check_finite=False
            )
            u_b = b0[act].T @ r_proj_b  # (d0, B_s)
            z_b = (evecs_k.T @ u_b) * inv_sqrt_ev[:, None]  # (df_cmh, B_s)
            m_mat += c_ws * (z_b @ z_b.T)
            eff_nu_terms.append((1.0 / float(np.sum(w_b * w_b))) - 1.0)
            used_any = True
        if used_any:
            nu = float(sum(eff_nu_terms))
            tr_m = float(np.trace(m_mat))
            if math.isfinite(tr_m) and tr_m > 0.0:
                if nu < float(min_nu_second_order) or nu <= 1.0:
                    rs_scale = tr_m / float(df_cmh)
                    df_eff = float(df_cmh)
                else:
                    tr_m2 = float(np.sum(m_mat * m_mat))
                    u_fac = (nu * nu) / ((nu - 1.0) * (nu + 2.0))
                    tr_l2 = max(
                        u_fac * (tr_m2 - (tr_m * tr_m) / nu),
                        (tr_m * tr_m) / float(df_cmh),
                    )
                    rs_scale = tr_l2 / tr_m
                    df_eff = (tr_m * tr_m) / tr_l2

    p_val = float(sp_stats.chi2.sf(max(0.0, q_cmh / max(rs_scale, 1e-30)), max(df_eff, 1e-9)))
    return MaskTestResult(
        mask=mask,
        g2=q_cmh,
        df=df_cmh,
        p_value=p_val,
        rs_scale=float(rs_scale),
        df_eff=float(df_eff),
        ipf=None,
    )


# ---------------------------------------------------------------------------
# 6. Minimum-Effect Hypothesis Test H_0: |delta| <= delta0
# ---------------------------------------------------------------------------
def minimum_effect_test(
    delta_hat: np.ndarray,
    se_delta: np.ndarray,
    delta0: float,
    *,
    delta_is_boundary: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Test minimum-effect null ``H_0: |delta| <= delta0`` safely across boundaries.

    Computes signed ``z_delta0 = sign(delta_hat) * max(0, |delta_hat| - delta0) / se_delta``
    and two-sided ``p = 2 * sf(|z_delta0|)`` (``1.0`` whenever ``|delta_hat| <= delta0``).
    Guards ``se <= 0``, ``inf``, ``NaN``, and unregularised boundary cells so no
    ``NaN``s are ever produced.
    """
    if not math.isfinite(delta0) or delta0 < 0.0:
        raise ValueError(f"delta0 must be finite and >= 0, got {delta0}")

    d_arr = np.asarray(delta_hat, dtype=np.float64)
    se_arr = np.asarray(se_delta, dtype=np.float64)
    if d_arr.shape != se_arr.shape:
        raise ValueError(f"delta_hat shape {d_arr.shape} != se_delta shape {se_arr.shape}")

    if delta_is_boundary is None:
        bdry = np.zeros(d_arr.shape, dtype=bool)
    else:
        bdry = np.broadcast_to(np.asarray(delta_is_boundary, dtype=bool), d_arr.shape)

    z_out = np.zeros(d_arr.shape, dtype=np.float64)
    p_out = np.ones(d_arr.shape, dtype=np.float64)

    finite_d = np.isfinite(d_arr)
    finite_pos_se = np.isfinite(se_arr) & (se_arr > 0.0)

    # Normal finite path (including Haldane-Anscombe regularised boundary cells).
    valid = finite_d & finite_pos_se
    if np.any(valid):
        d_v = d_arr[valid]
        se_v = se_arr[valid]
        excess = np.maximum(0.0, np.abs(d_v) - float(delta0))
        z_v = np.where(excess > 0.0, np.sign(d_v) * (excess / se_v), 0.0)
        z_out[valid] = z_v
        p_out[valid] = _norm_two_sided_p(z_v)

    # Non-boundary infinite effect with finite positive SE -> +/-inf, p = 0.0.
    inf_non_bdry = np.isinf(d_arr) & finite_pos_se & (~bdry)
    if np.any(inf_non_bdry):
        z_out[inf_non_bdry] = np.sign(d_arr[inf_non_bdry]) * np.inf
        p_out[inf_non_bdry] = 0.0

    # All remaining entries (NaN, se <= 0, se == +inf, inf/inf, or unregularised
    # boundary inf) stay conservatively at z = 0.0, p = 1.0 with zero NaNs.
    return z_out, p_out


# ---------------------------------------------------------------------------
# 7. Parametric Poisson Bootstrap Max-T Accumulator
# ---------------------------------------------------------------------------
def parametric_bootstrap_max_t(
    m0_expected: np.ndarray,
    *,
    n_boot: int = 200,
    prior: np.ndarray | None = None,
    is_palindromic_both_strand: bool = False,
    rc_word_perm: np.ndarray | None = None,
    seed: int = 0,
) -> MaxTAccumulator:
    """Draw parametric Poisson bootstrap replicates from ``m0_expected`` into ``MaxTAccumulator``.

    When ``is_palindromic_both_strand=True``, draws forward-strand Poisson
    replicates at half rate ``0.5 * m0_expected`` and symmetrises
    ``n_boot = n_fwd + tau(n_fwd)`` so exact double-strand involution and
    self-conjugate variance hold in every bootstrap table. Fits each replicate
    with ``ipf.ipf_batch``, computes exact Haberman ``max_a |z_a|`` via
    ``stats.build_null_space_fisher``, and updates a ``MaxTAccumulator(n_boot)``.
    """
    if isinstance(n_boot, bool) or not isinstance(n_boot, (int, np.integer)) or n_boot < 1:
        raise ValueError(f"n_boot must be an integer >= 1, got {n_boot!r}")

    m0_arr = np.asarray(m0_expected, dtype=np.float64)
    if m0_arr.ndim < 2 or any(s < 2 for s in m0_arr.shape):
        raise ValueError(
            f"m0_expected must have ndim >= 2 with axes >= 2, got shape {m0_arr.shape}"
        )
    if not np.all(np.isfinite(m0_arr)) or np.any(m0_arr < 0.0):
        raise ValueError("m0_expected must be finite and non-negative")

    if prior is not None:
        prior_arr = np.asarray(prior, dtype=np.float64)
        if prior_arr.shape != m0_arr.shape:
            raise ValueError(
                f"prior shape {prior_arr.shape} != m0_expected shape {m0_arr.shape}"
            )
        if not np.all(np.isfinite(prior_arr)) or np.any(prior_arr < 0.0):
            raise ValueError("prior must be finite and non-negative")
    else:
        prior_arr = None

    shape = m0_arr.shape
    n_cells = int(m0_arr.size)
    n_boot_i = int(n_boot)
    rng = np.random.default_rng(seed)

    rc_perm: np.ndarray | None = None
    if is_palindromic_both_strand:
        if rc_word_perm is None:
            if not all(s == ALPHABET_SIZE for s in shape):
                raise ValueError(
                    f"rc_word_perm must be provided for non-4^r shape {shape} "
                    "when is_palindromic_both_strand=True"
                )
            rc_perm = build_rc_word_perm(len(shape)).astype(np.intp)
        else:
            rc_perm = np.asarray(rc_word_perm, dtype=np.intp).ravel()
            if rc_perm.size != n_cells:
                raise ValueError(f"rc_word_perm length {rc_perm.size} != {n_cells}")
            if not np.array_equal(rc_perm[rc_perm], np.arange(n_cells, dtype=np.intp)):
                raise ValueError("rc_word_perm must be an involution")

        m0_flat = m0_arr.ravel()
        m0_sym = 0.5 * (m0_flat + m0_flat[rc_perm])
        n_fwd = rng.poisson(0.5 * m0_sym, size=(n_boot_i, n_cells))
        counts_boot = (n_fwd + n_fwd[:, rc_perm]).reshape((n_boot_i,) + shape).astype(np.float64)
    else:
        counts_boot = rng.poisson(m0_arr, size=(n_boot_i,) + shape).astype(np.float64)

    exp_boot, _, _, _ = ipf.ipf_batch(counts_boot, priors_batch=prior_arr)

    max_abs_z = np.zeros(n_boot_i, dtype=np.float64)
    for b in range(n_boot_i):
        obs_b = counts_boot[b].ravel()
        exp_b = exp_boot[b].ravel()
        tot_b = float(obs_b.sum())
        if tot_b <= 0.0:
            max_abs_z[b] = 0.0
            continue
        zero_tol_b = 1e-11 * tot_b / n_cells
        fisher_b = stats.build_null_space_fisher(
            exp_boot[b],
            is_palindromic_both_strand=is_palindromic_both_strand,
            rc_word_perm=rc_perm,
            zero_tol=zero_tol_b,
        )
        if fisher_b.effective_df <= 0:
            max_abs_z[b] = 0.0
            continue
        var_b = fisher_b.diag_var
        pos_e = fisher_b.active_mask & (exp_b > 0.0) & (var_b > 0.0)
        ident = pos_e & ((var_b / np.where(pos_e, exp_b, 1.0)) > _LEVERAGE_GUARD)
        if np.any(ident):
            z_b = np.abs(obs_b[ident] - exp_b[ident]) / np.sqrt(var_b[ident])
            val = float(np.max(z_b))
            max_abs_z[b] = val if math.isfinite(val) else -np.inf
        else:
            max_abs_z[b] = 0.0

    acc = MaxTAccumulator(n_boot_i)
    acc.update(max_abs_z)
    return acc


__all__ = [
    "BlockVarianceResult",
    "block_jackknife_variance",
    "e4_gap_stratified_scan",
    "loo_ipf_e3_variance",
    "minimum_effect_test",
    "parametric_bootstrap_max_t",
    "rao_scott_scale_t1",
    "stratified_cmh_scan",
    "stratified_q_cmh",
]
