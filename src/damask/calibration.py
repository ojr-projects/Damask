"""Calibration, variance-scaling, stratification, and bootstrap methods for Damask.

Implements Phase-2 statistical calibration on top of ``damask.stats``:

- Linearised block-jackknife per-word variance via a single BLAS ``dgemm`` per
  mask with exact unequal-block-length weighting ``c_w = 1 / (1 - sum(w_b^2))``
  and automatic double-strand palindromic covariance consistency.
- Wishart-safe Rao–Scott scaling and adaptive two-stage studentized Rademacher
  wild bootstrap for mask-level ``T1`` and ``Q_CMH`` (exact factor-of-2 handling
  on palindromic double-strand tables; ``P4-B22``).
- Unified compositional (GC) and ``E4`` gap-stratified Cochran–Mantel–Haenszel
  (CMH) score scans (:func:`stratified_cmh_core`) with sequential orbit peeling,
  collinear alias-class detection, and GC-stratified block jackknife.
- Boundary-safe minimum-effect testing ``H_0: |delta| <= delta0`` (zero ``NaN``s)
  supporting finite-sample Student-``t_{df_t}`` tails (``P4-B5``).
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
from damask._utils import _norm_two_sided_p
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

_LEVERAGE_GUARD: float = 1e-3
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
    min_expected_cell: float = 5.0,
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
    # P4-B12: guard sparse cells directly inside block_jackknife_variance so
    # direct callers (not just pipeline.py) are protected from t-tail inflation.
    if min_expected_cell > 0.0:
        mean_cell = float(table.n_windows) / float(max(n_cells, 1))
        if mean_cell < float(min_expected_cell):
            identifiable[:] = False
        else:
            identifiable &= exp_flat >= float(min_expected_cell)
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
# 2. Wishart-Safe Rao-Scott Scaling for T1
# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# 3. Wishart-safe Rao–Scott + studentized Rademacher wild bootstrap (P4-B22)
# ---------------------------------------------------------------------------
def _studentized_rademacher_wb_p(
    z_c: np.ndarray,
    weights: np.ndarray,
    q_obs: float,
    *,
    n_boot: int = 1999,
    max_boot: int | None = None,
    seed: int = 0,
) -> float:
    """Adaptive two-stage studentized Rademacher wild bootstrap p-value (P4-B22).

    Solves ``P4-B22``: holds nominal level at both ``alpha=0.05`` and ``0.0025``
    under rank-1 dominant-direction overdispersion (unlike 2nd-order Rao-Scott
    ``F`` which inflates ~6x in the deep tail) while staying conservative under
    isotropic overdispersion. Use for effective block df ``nu >= 16.0`` (fall
    back to 2nd-order ``F(df_eff, df_eff * nu)`` for smaller ``nu``).

    When ``max_boot`` exceeds ``n_boot`` and fewer than 10 exceedances appear in
    stage 1, extends draws in chunks of up to 10,000 using Besag-Clifford (1991)
    sequential stopping (stop early at 20 exceedances) so multi-mask FWER
    budgets on ``max_span=12`` scans are never starved by a ``5e-4`` MC floor.
    """
    if not math.isfinite(q_obs):
        return 0.0 if q_obs == math.inf else float("nan")
    _, n_blk = z_c.shape
    sum_w2 = float(np.dot(weights, weights))
    denom = 1.0 - sum_w2
    if denom <= _BLOCK_WEIGHT_TOL or n_blk < 2:
        return float("nan")
    c_w = 1.0 / denom
    tr_raw = float(np.sum(z_c * z_c))
    tr_k = c_w * tr_raw
    if not math.isfinite(tr_k) or tr_k <= 0.0:
        return 1.0

    t_obs = float(q_obs) / tr_k
    rng = np.random.default_rng(seed)
    z_w = z_c * weights[None, :]
    signs = np.array([-1.0, 1.0], dtype=np.float64)

    def _draw_chunk(n_c: int) -> int:
        r_mat = rng.choice(signs, size=(n_blk, n_c))
        u_star = z_c @ r_mat
        u2 = np.sum(u_star * u_star, axis=0)
        q_star = c_w * u2
        cross = np.sum((z_w @ r_mat) * u_star, axis=0)
        tr_k_star = c_w * np.maximum(tr_raw - 2.0 * cross + sum_w2 * u2, 1e-30)
        return int(np.count_nonzero((q_star / tr_k_star) >= t_obs))

    n_stage1 = int(n_boot)
    ge_total = _draw_chunk(n_stage1)
    n_total = n_stage1
    cap = None if max_boot is None else int(max_boot)
    if cap is None or cap <= n_stage1 or ge_total >= 10:
        return float((ge_total + 1.0) / (n_total + 1.0))

    # Stage 2: Besag-Clifford sequential Monte Carlo refinement.
    while n_total < cap:
        chunk = min(10_000, cap - n_total)
        ge_total += _draw_chunk(chunk)
        n_total += chunk
        if ge_total >= 20:
            return float(ge_total) / float(n_total)
    return float((ge_total + 1.0) / (n_total + 1.0))


def rao_scott_scale_t1(
    t1_res: MaskTestResult,
    table: MaskCountTable,
    block_tables: BlockCountTables,
    fisher: NullSpaceFisher,
    *,
    order: Literal["auto", 1, 2] = "auto",
    min_nu_second_order: float = 10.0,
    max_boot: int | None = None,
) -> MaskTestResult:
    """Apply Wishart-safe Rao–Scott scaling (+ studentized Rademacher WB) to ``T1``.

    - Centres block dual scores with unequal-block weights ``w_b = N_b / N``
      and unbiased scaling ``c_w = 1 / (1 - sum(w_b^2))``.
    - On palindromic double-strand tables, divides ``M`` by ``2.0`` because
      ``Cov(u_tot) = 2 F`` on ``V_+`` while ``t1_res.g2`` is already halved.
    - Uses 1st-order Rao–Scott when ``order == 1`` or ``nu <= 1.0``.
    - Otherwise computes 2nd-order unbiased Wishart ``rs_scale`` / ``df_eff``
      (``min_nu_second_order`` retained for signature back-compat), and uses
      :func:`_studentized_rademacher_wb_p` when ``nu >= 16.0`` (falling back to
      ``F(df_eff, df_eff * nu)`` for ``nu < 16.0``; ``P4-B22``).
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
    if (
        not math.isfinite(t1_res.p_value)
        or (t1_res.ipf is not None and not t1_res.ipf.converged)
    ):
        return MaskTestResult(
            mask=t1_res.mask,
            g2=t1_res.g2,
            df=t1_res.df,
            p_value=float("nan"),
            rs_scale=1.0,
            df_eff=float(t1_res.df),
            ipf=t1_res.ipf,
        )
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
    use_first_order = (order == 1) or (nu <= 1.0)

    if use_first_order:
        c = tr_m / float(d)
        df_eff = float(d)
        p_val = float(sp_stats.chi2.sf(max(0.0, t1_res.g2 / c), df_eff))
    else:
        tr_m2 = float(np.sum(m_mat * m_mat))
        u_factor = (nu * nu) / ((nu - 1.0) * (nu + 2.0))
        tr_l2_raw = u_factor * (tr_m2 - (tr_m * tr_m) / nu)
        tr_l2_floor = (tr_m * tr_m) / float(d)
        tr_l2 = max(tr_l2_raw, tr_l2_floor)
        c = tr_l2 / tr_m
        df_eff = (tr_m * tr_m) / tr_l2
        if nu >= 16.0:
            z_wb = (z_mat / math.sqrt(2.0)) if is_pal_both else z_mat
            p_val = _studentized_rademacher_wb_p(
                z_wb, weights, float(t1_res.g2), max_boot=max_boot
            )
        else:
            p_val = float(sp_stats.f.sf(max(0.0, t1_res.g2 / c) / df_eff, df_eff, df_eff * nu))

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
# 4. Unified Stratified CMH Core (GC, E4 Gap, GC x Gap) + Block RS/JK (P4-X2)
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class StratifiedCMHResult:
    """Unified output of :func:`stratified_cmh_core`."""

    word_table: WordScanTable            # model-based CMH word stats
    mask_result: MaskTestResult          # omnibus Q_CMH (with block RS if requested)
    word_z_jk: np.ndarray | None         # block-jackknife t-stat per row (if blocks used)
    word_p_jk: np.ndarray | None         # block-jackknife t_nu p-value per row
    df_t: float | None                   # effective jackknife degrees of freedom nu
    nu_rs: float | None                  # effective block df for Rao-Scott / wild bootstrap
    z_blocks_centered: np.ndarray | None # whitened centred block scores (d_eff, B)
    n_strata_used: int
    n_strata_dropped_sparse: int
    obs_sum: np.ndarray                  # total observed counts across kept strata (4**r,)
    exp_sum: np.ndarray                  # total expected counts across kept strata (4**r,)
    u_cmh: np.ndarray                    # combined score on B0 (d0,)
    sigma_cmh: np.ndarray                # combined Fisher covariance on B0 (d0, d0)
    word_se_jk: np.ndarray | None = None # block-jackknife SE(delta_hat) per row (if blocks used)
    post_mask_result: MaskTestResult | None = None
    peel_g2_trace: np.ndarray | None = None
    g2_res_trace: np.ndarray | None = None
    n_aliased_peels: int = 0
    blank_mask_post: np.ndarray | None = None
    b0_basis: np.ndarray | None = None
    n_ipf_nonconverged: int = 0
    insufficient_blocks: bool = False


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


def _equal_width_gc_bins(values: np.ndarray, n_strata: int) -> np.ndarray:
    """Assign each entry in ``values`` to a bounded-width GC stratum ``0 .. K-1``."""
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


_quantile_bin_indices = _equal_width_gc_bins


def _assign_chunk_strata_and_blocks(
    corpus: Corpus,
    mask: Mask,
    *,
    use_gc: bool,
    n_strata: int,
    gc_window_bp: int | None,
    use_existing_strata: bool,
    block_size: int | None,
    max_blocks: int,
) -> tuple[Corpus, np.ndarray, np.ndarray, int]:
    """Partition ``corpus`` into GC/window chunks with separate jackknife block IDs.

    Returns ``(work_corpus, gc_bin_of_chunk, blk_of_chunk, n_blocks)``.
    Within-block repeats stay grouped inside the same jackknife block even when
    GC stratification uses finer ``gc_window_bp`` chunks (P4-B6).
    """
    if corpus.n_seqs == 0:
        return (
            corpus,
            np.empty(0, dtype=np.int32),
            np.empty(0, dtype=np.int64),
            0,
        )

    use_pre_strata = use_gc and use_existing_strata and (corpus.strata is not None)
    if use_gc and not use_pre_strata and n_strata > 1:
        win_bp = (
            max(mask.span * 4, int(gc_window_bp))
            if (gc_window_bp is not None and int(gc_window_bp) >= 1)
            else None
        )
        if win_bp is None and corpus.n_seqs < n_strata:
            target_chunks = max(8 * n_strata, 32)
            win_bp = max(mask.span * 4, min(10_000, max(100, int(corpus.total_bases) // target_chunks)))
        if win_bp is not None:
            work_corpus, parent_idx = corpus.chunk(win_bp)
        else:
            work_corpus = corpus
            parent_idx = np.arange(corpus.n_seqs, dtype=np.int64)
        gc_vals = _sequence_gc_fractions(work_corpus)
        gc_bin = _equal_width_gc_bins(gc_vals, n_strata)
    elif use_pre_strata and corpus.strata is not None:
        # If sequences are long and block_size is set, still allow splitting long
        # contigs into jackknife blocks while preserving their exact stratum label.
        if block_size is not None and int(block_size) >= 1 and int(np.max(corpus.lengths)) > int(block_size):
            work_corpus, parent_idx = corpus.chunk(max(mask.span * 4, int(block_size)))
        else:
            work_corpus = corpus
            parent_idx = np.arange(corpus.n_seqs, dtype=np.int64)
        _, gc_bin = np.unique(work_corpus.strata, return_inverse=True)
        gc_bin = gc_bin.astype(np.int32)
    else:
        if block_size is not None and int(block_size) >= 1 and int(np.max(corpus.lengths)) > int(block_size):
            work_corpus, parent_idx = corpus.chunk(max(mask.span * 4, int(block_size)))
        else:
            work_corpus = corpus
            parent_idx = np.arange(corpus.n_seqs, dtype=np.int64)
        gc_bin = np.zeros(work_corpus.n_seqs, dtype=np.int32)

    # Filter out chunks shorter than mask.span (they contribute zero windows).
    valid_c = work_corpus.lengths >= mask.span
    if not np.all(valid_c):
        keep_idx = np.flatnonzero(valid_c)
        work_corpus = work_corpus.take(keep_idx)
        parent_idx = parent_idx[keep_idx]
        gc_bin = gc_bin[keep_idx]

    n_chunks = work_corpus.n_seqs
    if n_chunks == 0:
        return work_corpus, np.empty(0, dtype=np.int32), np.empty(0, dtype=np.int64), 0

    if block_size is None:
        return work_corpus, gc_bin, np.zeros(n_chunks, dtype=np.int64), 1

    # Assign jackknife block IDs from parent sequence positions so fine GC windows
    # inside the same block_size macro-block stay together.
    eff_bs = max(mask.span * 4, int(block_size))
    raw_blk_ids = np.empty(n_chunks, dtype=np.int64)
    if use_gc and not use_pre_strata and n_strata > 1:
        # Compute cumulative base offset within each parent sequence.
        pos_in_parent = np.zeros(n_chunks, dtype=np.int64)
        prev_p = -1
        acc = 0
        lens = work_corpus.lengths
        for ci in range(n_chunks):
            pi = int(parent_idx[ci])
            if pi != prev_p:
                acc = 0
                prev_p = pi
            pos_in_parent[ci] = acc
            acc += int(lens[ci])
        parent_lens = corpus.lengths
        parent_has_multi = parent_lens > eff_bs
        if np.any(parent_has_multi):
            # Each parent starts a fresh block group; long parents split by eff_bs.
            n_sub = np.maximum(1, (parent_lens + eff_bs - 1) // eff_bs)
            p_base = np.zeros(corpus.n_seqs + 1, dtype=np.int64)
            p_base[1:] = np.cumsum(n_sub)
            raw_blk_ids = p_base[parent_idx] + np.minimum(
                pos_in_parent // eff_bs, n_sub[parent_idx] - 1
            )
        else:
            raw_blk_ids = parent_idx.copy()
    else:
        raw_blk_ids = np.arange(n_chunks, dtype=np.int64)

    _, blk_compact = np.unique(raw_blk_ids, return_inverse=True)
    n_blk = int(blk_compact.max()) + 1
    cap = max(2, int(max_blocks))
    if n_blk > cap:
        blk_compact = (blk_compact * cap) // n_blk
        _, blk_compact = np.unique(blk_compact, return_inverse=True)
        n_blk = int(blk_compact.max()) + 1
    return work_corpus, gc_bin, blk_compact.astype(np.int64), n_blk


def _count_chunk_tables(
    work_corpus: Corpus,
    mask: Mask,
    *,
    use_e4: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Count per-chunk mask or span-wide gap-stratified tables.

    Returns ``(chunk_counts, chunk_weights)`` where ``chunk_counts`` has shape
    ``(n_chunks, n_gap_strata, 4**r)`` float64 and ``chunk_weights`` has shape
    ``(n_chunks,)``.
    """
    n_chunks = work_corpus.n_seqs
    r = mask.order
    g = mask.gaps
    n_cells = ALPHABET_SIZE ** r
    n_gap = (ALPHABET_SIZE ** g) if (use_e4 and g > 0) else 1
    out = np.zeros((n_chunks, n_gap, n_cells), dtype=np.float64)
    if n_chunks == 0:
        return out, np.empty(0, dtype=np.float64)

    pos_set = set(mask.positions)
    gap_axes = tuple(ax for ax in range(mask.span) if ax not in pos_set)
    perm_axes = gap_axes + mask.positions
    for ci in range(n_chunks):
        sub = work_corpus.take([ci], keep_strata=False)
        if use_e4:
            sp_c = counting.count_contiguous_kmers(sub, mask.span)
            if g == 0:
                out[ci, 0, :] = sp_c.ravel()
            else:
                out[ci] = np.transpose(sp_c, perm_axes).reshape(n_gap, n_cells)
        else:
            out[ci, 0, :] = counting.count_mask(sub, mask).counts.ravel()
    weights = out.sum(axis=(1, 2))
    return out, weights


def _effective_block_count(lengths: np.ndarray, block_size: int) -> float:
    """Effective (Kish) block count ``1 / sum(w_b^2)`` under chunking at ``block_size`` (DMK-S3)."""
    bs = int(block_size)
    if bs <= 0 or lengths.size == 0:
        return 0.0
    pos = lengths[lengths > 0].astype(np.float64)
    if pos.size == 0:
        return 0.0
    tot = float(pos.sum())
    if tot <= 0.0:
        return 0.0
    n_full = np.floor(pos / float(bs))
    rem = pos - n_full * float(bs)
    sum_sq = float(np.sum(n_full * float(bs * bs) + rem * rem))
    return (tot * tot) / sum_sq if sum_sq > 0.0 else 0.0


def _resolve_block_and_gc_sizes(
    corpus: Corpus,
    mask: Mask,
    block_size: int | None,
    gc_window_bp: int | None,
    *,
    min_blocks: int = 8,
    target_blocks: int = 30,
    min_block_bp: int = 500,
) -> tuple[int | None, int | None]:
    """Auto-scale block_size and gc_window_bp to corpus length using effective block count (DMK-S3)."""
    if block_size is None:
        return None, gc_window_bp
    bs = int(block_size)
    gw = None if gc_window_bp is None else int(gc_window_bp)
    if corpus.n_seqs == 0 or corpus.total_bases <= 0:
        return bs, gw
    lens = corpus.lengths
    eff_blocks = _effective_block_count(lens, bs)
    floor_bp = max(int(min_block_bp), mask.span * 8)
    if eff_blocks < float(min_blocks) and corpus.total_bases >= int(min_blocks) * floor_bp:
        scaled = max(floor_bp, min(bs, int(corpus.total_bases) // int(target_blocks)))
        bs = scaled
        if gw is not None and gw > scaled:
            gw = scaled
    return bs, gw


def stratified_cmh_core(
    corpus: Corpus,
    mask: Mask,
    *,
    mode: Literal["gc_cmh", "e4", "e4_gc_cmh"] = "gc_cmh",
    n_strata: int = 8,
    gc_window_bp: int | None = 1_000,
    use_existing_strata: bool = True,
    prior_mode: Literal["E2", "E3"] = "E2",
    pseudocount: float = 0.5,
    e4_max_span: int = 8,
    min_stratum_count: int = 16,
    min_expected_cell: float = 0.0,
    blank_mask: np.ndarray | None = None,
    block_size: int | None = None,
    max_blocks: int = 256,
    mask_idx: int = 0,
    tol: float = 1e-10,
    max_iter: int = 2000,
    compute_blocks: bool = True,
    max_peel: int = 0,
    peel_alpha: float = 0.05,
    use_jk_peel_gate: bool = False,
    stop_half_df: bool = False,
    max_boot: int | None = None,
    seed: int = 0,
) -> StratifiedCMHResult:
    """Unified Mantel-Haenszel core for ``gc_cmh``, ``e4``, and ``e4_gc_cmh`` (P4-X2).

    - Accumulates projected stratum residuals ``G_s @ n_{s,b}`` across **ALL**
      kept strata (including 1-block strata) into parent jackknife block scores
      ``U[:, b]`` and centres **once** globally (clears ``P4-B7``, ``P4-B8``).
    - Supports optional sequential orbit peeling (``max_peel > 0``) with
      collinear alias detection on the stratified Fisher covariance
      ``b0 @ Sigma_CMH @ b0^T`` so Hamming-1 shadow words are cleared under
      ``gc_cmh``, ``e4``, ``e4_gc_cmh``, and ``gc_block_jackknife``.
    - Supports an optional ``blank_mask`` (shape ``(4,)*r``) for exact post-peel
      residual testing under the same strata and blocks (clears ``P4-B1``).
    - Guards sparse strata via mean count per cell ``min_expected_cell`` (clears
      ``P4-B9``).
    - Returns model-based CMH word table, omnibus ``Q_CMH`` (with unified
      2nd-order Wishart + studentized Rademacher WB / ``F`` block RS when
      ``block_size`` is set; adaptive ``max_boot`` supported), and
      GC-stratified block-jackknife word ``t_nu`` stats (clears ``P4-B6``).
    """
    if mode not in ("gc_cmh", "e4", "e4_gc_cmh"):
        raise ValueError(f"mode must be 'gc_cmh', 'e4', or 'e4_gc_cmh'; got {mode!r}")
    if prior_mode not in ("E2", "E3"):
        raise ValueError(f"prior_mode must be 'E2' or 'E3', got {prior_mode!r}")
    if isinstance(n_strata, bool) or not isinstance(n_strata, (int, np.integer)) or int(n_strata) < 1:
        raise ValueError(f"n_strata must be an integer >= 1, got {n_strata!r}")
    if not math.isfinite(pseudocount) or pseudocount < 0.0:
        raise ValueError(f"pseudocount must be finite and >= 0, got {pseudocount}")
    if not math.isfinite(min_expected_cell) or min_expected_cell < 0.0:
        raise ValueError(f"min_expected_cell must be finite and >= 0, got {min_expected_cell}")
    if mode in ("e4", "e4_gc_cmh") and mask.span > int(e4_max_span):
        raise ValueError(
            f"mask.span={mask.span} exceeds e4_max_span={int(e4_max_span)}; "
            "use E3 Markov prior for larger spans to avoid 4^span memory blowup"
        )
    max_peel_i = int(max_peel)
    if max_peel_i < 0:
        raise ValueError(f"max_peel must be >= 0, got {max_peel}")

    use_gc = mode in ("gc_cmh", "e4_gc_cmh")
    use_e4 = mode in ("e4", "e4_gc_cmh")
    r = mask.order
    g = mask.gaps
    n_cells = ALPHABET_SIZE ** r
    is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
    rc_perm = build_rc_word_perm(r).astype(np.intp)
    rc_gap_perm = build_rc_word_perm(g).astype(np.intp) if (is_pal_both and use_e4 and g > 0) else None
    init_blank = (
        None
        if blank_mask is None
        else np.ascontiguousarray(blank_mask, dtype=bool).reshape((ALPHABET_SIZE,) * r)
    )

    b0 = np.asarray(
        stats._cached_default_symmetric_basis((ALPHABET_SIZE,) * r)
        if is_pal_both
        else stats.contrast_basis(r),
        dtype=np.float64,
    )
    d0 = int(b0.shape[1])

    eff_block_size = block_size if compute_blocks else None
    eff_gc_window_bp = gc_window_bp
    if eff_block_size is not None:
        eff_block_size, eff_gc_window_bp = _resolve_block_and_gc_sizes(
            corpus, mask, eff_block_size, gc_window_bp
        )
    work_c, gc_bin, blk_of_c, n_blk = _assign_chunk_strata_and_blocks(
        corpus,
        mask,
        use_gc=use_gc,
        n_strata=int(n_strata),
        gc_window_bp=eff_gc_window_bp,
        use_existing_strata=use_existing_strata,
        block_size=eff_block_size,
        max_blocks=max_blocks,
    )
    chunk_counts, chunk_w = _count_chunk_tables(work_c, mask, use_e4=use_e4)
    bw_all = (
        np.bincount(blk_of_c, weights=chunk_w, minlength=n_blk).astype(np.float64)
        if (eff_block_size is not None and n_blk > 0)
        else np.empty(0, dtype=np.float64)
    )
    bw_all_sum = float(bw_all.sum()) if bw_all.size > 0 else 0.0
    b_eff_count = (
        (bw_all_sum * bw_all_sum) / float(np.sum(bw_all * bw_all))
        if bw_all_sum > 0.0 and float(np.sum(bw_all * bw_all)) > 0.0
        else 0.0
    )
    insufficient_blks = (eff_block_size is not None) and (b_eff_count < 4.0)
    use_blocks = (eff_block_size is not None) and (n_blk >= 2) and (not insufficient_blks)
    m_ord = priors.markov_order_for_mask(mask) if (prior_mode == "E3" and not use_e4) else 0
    kappa_pal = 2.0 if is_pal_both else 1.0
    test_kind_str = (
        "E4_GC_CMH"
        if mode == "e4_gc_cmh"
        else ("E4_CMH" if mode == "e4" else f"CMH_{prior_mode}")
    )

    # Pre-cache per-GC-stratum totals, block maps, and optional E3 priors once across peel steps.
    gc_entries: list[tuple[np.ndarray, np.ndarray, np.ndarray | None, np.ndarray, np.ndarray]] = []
    if work_c.n_seqs > 0:
        for gc_val in np.unique(gc_bin).tolist():
            c_idx = np.flatnonzero(gc_bin == gc_val)
            gc_tot_counts = chunk_counts[c_idx].sum(axis=0)  # (n_gap, n_cells)
            q_gc: np.ndarray | None = None
            if prior_mode == "E3" and (not use_e4) and m_ord >= 1:
                sub_gc = work_c.take(c_idx, keep_strata=False)
                if sub_gc.strand_mode == "both":
                    sub_single = Corpus(
                        concat_bases=sub_gc.concat_bases,
                        offsets=sub_gc.offsets,
                        seq_ids=sub_gc.seq_ids,
                        strand_mode="single",
                    )
                    kc = counting.count_contiguous_kmers(sub_single, m_ord + 1)
                    q_gc = priors.markov_mixture_prior_for_mask(
                        mask, kc, pseudocount=pseudocount, strand_mode="both"
                    )
                else:
                    kc = counting.count_contiguous_kmers(sub_gc, m_ord + 1)
                    q_gc = priors.markov_prior_for_mask(
                        mask, kc, pseudocount=pseudocount, strand_mode=sub_gc.strand_mode
                    )
            if use_blocks:
                local_blks = blk_of_c[c_idx]
                uniq_blks = np.unique(local_blks)
            else:
                local_blks = np.empty(0, dtype=np.int64)
                uniq_blks = np.empty(0, dtype=np.int64)
            gc_entries.append((c_idx, gc_tot_counts, q_gc, local_blks, uniq_blks))

    bw = (
        np.bincount(blk_of_c, weights=chunk_w, minlength=n_blk).astype(np.float64)
        if use_blocks
        else np.empty(0, dtype=np.float64)
    )
    bw_sum = float(bw.sum()) if use_blocks else 0.0
    w_b = (bw / bw_sum) if (use_blocks and bw_sum > 0.0) else None
    denom_wb = (1.0 - float(np.sum(w_b * w_b))) if w_b is not None else 0.0

    def _eval_pass(cur_blank: np.ndarray | None, need_cov: bool) -> dict[str, object]:
        n_active_design = int(np.count_nonzero(cur_blank)) if cur_blank is not None else n_cells
        min_tot_floor = max(
            float(min_stratum_count),
            float(min_expected_cell) * max(1, n_active_design) if min_expected_cell > 0.0 else 0.0,
        )
        obs_sum = np.zeros(n_cells, dtype=np.float64)
        exp_sum = np.zeros(n_cells, dtype=np.float64)
        resid_sum = np.zeros(n_cells, dtype=np.float64)
        u_cmh = np.zeros(d0, dtype=np.float64)
        sigma_cmh = np.zeros((d0, d0), dtype=np.float64)
        u_blocks = np.zeros((d0, n_blk), dtype=np.float64) if use_blocks else None
        n_used = 0
        n_dropped = 0
        n_ipf_nc = 0
        tot_windows_all = 0.0
        tot_windows_used = 0.0

        for c_idx, gc_tot_counts, q_gc, local_blks, uniq_blks in gc_entries:
            n_gap = gc_tot_counts.shape[0]
            for gamma in range(n_gap):
                if rc_gap_perm is not None and gamma > int(rc_gap_perm[gamma]):
                    continue
                n_s = gc_tot_counts[gamma]
                tot_s = float(n_s.sum())
                is_pair = bool(rc_gap_perm is not None and int(rc_gap_perm[gamma]) != gamma)
                pair_mult = 2.0 if is_pair else 1.0
                tot_windows_all += pair_mult * tot_s
                if tot_s < min_tot_floor:
                    n_dropped += 1
                    continue

                tot_windows_used += pair_mult * tot_s
                m_s = ipf.ipf(
                    n_s.reshape((ALPHABET_SIZE,) * r),
                    prior=q_gc,
                    mask=cur_blank,
                    tol=tol,
                    max_iter=max_iter,
                    compute_diagnostics=False,
                    return_log_potentials=False,
                )
                if not m_s.converged:
                    n_ipf_nc += 1
                zero_tol_s = (
                    1e-11 * tot_s / max(1, n_active_design)
                    if (m_s.has_boundary_zeros and tot_s > 0.0)
                    else 0.0
                )
                f_s = stats.build_null_space_fisher(
                    m_s.expected,
                    active_mask=cur_blank,
                    is_palindromic_both_strand=is_pal_both and (not is_pair),
                    rc_word_perm=rc_perm if (is_pal_both and not is_pair) else None,
                    zero_tol=zero_tol_s,
                )
                if f_s.effective_df <= 0 or not np.any(f_s.active_mask):
                    continue

                exp_f = np.asarray(m_s.expected, dtype=np.float64).ravel()
                act = f_s.active_mask
                r_s = n_s[act] - exp_f[act]
                b_s = (2.0 * b0[act]) if is_pair else b0[act]
                kappa_s = 1.0 if is_pair else kappa_pal

                u_cmh += b_s.T @ r_s
                p_s = la.solve_triangular(
                    f_s.chol_inv_fisher,
                    f_s.eff_basis.T @ b_s,
                    lower=True,
                    check_finite=False,
                )
                sigma_cmh += kappa_s * (p_s.T @ p_s)

                if is_pair:
                    obs_sum += n_s + n_s[rc_perm]
                    exp_sum += exp_f + exp_f[rc_perm]
                    r_full = np.where(act, n_s - exp_f, 0.0)
                    resid_sum += r_full + r_full[rc_perm]
                else:
                    obs_sum += n_s
                    exp_sum += exp_f
                    resid_sum += np.where(act, n_s - exp_f, 0.0)

                if use_blocks and u_blocks is not None and uniq_blks.size > 0:
                    h_s = la.cho_solve(
                        (f_s.chol_inv_fisher, True),
                        f_s.eff_basis.T @ b_s,
                        check_finite=False,
                    )
                    inv_exp_act = 1.0 / np.maximum(exp_f[act], 1e-300)
                    g_act = h_s.T @ (f_s.eff_basis.T * inv_exp_act[None, :])
                    n_s_sub = chunk_counts[c_idx, gamma, :][:, act]
                    u_chunk = g_act @ n_s_sub.T
                    for b_id in uniq_blks.tolist():
                        mask_b = local_blks == b_id
                        u_blocks[:, b_id] += u_chunk[:, mask_b].sum(axis=1)

                n_used += 1

        r_words = b0 @ u_cmh
        v_mat = (b0 @ sigma_cmh @ b0.T) if need_cov else None
        v_model = (
            np.diag(v_mat)
            if v_mat is not None
            else np.einsum("ij,jk,ik->i", b0, sigma_cmh, b0)
        )
        w_tbl = _build_word_scan_table_from_cmh(
            mask,
            corpus.strand_mode,
            obs_sum,
            exp_sum,
            resid_sum,
            np.maximum(v_model, 0.0),
            mask_idx=mask_idx,
            test_kind=test_kind_str,
        )
        if cur_blank is not None and len(w_tbl) > 0:
            blank_flat = cur_blank.ravel()
            is_bl = ~blank_flat[w_tbl.word_code.astype(np.intp)]
            if np.any(is_bl):
                w_tbl.z_score[is_bl] = np.nan
                w_tbl.p_value[is_bl] = np.nan
                w_tbl.delta_hat[is_bl] = np.nan
                w_tbl.se_delta[is_bl] = np.nan
                w_tbl.test_kind[is_bl] = "non_identifiable"

        evals, evecs = la.eigh(0.5 * (sigma_cmh + sigma_cmh.T))
        max_ev = float(np.max(evals)) if evals.size > 0 else 0.0
        if max_ev <= 0.0:
            p_max0 = float("nan") if n_ipf_nc > 0 else 1.0
            if n_ipf_nc > 0 and len(w_tbl) > 0:
                w_tbl.p_value[:] = np.nan
                w_tbl.z_score[:] = np.nan
            return {
                "word_table": w_tbl,
                "mask_result": MaskTestResult(
                    mask=mask, g2=0.0, df=0, p_value=p_max0, rs_scale=1.0, df_eff=0.0, ipf=None
                ),
                "word_z_jk": None,
                "word_p_jk": None,
                "word_se_jk": None,
                "df_t": None,
                "nu_rs": None,
                "z_blocks_centered": None,
                "n_strata_used": n_used,
                "n_strata_dropped_sparse": n_dropped,
                "tot_windows_all": tot_windows_all,
                "tot_windows_used": tot_windows_used,
                "n_ipf_nonconverged": n_ipf_nc,
                "obs_sum": obs_sum,
                "exp_sum": exp_sum,
                "u_cmh": u_cmh,
                "sigma_cmh": sigma_cmh,
                "v_mat": v_mat,
                "v_model": v_model,
            }

        keep = evals > 1e-10 * max(1.0, max_ev)
        evals_k = evals[keep]
        evecs_k = evecs[:, keep]
        df_cmh = int(evals_k.size)
        proj = evecs_k.T @ u_cmh
        q_cmh = float(np.sum((proj * proj) / evals_k))
        rs_scale = 1.0
        df_eff = float(df_cmh)
        p_mask = float(sp_stats.chi2.sf(max(0.0, q_cmh), df_cmh))
        nu_out: float | None = None
        df_t_out: float | None = None
        z_blocks_c_out: np.ndarray | None = None
        word_z_jk: np.ndarray | None = None
        word_p_jk: np.ndarray | None = None
        word_se_jk: np.ndarray | None = None

        if use_blocks and u_blocks is not None and w_b is not None and denom_wb > 0.0:
            c_w = 1.0 / denom_wb
            nu = (1.0 / float(np.sum(w_b * w_b))) - 1.0
            nu_out = float(nu)
            df_t_out = max(float(nu), 1.0)
            u_tot_b = u_blocks.sum(axis=1)
            u_c = u_blocks - np.outer(u_tot_b, w_b)

            inv_sqrt_ev = 1.0 / np.sqrt(evals_k)
            z_c = (evecs_k.T @ u_c) * inv_sqrt_ev[:, None]
            z_blocks_c_out = z_c
            k_mat = c_w * (z_c @ z_c.T)
            tr_k = float(np.trace(k_mat))
            if math.isfinite(tr_k) and tr_k > 0.0:
                if nu <= 1.0:
                    rs_scale = tr_k / float(df_cmh)
                    df_eff = float(df_cmh)
                    p_mask = float(sp_stats.chi2.sf(max(0.0, q_cmh / rs_scale), df_eff))
                else:
                    tr_k2 = float(np.sum(k_mat * k_mat))
                    u_fac = (nu * nu) / ((nu - 1.0) * (nu + 2.0))
                    tr_l2 = max(
                        u_fac * (tr_k2 - (tr_k * tr_k) / nu),
                        (tr_k * tr_k) / float(df_cmh),
                    )
                    rs_scale = tr_l2 / tr_k
                    df_eff = (tr_k * tr_k) / tr_l2
                    if nu >= 16.0:
                        p_mask = _studentized_rademacher_wb_p(
                            z_c, w_b, float(q_cmh), max_boot=max_boot, seed=seed
                        )
                    else:
                        p_mask = float(
                            sp_stats.f.sf(
                                max(0.0, q_cmh / rs_scale) / df_eff,
                                df_eff,
                                df_eff * nu,
                            )
                        )

            r_blk_c = b0 @ u_c
            v_emp_all = c_w * np.einsum("ij,ij->i", r_blk_c, r_blk_c)
            sel = w_tbl.word_code.astype(np.intp)
            v_emp_s = v_emp_all[sel]
            v_mod_s = np.maximum(v_model[sel], 0.0)
            exp_s = exp_sum[sel]
            lev_s = np.zeros_like(v_mod_s)
            pos_exp_s = exp_s > 0.0
            lev_s[pos_exp_s] = v_mod_s[pos_exp_s] / exp_s[pos_exp_s]
            active_b = (
                cur_blank.ravel()[sel]
                if cur_blank is not None
                else np.ones(sel.size, dtype=bool)
            )
            ok = (
                active_b
                & (v_emp_s > 0.0)
                & (v_mod_s > 1e-10)
                & (lev_s > _LEVERAGE_GUARD)
                & (exp_s >= float(min_expected_cell))
            )
            word_z_jk = np.full(sel.size, np.nan, dtype=np.float64)
            word_p_jk = np.full(sel.size, np.nan, dtype=np.float64)
            word_se_jk = np.full(sel.size, np.nan, dtype=np.float64)
            if np.any(ok):
                word_z_jk[ok] = r_words[sel][ok] / np.sqrt(v_emp_s[ok])
                word_p_jk[ok] = _t_two_sided_p(word_z_jk[ok], df=df_t_out)
                ok_se = ok & np.isfinite(w_tbl.se_delta)
                if np.any(ok_se):
                    word_se_jk[ok_se] = w_tbl.se_delta[ok_se] * np.sqrt(
                        v_emp_s[ok_se] / v_mod_s[ok_se]
                    )

        # DMK-S7: apply per-cell min_expected_cell floor to mask omnibus test
        # over active (unpeeled) cells only; peeled cells have structural exp=0.
        active_exp = exp_sum[cur_blank.ravel()] if cur_blank is not None else exp_sum
        if (
            min_expected_cell > 0.0
            and n_used > 0
            and (active_exp.size == 0 or float(np.min(active_exp)) < float(min_expected_cell))
        ):
            p_mask = float("nan")
        # DMK-S21: fail closed on non-converged IPF fits (NaN mask & word tests).
        if n_ipf_nc > 0:
            p_mask = float("nan")
            w_tbl.p_value[:] = np.nan
            w_tbl.z_score[:] = np.nan
            if word_z_jk is not None:
                word_z_jk[:] = np.nan
            if word_p_jk is not None:
                word_p_jk[:] = np.nan
            if word_se_jk is not None:
                word_se_jk[:] = np.nan
        # DMK-S3: fail closed (NaN + warning) instead of silently falling back to nominal.
        if insufficient_blks:
            p_mask = float("nan")
            word_z_jk = np.full(len(w_tbl), np.nan, dtype=np.float64)
            word_p_jk = np.full(len(w_tbl), np.nan, dtype=np.float64)
            word_se_jk = np.full(len(w_tbl), np.nan, dtype=np.float64)
            w_tbl.p_value[:] = np.nan

        return {
            "word_table": w_tbl,
            "mask_result": MaskTestResult(
                mask=mask,
                g2=q_cmh,
                df=df_cmh,
                p_value=p_mask,
                rs_scale=float(rs_scale),
                df_eff=float(df_eff),
                ipf=None,
            ),
            "word_z_jk": word_z_jk,
            "word_p_jk": word_p_jk,
            "word_se_jk": word_se_jk,
            "df_t": df_t_out,
            "nu_rs": nu_out,
            "z_blocks_centered": z_blocks_c_out,
            "n_strata_used": n_used,
            "n_strata_dropped_sparse": n_dropped,
            "tot_windows_all": tot_windows_all,
            "tot_windows_used": tot_windows_used,
            "obs_sum": obs_sum,
            "exp_sum": exp_sum,
            "u_cmh": u_cmh,
            "sigma_cmh": sigma_cmh,
            "v_mat": v_mat,
            "v_model": v_model,
            "r_words": r_words,
            "r_blk_c": (b0 @ u_c) if (use_blocks and u_blocks is not None and w_b is not None and denom_wb > 0.0) else None,
            "c_w": (1.0 / denom_wb) if (use_blocks and denom_wb > 0.0) else None,
            "n_ipf_nonconverged": n_ipf_nc,
        }

    def _find_collinear_members(
        v_mat: np.ndarray,
        v_model: np.ndarray,
        sel: np.ndarray,
        active_row: np.ndarray,
        cos_tol: float = 1e-6,
    ) -> dict[int, list[int]]:
        n_rows = sel.size
        valid = np.flatnonzero(active_row & (np.maximum(v_model[sel], 0.0) > 1e-10))
        if valid.size < 2:
            return {}
        sub_c = v_mat[np.ix_(sel[valid], sel[valid])]
        diag = np.sqrt(np.maximum(np.diag(sub_c), 1e-300))
        corr = np.abs(sub_c) / np.outer(diag, diag)
        groups: dict[int, list[int]] = {}
        parent = list(range(valid.size))

        def _find(x: int) -> int:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        for i in range(valid.size):
            for j in range(i + 1, valid.size):
                if corr[i, j] >= 1.0 - cos_tol:
                    ri, rj = _find(i), _find(j)
                    if ri != rj:
                        parent[rj] = ri
        comp: dict[int, list[int]] = {}
        for idx_v in range(valid.size):
            comp.setdefault(_find(idx_v), []).append(int(valid[idx_v]))
        for members in comp.values():
            if len(members) >= 2:
                members.sort()
                for m_row in members:
                    groups[m_row] = members
        return groups

    def _detect_2v2_tie_line(
        cur_res_d: dict[str, object],
        sel_arr: np.ndarray,
        active_arr: np.ndarray,
        z_cand_arr: np.ndarray,
        best_r: int,
        *,
        use_jk: bool,
        df_t_val: float | None,
        ratio_thresh: float = 1.05,
        min_member_z: float = 1.50,
        min_member_z_jk: float = 1.50,
    ) -> tuple[list[int], list[int], list[int], float, float] | None:
        """Detect a 2-fold degenerate 2-vs-2 split on a coordinate line through ``best_r`` (DMK-S1/DMK-S17).

        Requires all four members to individually depart from expectation
        (``|z_mod| >= min_member_z``; under JK also ``|z_cand| >= min_member_z_jk``
        with matching signs), and requires the 2-vs-2 contrast to exceed both the
        strongest single word and the strongest 1-vs-1 pair contrast by
        ``ratio_thresh``. Uses model-covariance statistics for line detection and
        reports the JK group test when ``use_jk=True``.
        """
        code_to_row = {int(sel_arr[i]): i for i in range(sel_arr.size)}
        base_code = int(sel_arr[best_r])
        w_cur_d: WordScanTable | None = cur_res_d.get("word_table")  # type: ignore[assignment]
        r_words_d: np.ndarray | None = cur_res_d.get("r_words")  # type: ignore[assignment]
        r_blk_d: np.ndarray | None = cur_res_d.get("r_blk_c")  # type: ignore[assignment]
        c_w_d: float | None = cur_res_d.get("c_w")  # type: ignore[assignment]
        v_mat_d: np.ndarray | None = cur_res_d.get("v_mat")  # type: ignore[assignment]
        if w_cur_d is None or r_words_d is None or v_mat_d is None:
            return None
        z_mod = np.asarray(w_cur_d.z_score, dtype=np.float64)

        best_found: tuple[list[int], list[int], list[int], float, float] | None = None
        best_abs_z2_mod = -1.0
        for j in range(r):
            shift = 2 * (r - 1 - j)
            clear_mask = ~(0b11 << shift)
            rows_4: list[int] = []
            valid_line = True
            for base_val in range(ALPHABET_SIZE):
                wc = (base_code & clear_mask) | (base_val << shift)
                if is_pal_both:
                    rc_wc = int(rc_perm[wc])
                    wc = wc if wc <= rc_wc else rc_wc
                row_i = code_to_row.get(wc)
                if (
                    row_i is None
                    or row_i in rows_4
                    or (not active_arr[row_i])
                    or (not math.isfinite(float(z_cand_arr[row_i])))
                    or (not math.isfinite(float(z_mod[row_i])))
                ):
                    valid_line = False
                    break
                rows_4.append(row_i)
            if not valid_line or len(rows_4) != 4:
                continue
            rows_sorted = sorted(rows_4, key=lambda ri: float(z_mod[ri]), reverse=True)
            p_rows = rows_sorted[:2]
            n_rows = rows_sorted[2:]
            if not (float(z_mod[p_rows[1]]) > 0.0 and float(z_mod[n_rows[0]]) < 0.0):
                continue
            abs_z_mod_4 = [abs(float(z_mod[ri])) for ri in rows_sorted]
            max_z_indiv_mod = max(abs_z_mod_4)
            # DMK-S17: every member must individually depart from expectation.
            if min(abs_z_mod_4) < min_member_z:
                continue
            if use_jk:
                if not (
                    all(float(z_cand_arr[ri]) > 0.0 for ri in p_rows)
                    and all(float(z_cand_arr[ri]) < 0.0 for ri in n_rows)
                ):
                    continue
                if min(abs(float(z_cand_arr[ri])) for ri in rows_sorted) < min_member_z_jk:
                    continue
            codes_4 = sel_arr[np.asarray(rows_sorted, dtype=np.intp)]
            c_vec = np.array([1.0, 1.0, -1.0, -1.0], dtype=np.float64)
            num = float(c_vec @ r_words_d[codes_4])
            var_2v2_mod = float(c_vec @ v_mat_d[np.ix_(codes_4, codes_4)] @ c_vec)
            if var_2v2_mod <= 1e-30 or not math.isfinite(var_2v2_mod):
                continue
            z_2v2_mod = num / math.sqrt(var_2v2_mod)
            # Compare against strongest 1-vs-1 pair contrast (strongest pos vs strongest neg).
            c_1v1 = np.array([1.0, 0.0, 0.0, -1.0], dtype=np.float64)
            num_1v1 = float(c_1v1 @ r_words_d[codes_4])
            var_1v1_mod = float(c_1v1 @ v_mat_d[np.ix_(codes_4, codes_4)] @ c_1v1)
            z_1v1_mod = (
                abs(num_1v1) / math.sqrt(var_1v1_mod)
                if (var_1v1_mod > 1e-30 and math.isfinite(var_1v1_mod))
                else 0.0
            )
            gate_mod = max(max_z_indiv_mod, z_1v1_mod)
            if abs(z_2v2_mod) >= ratio_thresh * gate_mod and abs(z_2v2_mod) > best_abs_z2_mod:
                if use_jk and r_blk_d is not None and c_w_d is not None and df_t_val is not None:
                    c_blk = c_vec @ r_blk_d[codes_4, :]
                    var_2v2 = float(c_w_d * np.dot(c_blk, c_blk))
                    if var_2v2 <= 1e-30 or not math.isfinite(var_2v2):
                        continue
                    z_2v2 = num / math.sqrt(var_2v2)
                    p_raw = float(_t_two_sided_p(np.array([z_2v2], dtype=np.float64), df=df_t_val)[0])
                else:
                    z_2v2 = z_2v2_mod
                    p_raw = float(2.0 * sp_stats.norm.sf(abs(z_2v2_mod)))
                best_abs_z2_mod = abs(z_2v2_mod)
                p_grp = min(1.0, float(3 * r) * p_raw)
                best_found = (rows_sorted, p_rows, n_rows, abs(z_2v2), p_grp)
        return best_found

    cur_blank = (
        np.ones((ALPHABET_SIZE,) * r, dtype=bool) if init_blank is None else init_blank.copy()
    )
    need_cov = max_peel_i > 0
    res0 = _eval_pass(init_blank if max_peel_i == 0 else cur_blank, need_cov=need_cov)
    w0_tbl: WordScanTable = res0["word_table"]  # type: ignore[assignment]
    w0_z_jk: np.ndarray | None = res0["word_z_jk"]  # type: ignore[assignment]
    unpeeled_delta_snap = np.asarray(w0_tbl.delta_hat, dtype=np.float64).copy()
    unpeeled_z_snap = (
        np.asarray(w0_z_jk, dtype=np.float64).copy()
        if (use_jk_peel_gate and w0_z_jk is not None)
        else np.asarray(w0_tbl.z_score, dtype=np.float64).copy()
    )
    w0_tbl.unpeeled_delta_hat = unpeeled_delta_snap.copy()
    w0_tbl.unpeeled_z_score = unpeeled_z_snap.copy()
    if mode in ("gc_cmh", "e4_gc_cmh") and int(res0.get("n_strata_dropped_sparse", 0)) > 0:
        n_dr = int(res0["n_strata_dropped_sparse"])  # type: ignore[arg-type]
        tw_all = float(res0.get("tot_windows_all", 0.0))
        tw_used = float(res0.get("tot_windows_used", 0.0))
        used_pct = (100.0 * tw_used / tw_all) if tw_all > 0.0 else 0.0
        warnings.warn(
            f"Dropped {n_dr} sparse GC stratum/strata for mask {mask.positions} "
            f"(retaining {used_pct:.1f}% of sequence windows; DMK-S26).",
            UserWarning,
            stacklevel=2,
        )
    if insufficient_blks:
        warnings.warn(
            f"Too few effective jackknife blocks (n_blk={n_blk}, b_eff={b_eff_count:.2f} < 4) for mask {mask.positions} "
            f"(total_bases={corpus.total_bases}); returning NaN p-values instead of "
            "silently falling back to nominal inference (DMK-S3).",
            UserWarning,
            stacklevel=2,
        )
    n_ipf_nc_res0 = int(res0.get("n_ipf_nonconverged", 0))
    if max_peel_i == 0 or n_ipf_nc_res0 > 0:
        if n_ipf_nc_res0 > 0:
            warnings.warn(
                f"IPF failed to converge in {n_ipf_nc_res0} stratum solve(s) "
                f"for mask {mask.positions}; returning NaN mask and word tests (DMK-S21).",
                UserWarning,
                stacklevel=2,
            )
        return StratifiedCMHResult(
            word_table=res0["word_table"],  # type: ignore[arg-type]
            mask_result=res0["mask_result"],  # type: ignore[arg-type]
            word_z_jk=res0["word_z_jk"],  # type: ignore[arg-type]
            word_p_jk=res0["word_p_jk"],  # type: ignore[arg-type]
            df_t=res0["df_t"],  # type: ignore[arg-type]
            nu_rs=res0["nu_rs"],  # type: ignore[arg-type]
            z_blocks_centered=res0["z_blocks_centered"],  # type: ignore[arg-type]
            n_strata_used=int(res0["n_strata_used"]),  # type: ignore[arg-type]
            n_strata_dropped_sparse=int(res0["n_strata_dropped_sparse"]),  # type: ignore[arg-type]
            obs_sum=res0["obs_sum"],  # type: ignore[arg-type]
            exp_sum=res0["exp_sum"],  # type: ignore[arg-type]
            u_cmh=res0["u_cmh"],  # type: ignore[arg-type]
            sigma_cmh=res0["sigma_cmh"],  # type: ignore[arg-type]
            word_se_jk=res0["word_se_jk"],  # type: ignore[arg-type]
            post_mask_result=res0["mask_result"],  # type: ignore[arg-type]
            peel_g2_trace=np.empty(0, dtype=np.float64),
            g2_res_trace=np.empty(0, dtype=np.float64),
            n_aliased_peels=0,
            blank_mask_post=cur_blank.copy(),
            b0_basis=b0,
            n_ipf_nonconverged=int(res0.get("n_ipf_nonconverged", 0)),
            insufficient_blocks=insufficient_blks,
        )

    # Sequential orbit peeling under the unified stratified CMH model.
    df_init = int(res0["mask_result"].df)  # type: ignore[union-attr]
    cur_res = res0
    peeled_records: dict[int, dict[str, object]] = {}
    peel_g2_trace: list[float] = []
    g2_res_trace: list[float] = []
    n_aliased_peels = 0
    next_alias_id = 0
    blank_flat = cur_blank.ravel()

    def _orbit_of(code: int) -> tuple[int, ...]:
        if is_pal_both:
            rc_c = int(rc_perm[code])
            return (code,) if rc_c == code else (code, rc_c)
        return (code,)

    for step in range(1, max_peel_i + 1):
        cur_mres: MaskTestResult = cur_res["mask_result"]  # type: ignore[assignment]
        if cur_mres.df <= 0:
            break
        if stop_half_df and df_init > 0 and cur_mres.df <= max(1, df_init // 2):
            break
        w_cur: WordScanTable = cur_res["word_table"]  # type: ignore[assignment]
        if len(w_cur) == 0:
            break
        sel = w_cur.word_code.astype(np.intp)
        active_row = np.array(
            [bool(blank_flat[int(c)]) and (i not in peeled_records) for i, c in enumerate(sel)],
            dtype=bool,
        )
        cur_p_jk: np.ndarray | None = cur_res["word_p_jk"]  # type: ignore[assignment]
        cur_z_jk: np.ndarray | None = cur_res["word_z_jk"]  # type: ignore[assignment]
        cur_se_jk: np.ndarray | None = cur_res["word_se_jk"]  # type: ignore[assignment]
        if use_jk_peel_gate and cur_p_jk is not None and cur_z_jk is not None:
            z_cand = cur_z_jk
            p_cand = cur_p_jk
        else:
            z_cand = w_cur.z_score
            p_cand = w_cur.p_value

        valid_cand = active_row & np.isfinite(p_cand) & np.isfinite(z_cand)
        if not np.any(valid_cand):
            break
        cand_idx = np.flatnonzero(valid_cand)
        # Pick largest |z_cand| (smallest p_cand on ties).
        order_key = np.lexsort((-np.abs(z_cand[cand_idx]), p_cand[cand_idx]))
        best_row = int(cand_idx[order_key[0]])
        best_p = float(p_cand[best_row])
        best_z = float(z_cand[best_row])
        if best_p >= float(peel_alpha):
            break

        alias_map = _find_collinear_members(
            cur_res["v_mat"],  # type: ignore[arg-type]
            cur_res["v_model"],  # type: ignore[arg-type]
            sel,
            active_row,
        )
        members = alias_map.get(best_row, [best_row])
        is_alias = len(members) > 1
        tie_2v2 = None
        if not is_alias:
            tie_2v2 = _detect_2v2_tie_line(
                cur_res,
                sel,
                active_row,
                z_cand,
                best_row,
                use_jk=bool(use_jk_peel_gate and cur_p_jk is not None and cur_z_jk is not None),
                df_t_val=cur_res["df_t"],  # type: ignore[arg-type]
            )
        if tie_2v2 is not None:
            members, p_rows_2v2, n_rows_2v2, z_abs_2v2, p_grp_2v2 = tie_2v2
            is_alias = True
            alias_id = next_alias_id
            next_alias_id += 1
            n_aliased_peels += 1
            p_set_2v2 = set(p_rows_2v2)
            for m_row in members:
                sgn = 1.0 if m_row in p_set_2v2 else -1.0
                signed_grp_z = sgn * z_abs_2v2
                own_z_mod = float(w_cur.z_score[m_row])
                own_g2 = math.copysign(own_z_mod * own_z_mod, own_z_mod) if math.isfinite(own_z_mod) else float("nan")
                # DMK-S17: never overwrite per-word z_score/p_value; store group stats separately.
                peeled_records[m_row] = {
                    "obs": float(w_cur.obs[m_row]),
                    "exp": float(w_cur.exp[m_row]),
                    "delta_hat": float(w_cur.delta_hat[m_row]),
                    "delta_is_boundary": bool(w_cur.delta_is_boundary[m_row]),
                    "se_delta": float(w_cur.se_delta[m_row]),
                    "z_score": own_z_mod,
                    "g2_1": own_g2,
                    "deviance_bound": float(w_cur.deviance_bound[m_row]),
                    "leverage_1_minus_h": float(w_cur.leverage_1_minus_h[m_row]),
                    "p_value": float(w_cur.p_value[m_row]),
                    "peel_step": int(step),
                    "test_kind": "T2b_alias_group",
                    "alias_group": int(alias_id),
                    "alias_group_z": signed_grp_z,
                    "alias_group_p": p_grp_2v2,
                    "z_jk": float(cur_z_jk[m_row]) if (cur_z_jk is not None) else float("nan"),
                    "p_jk": float(cur_p_jk[m_row]) if (cur_p_jk is not None) else float("nan"),
                    "se_jk": float(cur_se_jk[m_row]) if (cur_se_jk is not None) else float("nan"),
                }
                for x in _orbit_of(int(sel[m_row])):
                    blank_flat[x] = False
        else:
            alias_id = next_alias_id if is_alias else -1
            if is_alias:
                next_alias_id += 1
                n_aliased_peels += 1
            # Snapshot pre-blank stats before blanking member orbit(s).
            # DMK-S23: collinear pairs share the larger (more conservative) finite p-value.
            fin_p_mod = [
                float(w_cur.p_value[m_row])
                for m_row in members
                if math.isfinite(float(w_cur.p_value[m_row]))
            ]
            shared_p_mod = (max(fin_p_mod) if fin_p_mod else float("nan")) if is_alias else float("nan")
            shared_p_jk = float("nan")
            if is_alias and cur_p_jk is not None:
                fin_p_jk = [
                    float(cur_p_jk[m_row])
                    for m_row in members
                    if math.isfinite(float(cur_p_jk[m_row]))
                ]
                shared_p_jk = max(fin_p_jk) if fin_p_jk else float("nan")
            for m_row in members:
                rec_z = float(w_cur.z_score[m_row])
                rec_g2 = math.copysign(rec_z * rec_z, rec_z) if math.isfinite(rec_z) else float("nan")
                peeled_records[m_row] = {
                    "obs": float(w_cur.obs[m_row]),
                    "exp": float(w_cur.exp[m_row]),
                    "delta_hat": float(w_cur.delta_hat[m_row]),
                    "delta_is_boundary": bool(w_cur.delta_is_boundary[m_row]),
                    "se_delta": float(w_cur.se_delta[m_row]),
                    "z_score": rec_z,
                    "g2_1": rec_g2,
                    "deviance_bound": float(w_cur.deviance_bound[m_row]),
                    "leverage_1_minus_h": float(w_cur.leverage_1_minus_h[m_row]),
                    "p_value": shared_p_mod if is_alias else float(w_cur.p_value[m_row]),
                    "peel_step": int(step),
                    "test_kind": "T2b_aliased" if is_alias else str(w_cur.test_kind[m_row]),
                    "alias_group": int(alias_id),
                    "alias_group_z": rec_z if is_alias else float("nan"),
                    "alias_group_p": (shared_p_jk if (is_alias and cur_p_jk is not None) else shared_p_mod) if is_alias else float("nan"),
                    "z_jk": float(cur_z_jk[m_row]) if cur_z_jk is not None else float("nan"),
                    "p_jk": (shared_p_jk if is_alias else float(cur_p_jk[m_row])) if cur_p_jk is not None else float("nan"),
                    "se_jk": float(cur_se_jk[m_row]) if cur_se_jk is not None else float("nan"),
                }
                for x in _orbit_of(int(sel[m_row])):
                    blank_flat[x] = False

        next_res = _eval_pass(cur_blank, need_cov=True)
        n_ipf_nc_step = int(next_res.get("n_ipf_nonconverged", 0))
        if n_ipf_nc_step > 0:
            warnings.warn(
                f"IPF failed to converge in {n_ipf_nc_step} stratum solve(s) during peeling "
                f"for mask {mask.positions}; returning NaN mask and word tests (DMK-S21).",
                UserWarning,
                stacklevel=2,
            )
            cur_res = next_res
            res0["n_ipf_nonconverged"] = n_ipf_nc_res0 + n_ipf_nc_step
            break
        next_mres: MaskTestResult = next_res["mask_result"]  # type: ignore[assignment]
        delta_g2 = max(0.0, float(cur_mres.g2) - float(next_mres.g2))
        if not is_alias:
            peeled_records[best_row]["g2_1"] = delta_g2 if best_z >= 0.0 else -delta_g2
        peel_g2_trace.append(delta_g2)
        g2_res_trace.append(float(next_mres.g2))
        cur_res = next_res

    final_w_tbl: WordScanTable = cur_res["word_table"]  # type: ignore[assignment]
    final_z_jk: np.ndarray | None = (
        None if cur_res["word_z_jk"] is None else np.asarray(cur_res["word_z_jk"], dtype=np.float64).copy()
    )
    final_p_jk: np.ndarray | None = (
        None if cur_res["word_p_jk"] is None else np.asarray(cur_res["word_p_jk"], dtype=np.float64).copy()
    )
    final_se_jk: np.ndarray | None = (
        None if cur_res["word_se_jk"] is None else np.asarray(cur_res["word_se_jk"], dtype=np.float64).copy()
    )
    if final_w_tbl.alias_group is None:
        final_w_tbl.alias_group = np.full(len(final_w_tbl), -1, dtype=np.int32)
    final_ag_z = np.full(len(final_w_tbl), np.nan, dtype=np.float64)
    final_ag_p = np.full(len(final_w_tbl), np.nan, dtype=np.float64)

    # Mark remaining unpeeled collinear alias groups on the final residual fit.
    final_mres: MaskTestResult = cur_res["mask_result"]  # type: ignore[assignment]
    if final_mres.df > 0 and len(final_w_tbl) > 0:
        sel_f = final_w_tbl.word_code.astype(np.intp)
        active_f = np.array(
            [bool(blank_flat[int(c)]) and (i not in peeled_records) for i, c in enumerate(sel_f)],
            dtype=bool,
        )
        rem_alias = _find_collinear_members(
            cur_res["v_mat"],  # type: ignore[arg-type]
            cur_res["v_model"],  # type: ignore[arg-type]
            sel_f,
            active_f,
        )
        seen_groups: set[tuple[int, ...]] = set()
        for members in rem_alias.values():
            key = tuple(members)
            if key in seen_groups:
                continue
            seen_groups.add(key)
            aid = next_alias_id
            next_alias_id += 1
            # DMK-S1: preserve finite pre-alias stats and share the single 1-df p-value.
            unp_members = [m_row for m_row in members if m_row not in peeled_records]
            if not unp_members:
                continue
            fin_p_mod = [float(final_w_tbl.p_value[m_row]) for m_row in unp_members if math.isfinite(float(final_w_tbl.p_value[m_row]))]
            shared_p_mod = max(fin_p_mod) if fin_p_mod else float("nan")
            shared_p_jk = float("nan")
            if final_p_jk is not None:
                fin_p_jk = [float(final_p_jk[m_row]) for m_row in unp_members if math.isfinite(float(final_p_jk[m_row]))]
                shared_p_jk = max(fin_p_jk) if fin_p_jk else float("nan")
            for m_row in unp_members:
                final_w_tbl.alias_group[m_row] = aid
                final_w_tbl.p_value[m_row] = shared_p_mod
                final_w_tbl.test_kind[m_row] = "T2b_aliased"
                final_ag_z[m_row] = float(final_w_tbl.z_score[m_row])
                final_ag_p[m_row] = shared_p_jk if final_p_jk is not None else shared_p_mod
                if final_p_jk is not None:
                    final_p_jk[m_row] = shared_p_jk

        # DMK-S1 (3.1) & DMK-S17: annotate unpeeled balanced 2-vs-2 groups passing
        # individual departure gates for any active ungrouped row with p <= 0.05.
        use_jk_post = bool(use_jk_peel_gate and final_p_jk is not None and final_z_jk is not None)
        z_cand_f = final_z_jk if use_jk_post else final_w_tbl.z_score
        p_cand_f = final_p_jk if use_jk_post else final_w_tbl.p_value
        ungrouped_f = active_f & (final_w_tbl.alias_group < 0)
        cand_f = np.flatnonzero(
            ungrouped_f & np.isfinite(p_cand_f) & np.isfinite(z_cand_f) & (p_cand_f <= 0.05)
        )
        if cand_f.size > 0:
            ord_f = cand_f[np.argsort(-np.abs(z_cand_f[cand_f]))]
            for r_i in ord_f.tolist():
                if not ungrouped_f[r_i]:
                    continue
                tie_post = _detect_2v2_tie_line(
                    cur_res,
                    sel_f,
                    ungrouped_f,
                    z_cand_f,
                    r_i,
                    use_jk=use_jk_post,
                    df_t_val=cur_res["df_t"],  # type: ignore[arg-type]
                )
                if tie_post is None:
                    continue
                members_p, p_rows_p, _, z_abs_p, p_grp_p = tie_post
                aid_p = next_alias_id
                next_alias_id += 1
                p_set_p = set(p_rows_p)
                for m_row in members_p:
                    sgn = 1.0 if m_row in p_set_p else -1.0
                    final_w_tbl.alias_group[m_row] = aid_p
                    final_w_tbl.test_kind[m_row] = "T2b_alias_group"
                    final_ag_z[m_row] = sgn * z_abs_p
                    final_ag_p[m_row] = p_grp_p
                    ungrouped_f[m_row] = False

    # Overlay peeled words' pre-peel stats onto the final table and JK arrays.
    for row_i, rec in peeled_records.items():
        final_w_tbl.obs[row_i] = rec["obs"]
        final_w_tbl.exp[row_i] = rec["exp"]
        final_w_tbl.delta_hat[row_i] = rec["delta_hat"]
        final_w_tbl.delta_is_boundary[row_i] = rec["delta_is_boundary"]
        final_w_tbl.se_delta[row_i] = rec["se_delta"]
        final_w_tbl.z_score[row_i] = rec["z_score"]
        final_w_tbl.g2_1[row_i] = rec["g2_1"]
        final_w_tbl.deviance_bound[row_i] = rec["deviance_bound"]
        final_w_tbl.leverage_1_minus_h[row_i] = rec["leverage_1_minus_h"]
        final_w_tbl.p_value[row_i] = rec["p_value"]
        final_w_tbl.peel_step[row_i] = rec["peel_step"]
        final_w_tbl.test_kind[row_i] = rec["test_kind"]
        final_w_tbl.alias_group[row_i] = rec["alias_group"]
        final_ag_z[row_i] = rec["alias_group_z"]
        final_ag_p[row_i] = rec["alias_group_p"]
        if final_z_jk is not None:
            final_z_jk[row_i] = rec["z_jk"]
        if final_p_jk is not None:
            final_p_jk[row_i] = rec["p_jk"]
        if final_se_jk is not None:
            final_se_jk[row_i] = rec["se_jk"]

    final_w_tbl.alias_group_z = final_ag_z
    final_w_tbl.alias_group_p = final_ag_p
    final_w_tbl.unpeeled_delta_hat = unpeeled_delta_snap
    final_w_tbl.unpeeled_z_score = unpeeled_z_snap

    # DMK-S21: if any peel step failed to converge, fail closed across mask and word outputs.
    final_mres_res0: MaskTestResult = res0["mask_result"]  # type: ignore[assignment]
    if int(res0.get("n_ipf_nonconverged", 0)) > 0:
        final_w_tbl.p_value[:] = np.nan
        final_w_tbl.z_score[:] = np.nan
        if final_w_tbl.alias_group_z is not None:
            final_w_tbl.alias_group_z[:] = np.nan
        if final_w_tbl.alias_group_p is not None:
            final_w_tbl.alias_group_p[:] = np.nan
        if final_p_jk is not None:
            final_p_jk[:] = np.nan
        if final_z_jk is not None:
            final_z_jk[:] = np.nan
        if final_se_jk is not None:
            final_se_jk[:] = np.nan
        final_mres_res0 = MaskTestResult(
            mask=final_mres_res0.mask,
            g2=final_mres_res0.g2,
            df=final_mres_res0.df,
            p_value=float("nan"),
            rs_scale=final_mres_res0.rs_scale,
            df_eff=final_mres_res0.df_eff,
            ipf=final_mres_res0.ipf,
        )
        final_mres = MaskTestResult(
            mask=final_mres.mask,
            g2=final_mres.g2,
            df=final_mres.df,
            p_value=float("nan"),
            rs_scale=final_mres.rs_scale,
            df_eff=final_mres.df_eff,
            ipf=final_mres.ipf,
        )

    return StratifiedCMHResult(
        word_table=final_w_tbl,
        mask_result=final_mres_res0,
        word_z_jk=final_z_jk,
        word_p_jk=final_p_jk,
        df_t=res0["df_t"],  # type: ignore[arg-type]
        nu_rs=res0["nu_rs"],  # type: ignore[arg-type]
        z_blocks_centered=res0["z_blocks_centered"],  # type: ignore[arg-type]
        n_strata_used=int(res0["n_strata_used"]),  # type: ignore[arg-type]
        n_strata_dropped_sparse=int(res0["n_strata_dropped_sparse"]),  # type: ignore[arg-type]
        obs_sum=res0["obs_sum"],  # type: ignore[arg-type]
        exp_sum=res0["exp_sum"],  # type: ignore[arg-type]
        u_cmh=res0["u_cmh"],  # type: ignore[arg-type]
        sigma_cmh=res0["sigma_cmh"],  # type: ignore[arg-type]
        word_se_jk=final_se_jk,
        post_mask_result=final_mres,
        peel_g2_trace=np.asarray(peel_g2_trace, dtype=np.float64),
        g2_res_trace=np.asarray(g2_res_trace, dtype=np.float64),
        n_aliased_peels=int(n_aliased_peels),
        blank_mask_post=cur_blank.copy(),
        b0_basis=b0,
        n_ipf_nonconverged=int(res0.get("n_ipf_nonconverged", 0)),
        insufficient_blocks=insufficient_blks,
    )


def stratified_cmh_scan(
    corpus: Corpus,
    mask: Mask,
    *,
    n_strata: int = 8,
    gc_window_bp: int | None = 1_000,
    use_existing_strata: bool = True,
    prior_mode: Literal["E2", "E3"] = "E2",
    pseudocount: float = 0.5,
    min_stratum_windows: int = 32,
    min_expected_cell: float = 0.0,
    mask_idx: int = 0,
) -> WordScanTable:
    """Thin wrapper around :func:`stratified_cmh_core` for GC-stratified word CMH."""
    res = stratified_cmh_core(
        corpus,
        mask,
        mode="gc_cmh",
        n_strata=n_strata,
        gc_window_bp=gc_window_bp,
        use_existing_strata=use_existing_strata,
        prior_mode=prior_mode,
        pseudocount=pseudocount,
        min_stratum_count=min_stratum_windows,
        min_expected_cell=min_expected_cell,
        mask_idx=mask_idx,
        compute_blocks=False,
    )
    return res.word_table


def e4_gap_stratified_scan(
    corpus: Corpus,
    mask: Mask,
    *,
    e4_max_span: int = 8,
    min_stratum_count: int = 16,
    min_expected_cell: float = 0.0,
    gc_strata_n: int | None = None,
    gc_window_bp: int | None = 1_000,
    mask_idx: int = 0,
) -> WordScanTable:
    """Thin wrapper around :func:`stratified_cmh_core` for E4 / GC x gap word CMH."""
    use_gc = gc_strata_n is not None and int(gc_strata_n) >= 2
    res = stratified_cmh_core(
        corpus,
        mask,
        mode="e4_gc_cmh" if use_gc else "e4",
        n_strata=int(gc_strata_n) if use_gc else 1,
        gc_window_bp=gc_window_bp,
        use_existing_strata=True,
        e4_max_span=e4_max_span,
        min_stratum_count=min_stratum_count,
        min_expected_cell=min_expected_cell,
        mask_idx=mask_idx,
        compute_blocks=False,
    )
    return res.word_table


def stratified_q_cmh(
    corpus: Corpus,
    mask: Mask,
    *,
    mode: Literal["gc_cmh", "e4", "e4_gc_cmh"] = "gc_cmh",
    n_strata: int = 8,
    gc_window_bp: int | None = 1_000,
    explainer: Literal["E2", "E3"] = "E2",
    prior_pseudocount: float = 0.5,
    e4_max_span: int = 8,
    min_stratum_count: int = 16,
    min_expected_cell: float = 0.0,
    blank_mask: np.ndarray | None = None,
    block_size: int | None = None,
    max_blocks: int = 256,
    tol: float = 1e-10,
    max_iter: int = 2000,
) -> MaskTestResult:
    """Thin wrapper around :func:`stratified_cmh_core` returning omnibus ``Q_CMH``."""
    res = stratified_cmh_core(
        corpus,
        mask,
        mode=mode,
        n_strata=n_strata,
        gc_window_bp=gc_window_bp,
        prior_mode=explainer,
        pseudocount=prior_pseudocount,
        e4_max_span=e4_max_span,
        min_stratum_count=min_stratum_count,
        min_expected_cell=min_expected_cell,
        blank_mask=blank_mask,
        block_size=block_size,
        max_blocks=max_blocks,
        tol=tol,
        max_iter=max_iter,
        compute_blocks=block_size is not None,
    )
    return res.mask_result


# ---------------------------------------------------------------------------
# 6. Minimum-Effect Hypothesis Test H_0: |delta| <= delta0
# ---------------------------------------------------------------------------
def minimum_effect_test(
    delta_hat: np.ndarray,
    se_delta: np.ndarray,
    delta0: float,
    *,
    delta_is_boundary: np.ndarray | None = None,
    df_t: float | np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Test minimum-effect null ``H_0: |delta| <= delta0`` safely across boundaries.

    Computes signed ``z_delta0 = sign(delta_hat) * max(0, |delta_hat| - delta0) / se_delta``
    and two-sided ``p = 2 * sf(|z_delta0|)`` (``1.0`` whenever ``|delta_hat| <= delta0``).
    When ``df_t`` is provided (e.g. from block jackknife, ``P4-B5``), uses the
    finite-sample Student-``t_{df_t}`` tail instead of ``N(0, 1)``.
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

    df_arr: np.ndarray | None = None
    if df_t is not None:
        df_arr = np.broadcast_to(np.asarray(df_t, dtype=np.float64), d_arr.shape)

    z_out = np.zeros(d_arr.shape, dtype=np.float64)
    p_out = np.ones(d_arr.shape, dtype=np.float64)

    finite_d = np.isfinite(d_arr)
    finite_pos_se = np.isfinite(se_arr) & (se_arr > 0.0)

    # Normal / Student-t finite path (including Haldane-Anscombe regularised boundary cells).
    valid = finite_d & finite_pos_se
    if np.any(valid):
        d_v = d_arr[valid]
        se_v = se_arr[valid]
        excess = np.maximum(0.0, np.abs(d_v) - float(delta0))
        z_v = np.where(excess > 0.0, np.sign(d_v) * (excess / se_v), 0.0)
        z_out[valid] = z_v
        if df_arr is not None:
            df_v = df_arr[valid]
            p_v = np.empty_like(z_v)
            fin_df = np.isfinite(df_v) & (df_v > 0.0)
            if np.any(fin_df):
                p_v[fin_df] = _t_two_sided_p(z_v[fin_df], df=df_v[fin_df]) if np.ndim(df_v[fin_df]) == 0 else np.asarray(2.0 * sp_stats.t.sf(np.abs(z_v[fin_df]), df=np.maximum(df_v[fin_df], 1.0)), dtype=np.float64)
            if np.any(~fin_df):
                p_v[~fin_df] = _norm_two_sided_p(z_v[~fin_df])
            p_out[valid] = p_v
        else:
            p_out[valid] = _norm_two_sided_p(z_v)

    # Non-boundary infinite effect with finite positive SE -> +/-inf, p = 0.0.
    inf_non_bdry = np.isinf(d_arr) & finite_pos_se & (~bdry)
    if np.any(inf_non_bdry):
        z_out[inf_non_bdry] = np.sign(d_arr[inf_non_bdry]) * np.inf
        p_out[inf_non_bdry] = 0.0

    # All remaining entries (NaN, se <= 0, se == +inf, inf/inf, or unregularised
    # boundary inf) stay conservatively at z = 0.0, p = 1.0 with zero NaNs.
    return z_out, p_out


__all__ = [
    "BlockVarianceResult",
    "StratifiedCMHResult",
    "block_jackknife_variance",
    "e4_gap_stratified_scan",
    "minimum_effect_test",
    "rao_scott_scale_t1",
    "stratified_cmh_core",
    "stratified_cmh_scan",
    "stratified_q_cmh",
]
