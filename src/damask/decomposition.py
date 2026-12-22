"""Mask-level diffuse vs. focal higher-order decomposition for Damask (Phase 4A).

Implements Proposal ``docs/DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md`` (v0.2):

- Mask-level RMS effect size, non-central chi-square minimum-effect testing,
  and deterministic down-sampling stability (``DC-F1``, ``DC-A1``).
- Noise-debiased peeling fraction ``f*_peel`` (``DC-F2``).
- Unbiased Hermite-moment participation ratio ``N_eff_WH`` with CI suppression
  (``DC-F3``) and full-``4^r`` active-cell deviance share ``N_eff_cell``
  (Carbon ``[IMPORTANT-1]``).
- G8 geometry-exchangeability and symmetric-mixture ``SW_all`` cumulant sign
  check (``DC-F6``, ``DC-A5``).
- Exact closed-form ``tau``-adapted Walsh-Hadamard basis ``B_WH_tau``
  (Carbon ``[CRITICAL-2]``), symmetric Löwdin/Mahalanobis whitening, and
  rank-1 product-tensor factor peakedness fit (``DC-F5``, ``DC-A3``).
- Post-peel exact 1-df Rao score template projections (with Fisher-orthogonal
  ``GU_wobble_orth`` / ``GU_stack_orth``), WH-coordinate max scan,
  Klein-four relational-sector subspace test, and Pythagorean Amari order
  decomposition (``DC-A2``, ``DC-A4``, ``DC-F11``).
- Excess spectrum ``E(S)`` (fixing Carbon ``[CRITICAL-1]`` double-``df``
  division) and direct 1-df 3-bp coding phase-class contrast (``DC-F8``).
- Geometry-family assignment/aggregation (``DC-A6``), exact 8-leaf mutually
  exclusive regime decision tree (v0.2 §3.5), order-balanced closed-testing
  FWER allocation, and high-level background/contrast orchestrators.
"""

from __future__ import annotations

import dataclasses
import functools
import itertools
import math
from collections.abc import Sequence
from typing import Any

import numpy as np
from scipy import linalg as la
from scipy import optimize, special, stats as sp_stats

from damask import calibration, contrasts, ipf, multiplicity, stats
from damask.masks import build_rc_word_perm, palindromic_sym_df
from damask.types import (
    ALPHABET_SIZE,
    BASE_C,
    BASE_G,
    BASE_T,
    BlockCountTables,
    DecompositionConfig,
    DiffuseSubtype,
    GeometryFamilySummary,
    IPFResult,
    Mask,
    MaskCountTable,
    MaskDecompositionCard,
    NullSpaceFisher,
    RegimeLabel,
    StrandMode,
)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
_LEVERAGE_GUARD: float = 1e-10
_SVD_RANK_TOL: float = 1e-10
_MIN_DENOM: float = 1e-12

_SINGLE_BASE_WH: np.ndarray = np.array(
    [
        [-0.5, +0.5, +0.5, -0.5],  # SW (tau-even, +1)
        [+0.5, -0.5, +0.5, -0.5],  # RY (tau-odd,  -1)
        [+0.5, +0.5, -0.5, -0.5],  # KM (tau-odd,  -1)
    ],
    dtype=np.float64,
)
_SINGLE_BASE_WH_SIGMA: tuple[int, int, int] = (+1, -1, -1)
_WH_NAMES: tuple[str, str, str] = ("SW", "RY", "KM")

_G_REQUIRED_KEYS: tuple[str, ...] = (
    "g0_hygiene",
    "g1_min_effect",
    "g2_rung3",
    "g3_strat_jk",
    "g4_e4_or_c10",
    "g5_full_4r",
    "g6_post_peel",
    "g7_order_specific",
    "g8_exchangeable",
)


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------
def _cell_deviance_array(
    obs: np.ndarray,
    exp: np.ndarray,
    active: np.ndarray,
) -> np.ndarray:
    """Element-wise Poisson deviance 2[n log(n/m) - (n - m)] >= 0 on active cells."""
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


def _norm_two_sided_p(z: float) -> float:
    if not math.isfinite(z):
        return 0.0 if math.isinf(z) else float("nan")
    return float(special.erfc(abs(z) / math.sqrt(2.0)))


def _is_contrast_table_shape(shape: tuple[int, ...], is_contrast: bool | None) -> bool:
    if is_contrast is not None:
        return bool(is_contrast)
    if len(shape) < 3:
        return False
    return shape[-1] != ALPHABET_SIZE or any(s != ALPHABET_SIZE for s in shape[:-1])


def _effective_n_from_counts(counts: np.ndarray, is_contrast: bool) -> float:
    """Effective sample size N_S: total windows for background, fg*bg/(fg+bg) for K=2 contrast."""
    arr = np.asarray(counts, dtype=np.float64)
    if not is_contrast:
        return float(np.sum(arr))
    k_levels = arr.shape[-1]
    totals = arr.reshape(-1, k_levels).sum(axis=0)
    pos = totals[totals > 0.0]
    if pos.size < 2:
        return 0.0
    if pos.size == 2:
        return float((pos[0] * pos[1]) / (pos[0] + pos[1]))
    # General K >= 3 conservative harmonic effective N
    return float(1.0 / np.sum(1.0 / pos))


def _collapse_contrast_to_word_table(
    obs: np.ndarray,
    exp: np.ndarray,
    active_mask: np.ndarray,
    r: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Collapse a ``(4,)*r + (2,)`` binary contrast table to exact harmonic-weight word arrays.

    Returns ``(resid_word, var_weight_word, active_word)`` each of shape ``(4**r,)`` where
    ``resid_word = obs_1 - m_1`` and ``var_weight_word = m_0 * m_1 / (m_0 + m_1)``.
    """
    n_words = ALPHABET_SIZE ** r
    obs_2d = obs.reshape(n_words, 2)
    exp_2d = exp.reshape(n_words, 2)
    act_2d = active_mask.reshape(n_words, 2)
    m0 = exp_2d[:, 0]
    m1 = exp_2d[:, 1]
    active_word = act_2d[:, 0] & act_2d[:, 1] & (m0 > 0.0) & (m1 > 0.0)
    v_harm = np.zeros(n_words, dtype=np.float64)
    v_harm[active_word] = (m0[active_word] * m1[active_word]) / (
        m0[active_word] + m1[active_word]
    )
    resid = np.zeros(n_words, dtype=np.float64)
    resid[active_word] = obs_2d[active_word, 1] - m1[active_word]
    return resid, v_harm, active_word


def _restrict_basis_to_active(
    b_base: np.ndarray,
    active_word: np.ndarray,
) -> np.ndarray:
    """Exact null-space basis ``B[S_+, :] @ ker(B[S_0, :])`` embedded in full ``(4**r, d_eff)``."""
    n_words = b_base.shape[0]
    zero_set = ~active_word
    if not np.any(zero_set):
        return np.array(b_base, dtype=np.float64, copy=True)
    b_zero = b_base[zero_set, :]
    _, s_vals, vt = la.svd(b_zero, full_matrices=True, check_finite=False)
    s_max = float(s_vals[0]) if s_vals.size > 0 else 0.0
    rank = int(np.sum(s_vals > _SVD_RANK_TOL * max(1.0, s_max)))
    n_0 = vt[rank:, :].T
    if n_0.shape[1] == 0:
        return np.empty((n_words, 0), dtype=np.float64)
    out = np.zeros((n_words, n_0.shape[1]), dtype=np.float64)
    out[active_word, :] = b_base[active_word, :] @ n_0
    return out


# ---------------------------------------------------------------------------
# 1. Effect size, minimum-effect test, down-sampling stability, f*_peel, N_eff
# ---------------------------------------------------------------------------
def mask_rms_effect_size(
    g2: float,
    df_eff: float,
    n_eff: float,
    cal_scale: float = 1.0,
) -> float:
    """Mask-level RMS top-order log-interaction effect size ``epsilon_rms``.

    Computes ``sqrt(max(0, (g2 / cal_scale - df_eff) / n_eff))``.
    """
    g2_f = float(g2)
    df_f = float(df_eff)
    n_f = float(n_eff)
    cal_f = float(cal_scale)
    if cal_f <= 0.0 or not math.isfinite(cal_f):
        raise ValueError(f"cal_scale must be finite and > 0, got {cal_scale}")
    if df_f < 0.0 or not math.isfinite(df_f):
        raise ValueError(f"df_eff must be finite and >= 0, got {df_eff}")
    if n_f < 0.0 or not math.isfinite(n_f):
        raise ValueError(f"n_eff must be finite and >= 0, got {n_eff}")
    if math.isnan(g2_f):
        return float("nan")
    if math.isinf(g2_f):
        return float("inf") if g2_f > 0.0 else 0.0
    if n_f == 0.0:
        return 0.0
    excess = max(0.0, g2_f / cal_f - df_f)
    return float(math.sqrt(excess / n_f))


def _ncx2_ncp_ci(
    g2_adj: float,
    df_eff: float,
    alpha: float = 0.05,
) -> tuple[float, float]:
    """Invert non-central chi-square CDF/SF for a (1 - alpha) CI on ``ncp``."""
    tail = 0.5 * float(alpha)
    if df_eff <= 0.0 or not math.isfinite(g2_adj):
        return (0.0, float("inf") if g2_adj == math.inf else 0.0)
    if g2_adj <= 0.0:
        return (0.0, 0.0)

    # Normal-approximation initial estimates for bracket construction.
    z = float(sp_stats.norm.isf(tail))

    def _approx_bounds() -> tuple[float, float]:
        # Solve (g2_adj - df - nc)^2 = 2 * z^2 * (df + 2 * nc)
        a_c = 1.0
        b_c = -2.0 * (g2_adj - df_eff + 2.0 * z * z)
        c_c = (g2_adj - df_eff) ** 2 - 2.0 * z * z * df_eff
        disc = max(0.0, b_c * b_c - 4.0 * a_c * c_c)
        sq = math.sqrt(disc)
        lo = max(0.0, 0.5 * (-b_c - sq))
        hi = max(lo, 0.5 * (-b_c + sq))
        return lo, hi

    approx_lo, approx_hi = _approx_bounds()

    # Lower bound: solve ncx2.sf(g2_adj, df, nc) = tail
    if float(sp_stats.chi2.sf(g2_adj, df=df_eff)) >= tail:
        ncp_lo = 0.0
    else:
        hi_b = max(approx_hi * 1.5, g2_adj + 10.0 * math.sqrt(max(1.0, 2.0 * df_eff)))
        try:
            while float(sp_stats.ncx2.sf(g2_adj, df=df_eff, nc=hi_b)) < tail and hi_b < 1e15:
                hi_b *= 2.0
            f_hi = float(sp_stats.ncx2.sf(g2_adj, df=df_eff, nc=hi_b)) - tail
            if f_hi < 0.0:
                ncp_lo = approx_lo
            else:
                ncp_lo = float(
                    optimize.brentq(
                        lambda nc: float(sp_stats.ncx2.sf(g2_adj, df=df_eff, nc=nc)) - tail,
                        0.0,
                        hi_b,
                        xtol=1e-6,
                        maxiter=120,
                    )
                )
        except (ValueError, RuntimeError):
            ncp_lo = approx_lo

    # Upper bound: solve ncx2.cdf(g2_adj, df, nc) = tail
    if float(sp_stats.chi2.cdf(g2_adj, df=df_eff)) <= tail:
        ncp_hi = 0.0
    else:
        hi_b = max(approx_hi * 2.0, g2_adj + 20.0 * math.sqrt(max(1.0, 2.0 * g2_adj + df_eff)), 10.0)
        try:
            while float(sp_stats.ncx2.cdf(g2_adj, df=df_eff, nc=hi_b)) > tail and hi_b < 1e15:
                hi_b *= 2.0
            f_hi = float(sp_stats.ncx2.cdf(g2_adj, df=df_eff, nc=hi_b)) - tail
            if f_hi > 0.0:
                ncp_hi = approx_hi
            else:
                ncp_hi = float(
                    optimize.brentq(
                        lambda nc: float(sp_stats.ncx2.cdf(g2_adj, df=df_eff, nc=nc)) - tail,
                        ncp_lo,
                        hi_b,
                        xtol=1e-6,
                        maxiter=120,
                    )
                )
        except (ValueError, RuntimeError):
            ncp_hi = approx_hi

    return (max(0.0, ncp_lo), max(max(0.0, ncp_lo), ncp_hi))


def test_mask_min_effect(
    g2: float,
    df_eff: float,
    n_eff: float,
    delta0_mask: float,
    cal_scale: float = 1.0,
    *,
    alpha: float = 0.05,
) -> tuple[float, float, tuple[float, float]]:
    """Non-central chi-square minimum-effect test ``H_0: epsilon_rms <= delta0_mask``.

    Returns ``(epsilon_rms, p_min_effect, (ci_lo, ci_hi))``. When
    ``delta0_mask <= 0``, ``p_min_effect`` falls back to central ``chi2.sf``.
    """
    d0 = float(delta0_mask)
    if d0 < 0.0 or not math.isfinite(d0):
        raise ValueError(f"delta0_mask must be finite and >= 0, got {delta0_mask}")
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must lie in (0, 1), got {alpha}")

    eps = mask_rms_effect_size(g2, df_eff, n_eff, cal_scale=cal_scale)
    if math.isnan(eps):
        return (eps, float("nan"), (float("nan"), float("nan")))

    df_f = float(df_eff)
    n_f = float(n_eff)
    cal_f = float(cal_scale)
    if df_f <= 0.0 or n_f <= 0.0:
        return (eps, 1.0, (0.0, 0.0))

    g2_adj = max(0.0, float(g2) / cal_f)
    if math.isinf(g2_adj):
        return (eps, 0.0, (eps, eps))

    if d0 <= 0.0:
        p_min = float(sp_stats.chi2.sf(g2_adj, df=df_f))
    else:
        nc = n_f * d0 * d0
        p_min = float(sp_stats.ncx2.sf(g2_adj, df=df_f, nc=nc))
        if not math.isfinite(p_min):
            p_min = 0.0 if g2_adj > df_f + nc else 1.0

    ncp_lo, ncp_hi = _ncx2_ncp_ci(g2_adj, df_f, alpha=alpha)
    ci_lo = float(math.sqrt(ncp_lo / n_f))
    ci_hi = float(math.sqrt(ncp_hi / n_f))
    return (eps, p_min, (ci_lo, ci_hi))


def downsampling_stability_check(
    counts: np.ndarray,
    *,
    factors: tuple[int, ...] = (4, 16),
    delta0_mask: float = 0.0,
    cal_scale: float = 1.0,
    min_effect_alpha: float = 0.05,
    is_palindromic_both_strand: bool = False,
    prior: np.ndarray | None = None,
    is_contrast: bool | None = None,
) -> bool:
    """Deterministic expected-count down-sampling stability check for ``epsilon_rms``."""
    obs = np.asarray(counts, dtype=np.float64)
    if obs.ndim < 2:
        raise ValueError(f"counts must have ndim >= 2, got shape {obs.shape}")
    if np.any(obs < 0.0) or not np.all(np.isfinite(obs)):
        raise ValueError("counts must be finite and non-negative")

    contrast_flag = _is_contrast_table_shape(obs.shape, is_contrast)
    n_eff = _effective_n_from_counts(obs, contrast_flag)
    if n_eff <= 0.0:
        return False

    fit = ipf.ipf(obs, prior=prior, compute_diagnostics=False, return_log_potentials=False)
    exp = np.asarray(fit.expected, dtype=np.float64)
    active = exp > 0.0
    g2_raw = float(np.sum(_cell_deviance_array(obs, exp, active)))
    pal_scale = 0.5 if is_palindromic_both_strand else 1.0
    g2_full = max(0.0, pal_scale * g2_raw)
    if not math.isfinite(g2_full):
        return False

    if is_palindromic_both_strand:
        r = obs.ndim - 1 if contrast_flag else obs.ndim
        base_df = palindromic_sym_df(r)
        df_eff = float(base_df * (obs.shape[-1] - 1) if contrast_flag else base_df)
    else:
        df_eff = float(math.prod(s - 1 for s in obs.shape))

    eps_full = mask_rms_effect_size(g2_full, df_eff, n_eff, cal_scale=cal_scale)
    if eps_full <= 0.0 or (delta0_mask > 0.0 and eps_full <= delta0_mask):
        return False

    ncp_full = max(0.0, g2_full / float(cal_scale) - df_eff)
    for fac in factors:
        f_val = float(fac)
        if f_val <= 1.0:
            continue
        # Expected G^2 under independent sub-sampling by factor f:
        #   E[G^2_sub / cal_scale] = df_eff + ncp_full / f
        g2_s = float(cal_scale) * (df_eff + ncp_full / f_val)
        eps_s, p_min_s, (ci_lo, ci_hi) = test_mask_min_effect(
            g2_s,
            df_eff,
            n_eff / f_val,
            delta0_mask,
            cal_scale=cal_scale,
            alpha=min_effect_alpha,
        )
        if eps_s < 0.5 * eps_full:
            return False
        if delta0_mask > 0.0 and eps_s <= delta0_mask:
            return False
        if not (ci_lo <= eps_full <= ci_hi):
            return False
        if delta0_mask == 0.0 and p_min_s > min_effect_alpha:
            return False
    return True


def compute_f_peel_star(
    peel_g2_trace: Sequence[float] | np.ndarray,
    g2_init: float,
    df_eff: float,
    cal_scale: float = 1.0,
) -> tuple[float, float]:
    """Noise-debiased peeling fraction ``(f_peel_star_1, f_peel_star_kmax)`` (DC-F2)."""
    trace = np.asarray(peel_g2_trace, dtype=np.float64).ravel()
    if trace.size == 0:
        return (0.0, 0.0)
    cal_f = max(float(cal_scale), _MIN_DENOM)
    denom = max(_MIN_DENOM, float(g2_init) - cal_f * float(df_eff))
    step_excess = np.maximum(0.0, np.abs(trace) - cal_f)
    f1 = float(np.clip(step_excess[0] / denom, 0.0, 1.0))
    fk = float(np.clip(float(np.sum(step_excess)) / denom, 0.0, 1.0))
    return (f1, fk)


def compute_unbiased_neff_wh(
    z_sym: np.ndarray,
    block_z_sym: np.ndarray | None = None,
    *,
    alpha: float = 0.05,
) -> tuple[float, tuple[float, float]]:
    """Unbiased Hermite-moment participation ratio ``N_eff_WH = S2^2 / S4`` (DC-F3).

    Suppresses ``(nan, (nan, nan))`` whenever ``S2 <= 0``, ``S4 <= 0``, or the
    ``(1 - alpha)`` confidence interval for ``S4`` covers ``0``.
    """
    if not (0.0 < alpha < 1.0):
        raise ValueError(f"alpha must lie in (0, 1), got {alpha}")
    z = np.asarray(z_sym, dtype=np.float64).ravel()
    finite = np.isfinite(z)
    z = z[finite]
    if z.size == 0:
        return (float("nan"), (float("nan"), float("nan")))

    z2 = z * z
    s2 = float(np.sum(z2 - 1.0))
    s4 = float(np.sum(z2 * z2 - 6.0 * z2 + 3.0))
    if s2 <= 0.0 or s4 <= 0.0 or not (math.isfinite(s2) and math.isfinite(s4)):
        return (float("nan"), (float("nan"), float("nan")))

    if block_z_sym is not None:
        bz = np.asarray(block_z_sym, dtype=np.float64)
        if bz.ndim != 2 or bz.shape[0] != finite.size or bz.shape[1] < 2:
            raise ValueError(
                f"block_z_sym must have shape ({finite.size}, B) with B >= 2, got {bz.shape}"
            )
        bz_f = bz[finite, :]
        n_b = bz_f.shape[1]
        bz2 = bz_f * bz_f
        s2_b = np.sum(bz2 - 1.0, axis=0)
        s4_b = np.sum(bz2 * bz2 - 6.0 * bz2 + 3.0, axis=0)
        jk_scale = float(n_b - 1) / float(n_b)
        se_s4 = float(math.sqrt(jk_scale * float(np.sum((s4_b - float(np.mean(s4_b))) ** 2))))
        t_crit = float(sp_stats.t.ppf(1.0 - 0.5 * alpha, df=n_b - 1))
        if (s4 - t_crit * se_s4) <= 0.0:
            return (float("nan"), (float("nan"), float("nan")))
        neff = float((s2 * s2) / s4)
        if np.all(s2_b > 0.0) and np.all(s4_b > 0.0):
            neff_b = (s2_b * s2_b) / s4_b
            se_neff = float(
                math.sqrt(jk_scale * float(np.sum((neff_b - float(np.mean(neff_b))) ** 2)))
            )
            ci_lo = max(0.0, neff - t_crit * se_neff)
            ci_hi = max(ci_lo, neff + t_crit * se_neff)
            return (neff, (float(ci_lo), float(ci_hi)))
        # Fallback delta-method CI from block covariance of (S2, S4)
        ds2 = s2_b - float(np.mean(s2_b))
        ds4 = s4_b - float(np.mean(s4_b))
        var_s2 = jk_scale * float(np.sum(ds2 * ds2))
        var_s4 = jk_scale * float(np.sum(ds4 * ds4))
        cov_24 = jk_scale * float(np.sum(ds2 * ds4))
        g2 = 2.0 * s2 / s4
        g4 = -(s2 * s2) / (s4 * s4)
        var_neff = max(0.0, g2 * g2 * var_s2 + 2.0 * g2 * g4 * cov_24 + g4 * g4 * var_s4)
        se_neff = math.sqrt(var_neff)
        return (neff, (float(max(0.0, neff - t_crit * se_neff)), float(neff + t_crit * se_neff)))

    # Analytical delta-method variance on unit-variance coordinates z_i ~ N(mu_i, 1):
    #   Var(He_2(z)) = 2 + 4 mu^2
    #   Var(He_4(z)) = 24 + 96 mu^2 + 72 mu^4 + 16 mu^6
    #   Cov(He_2, He_4) = 12 mu^2 + 8 mu^4
    m2 = np.maximum(0.0, z2 - 1.0)
    var_s2 = float(np.sum(2.0 + 4.0 * m2))
    var_s4 = float(np.sum(24.0 + 96.0 * m2 + 72.0 * (m2 * m2) + 16.0 * (m2 * m2 * m2)))
    cov_24 = float(np.sum(12.0 * m2 + 8.0 * (m2 * m2)))
    z_crit = float(sp_stats.norm.isf(0.5 * alpha))
    se_s4 = math.sqrt(max(0.0, var_s4))
    if (s4 - z_crit * se_s4) <= 0.0:
        return (float("nan"), (float("nan"), float("nan")))

    neff = float((s2 * s2) / s4)
    g2 = 2.0 * s2 / s4
    g4 = -(s2 * s2) / (s4 * s4)
    var_neff = max(0.0, g2 * g2 * var_s2 + 2.0 * g2 * g4 * cov_24 + g4 * g4 * var_s4)
    se_neff = math.sqrt(var_neff)
    ci_lo = float(max(0.0, neff - z_crit * se_neff))
    ci_hi = float(max(ci_lo, neff + z_crit * se_neff))
    return (neff, (ci_lo, ci_hi))


def compute_neff_cell(
    obs: np.ndarray,
    exp: np.ndarray,
    active_mask: np.ndarray | None = None,
    *,
    is_contrast: bool | None = None,
) -> float:
    """Full-``4^r`` active-cell deviance-share effective count ``N_eff_cell``.

    For contrast tables ``(4,)*r + (K,)``, sums Poisson deviance across the
    label axis ``axis=-1`` before normalizing shares (fixing Carbon
    ``[IMPORTANT-1]`` factor-of-2 bug).
    """
    o = np.asarray(obs, dtype=np.float64)
    e = np.asarray(exp, dtype=np.float64)
    if o.shape != e.shape:
        raise ValueError(f"obs shape {o.shape} != exp shape {e.shape}")
    if active_mask is None:
        act = e > 0.0
    else:
        act = np.asarray(active_mask, dtype=bool).reshape(o.shape) & (e > 0.0)

    d = _cell_deviance_array(o, e, act)
    if _is_contrast_table_shape(o.shape, is_contrast):
        d_word = np.sum(d, axis=-1)
        act_word = np.any(act, axis=-1)
    else:
        d_word = d
        act_word = act

    d_pos = d_word[act_word]
    if d_pos.size == 0 or not np.all(np.isfinite(d_pos)):
        return 0.0
    total = float(np.sum(d_pos))
    if total <= 0.0:
        return 0.0
    p = d_pos / total
    sum_p2 = float(np.sum(p * p))
    return float(1.0 / sum_p2) if sum_p2 > 0.0 else 0.0


# ---------------------------------------------------------------------------
# 2. G8 geometry-exchangeability & latent-composition check (DC-F6, DC-A5)
# ---------------------------------------------------------------------------
def check_g8_exchangeability(
    cards_same_order: Sequence[MaskDecompositionCard],
    *,
    sw_z_by_order: dict[int, float] | None = None,
    cv_thresh: float = 0.25,
) -> dict[str, bool | float]:
    """Check G8 geometry exchangeability and symmetric-mixture ``SW_all`` cumulant signs."""
    if cv_thresh < 0.0 or not math.isfinite(cv_thresh):
        raise ValueError(f"cv_thresh must be finite and >= 0, got {cv_thresh}")

    cumulant_match = False
    if sw_z_by_order is not None and (2 in sw_z_by_order) and (4 in sw_z_by_order):
        z2 = float(sw_z_by_order[2])
        z4 = float(sw_z_by_order[4])
        # Scale-consistent odd-order tolerance so finite-sample 50/50 domain
        # asymmetry at large |z2|, |z4| does not spuriously fail |z3| < 2.5.
        odd_tol = max(2.5, 0.15 * min(abs(z2), abs(z4)))
        z3_ok = True if 3 not in sw_z_by_order else abs(float(sw_z_by_order[3])) < odd_tol
        z5_ok = True if 5 not in sw_z_by_order else abs(float(sw_z_by_order[5])) < odd_tol
        cumulant_match = bool(
            math.isfinite(z2)
            and math.isfinite(z4)
            and z2 > 2.0
            and z4 < -2.0
            and z3_ok
            and z5_ok
        )

    eps_vals = np.array(
        [float(c.epsilon_rms) for c in cards_same_order if math.isfinite(c.epsilon_rms)],
        dtype=np.float64,
    )
    if eps_vals.size < 2:
        return {
            "exchangeable": False,
            "is_compositional_domain": bool(cumulant_match),
            "geom_cv": 0.0,
            "cumulant_match": bool(cumulant_match),
        }

    mean_eps = float(np.mean(eps_vals))
    if mean_eps <= 0.0:
        geom_cv = 0.0
        exchangeable = False
    else:
        geom_cv = float(np.std(eps_vals, ddof=0) / mean_eps)
        exchangeable = bool(geom_cv <= float(cv_thresh))

    return {
        "exchangeable": exchangeable,
        "is_compositional_domain": bool(exchangeable or cumulant_match),
        "geom_cv": geom_cv,
        "cumulant_match": bool(cumulant_match),
    }


# ---------------------------------------------------------------------------
# 3. Exact tau-adapted WH basis, Löwdin whitening & rank-1 peakedness
# ---------------------------------------------------------------------------
def _wh_kron_vec(b_tuple: tuple[int, ...]) -> np.ndarray:
    vec = _SINGLE_BASE_WH[b_tuple[0]]
    for idx in b_tuple[1:]:
        vec = np.kron(vec, _SINGLE_BASE_WH[idx])
    return vec


@functools.lru_cache(maxsize=32)
def build_tau_adapted_wh_basis(
    r: int,
    is_palindromic_both_strand: bool = False,
) -> np.ndarray:
    """Closed-form orthonormal ``tau``-adapted Walsh-Hadamard basis ``B_WH_tau``.

    On ``{A=0, C=1, G=2, T=3}``:
      ``c_SW = (-1, +1, +1, -1)/2`` (``sigma = +1``),
      ``c_RY = (+1, -1, +1, -1)/2`` (``sigma = -1``),
      ``c_KM = (+1, +1, -1, -1)/2`` (``sigma = -1``).

    When ``is_palindromic_both_strand=True``, returns the exact ``d_+(r)``-dim
    ``tau``-symmetric basis (``6, 12, 45, 117`` for ``r = 2..5``) satisfying
    ``B.T @ B == I`` and ``P_tau @ B == B``.
    """
    order = int(r)
    if order < 2:
        raise ValueError(f"Order must be >= 2, got {r}")

    cols: list[np.ndarray] = []
    inv_sqrt2 = 1.0 / math.sqrt(2.0)

    for b_tuple in itertools.product((0, 1, 2), repeat=order):
        if not is_palindromic_both_strand:
            cols.append(_wh_kron_vec(b_tuple))
            continue

        rev_tuple = b_tuple[::-1]
        sign = 1
        for idx in b_tuple:
            sign *= _SINGLE_BASE_WH_SIGMA[idx]

        if b_tuple == rev_tuple:
            if sign == 1:
                cols.append(_wh_kron_vec(b_tuple))
        elif b_tuple < rev_tuple:
            v_b = _wh_kron_vec(b_tuple)
            v_rev = _wh_kron_vec(rev_tuple)
            cols.append(inv_sqrt2 * (v_b + float(sign) * v_rev))

    basis = np.ascontiguousarray(np.column_stack(cols), dtype=np.float64)
    basis.setflags(write=False)
    return basis


@functools.lru_cache(maxsize=32)
def _build_v4_relational_wh_basis(
    r: int,
    is_palindromic_both_strand: bool = False,
) -> np.ndarray:
    """Orthonormal basis for the Klein-four (``V_4``) relational-sector subspace.

    Dimension on single/asymmetric masks is ``(3^r + 3 * (-1)^r) / 4``
    (``3, 6, 21, 60`` for ``r = 2..5``): tuples ``(b_0, ..., b_{r-1})`` whose
    counts ``(n_SW, n_RY, n_KM)`` all share the same parity.
    """
    order = int(r)
    if order < 2:
        raise ValueError(f"Order must be >= 2, got {r}")

    def _is_v4_inv(t: tuple[int, ...]) -> bool:
        c0 = t.count(0) % 2
        c1 = t.count(1) % 2
        c2 = t.count(2) % 2
        return c0 == c1 == c2

    cols: list[np.ndarray] = []
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for b_tuple in itertools.product((0, 1, 2), repeat=order):
        if not _is_v4_inv(b_tuple):
            continue
        if not is_palindromic_both_strand:
            cols.append(_wh_kron_vec(b_tuple))
            continue
        rev_tuple = b_tuple[::-1]
        # Under V_4 invariance, n_RY + n_KM is always even, so sign == +1 automatically.
        if b_tuple == rev_tuple:
            cols.append(_wh_kron_vec(b_tuple))
        elif b_tuple < rev_tuple:
            cols.append(inv_sqrt2 * (_wh_kron_vec(b_tuple) + _wh_kron_vec(rev_tuple)))

    if not cols:
        return np.empty((ALPHABET_SIZE ** order, 0), dtype=np.float64)
    basis = np.ascontiguousarray(np.column_stack(cols), dtype=np.float64)
    basis.setflags(write=False)
    return basis


def lowdin_whiten_wh_scores(
    obs: np.ndarray,
    exp: np.ndarray,
    fisher: NullSpaceFisher,
    is_palindromic_both_strand: bool = False,
    *,
    rc_word_perm: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute symmetric Löwdin/Mahalanobis-whitened ``tau``-adapted WH scores.

    Supports both background ``(4,)*r`` and binary contrast ``(4,)*r + (2,)``
    tables (collapsed via exact harmonic weights ``v_harm = m0*m1/(m0+m1)``).

    Returns ``(z_sym, b_wh_full)`` where ``||z_sym||_2^2 == chi2_score_adj`` and
    ``b_wh_full`` has shape ``(4**r, len(z_sym))`` with zeros on inactive words.
    """
    o = np.asarray(obs, dtype=np.float64)
    e = np.asarray(exp, dtype=np.float64)
    if o.shape != e.shape:
        raise ValueError(f"obs shape {o.shape} != exp shape {e.shape}")

    is_pal_both = bool(is_palindromic_both_strand or fisher.is_palindromic_both_strand)
    is_binary_contrast = (
        o.ndim >= 3
        and o.shape[-1] == 2
        and all(s == ALPHABET_SIZE for s in o.shape[:-1])
    )
    if is_binary_contrast:
        r = o.ndim - 1
        resid_w, var_w, active_w = _collapse_contrast_to_word_table(
            o, e, fisher.active_mask, r
        )
    else:
        if not all(s == ALPHABET_SIZE for s in o.shape):
            raise ValueError(f"Unsupported table shape {o.shape}; expected (4,)*r or (4,)*r + (2,)")
        r = o.ndim
        n_words = ALPHABET_SIZE ** r
        e_flat = e.ravel()
        active_w = fisher.active_mask.reshape(n_words) & (e_flat > 0.0)
        resid_w = np.zeros(n_words, dtype=np.float64)
        var_w = np.zeros(n_words, dtype=np.float64)
        resid_w[active_w] = o.ravel()[active_w] - e_flat[active_w]
        var_w[active_w] = e_flat[active_w]

    n_words = ALPHABET_SIZE ** r
    if rc_word_perm is not None:
        rc_arr = np.asarray(rc_word_perm, dtype=np.intp).ravel()
        if rc_arr.size != n_words:
            raise ValueError(f"rc_word_perm length {rc_arr.size} != {n_words}")

    b_base = build_tau_adapted_wh_basis(r, is_palindromic_both_strand=is_pal_both)
    b_wh_full = _restrict_basis_to_active(b_base, active_w)
    d_wh = b_wh_full.shape[1]
    if d_wh == 0 or not np.any(active_w):
        return (
            np.empty(0, dtype=np.float64),
            np.empty((n_words, 0), dtype=np.float64),
        )

    b_pos = b_wh_full[active_w, :]
    w_pos = var_w[active_w]
    r_pos = resid_w[active_w]

    inv_sqrt_w = 1.0 / np.sqrt(w_pos)
    wb = b_pos * inv_sqrt_w[:, None]
    f_wh = wb.T @ wb
    f_wh = 0.5 * (f_wh + f_wh.T)

    evals, evecs = la.eigh(f_wh)
    max_ev = float(np.max(evals)) if evals.size > 0 else 0.0
    if max_ev <= 0.0:
        return (np.zeros(d_wh, dtype=np.float64), b_wh_full)
    keep = evals > 1e-12 * max_ev
    # Symmetric Löwdin inverse square root F_WH^{-1/2} = U diag(lambda^{-1/2}) U^T
    inv_sqrt_ev = np.zeros_like(evals)
    inv_sqrt_ev[keep] = 1.0 / np.sqrt(evals[keep])
    u_dual = b_pos.T @ (r_pos / w_pos)
    kappa = 2.0 if is_pal_both else 1.0
    z_sym = (evecs @ (inv_sqrt_ev * (evecs.T @ u_dual))) / math.sqrt(kappa)
    return (np.asarray(z_sym, dtype=np.float64), b_wh_full)


def _rank1_als_from_init(
    u: np.ndarray,
    factors_init: list[np.ndarray],
    n_iter: int,
    tol: float,
) -> tuple[float, list[np.ndarray]]:
    r = u.ndim
    factors = [f.copy() for f in factors_init]
    eps_prev = 0.0
    eps = 0.0
    for _ in range(n_iter):
        old_factors = [f.copy() for f in factors]
        for j in range(r):
            # Contract all modes != j sequentially
            cur = u
            # Reduce modes > j from right to left so axis indices stay valid
            for ax in range(r - 1, j, -1):
                cur = np.tensordot(cur, factors[ax], axes=([ax], [0]))
            # Reduce modes < j from left to right (always axis 0)
            for ax in range(j):
                cur = np.tensordot(factors[ax], cur, axes=([0], [0]))
            v_j = cur - float(np.mean(cur))
            norm_j = float(np.linalg.norm(v_j))
            if norm_j > 0.0:
                factors[j] = v_j / norm_j
                eps = norm_j
            else:
                eps = 0.0
        # Compute signed eps = <u, kron(factors)>
        max_change = max(
            1.0 - abs(float(np.dot(f_new, f_old)))
            for f_new, f_old in zip(factors, old_factors)
        )
        if max_change < tol and abs(eps - eps_prev) < tol * max(1.0, abs(eps)):
            break
        eps_prev = eps

    # Final exact signed projection epsilon
    cur = u
    for ax in range(r - 1, -1, -1):
        cur = np.tensordot(cur, factors[ax], axes=([ax], [0]))
    eps_signed = float(cur)
    return eps_signed, factors


def fit_rank1_factor_peakedness(
    u_tensor: np.ndarray,
    r: int,
    *,
    n_iter: int = 50,
    tol: float = 1e-10,
) -> dict[str, object]:
    """Fit a zero-sum rank-1 product tensor ``epsilon * kron_j c_j`` via ALS (DC-F5, DC-A3).

    Returns ``rank1_var_frac``, ``pos_peakedness = tuple(4/3 * max(c_j^2))``,
    ``pred_best_word_share = prod(pi_j)``, and
    ``is_degenerate_iupac = (rank1_var_frac >= 0.70 and max(pi_j) <= 0.45)``.
    """
    order = int(r)
    if order < 2:
        raise ValueError(f"Order must be >= 2, got {r}")
    u = np.asarray(u_tensor, dtype=np.float64).reshape((ALPHABET_SIZE,) * order)
    ss_tot = float(np.sum(u * u))
    if ss_tot <= 0.0 or not math.isfinite(ss_tot):
        default_pi = tuple(1.0 / 3.0 for _ in range(order))
        return {
            "rank1_var_frac": 0.0,
            "pos_peakedness": default_pi,
            "pred_best_word_share": float(math.prod(default_pi)),
            "is_degenerate_iupac": False,
            "epsilon": 0.0,
            "factors": tuple(np.full(ALPHABET_SIZE, 0.0, dtype=np.float64) for _ in range(order)),
        }

    # Build deterministic initializations:
    # (1) mode-wise leading SVD vector (zero-sum projected)
    # (2) max-|u| word indicator (zero-sum projected)
    # (3) uniform WH axes SW/RY/KM
    inits: list[list[np.ndarray]] = []
    svd_init: list[np.ndarray] = []
    for j in range(order):
        mat = np.moveaxis(u, j, 0).reshape(ALPHABET_SIZE, -1)
        left, _, _ = la.svd(mat, full_matrices=False, check_finite=False)
        v = left[:, 0] - float(np.mean(left[:, 0]))
        nrm = float(np.linalg.norm(v))
        svd_init.append(v / nrm if nrm > 0.0 else _SINGLE_BASE_WH[0].copy())
    inits.append(svd_init)

    peak_coords = np.unravel_index(int(np.argmax(np.abs(u))), u.shape)
    word_init: list[np.ndarray] = []
    for b in peak_coords:
        v = -np.full(ALPHABET_SIZE, 0.25, dtype=np.float64)
        v[int(b)] += 1.0
        word_init.append(v / float(np.linalg.norm(v)))
    inits.append(word_init)

    for wh_idx in range(3):
        inits.append([_SINGLE_BASE_WH[wh_idx].copy() for _ in range(order)])

    best_eps = 0.0
    best_factors = svd_init
    for init in inits:
        eps_c, fac_c = _rank1_als_from_init(u, init, n_iter=n_iter, tol=tol)
        if abs(eps_c) > abs(best_eps):
            best_eps = eps_c
            best_factors = fac_c

    rank1_var_frac = float(np.clip((best_eps * best_eps) / ss_tot, 0.0, 1.0))
    pos_peakedness = tuple(
        float(np.clip((4.0 / 3.0) * float(np.max(f * f)), 1.0 / 3.0, 1.0))
        for f in best_factors
    )
    pred_best_word_share = float(math.prod(pos_peakedness))
    is_degenerate_iupac = bool(rank1_var_frac >= 0.70 and max(pos_peakedness) <= 0.50)
    return {
        "rank1_var_frac": rank1_var_frac,
        "pos_peakedness": pos_peakedness,
        "pred_best_word_share": pred_best_word_share,
        "is_degenerate_iupac": is_degenerate_iupac,
        "epsilon": float(best_eps),
        "factors": tuple(best_factors),
    }


# ---------------------------------------------------------------------------
# 4. Post-peel exact 1-df Rao projections, WH max scan, relational sector, Amari
# ---------------------------------------------------------------------------
def _build_pairwise_wc_vector(r: int = 2) -> np.ndarray:
    c_sw, c_ry, c_km = _SINGLE_BASE_WH[0], _SINGLE_BASE_WH[1], _SINGLE_BASE_WH[2]
    assert r == 2
    return np.kron(c_sw, c_sw) - np.kron(c_ry, c_ry) - np.kron(c_km, c_km)


def _build_pairwise_id_vector() -> np.ndarray:
    c_sw, c_ry, c_km = _SINGLE_BASE_WH[0], _SINGLE_BASE_WH[1], _SINGLE_BASE_WH[2]
    return np.kron(c_sw, c_sw) + np.kron(c_ry, c_ry) + np.kron(c_km, c_km)


def _build_pairwise_gu_raw_vector() -> np.ndarray:
    """Raw indicator I(x0 x1 in {(G,T), (T,G)}) centered over 16 dinucleotides."""
    mat = np.zeros((4, 4), dtype=np.float64)
    mat[BASE_G, BASE_T] = 1.0
    mat[BASE_T, BASE_G] = 1.0
    v = mat.ravel()
    return v - float(np.mean(v))


def _build_wc_pair_matrix() -> np.ndarray:
    """4x4 centered Watson-Crick pairing indicator I_WC(a, b) - 1/4."""
    mat = np.full((4, 4), -0.25, dtype=np.float64)
    mat[0, 3] = 0.75
    mat[3, 0] = 0.75
    mat[1, 2] = 0.75
    mat[2, 1] = 0.75
    return mat


def _build_wc_gu_pair_matrix() -> np.ndarray:
    """4x4 Watson-Crick + GU wobble indicator I_{WC+GU}(a, b)."""
    mat = np.zeros((4, 4), dtype=np.float64)
    mat[0, 3] = 1.0
    mat[3, 0] = 1.0
    mat[1, 2] = 1.0
    mat[2, 1] = 1.0
    mat[BASE_G, BASE_T] = 1.0
    mat[BASE_T, BASE_G] = 1.0
    return mat


def _build_r4_stack_templates() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build (WC_stack, GU_stack_raw, CpG_coupling) vectors of length 256 for r=4."""
    wc_m = _build_wc_pair_matrix()
    wc_gu_m = _build_wc_gu_pair_matrix()
    wc_ind = (wc_m > 0.0).astype(np.float64)

    wc_stack = np.zeros((4, 4, 4, 4), dtype=np.float64)
    gu_stack_raw = np.zeros((4, 4, 4, 4), dtype=np.float64)
    cpg_mat = np.zeros((4, 4), dtype=np.float64)
    cpg_mat[BASE_C, BASE_G] = 1.0
    cpg_c = cpg_mat - float(np.mean(cpg_mat))
    cpg_coupling = np.zeros((4, 4, 4, 4), dtype=np.float64)

    for x0, x1, x2, x3 in itertools.product(range(4), repeat=4):
        wc_stack[x0, x1, x2, x3] = wc_m[x0, x3] * wc_m[x1, x2]
        # At least one GU wobble pair in a WC/GU stacked base-pair step
        gu_stack_raw[x0, x1, x2, x3] = (
            wc_gu_m[x0, x3] * wc_gu_m[x1, x2] - wc_ind[x0, x3] * wc_ind[x1, x2]
        )
        cpg_coupling[x0, x1, x2, x3] = cpg_c[x0, x1] * cpg_c[x2, x3]

    return (
        wc_stack.ravel(),
        (gu_stack_raw - float(np.mean(gu_stack_raw))).ravel(),
        cpg_coupling.ravel(),
    )


def _embed_template_vector(phi: np.ndarray, is_binary_contrast: bool) -> np.ndarray:
    if not is_binary_contrast:
        return phi
    out = np.zeros((phi.size, 2), dtype=np.float64)
    out[:, 1] = phi
    return out.ravel()


def post_peel_rao_projections(
    obs: np.ndarray,
    post_m0: IPFResult | np.ndarray,
    post_fisher: NullSpaceFisher,
    mask: Mask,
    *,
    strand_mode: StrandMode,
    block_var: calibration.BlockVarianceResult | None = None,
    rung1_log_odds: np.ndarray | None = None,
    alpha: float = 0.05,
) -> dict[str, object]:
    """Exact 1-df post-peel Rao score projections on ``NullSpaceFisher`` (v0.2 §3.4)."""
    o_arr = np.asarray(obs, dtype=np.float64)
    e_arr = np.asarray(
        post_m0.expected if isinstance(post_m0, IPFResult) else post_m0,
        dtype=np.float64,
    )
    if o_arr.shape != e_arr.shape:
        raise ValueError(f"obs shape {o_arr.shape} != post_m0 shape {e_arr.shape}")

    r = mask.order
    is_binary_contrast = (o_arr.ndim == r + 1 and o_arr.shape[-1] == 2)
    is_pal_both = bool(post_fisher.is_palindromic_both_strand)
    kappa = 2.0 if is_pal_both else 1.0

    # Assemble pre-registered template library (raw word-level vectors of length 4^r).
    raw_templates: dict[str, np.ndarray] = {
        "SW_all": _wh_kron_vec((0,) * r),
        "RY_all": _wh_kron_vec((1,) * r),
        "KM_all": _wh_kron_vec((2,) * r),
    }
    orth_pairs: dict[str, str] = {}
    if r == 2:
        raw_templates["WC_pair"] = _build_pairwise_wc_vector(2)
        if strand_mode == "single":
            raw_templates["GU_wobble_orth"] = _build_pairwise_gu_raw_vector()
            orth_pairs["GU_wobble_orth"] = "WC_pair"
        raw_templates["ID_pair"] = _build_pairwise_id_vector()
    elif r == 4:
        p = mask.positions
        if (p[1] - p[0]) == (p[3] - p[2]):
            wc_stack, gu_stack_raw, cpg_coupling = _build_r4_stack_templates()
            raw_templates["WC_stack"] = wc_stack
            if strand_mode == "single":
                raw_templates["GU_stack_orth"] = gu_stack_raw
                orth_pairs["GU_stack_orth"] = "WC_stack"
            raw_templates["CpG_coupling"] = cpg_coupling

    act = post_fisher.active_mask
    d_eff = int(post_fisher.effective_df)
    templates_out: dict[str, dict[str, float | bool]] = {}
    global_epi_r2 = float("nan")
    global_epi_z = float("nan")

    if d_eff <= 0 or not np.any(act):
        for name in raw_templates:
            templates_out[name] = {
                "z": float("nan"),
                "p": float("nan"),
                "p_adj": float("nan"),
                "r2": float("nan"),
                "identifiable": False,
            }
        return {
            "templates": templates_out,
            "top_phys_axis": None,
            "top_phys_z": float("nan"),
            "top_phys_p_adj": float("nan"),
            "top_phys_r2": float("nan"),
            "global_epistasis_r2": global_epi_r2,
            "global_epistasis_z": global_epi_z,
            "chi2_score_adj": 0.0,
            "n_active_templates": 0,
        }

    obs_pos = o_arr.ravel()[act]
    exp_pos = e_arr.ravel()[act]
    r_pos = obs_pos - exp_pos
    chol_l = post_fisher.chol_inv_fisher
    b_plus = post_fisher.eff_basis
    u_dual = la.solve_triangular(
        chol_l,
        b_plus.T @ (r_pos / exp_pos),
        lower=True,
        check_finite=False,
    )
    chi2_score_adj = float(np.dot(u_dual, u_dual)) / kappa

    use_jk = (
        block_var is not None
        and block_var.v_mat is not None
        and block_var.v_mat.shape[0] == d_eff
        and block_var.effective_blocks > 1.0
    )
    jk_cw = (
        float(block_var.effective_blocks) / (float(block_var.effective_blocks) - 1.0)
        if use_jk and block_var is not None
        else 0.0
    )
    jk_df = (
        max(float(block_var.df_t if block_var.df_t is not None else block_var.effective_blocks - 1.0), 1.0)
        if use_jk and block_var is not None
        else 1.0
    )

    def _score_w_vector(btv: np.ndarray, w_v: np.ndarray, v_norm: float) -> tuple[float, float, float, bool]:
        w_norm = float(np.linalg.norm(w_v))
        if v_norm <= 0.0 or w_norm <= _LEVERAGE_GUARD * v_norm:
            return (float("nan"), float("nan"), float("nan"), False)
        s_proj = float(np.dot(w_v, u_dual))
        var_0 = kappa * (w_norm * w_norm)
        z_nom = s_proj / math.sqrt(var_0)
        r2_v = (
            float(np.clip((z_nom * z_nom) / max(chi2_score_adj, 1e-30), 0.0, 1.0))
            if chi2_score_adj > 0.0
            else 0.0
        )
        if use_jk and block_var is not None and block_var.v_mat is not None:
            proj_b = btv @ block_var.v_mat
            var_jk = jk_cw * float(np.dot(proj_b, proj_b))
            if var_jk > 0.0 and math.isfinite(var_jk):
                t_stat = s_proj / math.sqrt(var_jk)
                p_val = float(2.0 * sp_stats.t.sf(abs(t_stat), df=jk_df))
                return (float(t_stat), p_val, r2_v, True)
        p_val = _norm_two_sided_p(z_nom)
        return (float(z_nom), p_val, r2_v, True)

    # First pass: compute non-orthogonalized templates
    w_cache: dict[str, tuple[np.ndarray, np.ndarray, float]] = {}
    for name, phi in raw_templates.items():
        if name in orth_pairs:
            continue
        v_pos = _embed_template_vector(phi, is_binary_contrast)[act]
        v_norm = float(np.linalg.norm(v_pos))
        btv = b_plus.T @ v_pos
        w_v = la.solve_triangular(chol_l, btv, lower=True, check_finite=False)
        w_cache[name] = (btv, w_v, v_norm)
        z_v, p_v, r2_v, ident = _score_w_vector(btv, w_v, v_norm)
        templates_out[name] = {
            "z": z_v,
            "p": p_v,
            "p_adj": float("nan"),
            "r2": r2_v,
            "identifiable": ident,
        }

    # Second pass: Fisher-orthogonalized GU templates
    for name, ref_name in orth_pairs.items():
        phi = raw_templates[name]
        v_pos = _embed_template_vector(phi, is_binary_contrast)[act]
        btv_raw = b_plus.T @ v_pos
        w_raw = la.solve_triangular(chol_l, btv_raw, lower=True, check_finite=False)
        btv_ref, w_ref, _ = w_cache[ref_name]
        ref_norm2 = float(np.dot(w_ref, w_ref))
        if ref_norm2 > 0.0:
            beta = float(np.dot(w_raw, w_ref)) / ref_norm2
            btv_orth = btv_raw - beta * btv_ref
            w_orth = w_raw - beta * w_ref
            ref_pos = _embed_template_vector(raw_templates[ref_name], is_binary_contrast)[act]
            v_norm = float(np.linalg.norm(v_pos - beta * ref_pos))
        else:
            btv_orth = btv_raw
            w_orth = w_raw
            v_norm = float(np.linalg.norm(v_pos))
        z_v, p_v, r2_v, ident = _score_w_vector(btv_orth, w_orth, v_norm)
        templates_out[name] = {
            "z": z_v,
            "p": p_v,
            "p_adj": float("nan"),
            "r2": r2_v,
            "identifiable": ident,
        }

    # Diagnostic global epistasis template a^{otimes r} (excluded from template Holm)
    if rung1_log_odds is not None:
        a_vec = np.asarray(rung1_log_odds, dtype=np.float64).ravel()
        if a_vec.size == ALPHABET_SIZE:
            a_c = a_vec - float(np.mean(a_vec))
            a_norm = float(np.linalg.norm(a_c))
            if a_norm > 0.0:
                a_u = a_c / a_norm
                phi_g = a_u
                for _ in range(r - 1):
                    phi_g = np.kron(phi_g, a_u)
                v_g = _embed_template_vector(phi_g, is_binary_contrast)[act]
                btv_g = b_plus.T @ v_g
                w_g = la.solve_triangular(chol_l, btv_g, lower=True, check_finite=False)
                global_epi_z, _, global_epi_r2, _ = _score_w_vector(
                    btv_g, w_g, float(np.linalg.norm(v_g))
                )

    # Holm across active identifiable pre-registered templates
    active_names = [
        name
        for name in raw_templates
        if templates_out[name]["identifiable"] and math.isfinite(float(templates_out[name]["p"]))
    ]
    if active_names:
        p_raw = np.array([float(templates_out[n]["p"]) for n in active_names], dtype=np.float64)
        p_adj, _, _ = multiplicity.holm_adjust(p_raw, alpha=alpha)
        for name, pa in zip(active_names, p_adj.tolist()):
            templates_out[name]["p_adj"] = float(pa)

        top_name = min(
            active_names,
            key=lambda n: (
                float(templates_out[n]["p_adj"]),
                -float(templates_out[n]["r2"]),
                -abs(float(templates_out[n]["z"])),
                n,
            ),
        )
        top_z = float(templates_out[top_name]["z"])
        top_pa = float(templates_out[top_name]["p_adj"])
        top_r2 = float(templates_out[top_name]["r2"])
    else:
        top_name = None
        top_z = float("nan")
        top_pa = float("nan")
        top_r2 = float("nan")

    return {
        "templates": templates_out,
        "top_phys_axis": top_name,
        "top_phys_z": top_z,
        "top_phys_p_adj": top_pa,
        "top_phys_r2": top_r2,
        "global_epistasis_r2": float(global_epi_r2),
        "global_epistasis_z": float(global_epi_z),
        "chi2_score_adj": chi2_score_adj,
        "n_active_templates": len(active_names),
    }


def wh_coordinate_max_scan(z_sym: np.ndarray) -> tuple[float, float]:
    """Max ``|z_sym|`` and Sidak-adjusted p-value across whitened WH coordinates."""
    z = np.asarray(z_sym, dtype=np.float64).ravel()
    z_fin = z[np.isfinite(z)]
    if z_fin.size == 0:
        return (0.0, 1.0)
    max_z = float(np.max(np.abs(z_fin)))
    p_single = _norm_two_sided_p(max_z)
    if p_single <= 0.0:
        return (max_z, 0.0)
    if p_single >= 1.0:
        return (max_z, 1.0)
    p_adj = float(-math.expm1(float(z_fin.size) * math.log1p(-p_single)))
    return (max_z, float(np.clip(p_adj, 0.0, 1.0)))


def relational_sector_test(
    obs: np.ndarray,
    post_m0: IPFResult | np.ndarray,
    post_fisher: NullSpaceFisher,
    r: int,
    *,
    is_palindromic_both_strand: bool = False,
) -> tuple[float, int, float]:
    """Klein-four (``V_4``) relational-sector subspace score test (DC-A4).

    Subspace dimension is ``(3^r + 3 * (-1)^r) / 4`` (``3, 6, 21, 60`` for
    ``r = 2..5``) on single/asymmetric masks, intersected with ``V_+`` on
    palindromic double-strand masks.
    """
    o_arr = np.asarray(obs, dtype=np.float64)
    e_arr = np.asarray(
        post_m0.expected if isinstance(post_m0, IPFResult) else post_m0,
        dtype=np.float64,
    )
    order = int(r)
    is_binary_contrast = (o_arr.ndim == order + 1 and o_arr.shape[-1] == 2)
    is_pal_both = bool(is_palindromic_both_strand or post_fisher.is_palindromic_both_strand)
    kappa = 2.0 if is_pal_both else 1.0

    act = post_fisher.active_mask
    d_eff = int(post_fisher.effective_df)
    if d_eff <= 0 or not np.any(act):
        return (0.0, 0, 1.0)

    b_rel = _build_v4_relational_wh_basis(order, is_palindromic_both_strand=is_pal_both)
    if b_rel.shape[1] == 0:
        return (0.0, 0, 1.0)

    if is_binary_contrast:
        p_full = np.zeros((b_rel.shape[0], 2, b_rel.shape[1]), dtype=np.float64)
        p_full[:, 1, :] = b_rel
        p_rel = p_full.reshape(-1, b_rel.shape[1])[act, :]
    else:
        p_rel = b_rel[act, :]

    chol_l = post_fisher.chol_inv_fisher
    b_plus = post_fisher.eff_basis
    w_rel = la.solve_triangular(chol_l, b_plus.T @ p_rel, lower=True, check_finite=False)
    u_svd, s_vals, _ = la.svd(w_rel, full_matrices=False, check_finite=False)
    s_max = float(s_vals[0]) if s_vals.size > 0 else 0.0
    if s_max <= 0.0:
        return (0.0, 0, 1.0)
    keep = s_vals > _SVD_RANK_TOL * max(1.0, s_max)
    df_rel = int(np.count_nonzero(keep))
    if df_rel <= 0:
        return (0.0, 0, 1.0)

    q_rel = u_svd[:, keep]
    r_pos = o_arr.ravel()[act] - e_arr.ravel()[act]
    m_pos = e_arr.ravel()[act]
    u_dual = la.solve_triangular(chol_l, b_plus.T @ (r_pos / m_pos), lower=True, check_finite=False)
    proj = q_rel.T @ u_dual
    stat = max(0.0, float(np.dot(proj, proj)) / kappa)
    p_val = float(sp_stats.chi2.sf(stat, df=df_rel))
    return (stat, df_rel, p_val)


def _kl_div(p: np.ndarray, q: np.ndarray) -> float:
    pos = p > 0.0
    if not np.any(pos):
        return 0.0
    safe_q = np.where(pos & (q > 0.0), q, 1.0)
    return max(0.0, float(np.sum(np.where(pos, p * np.log(np.where(pos, p, 1.0) / safe_q), 0.0))))


def amari_order_decomposition(
    counts: np.ndarray,
    *,
    is_contrast: bool | None = None,
    tol: float = 1e-10,
    max_iter: int = 2000,
) -> tuple[float, ...]:
    """Pythagorean nested I-projection KL chain ``1 -> 2 -> ... -> r`` (DC-A2).

    - Background ``(4,)*r``: decomposes ``D_KL(p || uniform)`` into additive
      order-1, order-2, ..., order-``r`` components.
    - Contrast ``(4,)*r + (K,)``: decomposes mutual information ``I(X_S; L)``
      into additive rung-1 (additive base-label), rung-2, ..., rung-``r``
      (irreducible top-order ``X_S x L``) components.
    """
    obs = np.asarray(counts, dtype=np.float64)
    if obs.ndim < 2:
        raise ValueError(f"counts must have ndim >= 2, got shape {obs.shape}")
    if np.any(obs < 0.0) or not np.all(np.isfinite(obs)):
        raise ValueError("counts must be finite and non-negative")

    contrast_flag = _is_contrast_table_shape(obs.shape, is_contrast)
    r = obs.ndim - 1 if contrast_flag else obs.ndim
    total = float(np.sum(obs))
    if total <= 0.0:
        return tuple(0.0 for _ in range(r))

    p_obs = obs / total
    models: list[np.ndarray] = []

    if not contrast_flag:
        # m_0: uniform
        models.append(np.full_like(p_obs, 1.0 / float(p_obs.size)))
        for k in range(1, r):
            margins = tuple(itertools.combinations(range(r), k))
            res = ipf.ipf(obs, margins=margins, tol=tol, max_iter=max_iter, compute_diagnostics=False)
            models.append(np.asarray(res.expected, dtype=np.float64) / total)
        models.append(p_obs)
    else:
        lbl_ax = r
        word_axes = tuple(range(r))
        # m_0: independence X_S _|_ L (word marginal x label marginal)
        p_w = np.sum(p_obs, axis=lbl_ax, keepdims=True)
        p_l = np.sum(p_obs, axis=word_axes, keepdims=True)
        models.append(p_w * p_l)
        for k in range(1, r):
            margins = (word_axes,) + tuple(comb + (lbl_ax,) for comb in itertools.combinations(range(r), k))
            res = ipf.ipf(obs, margins=margins, tol=tol, max_iter=max_iter, compute_diagnostics=False)
            models.append(np.asarray(res.expected, dtype=np.float64) / total)
        models.append(p_obs)

    return tuple(_kl_div(models[k], models[k - 1]) for k in range(1, r + 1))


# ---------------------------------------------------------------------------
# 5. Excess spectrum & 1-df 3-bp phase-class contrast (Carbon [CRITICAL-1], DC-F8)
# ---------------------------------------------------------------------------
def excess_spectrum_and_phase_contrast(
    masks: Sequence[Mask],
    g2_vals: np.ndarray,
    df_vals: np.ndarray,
    cal_scales: np.ndarray,
    *,
    perm_matrix: np.ndarray | None = None,
    block_g2_matrix: np.ndarray | None = None,
) -> dict[str, object]:
    """Compute excess spectrum ``E(S)`` and 1-df 3-bp phase-class contrast.

    Fixes Carbon ``[CRITICAL-1]`` double-``df`` division: for ``C1`` with
    ``perm_matrix``, ``E(S) = g2 / mean(perm_matrix, axis=1) - 1`` (where
    ``c_hat = mean_perm / df_eff``).
    """
    n_masks = len(masks)
    g2 = np.asarray(g2_vals, dtype=np.float64).ravel()
    df = np.asarray(df_vals, dtype=np.float64).ravel()
    cal = np.asarray(cal_scales, dtype=np.float64).ravel()
    if g2.size != n_masks or df.size != n_masks or cal.size != n_masks:
        raise ValueError("masks, g2_vals, df_vals, and cal_scales must have identical length")

    if perm_matrix is not None:
        pm = np.asarray(perm_matrix, dtype=np.float64)
        if pm.ndim != 2 or pm.shape[0] != n_masks or pm.shape[1] < 1:
            raise ValueError(f"perm_matrix must have shape ({n_masks}, n_perm), got {pm.shape}")
        mean_perm = np.mean(pm, axis=1)
        denom = np.where(mean_perm > 0.0, mean_perm, np.nan)
        excess_e = g2 / denom - 1.0
    else:
        pm = None
        denom = np.where((cal > 0.0) & (df > 0.0), cal * df, np.nan)
        excess_e = g2 / denom - 1.0

    on_idx = np.array(
        [i for i, m in enumerate(masks) if m.order == 2 and (m.positions[1] - m.positions[0]) % 3 == 0],
        dtype=np.intp,
    )
    off_idx = np.array(
        [i for i, m in enumerate(masks) if m.order == 2 and (m.positions[1] - m.positions[0]) % 3 != 0],
        dtype=np.intp,
    )

    phase_contrast = float("nan")
    phase_stat = float("nan")
    phase_p = float("nan")
    if on_idx.size > 0 and off_idx.size > 0:
        on_fin = excess_e[on_idx]
        off_fin = excess_e[off_idx]
        on_fin = on_fin[np.isfinite(on_fin)]
        off_fin = off_fin[np.isfinite(off_fin)]
        if on_fin.size > 0 and off_fin.size > 0:
            phase_contrast = float(np.mean(on_fin) - np.mean(off_fin))
            if pm is not None:
                e_perm = pm / denom[:, None] - 1.0
                null_diff = np.nanmean(e_perm[on_idx, :], axis=0) - np.nanmean(e_perm[off_idx, :], axis=0)
                null_fin = null_diff[np.isfinite(null_diff)]
                if null_fin.size > 0:
                    std_n = float(np.std(null_fin, ddof=1)) if null_fin.size > 1 else 0.0
                    phase_stat = (
                        float((phase_contrast - float(np.mean(null_fin))) / std_n)
                        if std_n > 0.0
                        else 0.0
                    )
                    ge = int(np.count_nonzero(np.abs(null_fin) >= abs(phase_contrast)))
                    phase_p = float((ge + 1.0) / (float(null_fin.size) + 1.0))
            elif block_g2_matrix is not None:
                bm = np.asarray(block_g2_matrix, dtype=np.float64)
                if bm.ndim != 2 or bm.shape[0] != n_masks or bm.shape[1] < 2:
                    raise ValueError(
                        f"block_g2_matrix must have shape ({n_masks}, B) with B >= 2, got {bm.shape}"
                    )
                n_b = bm.shape[1]
                e_blk = bm / denom[:, None] - 1.0
                diff_b = np.nanmean(e_blk[on_idx, :], axis=0) - np.nanmean(e_blk[off_idx, :], axis=0)
                diff_fin = diff_b[np.isfinite(diff_b)]
                if diff_fin.size >= 2:
                    jk_scale = float(diff_fin.size - 1) / float(diff_fin.size)
                    se = math.sqrt(
                        jk_scale * float(np.sum((diff_fin - float(np.mean(diff_fin))) ** 2))
                    )
                    if se > 0.0:
                        phase_stat = float(phase_contrast / se)
                        phase_p = float(2.0 * sp_stats.t.sf(abs(phase_stat), df=n_b - 1))

    gap_groups: dict[int, list[float]] = {}
    for m, ev in zip(masks, excess_e.tolist()):
        if math.isfinite(ev):
            gap_groups.setdefault(m.gaps, []).append(float(ev))
    gap_profile = {g: float(np.median(vals)) for g, vals in sorted(gap_groups.items())}

    return {
        "excess_e": excess_e,
        "phase_contrast": phase_contrast,
        "phase_stat": phase_stat,
        "phase_p": phase_p,
        "n_on_frame": int(on_idx.size),
        "n_off_frame": int(off_idx.size),
        "gap_profile": gap_profile,
    }


# ---------------------------------------------------------------------------
# 6. Geometry families, 8-leaf decision tree & FWER allocation
# ---------------------------------------------------------------------------
def assign_geometry_family(mask: Mask) -> str:
    """Assign canonical mask to one of the 6 declared geometry families (DC-A6)."""
    if mask.gaps == 0:
        return "contiguous"
    pos = mask.positions
    r = mask.order
    if r == 2:
        return "3bp_frame" if (pos[1] - pos[0]) % 3 == 0 else "pair_lag_d"
    if r == 4:
        d01 = pos[1] - pos[0]
        d12 = pos[2] - pos[1]
        d23 = pos[3] - pos[2]
        if d01 == 1 and d23 == 1 and d12 >= 2:
            return "antiparallel_stack"
        if d01 == d23 and d12 > d01:
            return "variable_spacer_dyad"
        if all((b - a) % 3 == 0 for a, b in zip(pos, pos[1:])):
            return "3bp_frame"
        return "gapped_general"
    if all((b - a) % 3 == 0 for a, b in zip(pos, pos[1:])):
        return "3bp_frame"
    if (
        mask.is_palindromic
        and r % 2 == 0
        and (pos[r // 2] - pos[r // 2 - 1]) >= 2
    ):
        return "variable_spacer_dyad"
    return "gapped_general"


def classify_mask_regime(
    *,
    p_mask_adj: float,
    alpha_m: float,
    epsilon_rms: float,
    delta0_mask: float,
    downsampling_stable: bool | None,
    g8_is_compositional_domain: bool,
    p_res_cal: float,
    f_peel_star_1: float,
    f_peel_star_kmax: float,
    k_peeled: int,
    rank1_var_frac: float,
    pos_peakedness: Sequence[float],
    n_eff_wh: float,
    df_eff: float,
    top_phys_p_adj: float,
    top_phys_r2: float,
    admissibility_flags: dict[str, bool | None],
) -> tuple[RegimeLabel, DiffuseSubtype]:
    """Exact 8-leaf mutually exclusive regime decision tree (Proposal v0.2 §3.5)."""
    # 1. Fails G1 omnibus test
    if not math.isfinite(p_mask_adj) or p_mask_adj > alpha_m:
        return ("null", "none")

    # 2. Fails G1 min-effect OR down-sampling stability
    if (
        not math.isfinite(epsilon_rms)
        or epsilon_rms <= delta0_mask
        or downsampling_stable is False
    ):
        return ("below_min_effect", "none")

    # 3. Fails G8 exchangeability / matches SW_all symmetric-mixture cumulant signs
    if g8_is_compositional_domain:
        return ("compositional_domain", "none")

    # 4. Post-peel residual NOT significant
    if not math.isfinite(p_res_cal) or p_res_cal > alpha_m:
        if k_peeled == 1 or f_peel_star_1 >= 0.75:
            return ("focal", "none")
        if k_peeled >= 2 or f_peel_star_kmax >= 0.75:
            return ("multi_motif", "none")
        return ("unresolved", "none")

    # 5. Post-peel residual IS significant
    gates_ok = all(admissibility_flags.get(k) is not False for k in _G_REQUIRED_KEYS)
    if f_peel_star_kmax < 0.50 and gates_ok:
        max_pi = max((float(x) for x in pos_peakedness), default=1.0)
        if math.isfinite(rank1_var_frac) and rank1_var_frac >= 0.70 and max_pi <= 0.50:
            return ("diffuse", "degenerate_iupac")
        low_ratio = (
            math.isfinite(n_eff_wh)
            and df_eff > 0.0
            and (n_eff_wh / df_eff) <= 0.25
        )
        strong_template = (
            math.isfinite(top_phys_p_adj)
            and top_phys_p_adj <= alpha_m
            and math.isfinite(top_phys_r2)
            and top_phys_r2 >= 0.25
        )
        if low_ratio or strong_template:
            return ("diffuse", "structured_low_rank")
        return ("diffuse", "isotropic_cloud")

    if 0.50 <= f_peel_star_kmax < 0.70 and k_peeled >= 1:
        return ("hybrid", "none")

    return ("unresolved", "none")


def aggregate_geometry_families(
    cards: Sequence[MaskDecompositionCard],
) -> tuple[GeometryFamilySummary, ...]:
    """Aggregate ``MaskDecompositionCard`` entries by declared geometry family (DC-A6)."""
    groups: dict[str, list[MaskDecompositionCard]] = {}
    for card in cards:
        groups.setdefault(card.geometry_family, []).append(card)

    summaries: list[GeometryFamilySummary] = []
    for fam in sorted(groups):
        grp = groups[fam]
        n_masks = len(grp)
        n_rej = sum(1 for c in grp if c.regime != "null")
        n_diff = sum(1 for c in grp if c.regime == "diffuse")
        eps_fin = [float(c.epsilon_rms) for c in grp if math.isfinite(c.epsilon_rms)]
        max_eps = max(eps_fin) if eps_fin else 0.0
        excess_list = [
            float(c.g2_init / (c.cal_scale * c.df_eff) - 1.0)
            for c in grp
            if c.cal_scale > 0.0 and c.df_eff > 0.0 and math.isfinite(c.g2_init)
        ]
        med_e = float(np.median(excess_list)) if excess_list else 0.0
        pos_e = [max(0.0, ev) for ev in excess_list]
        sum_pos_e = sum(pos_e)
        conc = float(max(pos_e) / sum_pos_e) if sum_pos_e > 0.0 else 0.0
        summaries.append(
            GeometryFamilySummary(
                family=fam,
                n_masks=n_masks,
                n_rejected=n_rej,
                n_diffuse=n_diff,
                max_epsilon_rms=max_eps,
                median_excess_e=med_e,
                concentration_ratio=conc,
            )
        )
    return tuple(summaries)


def apply_scan_g8_exchangeability(
    cards: Sequence[MaskDecompositionCard],
    *,
    sw_z_by_order: dict[int, float] | None = None,
    cv_thresh: float = 0.25,
) -> list[MaskDecompositionCard]:
    """Run G8 exchangeability across equal-order cards in a multi-mask scan (DC-F6, DC-A5)."""
    by_order: dict[int, list[int]] = {}
    for idx, c in enumerate(cards):
        by_order.setdefault(c.order, []).append(idx)

    # Derive median SW_all signed z per order from cards when not explicitly supplied.
    eff_sw_z: dict[int, float] = {} if sw_z_by_order is None else dict(sw_z_by_order)
    if sw_z_by_order is None:
        for r_ord, idxs in by_order.items():
            sw_zs = [
                float(cards[i].top_phys_z)
                for i in idxs
                if cards[i].top_phys_axis == "SW_all" and math.isfinite(cards[i].top_phys_z)
            ]
            if sw_zs:
                eff_sw_z[r_ord] = float(np.median(sw_zs))

    out = list(cards)
    for r_ord, idxs in by_order.items():
        if len(idxs) < 2:
            continue
        grp = [out[i] for i in idxs]
        # Skip orders where every card is already null / below_min_effect
        if not any(c.regime not in ("null", "below_min_effect") or c.p_mask_cal <= 0.05 for c in grp):
            continue
        g8_res = check_g8_exchangeability(
            grp,
            sw_z_by_order=eff_sw_z if eff_sw_z else None,
            cv_thresh=cv_thresh,
        )
        is_comp = bool(g8_res["is_compositional_domain"])
        for i in idxs:
            flags_i = dict(out[i].admissibility_flags)
            flags_i["g8_exchangeable"] = not is_comp
            out[i] = dataclasses.replace(out[i], admissibility_flags=flags_i)
    return out


def apply_decomposition_fwer(
    cards: Sequence[MaskDecompositionCard],
    *,
    alpha: float = 0.05,
    joint_fwer_split: tuple[float, float] | None = None,
    p_mask_adj_overrides: Sequence[float] | None = None,
) -> tuple[MaskDecompositionCard, ...]:
    """Apply order-balanced closed-testing FWER control across decomposition cards.

    When ``p_mask_adj_overrides`` is supplied (e.g. joint Westfall-Young max-T
    Level-1 p-values from ``permutation_max_t_c1(..., stat='g2_mask_z')``), Level-1
    uses those already-FWER-adjusted p-values directly rather than dividing a
    discrete ``1/(n_perm+1)``-floored per-mask p-value by ``w_m``.
    """
    if not cards:
        return ()
    if not (0.0 < alpha <= 1.0):
        raise ValueError(f"alpha must lie in (0, 1], got {alpha}")
    if joint_fwer_split is not None:
        w0, w1 = float(joint_fwer_split[0]), float(joint_fwer_split[1])
        if w0 <= 0.0 or w1 <= 0.0 or abs((w0 + w1) - 1.0) > 1e-9:
            raise ValueError(f"Invalid joint_fwer_split={joint_fwer_split}")
        eff_alpha = float(alpha) * w1
    else:
        eff_alpha = float(alpha)

    order_counts: dict[int, int] = {}
    for c in cards:
        order_counts[c.order] = order_counts.get(c.order, 0) + 1
    n_orders = len(order_counts)

    # First pass: compute order-balanced adjusted p-values for Levels 1, 2a, and 2b.
    updated: list[MaskDecompositionCard] = []
    for idx_c, c in enumerate(cards):
        w_m = 1.0 / (float(n_orders) * float(order_counts[c.order]))
        if p_mask_adj_overrides is not None and idx_c < len(p_mask_adj_overrides):
            ov = float(p_mask_adj_overrides[idx_c])
            p_mask_adj = ov if math.isfinite(ov) else float("nan")
        else:
            p_mask_adj = (
                min(1.0, float(c.p_mask_cal) / w_m)
                if math.isfinite(c.p_mask_cal)
                else float("nan")
            )
        p_res_adj = (
            min(1.0, float(c.p_res_cal) / w_m)
            if math.isfinite(c.p_res_cal)
            else float("nan")
        )
        top_p_adj_g = (
            min(1.0, float(c.top_phys_p_adj) / w_m)
            if math.isfinite(c.top_phys_p_adj)
            else float("nan")
        )
        flags_g = dict(c.admissibility_flags)
        flags_g["g6_post_peel"] = bool(math.isfinite(p_res_adj) and p_res_adj <= eff_alpha)
        g8_comp = flags_g.get("g8_exchangeable") is False
        delta0_implied = (
            0.0 if flags_g.get("g1_min_effect") is not False else c.epsilon_rms
        )
        regime, subtype = classify_mask_regime(
            p_mask_adj=p_mask_adj,
            alpha_m=eff_alpha,
            epsilon_rms=c.epsilon_rms,
            delta0_mask=delta0_implied,
            downsampling_stable=c.downsampling_stable,
            g8_is_compositional_domain=g8_comp,
            p_res_cal=p_res_adj,
            f_peel_star_1=c.f_peel_star_1,
            f_peel_star_kmax=c.f_peel_star_kmax,
            k_peeled=c.k_peeled,
            rank1_var_frac=c.rank1_var_frac,
            pos_peakedness=c.pos_peakedness,
            n_eff_wh=c.n_eff_wh,
            df_eff=c.df_eff,
            top_phys_p_adj=top_p_adj_g,
            top_phys_r2=c.top_phys_r2,
            admissibility_flags=flags_g,
        )
        updated.append(
            dataclasses.replace(
                c,
                p_mask_adj=p_mask_adj,
                top_phys_p_adj=top_p_adj_g,
                regime=regime,
                diffuse_subtype=subtype,
                admissibility_flags=flags_g,
            )
        )

    # Second pass: populate family geometry_concentration ratio.
    fam_map = {s.family: s.concentration_ratio for s in aggregate_geometry_families(updated)}
    return tuple(
        dataclasses.replace(c, geometry_concentration=fam_map.get(c.geometry_family, 0.0))
        for c in updated
    )


# ---------------------------------------------------------------------------
# 7. High-level orchestrators for background and contrast masks
# ---------------------------------------------------------------------------
def _default_k_max(d_base: int, k_max_cap: int) -> int:
    # Cap r=2 (d_base=9 -> 1) so 4-cell paired relations (WC_pair, ID_pair) do not
    # peel 3 of their 4 cells into 'unresolved' at high G^2 (Pass 6 [IMPORTANT-5]).
    return int(min(max(1, k_max_cap), max(1, d_base // 6)))


def _build_card_from_state(
    *,
    mask: Mask,
    obs: np.ndarray,
    is_contrast: bool,
    is_pal_both: bool,
    strand_mode: StrandMode,
    g2_init: float,
    df_eff: float,
    cal_scale: float,
    p_mask_cal: float,
    n_eff: float,
    post_m0: IPFResult,
    post_fisher: NullSpaceFisher,
    blank_mask: np.ndarray,
    peel_g2_trace: np.ndarray,
    g2_res_trace: np.ndarray,
    n_aliased_peels: int,
    k_max_used: int,
    p_res_cal: float,
    block_var_post: calibration.BlockVarianceResult | None,
    rung1_log_odds: np.ndarray | None,
    config: DecompositionConfig,
    alpha_m: float,
    g8_exchangeable: bool | None,
    admissibility_overrides: dict[str, bool | None] | None,
    prior: np.ndarray | None,
    tol: float,
    max_iter: int,
    use_e1_only: bool = False,
    pre_m0: IPFResult | None = None,
    pre_fisher: NullSpaceFisher | None = None,
) -> MaskDecompositionCard:
    r = mask.order
    rc_w = build_rc_word_perm(r).astype(np.intp)
    eps_rms, p_min_eff, eps_ci = test_mask_min_effect(
        g2_init,
        df_eff,
        n_eff,
        config.min_effect_mask_delta0,
        cal_scale=cal_scale,
    )
    ds_stable: bool | None = None
    if config.run_downsampling_check:
        ds_stable = downsampling_stability_check(
            obs,
            delta0_mask=config.min_effect_mask_delta0,
            cal_scale=cal_scale,
            is_palindromic_both_strand=is_pal_both,
            prior=prior,
            is_contrast=is_contrast,
        )

    amari_kl = amari_order_decomposition(
        obs, is_contrast=is_contrast, tol=tol, max_iter=max_iter
    )
    g2_r3_over_r2 = (
        float(amari_kl[-1] / amari_kl[-2])
        if (is_contrast and len(amari_kl) >= 2 and amari_kl[-2] > _MIN_DENOM)
        else None
    )

    f1, fk = compute_f_peel_star(peel_g2_trace, g2_init, df_eff, cal_scale=cal_scale)
    k_peeled = int(peel_g2_trace.size)
    g2_res_kmax = float(g2_res_trace[-1]) if g2_res_trace.size > 0 else float(g2_init)

    post_exp = np.asarray(post_m0.expected, dtype=np.float64)
    z_sym, b_wh_full = lowdin_whiten_wh_scores(
        obs,
        post_exp,
        post_fisher,
        is_palindromic_both_strand=is_pal_both,
        rc_word_perm=rc_w,
    )
    n_eff_wh, n_eff_wh_ci = compute_unbiased_neff_wh(z_sym)
    n_eff_cell = compute_neff_cell(
        obs, post_exp, blank_mask, is_contrast=is_contrast
    )

    # On diffuse masks (f*_peel < 0.50), evaluate rank-1 peakedness on the pre-peel
    # whitened tensor when available so peeling 1-3 noise-boosted cells does not punch
    # 0.0 holes that inflate max_j pi_j above 0.45 (Pass 6 [IMPORTANT-4]).
    r1_z_sym = z_sym
    r1_b_wh = b_wh_full
    if fk < 0.50 and pre_m0 is not None and pre_fisher is not None and pre_fisher.effective_df > 0:
        z_pre, b_pre = lowdin_whiten_wh_scores(
            obs,
            np.asarray(pre_m0.expected, dtype=np.float64),
            pre_fisher,
            is_palindromic_both_strand=is_pal_both,
            rc_word_perm=rc_w,
        )
        if z_pre.size > 0 and b_pre.shape[1] == z_pre.size:
            r1_z_sym = z_pre
            r1_b_wh = b_pre

    if r1_z_sym.size > 0 and r1_b_wh.shape[1] == r1_z_sym.size:
        u_vec = r1_b_wh @ r1_z_sym
        r1 = fit_rank1_factor_peakedness(u_vec, r)
    else:
        default_pi = tuple(1.0 / 3.0 for _ in range(r))
        r1 = {
            "rank1_var_frac": 0.0,
            "pos_peakedness": default_pi,
            "pred_best_word_share": float(math.prod(default_pi)),
        }

    rao = post_peel_rao_projections(
        obs,
        post_m0,
        post_fisher,
        mask,
        strand_mode=strand_mode,
        block_var=block_var_post,
        rung1_log_odds=rung1_log_odds,
        alpha=alpha_m,
    )

    if config.enable_wh_scan and z_sym.size > 0:
        wh_max_z, wh_max_p_adj = wh_coordinate_max_scan(z_sym)
    else:
        wh_max_z, wh_max_p_adj = (0.0, 1.0)

    if config.enable_relational_sector and post_fisher.effective_df > 0:
        _, _, rel_p = relational_sector_test(
            obs,
            post_m0,
            post_fisher,
            r,
            is_palindromic_both_strand=is_pal_both,
        )
    else:
        rel_p = 1.0

    g1_ok = bool(
        math.isfinite(eps_rms)
        and eps_rms > config.min_effect_mask_delta0
        and (ds_stable is not False)
    )
    g8_ok = True if g8_exchangeable is None else (not bool(g8_exchangeable))
    flags: dict[str, bool | None] = {
        "g0_hygiene": True,
        "g1_min_effect": g1_ok,
        "g2_rung3": True if is_contrast else None,
        "g3_strat_jk": True if block_var_post is not None else None,
        "g4_e4_or_c10": None,
        "g5_full_4r": not use_e1_only,
        "g6_post_peel": bool(math.isfinite(p_res_cal) and p_res_cal <= alpha_m),
        "g7_order_specific": True,
        "g8_exchangeable": g8_ok,
        "behrens_fisher_flag": False,
        "split_sample_confirmed": None,
    }
    if admissibility_overrides:
        flags.update(admissibility_overrides)

    regime, subtype = classify_mask_regime(
        p_mask_adj=p_mask_cal,
        alpha_m=alpha_m,
        epsilon_rms=eps_rms,
        delta0_mask=config.min_effect_mask_delta0,
        downsampling_stable=ds_stable,
        g8_is_compositional_domain=(flags.get("g8_exchangeable") is False),
        p_res_cal=p_res_cal,
        f_peel_star_1=f1,
        f_peel_star_kmax=fk,
        k_peeled=k_peeled,
        rank1_var_frac=float(r1["rank1_var_frac"]),
        pos_peakedness=tuple(float(x) for x in r1["pos_peakedness"]),  # type: ignore[union-attr]
        n_eff_wh=n_eff_wh,
        df_eff=df_eff,
        top_phys_p_adj=float(rao["top_phys_p_adj"]),
        top_phys_r2=float(rao["top_phys_r2"]),
        admissibility_flags=flags,
    )

    return MaskDecompositionCard(
        mask=mask,
        order=r,
        span=mask.span,
        gaps=mask.gaps,
        geometry_family=assign_geometry_family(mask),
        g2_init=float(g2_init),
        df_eff=float(df_eff),
        cal_scale=float(cal_scale),
        p_mask_cal=float(p_mask_cal),
        p_mask_adj=float(p_mask_cal),
        epsilon_rms=float(eps_rms),
        epsilon_rms_ci=(float(eps_ci[0]), float(eps_ci[1])),
        p_min_effect=float(p_min_eff),
        downsampling_stable=ds_stable,
        amari_order_kl=amari_kl,
        g2_rung3_over_rung2=g2_r3_over_r2,
        f_peel_star_1=float(f1),
        f_peel_star_kmax=float(fk),
        k_peeled=k_peeled,
        n_aliased_peels=int(n_aliased_peels),
        alias_flag=bool(n_aliased_peels > 0),
        g2_res_kmax=g2_res_kmax,
        p_res_cal=float(p_res_cal),
        k_max_used=int(k_max_used),
        n_eff_wh=float(n_eff_wh),
        n_eff_wh_ci=(float(n_eff_wh_ci[0]), float(n_eff_wh_ci[1])),
        n_eff_cell=float(n_eff_cell),
        rank1_var_frac=float(r1["rank1_var_frac"]),
        pos_peakedness=tuple(float(x) for x in r1["pos_peakedness"]),  # type: ignore[union-attr]
        pred_best_word_share=float(r1["pred_best_word_share"]),
        top_phys_axis=rao["top_phys_axis"],  # type: ignore[arg-type]
        top_phys_z=float(rao["top_phys_z"]),
        top_phys_p_adj=float(rao["top_phys_p_adj"]),
        top_phys_r2=float(rao["top_phys_r2"]),
        wh_max_z=float(wh_max_z),
        wh_max_p_adj=float(wh_max_p_adj),
        relational_sector_p=float(rel_p),
        global_epistasis_r2=float(rao["global_epistasis_r2"]),
        regime=regime,
        diffuse_subtype=subtype,
        geometry_concentration=0.0,
        admissibility_flags=flags,
    )


def decompose_background_mask(
    table: MaskCountTable,
    *,
    prior: np.ndarray | None = None,
    block_tables: BlockCountTables | None = None,
    omnibus_result: MaskTestResult | None = None,
    config: DecompositionConfig | None = None,
    alpha: float = 0.05,
    alpha_m: float | None = None,
    g8_exchangeable: bool | None = None,
    admissibility_overrides: dict[str, bool | None] | None = None,
    tol: float = 1e-10,
    max_iter: int = 2000,
) -> MaskDecompositionCard:
    """Run full Phase-4A mask-level decomposition on a background ``MaskCountTable``."""
    if table.label_levels is not None:
        raise ValueError("decompose_background_mask requires a background table (label_levels=None)")
    cfg = DecompositionConfig() if config is None else config
    eff_alpha_m = float(alpha if alpha_m is None else alpha_m)
    mask = table.mask
    r = mask.order
    is_pal_both = bool(mask.is_palindromic and table.strand_mode == "both")
    d_base = palindromic_sym_df(r) if is_pal_both else (3 ** r)
    k_max = _default_k_max(d_base, cfg.k_max_cap)

    rc_w = build_rc_word_perm(r).astype(np.intp)
    n_orbits = int(np.count_nonzero(np.arange(ALPHABET_SIZE ** r) <= rc_w)) if is_pal_both else (ALPHABET_SIZE ** r)
    gate_alpha = min(float(cfg.peel_alpha_decomp), 0.05 / max(1, n_orbits))

    # Calibrate peeling threshold BEFORE peeling when block_tables are supplied
    # (Pass 6 [IMPORTANT-3]) so overdispersed backgrounds never peel noise words.
    peel_alpha_eff = gate_alpha
    if block_tables is not None:
        t1_pre, _, fisher_pre = stats.scan_mask_with_peeling(
            table, prior=prior, peel_alpha=gate_alpha, max_peel=0, tol=tol, max_iter=max_iter
        )
        t1_cal_pre = calibration.rao_scott_scale_t1(
            t1_pre, table, block_tables, fisher_pre, order="auto", min_nu_second_order=10.0
        )
        c_pre = max(1.0, float(t1_cal_pre.rs_scale) if t1_cal_pre.rs_scale is not None else 1.0)
        if c_pre > 1.0:
            z_gate = float(sp_stats.norm.isf(0.5 * gate_alpha))
            peel_alpha_eff = min(
                gate_alpha,
                max(float(sp_stats.norm.sf(z_gate * math.sqrt(c_pre)) * 2.0), 1e-300),
            )

    t1_res, _, fisher_init, post_state = stats.scan_mask_with_peeling(
        table,
        prior=prior,
        peel_alpha=peel_alpha_eff,
        max_peel=k_max,
        tol=tol,
        max_iter=max_iter,
        return_post_peel_state=True,
        stop_half_df=True,
    )

    if omnibus_result is not None:
        # Honour caller-supplied stratified Q_CMH / E4 omnibus result (Pass 6 [CRITICAL-3]).
        g2_init_use = float(omnibus_result.g2)
        cal_scale = float(omnibus_result.rs_scale) if omnibus_result.rs_scale is not None else 1.0
        df_eff = float(omnibus_result.df_eff) if omnibus_result.df_eff is not None else float(omnibus_result.df)
        p_mask_cal = float(omnibus_result.p_value)
        block_var_post = (
            calibration.block_jackknife_variance(
                table, block_tables, post_state.cur_m0, post_state.cur_fisher
            )
            if (block_tables is not None and post_state.cur_fisher.effective_df > 0)
            else None
        )
        p_res_cal = max(
            p_mask_cal,
            float(sp_stats.chi2.sf(max(0.0, g2_init_use / max(cal_scale, 1e-30)), max(df_eff, 1e-9))),
        )
    elif block_tables is not None:
        t1_cal = calibration.rao_scott_scale_t1(
            t1_res, table, block_tables, fisher_init, order="auto", min_nu_second_order=10.0
        )
        g2_init_use = float(t1_res.g2)
        cal_scale = float(t1_cal.rs_scale) if t1_cal.rs_scale is not None else 1.0
        df_eff = float(t1_cal.df_eff) if t1_cal.df_eff is not None else float(t1_res.df)
        p_mask_cal = float(t1_cal.p_value)

        if post_state.cur_fisher.effective_df > 0:
            block_var_post = calibration.block_jackknife_variance(
                table, block_tables, post_state.cur_m0, post_state.cur_fisher
            )
            t1_res_post = stats.test_mask_t1(
                table, post_state.cur_m0, fisher=post_state.cur_fisher
            )
            t1_res_cal = calibration.rao_scott_scale_t1(
                t1_res_post,
                table,
                block_tables,
                post_state.cur_fisher,
                order="auto",
                min_nu_second_order=10.0,
            )
            p_res_cal = float(t1_res_cal.p_value)
        else:
            block_var_post = None
            p_res_cal = 1.0
    else:
        g2_init_use = float(t1_res.g2)
        cal_scale = 1.0
        df_eff = float(t1_res.df)
        p_mask_cal = float(t1_res.p_value)
        block_var_post = None
        df_res = int(post_state.cur_fisher.effective_df)
        g2_res_kmax = (
            float(post_state.g2_res_trace[-1])
            if post_state.g2_res_trace.size > 0
            else float(post_state.g2_init)
        )
        p_res_cal = float(sp_stats.chi2.sf(max(0.0, g2_res_kmax), df=df_res)) if df_res > 0 else 1.0

    obs = np.asarray(table.counts, dtype=np.float64)
    n_eff = float(np.sum(obs))
    return _build_card_from_state(
        mask=mask,
        obs=obs,
        is_contrast=False,
        is_pal_both=is_pal_both,
        strand_mode=table.strand_mode,
        g2_init=g2_init_use,
        df_eff=df_eff,
        cal_scale=cal_scale,
        p_mask_cal=p_mask_cal,
        n_eff=n_eff,
        post_m0=post_state.cur_m0,
        post_fisher=post_state.cur_fisher,
        blank_mask=post_state.blank_mask,
        peel_g2_trace=post_state.peel_g2_trace,
        g2_res_trace=post_state.g2_res_trace,
        n_aliased_peels=post_state.n_aliased_peels,
        k_max_used=k_max,
        p_res_cal=p_res_cal,
        block_var_post=block_var_post,
        rung1_log_odds=None,
        config=cfg,
        alpha_m=eff_alpha_m,
        g8_exchangeable=g8_exchangeable,
        admissibility_overrides=admissibility_overrides,
        prior=prior,
        tol=tol,
        max_iter=max_iter,
        pre_m0=t1_res.ipf,
        pre_fisher=fisher_init,
    )


def decompose_contrast_mask(
    table: MaskCountTable,
    *,
    perm_g2_null: np.ndarray | None = None,
    config: DecompositionConfig | None = None,
    alpha: float = 0.05,
    alpha_m: float | None = None,
    g8_exchangeable: bool | None = None,
    admissibility_overrides: dict[str, bool | None] | None = None,
    tol: float = 1e-10,
    max_iter: int = 2000,
    use_cpp: bool = True,
) -> MaskDecompositionCard:
    """Run full Phase-4A mask-level decomposition on a contrast ``MaskCountTable``."""
    if table.label_levels is None:
        raise ValueError("decompose_contrast_mask requires a contrast table (label_levels != None)")
    cfg = DecompositionConfig() if config is None else config
    eff_alpha_m = float(alpha if alpha_m is None else alpha_m)
    mask = table.mask
    r = mask.order
    k_levels = len(table.label_levels)
    is_pal_both = bool(mask.is_palindromic and table.strand_mode == "both")
    d_base = palindromic_sym_df(r) if is_pal_both else (3 ** r)
    k_max = _default_k_max(d_base, cfg.k_max_cap)

    t1_res, _, _ = contrasts.test_contrast_c1_mask(
        table, compute_rungs=False, tol=tol, max_iter=max_iter, use_cpp=use_cpp, return_fisher=True
    )
    df_eff = float(t1_res.df)
    if perm_g2_null is not None:
        pnull = np.asarray(perm_g2_null, dtype=np.float64).ravel()
        pnull = pnull[np.isfinite(pnull)]
        if pnull.size > 0 and df_eff > 0.0:
            mean_p = float(np.mean(pnull))
            cal_scale = max(mean_p / df_eff, _MIN_DENOM)
            p_mask_cal = float((int(np.count_nonzero(pnull >= float(t1_res.g2))) + 1.0) / (pnull.size + 1.0))
        else:
            cal_scale = 1.0
            p_mask_cal = float(t1_res.p_value)
    else:
        cal_scale = 1.0
        p_mask_cal = float(t1_res.p_value)

    post_state = contrasts.peel_contrast_mask_curve(
        table,
        max_peel=k_max,
        peel_alpha=cfg.peel_alpha_decomp,
        cal_scale=cal_scale,
        tol=tol,
        max_iter=max_iter,
        use_cpp=use_cpp,
    )
    g2_res_kmax = (
        float(post_state.g2_res_trace[-1])
        if post_state.g2_res_trace.size > 0
        else float(post_state.g2_init)
    )
    df_res = int(post_state.cur_fisher.effective_df)
    p_res_cal = (
        float(sp_stats.chi2.sf(max(0.0, g2_res_kmax / max(cal_scale, _MIN_DENOM)), df=df_res))
        if df_res > 0
        else 1.0
    )

    obs = np.asarray(table.counts, dtype=np.float64)
    n_eff = _effective_n_from_counts(obs, is_contrast=True)

    # Rung-1 base log-odds diagnostic profile for binary contrasts (DC-F11)
    rung1_log_odds: np.ndarray | None = None
    if k_levels == 2:
        marg0 = np.sum(obs[..., 0], axis=tuple(range(1, r))) + 0.5
        marg1 = np.sum(obs[..., 1], axis=tuple(range(1, r))) + 0.5
        for ax in range(1, r):
            axes_sum = tuple(j for j in range(r) if j != ax)
            marg0 = marg0 + (np.sum(obs[..., 0], axis=axes_sum) + 0.5)
            marg1 = marg1 + (np.sum(obs[..., 1], axis=axes_sum) + 0.5)
        rung1_log_odds = np.log(marg1 / marg0)

    return _build_card_from_state(
        mask=mask,
        obs=obs,
        is_contrast=True,
        is_pal_both=is_pal_both,
        strand_mode=table.strand_mode,
        g2_init=float(t1_res.g2),
        df_eff=df_eff,
        cal_scale=cal_scale,
        p_mask_cal=p_mask_cal,
        n_eff=n_eff,
        post_m0=post_state.cur_m0,
        post_fisher=post_state.cur_fisher,
        blank_mask=post_state.blank_mask,
        peel_g2_trace=post_state.peel_g2_trace,
        g2_res_trace=post_state.g2_res_trace,
        n_aliased_peels=post_state.n_aliased_peels,
        k_max_used=k_max,
        p_res_cal=p_res_cal,
        block_var_post=None,
        rung1_log_odds=rung1_log_odds,
        config=cfg,
        alpha_m=eff_alpha_m,
        g8_exchangeable=g8_exchangeable,
        admissibility_overrides=admissibility_overrides,
        prior=None,
        tol=tol,
        max_iter=max_iter,
    )


__all__ = [
    "aggregate_geometry_families",
    "amari_order_decomposition",
    "apply_decomposition_fwer",
    "assign_geometry_family",
    "build_tau_adapted_wh_basis",
    "check_g8_exchangeability",
    "classify_mask_regime",
    "compute_f_peel_star",
    "compute_neff_cell",
    "compute_unbiased_neff_wh",
    "decompose_background_mask",
    "decompose_contrast_mask",
    "downsampling_stability_check",
    "excess_spectrum_and_phase_contrast",
    "fit_rank1_factor_peakedness",
    "lowdin_whiten_wh_scores",
    "mask_rms_effect_size",
    "post_peel_rao_projections",
    "relational_sector_test",
    "test_mask_min_effect",
    "wh_coordinate_max_scan",
]
