"""Mask-level diffuse vs. concentrated higher-order decomposition.

Implements the simplified two-active-label regime decision tree (``DMK-S8``,
``DMK-D6``) and remediation of ``P4-B1``, ``P4-B13``–``P4-B18``:

- Corrected RMS effect size ``epsilon_rms = sqrt(max(0, (G^2 - c * df) / N_phys))``
  and non-central chi-square minimum-effect test with ``n_eff = N_phys / c``
  (halved on palindromic both-strand masks; ``P4-B14``).
- Gating on ``p_min_effect <= alpha_m`` rather than a point comparison (``P4-B15``).
- Fail-closed admissibility flags: ``calibrated`` must be explicitly ``True``
  (else ``"uncalibrated"``; ``P4-B16``).
- SW-majority G8 compositional-domain check replacing the CV rule (``P4-B13``):
  within each order, flags ``compositional_domain`` iff ``>= 3`` rejected masks
  exist, a strict majority have debiased pre-peel ``SW_all`` share ``>= 0.50``,
  and all dominant masks share a single sign.
- Minimal two-active-label tree (``DMK-S8``, ``DMK-D6``):
  ``untested`` (non-finite ``p_mask_adj``) -> ``null`` -> ``uncalibrated``
  -> ``below_min_effect`` -> ``compositional_domain``
  -> residual sig. & ``f_peel_star_1 < 0.50``: ``diffuse``
  -> else: ``concentrated``.
- Pre-peel subtype classification (largest debiased share among WH axes and
  WC/ID/GU/stack/CpG templates, cut ``0.50``) for both background and contrast.
- True post-peel residual testing on stratified CMH / E4 scans via optional
  ``post_peel_omnibus_fn`` callback (``P4-B1``).
- Stand-alone Pythagorean ``amari_order_decomposition`` retained for CS2.
"""

from __future__ import annotations

import dataclasses
import functools
import itertools
import math
from collections.abc import Callable, Sequence

import numpy as np
from scipy import linalg as la
from scipy import special, stats as sp_stats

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
    MaskTestResult,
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


# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------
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


def _effective_n_from_counts(
    counts: np.ndarray,
    is_contrast: bool,
    *,
    is_palindromic_both_strand: bool = False,
) -> float:
    """Physical effective sample size ``N_phys`` (halved for palindromic both-strand, P4-B14)."""
    arr = np.asarray(counts, dtype=np.float64)
    if not is_contrast:
        n_raw = float(np.sum(arr))
    else:
        k_levels = arr.shape[-1]
        totals = arr.reshape(-1, k_levels).sum(axis=0)
        pos = totals[totals > 0.0]
        if pos.size < 2:
            return 0.0
        if pos.size == 2:
            n_raw = float((pos[0] * pos[1]) / (pos[0] + pos[1]))
        else:
            n_raw = float(1.0 / np.sum(1.0 / pos))
    return 0.5 * n_raw if is_palindromic_both_strand else n_raw


def _collapse_contrast_to_word_table(
    obs: np.ndarray,
    exp: np.ndarray,
    active_mask: np.ndarray,
    r: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Collapse ``(4,)*r + (2,)`` binary contrast table to harmonic-weight word arrays."""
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
    """Exact null-space basis ``B[S_+, :] @ ker(B[S_0, :])`` embedded in ``(4**r, d_eff)``."""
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
# 1. Effect size (P4-B14), minimum-effect test (P4-B15), and f*_peel
# ---------------------------------------------------------------------------
def mask_rms_effect_size(
    g2: float,
    df_eff: float,
    n_phys: float,
    cal_scale: float = 1.0,
) -> float:
    """Corrected mask-level RMS log-interaction effect size ``epsilon_rms`` (P4-B14).

    Under overdispersion ``c = cal_scale``, ``E[G^2] = c * df_eff + N_phys * eps^2``,
    so ``epsilon_rms = sqrt(max(0, (G^2 - c * df_eff) / N_phys))`` (using
    ``n_phys = n_loci`` on palindromic both-strand masks).
    """
    g2_f = float(g2)
    df_f = float(df_eff)
    n_f = float(n_phys)
    cal_f = float(cal_scale)
    if cal_f <= 0.0 or not math.isfinite(cal_f):
        raise ValueError(f"cal_scale must be finite and > 0, got {cal_scale}")
    if df_f < 0.0 or not math.isfinite(df_f):
        raise ValueError(f"df_eff must be finite and >= 0, got {df_eff}")
    if n_f < 0.0 or not math.isfinite(n_f):
        raise ValueError(f"n_phys must be finite and >= 0, got {n_phys}")
    if math.isnan(g2_f):
        return float("nan")
    if math.isinf(g2_f):
        return float("inf") if g2_f > 0.0 else 0.0
    if n_f == 0.0:
        return 0.0
    excess = max(0.0, g2_f - cal_f * df_f)
    return float(math.sqrt(excess / n_f))


def test_mask_min_effect(
    g2: float,
    df_eff: float,
    n_phys: float,
    delta0_mask: float,
    cal_scale: float = 1.0,
) -> tuple[float, float]:
    """Non-central chi-square minimum-effect test ``H_0: epsilon_rms <= delta0_mask``.

    Uses ``n_eff = n_phys / cal_scale`` and non-centrality ``n_eff * delta0_mask**2``
    (P4-B14). Returns ``(epsilon_rms, p_min_effect)``.
    """
    d0 = float(delta0_mask)
    if d0 < 0.0 or not math.isfinite(d0):
        raise ValueError(f"delta0_mask must be finite and >= 0, got {delta0_mask}")

    eps = mask_rms_effect_size(g2, df_eff, n_phys, cal_scale=cal_scale)
    if math.isnan(eps):
        return (eps, float("nan"))

    df_f = float(df_eff)
    n_f = float(n_phys)
    cal_f = float(cal_scale)
    if df_f <= 0.0 or n_f <= 0.0:
        return (eps, 1.0)

    g2_adj = max(0.0, float(g2) / cal_f)
    if math.isinf(g2_adj):
        return (eps, 0.0)

    if d0 <= 0.0:
        p_min = float(sp_stats.chi2.sf(g2_adj, df=df_f))
    else:
        n_eff = n_f / cal_f
        nc = n_eff * d0 * d0
        p_min = float(sp_stats.ncx2.sf(g2_adj, df=df_f, nc=nc))
        if not math.isfinite(p_min):
            p_min = 0.0 if g2_adj > df_f + nc else 1.0
    return (eps, p_min)


def compute_f_peel_star(
    peel_g2_trace: Sequence[float] | np.ndarray,
    g2_init: float,
    df_eff: float,
    cal_scale: float = 1.0,
) -> tuple[float, float]:
    """Noise-debiased peeling fraction ``(f_peel_star_1, f_peel_star_kmax)``."""
    trace = np.asarray(peel_g2_trace, dtype=np.float64).ravel()
    if trace.size == 0:
        return (0.0, 0.0)
    cal_f = max(float(cal_scale), _MIN_DENOM)
    denom = max(_MIN_DENOM, float(g2_init) - cal_f * float(df_eff))
    step_excess = np.maximum(0.0, np.abs(trace) - cal_f)
    f1 = float(np.clip(step_excess[0] / denom, 0.0, 1.0))
    fk = float(np.clip(float(np.sum(step_excess)) / denom, 0.0, 1.0))
    return (f1, fk)


# ---------------------------------------------------------------------------
# 2. Exact tau-adapted WH basis & Löwdin whitening (pre-peel subtype)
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
    """Closed-form orthonormal ``tau``-adapted Walsh-Hadamard basis ``B_WH_tau``."""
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
            cols.append(inv_sqrt2 * (_wh_kron_vec(b_tuple) + float(sign) * _wh_kron_vec(rev_tuple)))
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
    is_contrast: bool | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute symmetric Löwdin-whitened ``tau``-adapted WH scores.

    Supports background ``(4,)*r`` and binary contrast ``(4,)*r + (2,)`` tables.
    Returns ``(z_sym, b_wh_full)`` with ``||z_sym||_2^2 == chi2_score_adj``.
    """
    o = np.asarray(obs, dtype=np.float64)
    e = np.asarray(exp, dtype=np.float64)
    if o.shape != e.shape:
        raise ValueError(f"obs shape {o.shape} != exp shape {e.shape}")

    is_pal_both = bool(is_palindromic_both_strand or fisher.is_palindromic_both_strand)
    if is_contrast is True:
        if o.ndim < 3 or o.shape[-1] != 2 or not all(s == ALPHABET_SIZE for s in o.shape[:-1]):
            raise ValueError(
                f"Only binary contrast tables (4,)*r + (2,) are supported; got shape {o.shape}"
            )
        is_binary_contrast = True
    elif is_contrast is False:
        if not all(s == ALPHABET_SIZE for s in o.shape):
            raise ValueError(f"Unsupported background table shape {o.shape}; expected (4,)*r")
        is_binary_contrast = False
    else:
        is_binary_contrast = (
            o.ndim >= 3
            and o.shape[-1] == 2
            and all(s == ALPHABET_SIZE for s in o.shape[:-1])
        )
    if is_binary_contrast:
        r = o.ndim - 1
        resid_w, var_w, active_w = _collapse_contrast_to_word_table(o, e, fisher.active_mask, r)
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
        return (np.empty(0, dtype=np.float64), np.empty((n_words, 0), dtype=np.float64))

    b_pos = b_wh_full[active_w, :]
    w_pos = var_w[active_w]
    r_pos = resid_w[active_w]
    wb = b_pos * (1.0 / np.sqrt(w_pos))[:, None]
    f_wh = 0.5 * (wb.T @ wb + (wb.T @ wb).T)
    evals, evecs = la.eigh(f_wh)
    max_ev = float(np.max(evals)) if evals.size > 0 else 0.0
    if max_ev <= 0.0:
        return (np.zeros(d_wh, dtype=np.float64), b_wh_full)
    keep = evals > 1e-12 * max_ev
    inv_sqrt_ev = np.zeros_like(evals)
    inv_sqrt_ev[keep] = 1.0 / np.sqrt(evals[keep])
    u_dual = b_pos.T @ (r_pos / w_pos)
    kappa = 2.0 if is_pal_both else 1.0
    z_sym = (evecs @ (inv_sqrt_ev * (evecs.T @ u_dual))) / math.sqrt(kappa)
    return (np.asarray(z_sym, dtype=np.float64), b_wh_full)


# ---------------------------------------------------------------------------
# 3. Exact 1-df Rao template projections & Amari order decomposition (CS2)
# ---------------------------------------------------------------------------
def _build_pairwise_wc_vector() -> np.ndarray:
    c_sw, c_ry, c_km = _SINGLE_BASE_WH[0], _SINGLE_BASE_WH[1], _SINGLE_BASE_WH[2]
    return np.kron(c_sw, c_sw) - np.kron(c_ry, c_ry) - np.kron(c_km, c_km)


def _build_pairwise_id_vector() -> np.ndarray:
    c_sw, c_ry, c_km = _SINGLE_BASE_WH[0], _SINGLE_BASE_WH[1], _SINGLE_BASE_WH[2]
    return np.kron(c_sw, c_sw) + np.kron(c_ry, c_ry) + np.kron(c_km, c_km)


def _build_pairwise_gu_raw_vector() -> np.ndarray:
    mat = np.zeros((4, 4), dtype=np.float64)
    mat[BASE_G, BASE_T] = 1.0
    mat[BASE_T, BASE_G] = 1.0
    v = mat.ravel()
    return v - float(np.mean(v))


def _build_wc_pair_matrix() -> np.ndarray:
    mat = np.full((4, 4), -0.25, dtype=np.float64)
    mat[0, 3] = mat[3, 0] = mat[1, 2] = mat[2, 1] = 0.75
    return mat


def _build_wc_gu_pair_matrix() -> np.ndarray:
    mat = np.zeros((4, 4), dtype=np.float64)
    mat[0, 3] = mat[3, 0] = mat[1, 2] = mat[2, 1] = 1.0
    mat[BASE_G, BASE_T] = mat[BASE_T, BASE_G] = 1.0
    return mat


def _build_r4_stack_templates() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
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
    model_m0: IPFResult | np.ndarray,
    fisher: NullSpaceFisher,
    mask: Mask,
    *,
    strand_mode: StrandMode,
    block_var: calibration.BlockVarianceResult | None = None,
    alpha: float = 0.05,
    is_contrast: bool | None = None,
) -> dict[str, object]:
    """Exact 1-df Rao score template projections on ``NullSpaceFisher``."""
    o_arr = np.asarray(obs, dtype=np.float64)
    e_arr = np.asarray(
        model_m0.expected if isinstance(model_m0, IPFResult) else model_m0,
        dtype=np.float64,
    )
    if o_arr.shape != e_arr.shape:
        raise ValueError(f"obs shape {o_arr.shape} != model_m0 shape {e_arr.shape}")

    r = mask.order
    if is_contrast is True:
        if o_arr.ndim != r + 1 or o_arr.shape[-1] != 2:
            raise ValueError(
                f"Only binary contrast tables (4,)*{r} + (2,) are supported; got shape {o_arr.shape}"
            )
        is_binary_contrast = True
    elif is_contrast is False:
        if o_arr.ndim != r:
            raise ValueError(
                f"Expected background table shape (4,)*{r}, got shape {o_arr.shape}"
            )
        is_binary_contrast = False
    else:
        is_binary_contrast = (o_arr.ndim == r + 1 and o_arr.shape[-1] == 2)
    is_pal_both = bool(fisher.is_palindromic_both_strand)
    kappa = 2.0 if is_pal_both else 1.0

    raw_templates: dict[str, np.ndarray] = {
        "SW_all": _wh_kron_vec((0,) * r),
        "RY_all": _wh_kron_vec((1,) * r),
        "KM_all": _wh_kron_vec((2,) * r),
    }
    orth_pairs: dict[str, str] = {}
    if r == 2:
        raw_templates["WC_pair"] = _build_pairwise_wc_vector()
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

    act = fisher.active_mask
    d_eff = int(fisher.effective_df)
    templates_out: dict[str, dict[str, float | bool]] = {}
    if d_eff <= 0 or not np.any(act):
        for name in raw_templates:
            templates_out[name] = {
                "z": float("nan"), "p": float("nan"), "p_adj": float("nan"),
                "r2": float("nan"), "debiased_share": 0.0, "identifiable": False,
            }
        return {
            "templates": templates_out,
            "top_phys_axis": None,
            "top_phys_z": float("nan"),
            "top_phys_p_adj": float("nan"),
            "top_phys_share": 0.0,
            "sw_all_share": 0.0,
            "sw_all_sign": 0.0,
            "chi2_score_adj": 0.0,
            "n_active_templates": 0,
        }

    obs_pos = o_arr.ravel()[act]
    exp_pos = e_arr.ravel()[act]
    r_pos = obs_pos - exp_pos
    chol_l = fisher.chol_inv_fisher
    b_plus = fisher.eff_basis
    u_dual = la.solve_triangular(
        chol_l, b_plus.T @ (r_pos / exp_pos), lower=True, check_finite=False
    )
    chi2_score_adj = float(np.dot(u_dual, u_dual)) / kappa
    excess_denom = max(chi2_score_adj - float(d_eff), _MIN_DENOM)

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

    def _score(btv: np.ndarray, w_v: np.ndarray, v_norm: float) -> tuple[float, float, float, float, bool]:
        w_norm = float(np.linalg.norm(w_v))
        if v_norm <= 0.0 or w_norm <= _LEVERAGE_GUARD * v_norm:
            return (float("nan"), float("nan"), float("nan"), 0.0, False)
        s_proj = float(np.dot(w_v, u_dual))
        z_nom = s_proj / math.sqrt(kappa * w_norm * w_norm)
        r2_v = (
            float(np.clip((z_nom * z_nom) / max(chi2_score_adj, 1e-30), 0.0, 1.0))
            if chi2_score_adj > 0.0
            else 0.0
        )
        deb_share = (
            float(np.clip((z_nom * z_nom - 1.0) / excess_denom, 0.0, 1.0))
            if chi2_score_adj > float(d_eff)
            else 0.0
        )
        if use_jk and block_var is not None and block_var.v_mat is not None:
            proj_b = btv @ block_var.v_mat
            var_jk = jk_cw * float(np.dot(proj_b, proj_b))
            if var_jk > 0.0 and math.isfinite(var_jk):
                t_stat = s_proj / math.sqrt(var_jk)
                p_val = float(2.0 * sp_stats.t.sf(abs(t_stat), df=jk_df))
                return (float(t_stat), p_val, r2_v, deb_share, True)
        return (float(z_nom), _norm_two_sided_p(z_nom), r2_v, deb_share, True)

    w_cache: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for name, phi in raw_templates.items():
        if name in orth_pairs:
            continue
        v_pos = _embed_template_vector(phi, is_binary_contrast)[act]
        v_norm = float(np.linalg.norm(v_pos))
        btv = b_plus.T @ v_pos
        w_v = la.solve_triangular(chol_l, btv, lower=True, check_finite=False)
        w_cache[name] = (btv, w_v)
        z_v, p_v, r2_v, deb_v, ident = _score(btv, w_v, v_norm)
        templates_out[name] = {
            "z": z_v, "p": p_v, "p_adj": float("nan"),
            "r2": r2_v, "debiased_share": deb_v, "identifiable": ident,
        }

    for name, ref_name in orth_pairs.items():
        phi = raw_templates[name]
        v_pos = _embed_template_vector(phi, is_binary_contrast)[act]
        btv_raw = b_plus.T @ v_pos
        w_raw = la.solve_triangular(chol_l, btv_raw, lower=True, check_finite=False)
        btv_ref, w_ref = w_cache[ref_name]
        ref_norm2 = float(np.dot(w_ref, w_ref))
        if ref_norm2 > 0.0:
            beta = float(np.dot(w_raw, w_ref)) / ref_norm2
            btv_orth = btv_raw - beta * btv_ref
            w_orth = w_raw - beta * w_ref
            ref_pos = _embed_template_vector(raw_templates[ref_name], is_binary_contrast)[act]
            v_norm = float(np.linalg.norm(v_pos - beta * ref_pos))
        else:
            btv_orth, w_orth, v_norm = btv_raw, w_raw, float(np.linalg.norm(v_pos))
        z_v, p_v, r2_v, deb_v, ident = _score(btv_orth, w_orth, v_norm)
        templates_out[name] = {
            "z": z_v, "p": p_v, "p_adj": float("nan"),
            "r2": r2_v, "debiased_share": deb_v, "identifiable": ident,
        }

    active_names = [
        n for n in raw_templates
        if templates_out[n]["identifiable"] and math.isfinite(float(templates_out[n]["p"]))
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
                -float(templates_out[n]["debiased_share"]),
                -abs(float(templates_out[n]["z"])),
                n,
            ),
        )
        top_z = float(templates_out[top_name]["z"])
        top_pa = float(templates_out[top_name]["p_adj"])
        top_share = float(templates_out[top_name]["debiased_share"])
    else:
        top_name, top_z, top_pa, top_share = None, float("nan"), float("nan"), 0.0

    sw_entry = templates_out.get("SW_all", {})
    sw_z = float(sw_entry.get("z", float("nan")))
    sw_share = float(sw_entry.get("debiased_share", 0.0)) if bool(sw_entry.get("identifiable", False)) else 0.0
    sw_sign = (1.0 if sw_z > 0.0 else (-1.0 if sw_z < 0.0 else 0.0)) if math.isfinite(sw_z) else 0.0

    return {
        "templates": templates_out,
        "top_phys_axis": top_name,
        "top_phys_z": top_z,
        "top_phys_p_adj": top_pa,
        "top_phys_share": top_share,
        "sw_all_share": sw_share,
        "sw_all_sign": sw_sign,
        "chi2_score_adj": chi2_score_adj,
        "n_active_templates": len(active_names),
    }


def _infer_pre_peel_subtype(
    obs: np.ndarray,
    pre_m0: IPFResult | np.ndarray,
    pre_fisher: NullSpaceFisher,
    mask: Mask,
    *,
    strand_mode: StrandMode,
    is_pal_both: bool,
    rao_pre: dict[str, object],
    share_cutoff: float = 0.50,
) -> DiffuseSubtype:
    """Pre-peel subtype: largest debiased share among WH axes and phys templates (cut 0.50)."""
    # 1. Physical templates (WC/ID/GU/stack/CpG) vs WH-all axes from rao_pre
    templates = rao_pre.get("templates", {})
    best_phys_share = 0.0
    best_wh_share = 0.0
    if isinstance(templates, dict):
        for name, entry in templates.items():
            if not isinstance(entry, dict) or not bool(entry.get("identifiable", False)):
                continue
            sh = float(entry.get("debiased_share", 0.0))
            if name in ("SW_all", "RY_all", "KM_all"):
                if sh > best_wh_share:
                    best_wh_share = sh
            else:
                if sh > best_phys_share:
                    best_phys_share = sh

    # 2. Full pre-peel WH coordinate max debiased share (covers WWWW / mixed-axis IUPAC)
    if pre_fisher.effective_df > 0:
        z_pre, _ = lowdin_whiten_wh_scores(
            obs,
            np.asarray(pre_m0.expected if isinstance(pre_m0, IPFResult) else pre_m0, dtype=np.float64),
            pre_fisher,
            is_palindromic_both_strand=is_pal_both,
        )
        if z_pre.size > 0:
            chi2_pre = float(np.dot(z_pre, z_pre))
            denom = max(chi2_pre - float(z_pre.size), _MIN_DENOM)
            if chi2_pre > float(z_pre.size):
                max_z2 = float(np.max(z_pre * z_pre))
                wh_coord_share = float(np.clip((max_z2 - 1.0) / denom, 0.0, 1.0))
                if wh_coord_share > best_wh_share:
                    best_wh_share = wh_coord_share

    best = max(best_wh_share, best_phys_share)
    if best < float(share_cutoff):
        return "isotropic_cloud"
    if best_wh_share >= best_phys_share:
        return "degenerate_iupac"
    return "structured_low_rank"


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
    """Pythagorean nested I-projection KL chain ``1 -> 2 -> ... -> r`` (retained for CS2)."""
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
        models.append(np.full_like(p_obs, 1.0 / float(p_obs.size)))
        for k in range(1, r):
            margins = tuple(itertools.combinations(range(r), k))
            res = ipf.ipf(obs, margins=margins, tol=tol, max_iter=max_iter, compute_diagnostics=False)
            models.append(np.asarray(res.expected, dtype=np.float64) / total)
        models.append(p_obs)
    else:
        lbl_ax = r
        word_axes = tuple(range(r))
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
# 4. Geometry families, two-active-label tree (DMK-D6), SW-majority G8 (P4-B13), FWER
# ---------------------------------------------------------------------------
def assign_geometry_family(mask: Mask) -> str:
    """Assign a canonical geometry family label from mask positions alone."""
    pos = mask.positions
    r = mask.order
    if mask.gaps == 0:
        return "contiguous"
    if r == 2:
        return "3bp_frame" if (pos[1] - pos[0]) % 3 == 0 else "pair_lag_d"
    if r == 4:
        d01, d12, d23 = pos[1] - pos[0], pos[2] - pos[1], pos[3] - pos[2]
        if d01 == 1 and d23 == 1 and d12 >= 2:
            return "antiparallel_stack"
        if d01 == d23 and d12 > d01:
            return "variable_spacer_dyad"
        if all((b - a) % 3 == 0 for a, b in zip(pos, pos[1:])):
            return "3bp_frame"
        return "gapped_general"
    if all((b - a) % 3 == 0 for a, b in zip(pos, pos[1:])):
        return "3bp_frame"
    if mask.is_palindromic and r % 2 == 0 and (pos[r // 2] - pos[r // 2 - 1]) >= 2:
        return "variable_spacer_dyad"
    return "gapped_general"


def classify_mask_regime(
    *,
    p_mask_adj: float,
    alpha_m: float,
    p_min_effect: float,
    delta0_mask: float,
    g8_is_compositional_domain: bool,
    p_res_cal: float,
    f_peel_star_1: float,
    k_peeled: int,
    admissibility_flags: dict[str, bool | None],
    subtype_candidate: DiffuseSubtype = "isotropic_cloud",
) -> tuple[RegimeLabel, DiffuseSubtype]:
    """Simplified two-active-label regime decision tree (DMK-S8, DMK-D6).

    1. ``not isfinite(p_mask_adj)`` -> ``("untested", "none")``
    2. ``p_mask_adj > alpha_m`` -> ``("null", "none")``
    3. ``admissibility_flags["calibrated"] is not True`` -> ``("uncalibrated", "none")`` (fail-closed)
    4. ``delta0_mask > 0`` and ``p_min_effect > alpha_m`` -> ``("below_min_effect", "none")``
    5. ``compositional_domain`` -> ``("compositional_domain", "none")``
    6. ``isfinite(p_res_cal) and p_res_cal <= alpha_m and f_peel_star_1 < 0.50`` -> ``("diffuse", subtype)``
    7. Else -> ``("concentrated", "none")``
    """
    _ = k_peeled  # retained in signature for backwards compatibility
    if not math.isfinite(p_mask_adj):
        return ("untested", "none")

    if p_mask_adj > alpha_m:
        return ("null", "none")

    if admissibility_flags.get("calibrated") is not True:
        return ("uncalibrated", "none")

    if admissibility_flags.get("behrens_fisher_flag") is True:
        return ("uncalibrated", "none")

    if delta0_mask > 0.0 and (not math.isfinite(p_min_effect) or p_min_effect > alpha_m):
        return ("below_min_effect", "none")

    if g8_is_compositional_domain or admissibility_flags.get("compositional_domain") is True:
        return ("compositional_domain", "none")

    if math.isfinite(p_res_cal) and p_res_cal <= alpha_m and f_peel_star_1 < 0.50:
        return ("diffuse", subtype_candidate)
    if f_peel_star_1 < 0.50 and not math.isfinite(p_res_cal):
        return ("uncalibrated", "none")
    return ("concentrated", "none")


def aggregate_geometry_families(
    cards: Sequence[MaskDecompositionCard],
) -> tuple[GeometryFamilySummary, ...]:
    """Aggregate ``MaskDecompositionCard`` entries by declared geometry family."""
    groups: dict[str, list[MaskDecompositionCard]] = {}
    for card in cards:
        groups.setdefault(card.geometry_family, []).append(card)
    summaries: list[GeometryFamilySummary] = []
    for fam in sorted(groups):
        grp = groups[fam]
        n_masks = len(grp)
        n_rej = sum(1 for c in grp if c.regime not in ("null", "untested"))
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
    alpha: float = 0.05,
    sw_share_thresh: float = 0.50,
    min_rejected_masks: int = 3,
) -> list[MaskDecompositionCard]:
    """SW-majority G8 compositional-domain check across equal-order cards (P4-B13).

    Within each order ``r``, flags ``compositional_domain = True`` on rejected
    masks iff:
      1. at least ``min_rejected_masks`` (default 3) masks of order ``r`` are rejected;
      2. a strict majority of those rejected masks have debiased pre-peel ``SW_all``
         share ``>= sw_share_thresh`` (default 0.50); and
      3. all ``SW_all``-dominant rejected masks share one common sign.
    """
    by_order: dict[int, list[int]] = {}
    for idx, c in enumerate(cards):
        by_order.setdefault(c.order, []).append(idx)

    out = list(cards)
    for idxs in by_order.values():
        rej_idxs = [
            i for i in idxs
            if math.isfinite(out[i].p_mask_adj) and out[i].p_mask_adj <= float(alpha)
        ]
        if len(rej_idxs) < int(min_rejected_masks):
            continue
        sw_dom = [
            i for i in rej_idxs
            if math.isfinite(out[i].sw_all_share)
            and out[i].sw_all_share >= float(sw_share_thresh)
            and out[i].sw_all_sign != 0.0
        ]
        is_comp = (
            len(sw_dom) > (len(rej_idxs) / 2.0)
            and abs(sum(math.copysign(1.0, out[i].sw_all_sign) for i in sw_dom)) == len(sw_dom)
        )
        if is_comp:
            for i in rej_idxs:
                flags_i = dict(out[i].admissibility_flags)
                flags_i["compositional_domain"] = True
                out[i] = dataclasses.replace(out[i], admissibility_flags=flags_i)
    return out


def apply_decomposition_fwer(
    cards: Sequence[MaskDecompositionCard],
    *,
    alpha: float = 0.05,
    joint_fwer_split: tuple[float, float] | None = None,
    p_mask_adj_overrides: Sequence[float] | None = None,
) -> tuple[MaskDecompositionCard, ...]:
    """Apply order-balanced closed-testing FWER control + SW-majority G8."""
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
    is_testable: list[bool] = []
    for idx_c, c in enumerate(cards):
        if p_mask_adj_overrides is not None and idx_c < len(p_mask_adj_overrides):
            testable = math.isfinite(float(p_mask_adj_overrides[idx_c]))
        else:
            testable = math.isfinite(float(c.p_mask_cal))
        is_testable.append(testable)
        if testable:
            order_counts[c.order] = order_counts.get(c.order, 0) + 1
    n_orders = len(order_counts)

    # First pass: assign adjusted p-values before running G8 SW-majority rule.
    adj_cards: list[MaskDecompositionCard] = []
    p_res_adjs: list[float] = []
    for idx_c, c in enumerate(cards):
        if not is_testable[idx_c] or n_orders == 0 or order_counts.get(c.order, 0) == 0:
            p_mask_adj = float("nan")
            p_res_adj = float("nan")
        else:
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
        p_res_adjs.append(p_res_adj)
        adj_cards.append(
            dataclasses.replace(
                c,
                p_mask_adj=p_mask_adj,
            )
        )

    # Run G8 SW-majority check using adjusted mask rejection status (P4-B13).
    g8_cards = apply_scan_g8_exchangeability(adj_cards, alpha=eff_alpha)

    # Holm-adjust p_min_effect across testable masks with delta0_mask > 0 (DMK-S16).
    me_indices = [
        i for i, c in enumerate(g8_cards)
        if c.delta0_mask > 0.0 and is_testable[i] and math.isfinite(float(c.p_min_effect))
    ]
    p_me_adj_map: dict[int, float] = {}
    if me_indices:
        raw_me = np.array([float(g8_cards[i].p_min_effect) for i in me_indices], dtype=np.float64)
        adj_me, _, _ = multiplicity.holm_adjust(raw_me, alpha=eff_alpha)
        for i, pa_me in zip(me_indices, adj_me.tolist()):
            p_me_adj_map[i] = float(pa_me)

    # Classify each card under the simplified two-active-label tree.
    updated: list[MaskDecompositionCard] = []
    for idx_u, (c, p_res_adj) in enumerate(zip(g8_cards, p_res_adjs)):
        flags_g = dict(c.admissibility_flags)
        flags_g["post_peel_residual_sig"] = (
            None if not math.isfinite(p_res_adj) else bool(p_res_adj <= eff_alpha)
        )
        p_me_use = p_me_adj_map.get(idx_u, float(c.p_min_effect))
        flags_g["min_effect_passed"] = bool(
            c.delta0_mask <= 0.0
            or (math.isfinite(p_me_use) and p_me_use <= eff_alpha)
        )
        is_comp = flags_g.get("compositional_domain") is True
        if c.diffuse_subtype != "none":
            sub_cand: DiffuseSubtype = c.diffuse_subtype
        elif math.isfinite(c.top_phys_share) and c.top_phys_share >= 0.50:
            sub_cand = (
                "degenerate_iupac"
                if c.top_phys_axis in ("SW_all", "RY_all", "KM_all")
                else "structured_low_rank"
            )
        else:
            sub_cand = "isotropic_cloud"
        regime, subtype = classify_mask_regime(
            p_mask_adj=c.p_mask_adj,
            alpha_m=eff_alpha,
            p_min_effect=p_me_use,
            delta0_mask=c.delta0_mask,
            g8_is_compositional_domain=is_comp,
            p_res_cal=p_res_adj,
            f_peel_star_1=c.f_peel_star_1,
            k_peeled=c.k_peeled,
            admissibility_flags=flags_g,
            subtype_candidate=sub_cand,
        )
        updated.append(
            dataclasses.replace(
                c,
                p_min_effect=p_me_use,
                regime=regime,
                diffuse_subtype=subtype,
                admissibility_flags=flags_g,
            )
        )

    fam_map = {s.family: s.concentration_ratio for s in aggregate_geometry_families(updated)}
    return tuple(
        dataclasses.replace(c, geometry_concentration=fam_map.get(c.geometry_family, 0.0))
        for c in updated
    )


# ---------------------------------------------------------------------------
# 5. High-level orchestrators for background and contrast masks
# ---------------------------------------------------------------------------
def _default_k_max(d_base: int, k_max_cap: int) -> int:
    # P4-W6 / Proposal: allow at least 2 peels at r=2 so two-word signals can be multi_motif.
    return int(min(max(1, k_max_cap), max(2, d_base // 3)))


def _stratified_cmh_pre_peel_rao_and_subtype(
    mask: Mask,
    u_cmh: np.ndarray,
    sigma_cmh: np.ndarray,
    b0: np.ndarray,
    *,
    strand_mode: StrandMode,
    is_pal_both: bool,
    alpha: float = 0.05,
    share_cutoff: float = 0.50,
) -> tuple[dict[str, object], DiffuseSubtype]:
    """Exact 1-df Rao template projections & WH subtype on stratified CMH ``(u, Sigma)``."""
    r = mask.order
    raw_templates: dict[str, np.ndarray] = {
        "SW_all": _wh_kron_vec((0,) * r),
        "RY_all": _wh_kron_vec((1,) * r),
        "KM_all": _wh_kron_vec((2,) * r),
    }
    orth_pairs: dict[str, str] = {}
    if r == 2:
        raw_templates["WC_pair"] = _build_pairwise_wc_vector()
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

    sym_sig = 0.5 * (sigma_cmh + sigma_cmh.T)
    evals, evecs = la.eigh(sym_sig)
    max_ev = float(np.max(evals)) if evals.size > 0 else 0.0
    keep = evals > 1e-10 * max(1.0, max_ev) if max_ev > 0.0 else np.zeros(evals.size, dtype=bool)
    d_eff = int(np.count_nonzero(keep))
    templates_out: dict[str, dict[str, float | bool]] = {}
    if d_eff <= 0:
        for name in raw_templates:
            templates_out[name] = {
                "z": float("nan"), "p": float("nan"), "p_adj": float("nan"),
                "r2": float("nan"), "debiased_share": 0.0, "identifiable": False,
            }
        return (
            {
                "templates": templates_out,
                "top_phys_axis": None,
                "top_phys_share": 0.0,
                "sw_all_share": 0.0,
                "sw_all_sign": 0.0,
                "chi2_score_adj": 0.0,
                "n_active_templates": 0,
            },
            "isotropic_cloud",
        )

    evals_k = evals[keep]
    evecs_k = evecs[:, keep]
    sqrt_ev = np.sqrt(evals_k)
    inv_sqrt_ev = 1.0 / sqrt_ev
    z_cmh = inv_sqrt_ev * (evecs_k.T @ u_cmh)
    chi2_score_adj = float(np.dot(z_cmh, z_cmh))
    excess_denom = max(chi2_score_adj - float(d_eff), _MIN_DENOM)
    lev_scale = math.sqrt(max_ev)

    def _score_w(w_v: np.ndarray, v_norm: float) -> tuple[float, float, float, float, bool]:
        w_norm = float(np.linalg.norm(w_v))
        if v_norm <= 0.0 or w_norm <= _LEVERAGE_GUARD * lev_scale * v_norm:
            return (float("nan"), float("nan"), float("nan"), 0.0, False)
        z_nom = float(np.dot(w_v, z_cmh)) / w_norm
        r2_v = (
            float(np.clip((z_nom * z_nom) / max(chi2_score_adj, 1e-30), 0.0, 1.0))
            if chi2_score_adj > 0.0
            else 0.0
        )
        deb_share = (
            float(np.clip((z_nom * z_nom - 1.0) / excess_denom, 0.0, 1.0))
            if chi2_score_adj > float(d_eff)
            else 0.0
        )
        return (float(z_nom), _norm_two_sided_p(z_nom), r2_v, deb_share, True)

    w_cache: dict[str, np.ndarray] = {}
    for name, phi in raw_templates.items():
        if name in orth_pairs:
            continue
        v_b = b0.T @ phi
        w_v = sqrt_ev * (evecs_k.T @ v_b)
        w_cache[name] = w_v
        z_v, p_v, r2_v, deb_v, ident = _score_w(w_v, float(np.linalg.norm(phi)))
        templates_out[name] = {
            "z": z_v, "p": p_v, "p_adj": float("nan"),
            "r2": r2_v, "debiased_share": deb_v, "identifiable": ident,
        }

    for name, ref_name in orth_pairs.items():
        phi = raw_templates[name]
        w_raw = sqrt_ev * (evecs_k.T @ (b0.T @ phi))
        w_ref = w_cache[ref_name]
        ref_norm2 = float(np.dot(w_ref, w_ref))
        if ref_norm2 > 0.0:
            beta = float(np.dot(w_raw, w_ref)) / ref_norm2
            w_orth = w_raw - beta * w_ref
            v_norm = float(np.linalg.norm(phi - beta * raw_templates[ref_name]))
        else:
            w_orth, v_norm = w_raw, float(np.linalg.norm(phi))
        z_v, p_v, r2_v, deb_v, ident = _score_w(w_orth, v_norm)
        templates_out[name] = {
            "z": z_v, "p": p_v, "p_adj": float("nan"),
            "r2": r2_v, "debiased_share": deb_v, "identifiable": ident,
        }

    active_names = [
        n for n in raw_templates
        if templates_out[n]["identifiable"] and math.isfinite(float(templates_out[n]["p"]))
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
                -float(templates_out[n]["debiased_share"]),
                -abs(float(templates_out[n]["z"])),
                n,
            ),
        )
        top_z = float(templates_out[top_name]["z"])
        top_pa = float(templates_out[top_name]["p_adj"])
        top_share = float(templates_out[top_name]["debiased_share"])
    else:
        top_name, top_z, top_pa, top_share = None, float("nan"), float("nan"), 0.0

    sw_entry = templates_out.get("SW_all", {})
    sw_z = float(sw_entry.get("z", float("nan")))
    sw_share = float(sw_entry.get("debiased_share", 0.0)) if bool(sw_entry.get("identifiable", False)) else 0.0
    sw_sign = (1.0 if sw_z > 0.0 else (-1.0 if sw_z < 0.0 else 0.0)) if math.isfinite(sw_z) else 0.0

    rao_pre = {
        "templates": templates_out,
        "top_phys_axis": top_name,
        "top_phys_share": top_share,
        "sw_all_share": sw_share,
        "sw_all_sign": sw_sign,
        "chi2_score_adj": chi2_score_adj,
        "n_active_templates": len(active_names),
    }

    best_phys_share = 0.0
    best_wh_share = 0.0
    for name, entry in templates_out.items():
        if not bool(entry.get("identifiable", False)):
            continue
        sh = float(entry.get("debiased_share", 0.0))
        if name in ("SW_all", "RY_all", "KM_all"):
            best_wh_share = max(best_wh_share, sh)
        else:
            best_phys_share = max(best_phys_share, sh)

    b_wh = build_tau_adapted_wh_basis(r, is_palindromic_both_strand=is_pal_both)
    m_wh = (evecs_k.T @ (b0.T @ b_wh)) * sqrt_ev[:, None]
    f_wh = m_wh.T @ m_wh
    f_wh = 0.5 * (f_wh + f_wh.T)
    ew, ev = la.eigh(f_wh)
    max_ew = float(np.max(ew)) if ew.size > 0 else 0.0
    if max_ew > 0.0:
        kw = ew > 1e-12 * max_ew
        is_ew = np.zeros_like(ew)
        is_ew[kw] = 1.0 / np.sqrt(ew[kw])
        z_wh = ev @ (is_ew * (ev.T @ (m_wh.T @ z_cmh)))
        chi2_wh = float(np.dot(z_wh, z_wh))
        d_wh_eff = int(np.count_nonzero(kw))
        if chi2_wh > float(d_wh_eff):
            wh_coord_share = float(
                np.clip((float(np.max(z_wh * z_wh)) - 1.0) / max(chi2_wh - float(d_wh_eff), _MIN_DENOM), 0.0, 1.0)
            )
            best_wh_share = max(best_wh_share, wh_coord_share)

    best = max(best_wh_share, best_phys_share)
    if best < float(share_cutoff):
        subtype: DiffuseSubtype = "isotropic_cloud"
    elif best_wh_share >= best_phys_share:
        subtype = "degenerate_iupac"
    else:
        subtype = "structured_low_rank"
    return rao_pre, subtype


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
    n_phys: float,
    pre_m0: IPFResult | None,
    pre_fisher: NullSpaceFisher | None,
    peel_g2_trace: np.ndarray,
    g2_res_kmax: float,
    n_aliased_peels: int,
    k_max_used: int,
    p_res_cal: float,
    block_var_pre: calibration.BlockVarianceResult | None,
    config: DecompositionConfig,
    alpha_m: float,
    admissibility_overrides: dict[str, bool | None] | None,
    tol: float,
    max_iter: int,
    f1_override: float | None = None,
    fk_override: float | None = None,
    rao_pre_override: dict[str, object] | None = None,
    subtype_override: DiffuseSubtype | None = None,
) -> MaskDecompositionCard:
    r = mask.order
    eps_rms, p_min_eff = test_mask_min_effect(
        g2_init, df_eff, n_phys, config.min_effect_mask_delta0, cal_scale=cal_scale
    )
    amari_kl = amari_order_decomposition(obs, is_contrast=is_contrast, tol=tol, max_iter=max_iter)

    f1, fk = compute_f_peel_star(peel_g2_trace, g2_init, df_eff, cal_scale=cal_scale)
    if f1_override is not None:
        f1 = float(np.clip(f1_override, 0.0, 1.0))
    if fk_override is not None:
        fk = float(np.clip(fk_override, 0.0, 1.0))
    k_peeled = int(peel_g2_trace.size)

    # Pre-peel Rao template projections & WH subtype (for both background and contrast, P4-B13, W5).
    if rao_pre_override is not None and subtype_override is not None:
        rao_pre = rao_pre_override
        subtype_cand = subtype_override
    else:
        assert pre_m0 is not None and pre_fisher is not None
        rao_pre = post_peel_rao_projections(
            obs, pre_m0, pre_fisher, mask,
            strand_mode=strand_mode, block_var=block_var_pre, alpha=alpha_m,
            is_contrast=is_contrast,
        )
        subtype_cand = _infer_pre_peel_subtype(
            obs, pre_m0, pre_fisher, mask,
            strand_mode=strand_mode, is_pal_both=is_pal_both, rao_pre=rao_pre,
        )

    min_eff_passed = bool(
        config.min_effect_mask_delta0 <= 0.0
        or (math.isfinite(p_min_eff) and p_min_eff <= alpha_m)
    )
    flags: dict[str, bool | None] = {
        "calibrated": None,  # fail-closed: caller MUST explicitly set True (P4-B16)
        "min_effect_passed": min_eff_passed,
        "post_peel_residual_sig": bool(math.isfinite(p_res_cal) and p_res_cal <= alpha_m),
        "compositional_domain": False,
        "behrens_fisher_flag": None,
    }
    if admissibility_overrides:
        flags.update(admissibility_overrides)

    regime, subtype = classify_mask_regime(
        p_mask_adj=p_mask_cal,
        alpha_m=alpha_m,
        p_min_effect=p_min_eff,
        delta0_mask=config.min_effect_mask_delta0,
        g8_is_compositional_domain=(flags.get("compositional_domain") is True),
        p_res_cal=p_res_cal,
        f_peel_star_1=f1,
        k_peeled=k_peeled,
        admissibility_flags=flags,
        subtype_candidate=subtype_cand,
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
        p_min_effect=float(p_min_eff),
        delta0_mask=float(config.min_effect_mask_delta0),
        amari_order_kl=amari_kl,
        f_peel_star_1=float(f1),
        f_peel_star_kmax=float(fk),
        k_peeled=k_peeled,
        n_aliased_peels=int(n_aliased_peels),
        alias_flag=bool(n_aliased_peels > 0),
        g2_res_kmax=float(g2_res_kmax),
        p_res_cal=float(p_res_cal),
        k_max_used=int(k_max_used),
        sw_all_share=float(rao_pre["sw_all_share"]),
        sw_all_sign=float(rao_pre["sw_all_sign"]),
        top_phys_axis=rao_pre["top_phys_axis"],  # type: ignore[arg-type]
        top_phys_share=float(rao_pre["top_phys_share"]),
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
    post_peel_omnibus_fn: Callable[[np.ndarray], MaskTestResult] | None = None,
    cmh_result: calibration.StratifiedCMHResult | None = None,
    config: DecompositionConfig | None = None,
    alpha: float = 0.05,
    alpha_m: float | None = None,
    admissibility_overrides: dict[str, bool | None] | None = None,
    tol: float = 1e-10,
    max_iter: int = 2000,
    max_boot: int | None = None,
) -> MaskDecompositionCard:
    """Run Phase-4A two-active-label decomposition on a background ``MaskCountTable``."""
    if table.label_levels is not None:
        raise ValueError("decompose_background_mask requires a background table (label_levels=None)")
    cfg = DecompositionConfig() if config is None else config
    eff_alpha_m = float(alpha if alpha_m is None else alpha_m)
    mask = table.mask
    r = mask.order
    is_pal_both = bool(mask.is_palindromic and table.strand_mode == "both")
    d_base = palindromic_sym_df(r) if is_pal_both else (3 ** r)
    k_max = _default_k_max(d_base, cfg.k_max_cap)
    n_phys = float(table.n_loci if is_pal_both else table.n_windows)

    # Stratified CMH / E4 / gc_block_jackknife path: peel & score strictly on (u_cmh, Sigma_cmh) (CRITICAL-3).
    if cmh_result is not None:
        m_pre = cmh_result.mask_result
        g2_init_use = float(m_pre.g2)
        cal_scale = float(m_pre.rs_scale) if m_pre.rs_scale is not None else 1.0
        df_eff = float(m_pre.df_eff) if m_pre.df_eff is not None else float(m_pre.df)
        p_mask_cal = float(m_pre.p_value)
        trace_arr = (
            np.asarray(cmh_result.peel_g2_trace, dtype=np.float64)
            if cmh_result.peel_g2_trace is not None
            else np.empty(0, dtype=np.float64)
        )
        m_post = cmh_result.post_mask_result
        if m_post is not None:
            g2_res_kmax = float(m_post.g2)
            p_res_cal = float(m_post.p_value)
        elif post_peel_omnibus_fn is not None and cmh_result.blank_mask_post is not None:
            p_res_obj = post_peel_omnibus_fn(cmh_result.blank_mask_post)
            g2_res_kmax = float(p_res_obj.g2)
            p_res_cal = float(p_res_obj.p_value)
        else:
            g2_res_kmax = g2_init_use
            p_res_cal = p_mask_cal

        b0_use = (
            cmh_result.b0_basis
            if cmh_result.b0_basis is not None
            else np.asarray(
                stats._cached_default_symmetric_basis((ALPHABET_SIZE,) * r)
                if is_pal_both
                else stats.contrast_basis(r),
                dtype=np.float64,
            )
        )
        rao_cmh, subtype_cmh = _stratified_cmh_pre_peel_rao_and_subtype(
            mask,
            cmh_result.u_cmh,
            cmh_result.sigma_cmh,
            b0_use,
            strand_mode=table.strand_mode,
            is_pal_both=is_pal_both,
            alpha=eff_alpha_m,
        )
        obs_cmh = np.asarray(cmh_result.obs_sum, dtype=np.float64).reshape((ALPHABET_SIZE,) * r)
        return _build_card_from_state(
            mask=mask,
            obs=obs_cmh,
            is_contrast=False,
            is_pal_both=is_pal_both,
            strand_mode=table.strand_mode,
            g2_init=g2_init_use,
            df_eff=df_eff,
            cal_scale=cal_scale,
            p_mask_cal=p_mask_cal,
            n_phys=n_phys,
            pre_m0=None,
            pre_fisher=None,
            peel_g2_trace=trace_arr,
            g2_res_kmax=g2_res_kmax,
            n_aliased_peels=int(cmh_result.n_aliased_peels),
            k_max_used=k_max,
            p_res_cal=p_res_cal,
            block_var_pre=None,
            config=cfg,
            alpha_m=eff_alpha_m,
            admissibility_overrides=admissibility_overrides,
            tol=tol,
            max_iter=max_iter,
            rao_pre_override=rao_cmh,
            subtype_override=subtype_cmh,
        )

    rc_w = build_rc_word_perm(r).astype(np.intp)
    n_orbits = int(np.count_nonzero(np.arange(ALPHABET_SIZE ** r) <= rc_w)) if is_pal_both else (ALPHABET_SIZE ** r)
    gate_alpha = min(float(cfg.peel_alpha_decomp), 0.05 / max(1, n_orbits))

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
    elif omnibus_result is not None and omnibus_result.rs_scale is not None and omnibus_result.rs_scale > 1.0:
        z_gate = float(sp_stats.norm.isf(0.5 * gate_alpha))
        peel_alpha_eff = min(
            gate_alpha,
            max(float(sp_stats.norm.sf(z_gate * math.sqrt(float(omnibus_result.rs_scale))) * 2.0), 1e-300),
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

    block_var_pre: calibration.BlockVarianceResult | None = None
    f1_ov: float | None = None
    fk_ov: float | None = None

    if omnibus_result is not None:
        g2_init_use = float(omnibus_result.g2)
        cal_scale = float(omnibus_result.rs_scale) if omnibus_result.rs_scale is not None else 1.0
        df_eff = float(omnibus_result.df_eff) if omnibus_result.df_eff is not None else float(omnibus_result.df)
        p_mask_cal = float(omnibus_result.p_value)
        if block_tables is not None and fisher_init.effective_df > 0:
            block_var_pre = calibration.block_jackknife_variance(
                table, block_tables, t1_res.ipf, fisher_init, min_expected_cell=0.0
            )
        # P4-B1: evaluate TRUE post-peel residual on the exact same strata/blocks!
        if post_state.cur_fisher.effective_df <= 0:
            g2_res_kmax = 0.0
            p_res_cal = 1.0
        elif post_peel_omnibus_fn is not None:
            post_res = post_peel_omnibus_fn(post_state.blank_mask)
            g2_res_kmax = float(post_res.g2)
            p_res_cal = float(post_res.p_value)
            if post_state.peel_g2_trace.size > 0:
                total_drop = max(0.0, g2_init_use - g2_res_kmax)
                denom = max(_MIN_DENOM, g2_init_use - cal_scale * df_eff)
                raw_sum = float(np.sum(np.maximum(0.0, post_state.peel_g2_trace)))
                if post_state.peel_g2_trace.size == 1 or raw_sum <= 0.0:
                    drop_1 = total_drop
                else:
                    drop_1 = total_drop * (max(0.0, float(post_state.peel_g2_trace[0])) / raw_sum)
                f1_ov = max(0.0, drop_1 - cal_scale) / denom
                fk_ov = max(0.0, total_drop - cal_scale * post_state.peel_g2_trace.size) / denom
        else:
            # Fallback when no callback is provided: use post-peel deviance (never pre-peel g2_init_use!).
            g2_res_kmax = (
                float(post_state.g2_res_trace[-1])
                if post_state.g2_res_trace.size > 0
                else float(post_state.g2_init)
            )
            df_res = int(post_state.cur_fisher.effective_df)
            p_res_cal = float(
                sp_stats.chi2.sf(max(0.0, g2_res_kmax / max(cal_scale, _MIN_DENOM)), df=df_res)
            )
    elif block_tables is not None:
        t1_cal = calibration.rao_scott_scale_t1(
            t1_res, table, block_tables, fisher_init,
            order="auto", min_nu_second_order=10.0, max_boot=max_boot,
        )
        g2_init_use = float(t1_res.g2)
        cal_scale = float(t1_cal.rs_scale) if t1_cal.rs_scale is not None else 1.0
        df_eff = float(t1_cal.df_eff) if t1_cal.df_eff is not None else float(t1_res.df)
        p_mask_cal = float(t1_cal.p_value)
        if fisher_init.effective_df > 0:
            block_var_pre = calibration.block_jackknife_variance(
                table, block_tables, t1_res.ipf, fisher_init, min_expected_cell=0.0
            )
        if post_state.cur_fisher.effective_df > 0:
            t1_res_post = stats.test_mask_t1(table, post_state.cur_m0, fisher=post_state.cur_fisher)
            t1_res_cal = calibration.rao_scott_scale_t1(
                t1_res_post, table, block_tables, post_state.cur_fisher,
                order="auto", min_nu_second_order=10.0, max_boot=max_boot,
            )
            g2_res_kmax = float(t1_res_post.g2)
            p_res_cal = float(t1_res_cal.p_value)
        else:
            g2_res_kmax = 0.0
            p_res_cal = 1.0
    else:
        g2_init_use = float(t1_res.g2)
        cal_scale = 1.0
        df_eff = float(t1_res.df)
        p_mask_cal = float(t1_res.p_value)
        df_res = int(post_state.cur_fisher.effective_df)
        g2_res_kmax = (
            float(post_state.g2_res_trace[-1])
            if post_state.g2_res_trace.size > 0
            else float(post_state.g2_init)
        )
        p_res_cal = float(sp_stats.chi2.sf(max(0.0, g2_res_kmax), df=df_res)) if df_res > 0 else 1.0

    # P4-B14: physical sample size halved on palindromic both-strand masks.
    obs = np.asarray(table.counts, dtype=np.float64)
    n_phys = float(table.n_loci if is_pal_both else table.n_windows)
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
        n_phys=n_phys,
        pre_m0=t1_res.ipf,
        pre_fisher=fisher_init,
        peel_g2_trace=post_state.peel_g2_trace,
        g2_res_kmax=g2_res_kmax,
        n_aliased_peels=post_state.n_aliased_peels,
        k_max_used=k_max,
        p_res_cal=p_res_cal,
        block_var_pre=block_var_pre,
        config=cfg,
        alpha_m=eff_alpha_m,
        admissibility_overrides=admissibility_overrides,
        tol=tol,
        max_iter=max_iter,
        f1_override=f1_ov,
        fk_override=fk_ov,
    )


def decompose_contrast_mask(
    table: MaskCountTable,
    *,
    perm_g2_null: np.ndarray | None = None,
    cal_scale: float | None = None,
    config: DecompositionConfig | None = None,
    alpha: float = 0.05,
    alpha_m: float | None = None,
    admissibility_overrides: dict[str, bool | None] | None = None,
    tol: float = 1e-10,
    max_iter: int = 2000,
    use_cpp: bool = True,
) -> MaskDecompositionCard:
    """Run Phase-4A two-active-label decomposition on a binary contrast ``MaskCountTable``."""
    if table.label_levels is None:
        raise ValueError("decompose_contrast_mask requires a contrast table (label_levels != None)")
    if len(table.label_levels) != 2 or int(np.asarray(table.counts).shape[-1]) != 2:
        raise ValueError(
            f"decompose_contrast_mask currently supports binary contrasts (K=2) only; "
            f"got label_levels={table.label_levels}, shape={np.asarray(table.counts).shape}"
        )
    cfg = DecompositionConfig() if config is None else config
    eff_alpha_m = float(alpha if alpha_m is None else alpha_m)
    mask = table.mask
    r = mask.order
    is_pal_both = bool(mask.is_palindromic and table.strand_mode == "both")
    d_base = palindromic_sym_df(r) if is_pal_both else (3 ** r)
    k_max = _default_k_max(d_base, cfg.k_max_cap)

    t1_res, _, fisher_init = contrasts.test_contrast_c1_mask(
        table, compute_rungs=False, tol=tol, max_iter=max_iter, use_cpp=use_cpp, return_fisher=True
    )
    df_eff = float(t1_res.df)
    if cal_scale is not None:
        cal_scale_use = max(float(cal_scale), _MIN_DENOM)
        if perm_g2_null is not None:
            pnull = np.asarray(perm_g2_null, dtype=np.float64).ravel()
            pnull = pnull[np.isfinite(pnull)]
            p_mask_cal = (
                float((int(np.count_nonzero(pnull >= float(t1_res.g2))) + 1.0) / (pnull.size + 1.0))
                if pnull.size > 0
                else float(sp_stats.chi2.sf(max(0.0, float(t1_res.g2) / cal_scale_use), df=df_eff))
            )
        else:
            p_mask_cal = float(sp_stats.chi2.sf(max(0.0, float(t1_res.g2) / cal_scale_use), df=df_eff))
    elif perm_g2_null is not None:
        pnull = np.asarray(perm_g2_null, dtype=np.float64).ravel()
        pnull = pnull[np.isfinite(pnull)]
        if pnull.size > 0 and df_eff > 0.0:
            mean_p = float(np.mean(pnull))
            cal_scale_use = max(mean_p / df_eff, _MIN_DENOM)
            p_mask_cal = float((int(np.count_nonzero(pnull >= float(t1_res.g2))) + 1.0) / (pnull.size + 1.0))
        else:
            cal_scale_use = 1.0
            p_mask_cal = float(t1_res.p_value)
    else:
        cal_scale_use = 1.0
        p_mask_cal = float(t1_res.p_value)

    post_state = contrasts.peel_contrast_mask_curve(
        table,
        max_peel=k_max,
        peel_alpha=cfg.peel_alpha_decomp,
        cal_scale=cal_scale_use,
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
        float(sp_stats.chi2.sf(max(0.0, g2_res_kmax / max(cal_scale_use, _MIN_DENOM)), df=df_res))
        if df_res > 0
        else 1.0
    )

    obs = np.asarray(table.counts, dtype=np.float64)
    n_phys = _effective_n_from_counts(
        obs, is_contrast=True, is_palindromic_both_strand=is_pal_both
    )
    return _build_card_from_state(
        mask=mask,
        obs=obs,
        is_contrast=True,
        is_pal_both=is_pal_both,
        strand_mode=table.strand_mode,
        g2_init=float(t1_res.g2),
        df_eff=df_eff,
        cal_scale=cal_scale_use,
        p_mask_cal=p_mask_cal,
        n_phys=n_phys,
        pre_m0=t1_res.ipf,
        pre_fisher=fisher_init,
        peel_g2_trace=post_state.peel_g2_trace,
        g2_res_kmax=g2_res_kmax,
        n_aliased_peels=post_state.n_aliased_peels,
        k_max_used=k_max,
        p_res_cal=p_res_cal,
        block_var_pre=None,
        config=cfg,
        alpha_m=eff_alpha_m,
        admissibility_overrides=admissibility_overrides,
        tol=tol,
        max_iter=max_iter,
    )


__all__ = [
    "aggregate_geometry_families",
    "amari_order_decomposition",
    "apply_decomposition_fwer",
    "apply_scan_g8_exchangeability",
    "assign_geometry_family",
    "build_tau_adapted_wh_basis",
    "classify_mask_regime",
    "compute_f_peel_star",
    "decompose_background_mask",
    "decompose_contrast_mask",
    "lowdin_whiten_wh_scores",
    "mask_rms_effect_size",
    "post_peel_rao_projections",
    "test_mask_min_effect",
]
