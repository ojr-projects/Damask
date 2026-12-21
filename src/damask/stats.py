"""Core statistical tests, dual null-space Fisher operator, and orbit peeling.

Implements the statistical testing layer of Damask on top of prior-initialised
I-projection (``IPFResult``):

- Cached orthonormal zero-sum contrast basis ``B = C^{\\otimes r}`` (and general
  tensor shapes ``(4,)*r + (K,)`` for contrasts) via closed-form Helmert
  factors.
- Exact ``NullSpaceFisher`` using ``N_0 = ker(B[S_0, :])`` under zero/blanked
  cells (never naive row slicing ``B[S_+, :]``) and the ``tau``-symmetric
  subspace ``V_+`` with exact double-strand variance
  ``Sigma_{a,a} + Sigma_{a, rc(a)} = 2 (Sigma_nom^+)_{a,a}`` and ``d_+(r)`` on
  palindromic double-strand tables.
- ``T1`` mask-level likelihood-ratio test (halved on palindromic double-strand
  tables).
- ``T2b`` exact Haberman adjusted residual score and ``T2c`` deviance screen
  (halved orbit sum on palindromic double-strand tables).
- ``T2a`` warm-started orbit-blanked likelihood-ratio test with exact
  ``delta_hat`` from ``IPFResult.extrapolated_expected``, exact M1 Fisher
  standard error ``se_delta``, and Haldane-Anscombe boundary fallback.
- Descriptive Kirkwood log-ratio (Mobius alternating sum of log marginal
  frequencies; not the MLE for ``r >= 3``).
- Sequential orbit peeling with ``1 - h_a > 1e-10`` identifiability guard and
  configurable ``T2b -> T2a`` screening (``t2a_screen_z``).
"""

from __future__ import annotations

import functools
import itertools
import math
from typing import Any, Callable

import numpy as np
from scipy import linalg as la
from scipy import special, stats as sp_stats

from damask.masks import build_rc_word_perm, palindromic_sym_df, word_code_to_tuple
from damask.types import (
    ALPHABET_SIZE,
    IPFResult,
    MaskCountTable,
    MaskTestResult,
    NullSpaceFisher,
    WordScanTable,
)

_LEVERAGE_GUARD: float = 1e-10
_SVD_RANK_TOL: float = 1e-10
_EXTRAP_ZERO_TOL: float = 1e-15


# ---------------------------------------------------------------------------
# Orthonormal zero-sum contrast bases
# ---------------------------------------------------------------------------
def _helmert_orthonormal(size: int) -> np.ndarray:
    """Closed-form orthonormal zero-sum Helmert contrast matrix of shape (size, size - 1)."""
    if size < 2:
        raise ValueError(f"Axis size must be >= 2, got {size}")
    c = np.zeros((size, size - 1), dtype=np.float64)
    for k in range(1, size):
        c[:k, k - 1] = 1.0
        c[k, k - 1] = -float(k)
        c[:, k - 1] /= math.sqrt(float(k * (k + 1)))
    return c


@functools.lru_cache(maxsize=64)
def contrast_basis_shape(shape: tuple[int, ...]) -> np.ndarray:
    """Cached orthonormal zero-sum contrast basis for an arbitrary tensor shape.

    For ``shape = (s_0, ..., s_{d-1})`` with every ``s_j >= 2``, returns
    ``B = C_{s_0} \\otimes ... \\otimes C_{s_{d-1}}`` of shape
    ``(prod(s_j), prod(s_j - 1))`` aligned with C-order flattening.
    Columns satisfy ``B^T B = I`` and sum to zero along every axis.
    """
    norm_shape = tuple(int(s) for s in shape)
    if len(norm_shape) < 2:
        raise ValueError(f"Table shape must have ndim >= 2, got {norm_shape}")
    if any(s < 2 for s in norm_shape):
        raise ValueError(f"Every table axis must be >= 2, got {norm_shape}")

    basis = _helmert_orthonormal(norm_shape[0])
    for s in norm_shape[1:]:
        basis = np.kron(basis, _helmert_orthonormal(s))
    basis = np.ascontiguousarray(basis, dtype=np.float64)
    basis.setflags(write=False)
    return basis


@functools.lru_cache(maxsize=32)
def contrast_basis(order: int) -> np.ndarray:
    """Cached orthonormal zero-sum contrast basis ``B = C^{\\otimes r}`` of shape ``(4**r, 3**r)``."""
    r = int(order)
    if r < 2:
        raise ValueError(f"Order must be >= 2, got {order}")
    return contrast_basis_shape((ALPHABET_SIZE,) * r)


def _default_rc_perm_for_shape(table_shape: tuple[int, ...]) -> np.ndarray | None:
    """Build standard reverse-complement involution for (4,)*r or (4,)*r + (K,) tables."""
    if all(s == ALPHABET_SIZE for s in table_shape):
        return build_rc_word_perm(len(table_shape)).astype(np.intp)
    if len(table_shape) >= 3 and all(s == ALPHABET_SIZE for s in table_shape[:-1]):
        r = len(table_shape) - 1
        k_levels = table_shape[-1]
        rc_w = build_rc_word_perm(r).astype(np.intp)
        return (rc_w[:, None] * k_levels + np.arange(k_levels, dtype=np.intp)[None, :]).ravel()
    return None


def _resolve_rc_perm_for_shape(
    table_shape: tuple[int, ...],
    rc_word_perm: np.ndarray | None,
) -> np.ndarray:
    """Validate and expand reverse-complement involution to match flattened ``table_shape``."""
    n_cells = int(math.prod(table_shape))
    if rc_word_perm is None:
        default_rc = _default_rc_perm_for_shape(table_shape)
        if default_rc is None:
            raise ValueError(
                f"rc_word_perm must be provided for non-4^r table shape {table_shape}"
            )
        return default_rc

    rc_arr = np.asarray(rc_word_perm, dtype=np.intp).ravel()
    if rc_arr.size == n_cells:
        rc_full = rc_arr
    elif len(table_shape) >= 3 and rc_arr.size * table_shape[-1] == n_cells:
        k_levels = table_shape[-1]
        rc_full = (rc_arr[:, None] * k_levels + np.arange(k_levels, dtype=np.intp)[None, :]).ravel()
    else:
        raise ValueError(
            f"rc_word_perm length {rc_arr.size} is incompatible with table shape {table_shape}"
        )

    if np.any(rc_full < 0) or np.any(rc_full >= n_cells):
        raise ValueError("rc_word_perm contains out-of-range indices")
    if not np.array_equal(rc_full[rc_full], np.arange(n_cells, dtype=np.intp)):
        raise ValueError("rc_word_perm must be an involution (rc[rc[x]] == x)")
    return rc_full


def _compute_tau_symmetric_basis(basis: np.ndarray, rc_full: np.ndarray) -> np.ndarray:
    """Compute orthonormal basis for V_+ = {v in col(basis) : P_tau v = +v}."""
    # M = B^T P_tau B is symmetric orthogonal with eigenvalues in {-1, +1}.
    m_tau = basis.T @ basis[rc_full, :]
    m_tau = 0.5 * (m_tau + m_tau.T)
    evals, evecs = la.eigh(m_tau)
    q_plus = evecs[:, evals > 0.0]
    b_sym = np.ascontiguousarray(basis @ q_plus, dtype=np.float64)
    return b_sym


@functools.lru_cache(maxsize=64)
def _cached_default_symmetric_basis(table_shape: tuple[int, ...]) -> np.ndarray:
    """Cached tau-symmetric basis for standard (4,)*r or (4,)*r + (K,) tables."""
    basis = contrast_basis_shape(table_shape)
    rc_full = _default_rc_perm_for_shape(table_shape)
    if rc_full is None:
        raise ValueError(f"No default reverse-complement permutation for shape {table_shape}")
    b_sym = _compute_tau_symmetric_basis(basis, rc_full)
    b_sym.setflags(write=False)
    return b_sym


# ---------------------------------------------------------------------------
# Dual null-space Fisher operator
# ---------------------------------------------------------------------------
def _chol_lower_psd_safe(gram: np.ndarray) -> np.ndarray:
    """Compute clean lower-triangular Cholesky factor L of symmetric positive-definite F."""
    try:
        c, _ = la.cho_factor(gram, lower=True, check_finite=False)
        return np.tril(c)
    except la.LinAlgError:
        # Extreme dynamic range fallback: symmetrise and add minimal relative diagonal jitter.
        sym = np.tril(gram) + np.tril(gram, -1).T
        diag_scale = float(np.max(np.diag(sym))) if sym.size > 0 else 1.0
        diag_scale = max(diag_scale, 1.0)
        for eps in (1e-12, 1e-10, 1e-8, 1e-6):
            try:
                jittered = sym.copy()
                jittered.flat[:: jittered.shape[0] + 1] += eps * diag_scale
                c, _ = la.cho_factor(jittered, lower=True, check_finite=False)
                return np.tril(c)
            except la.LinAlgError:
                continue
        raise


def build_null_space_fisher(
    expected: np.ndarray,
    active_mask: np.ndarray | None = None,
    *,
    is_palindromic_both_strand: bool = False,
    rc_word_perm: np.ndarray | None = None,
    zero_tol: float = 0.0,
) -> NullSpaceFisher:
    """Build exact dual null-space Fisher operator on active support ``S_+``.

    Under zero or blanked cells ``S_0 = ~active_mask | (m <= zero_tol)``, computes
    an orthonormal basis ``N_0`` for ``ker(B[S_0, :])`` via SVD and sets
    ``eff_basis = B[S_+, :] @ N_0`` (never naive row slicing ``B[S_+, :]``).

    When ``is_palindromic_both_strand=True``, restricts ``B`` to the
    ``tau``-symmetric subspace ``V_+`` (giving exact ``effective_df = dim(ker(B_0) \\cap V_+)``,
    matching ``d_+(r) = 6, 12, 45, 117`` on full support for ``r = 2..5``) and sets
    ``diag_var[a] = 2 * (Sigma_nom^+)_{a,a} = Sigma_nom[a,a] + Sigma_nom[a, rc(a)]``.
    """
    exp_arr = np.asarray(expected, dtype=np.float64)
    if exp_arr.ndim < 2 or any(s < 2 for s in exp_arr.shape):
        raise ValueError(f"expected must have ndim >= 2 with axes >= 2, got shape {exp_arr.shape}")
    if not np.all(np.isfinite(exp_arr)) or np.any(exp_arr < 0.0):
        raise ValueError("expected must be finite and non-negative")
    if zero_tol < 0.0 or not math.isfinite(zero_tol):
        raise ValueError(f"zero_tol must be finite and >= 0, got {zero_tol}")

    table_shape = tuple(int(s) for s in exp_arr.shape)
    n_cells = int(exp_arr.size)
    m_flat = exp_arr.ravel()

    if active_mask is None:
        act = np.ones(n_cells, dtype=bool)
    else:
        act_arr = np.asarray(active_mask, dtype=bool)
        if act_arr.shape != table_shape and act_arr.shape != (n_cells,):
            raise ValueError(
                f"active_mask shape {act_arr.shape} incompatible with expected shape {table_shape}"
            )
        act = act_arr.ravel()

    effective_active = np.ascontiguousarray(act & (m_flat > zero_tol), dtype=bool)
    zero_set = ~effective_active
    n_pos = int(np.count_nonzero(effective_active))

    if n_pos == 0:
        return NullSpaceFisher(
            active_mask=effective_active,
            eff_basis=np.empty((0, 0), dtype=np.float64),
            chol_inv_fisher=np.empty((0, 0), dtype=np.float64),
            diag_var=np.zeros(n_cells, dtype=np.float64),
            effective_df=0,
            is_palindromic_both_strand=bool(is_palindromic_both_strand),
        )

    if is_palindromic_both_strand:
        rc_full = _resolve_rc_perm_for_shape(table_shape, rc_word_perm)
        default_rc = _default_rc_perm_for_shape(table_shape)
        if default_rc is not None and np.array_equal(rc_full, default_rc):
            b_base = _cached_default_symmetric_basis(table_shape)
        else:
            b_base = _compute_tau_symmetric_basis(contrast_basis_shape(table_shape), rc_full)
    else:
        b_base = contrast_basis_shape(table_shape)

    if not np.any(zero_set):
        eff_basis = np.array(b_base, dtype=np.float64, copy=True)
    else:
        b_zero = b_base[zero_set, :]
        _, s_vals, vt = la.svd(b_zero, full_matrices=True, check_finite=False)
        s_max = float(s_vals[0]) if s_vals.size > 0 else 0.0
        rank_tol = _SVD_RANK_TOL * max(1.0, s_max)
        rank = int(np.sum(s_vals > rank_tol))
        n_0 = vt[rank:, :].T
        if n_0.shape[1] == 0:
            eff_basis = np.empty((n_pos, 0), dtype=np.float64)
        else:
            eff_basis = np.ascontiguousarray(b_base[effective_active, :] @ n_0, dtype=np.float64)

    effective_df = int(eff_basis.shape[1])
    if effective_df == 0:
        return NullSpaceFisher(
            active_mask=effective_active,
            eff_basis=np.empty((n_pos, 0), dtype=np.float64),
            chol_inv_fisher=np.empty((0, 0), dtype=np.float64),
            diag_var=np.zeros(n_cells, dtype=np.float64),
            effective_df=0,
            is_palindromic_both_strand=bool(is_palindromic_both_strand),
        )

    m_pos = m_flat[effective_active]
    inv_sqrt_m = 1.0 / np.sqrt(m_pos)
    weighted_basis = np.ascontiguousarray(eff_basis * inv_sqrt_m[:, None], dtype=np.float64)

    # BLAS dsyrk computes the lower triangle of weighted_basis^T @ weighted_basis.
    # Passing C-contiguous weighted_basis.T (Fortran-contiguous shape (d, |S_+|))
    # avoids copying the matrix.
    fisher_mat = la.blas.dsyrk(1.0, weighted_basis.T, trans=0, lower=1)
    chol_l = _chol_lower_psd_safe(fisher_mat)

    # Solve L Z = B_+^T so diag(Sigma_+) = col-wise squared Euclidean norm of Z.
    z_mat = la.solve_triangular(chol_l, eff_basis.T, lower=True, check_finite=False)
    var_pos = np.einsum("ij,ij->j", z_mat, z_mat)
    if is_palindromic_both_strand:
        var_pos = 2.0 * var_pos

    diag_var = np.zeros(n_cells, dtype=np.float64)
    diag_var[effective_active] = var_pos

    return NullSpaceFisher(
        active_mask=effective_active,
        eff_basis=eff_basis,
        chol_inv_fisher=chol_l,
        diag_var=diag_var,
        effective_df=effective_df,
        is_palindromic_both_strand=bool(is_palindromic_both_strand),
    )


# ---------------------------------------------------------------------------
# Internal G^2 / deviance and IPF dispatch helpers
# ---------------------------------------------------------------------------
def _resolve_ipf_fn(ipf_fn: Callable[..., IPFResult] | None) -> Callable[..., IPFResult]:
    """Return injectable IPF solver or lazily import ``damask.ipf.ipf``."""
    if ipf_fn is not None:
        return ipf_fn
    from damask.ipf import ipf as default_ipf

    return default_ipf


def _g2_masked(
    obs: np.ndarray,
    exp: np.ndarray,
    active_mask: np.ndarray | None = None,
) -> float:
    """Poisson deviance G^2 summed over active cells (0 log(0/m) = 0; +inf if obs>0 & exp<=0)."""
    obs_arr = np.asarray(obs, dtype=np.float64)
    exp_arr = np.asarray(exp, dtype=np.float64)
    if active_mask is None:
        act = np.ones(obs_arr.shape, dtype=bool)
    else:
        act = np.asarray(active_mask, dtype=bool).reshape(obs_arr.shape)

    if not np.any(act):
        return 0.0

    o = obs_arr[act]
    e = exp_arr[act]
    pos = o > 0.0
    if np.any(e[pos] <= 0.0):
        return float(np.inf)

    safe_e = np.where(pos, e, 1.0)
    safe_o = np.where(pos, o, 1.0)
    # Cell-wise non-negative form: 2 * [o * log(o/e) - (o - e)] >= 0
    terms = np.where(pos, o * np.log(safe_o / safe_e), 0.0) - (o - e)
    val = float(2.0 * np.sum(terms))
    return max(0.0, val)


def _cell_deviance(obs: np.ndarray, exp: np.ndarray, active: np.ndarray) -> np.ndarray:
    """Element-wise single-cell Poisson deviance d(x) = 2[n log(n/m) - (n - m)]."""
    out = np.zeros_like(obs, dtype=np.float64)
    pos_act = active & (obs > 0.0)
    zero_act = active & (obs <= 0.0)

    # obs == 0 on active cell: d(x) = 2 * m
    out[zero_act] = np.maximum(0.0, 2.0 * exp[zero_act])

    # obs > 0 on active cell
    bad = pos_act & (exp <= 0.0)
    out[bad] = np.inf
    good = pos_act & (exp > 0.0)
    if np.any(good):
        o = obs[good]
        e = exp[good]
        out[good] = np.maximum(0.0, 2.0 * (o * np.log(o / e) - (o - e)))
    return out


def _chi2_1df_sf(stat: float) -> float:
    """Accurate survival function P(chi^2_1 >= stat) using erfc for extreme tails."""
    if not math.isfinite(stat):
        return 0.0 if stat == math.inf else float(np.nan)
    if stat <= 0.0:
        return 1.0
    return float(special.erfc(math.sqrt(0.5 * stat)))


def _norm_two_sided_p(z: np.ndarray) -> np.ndarray:
    """Accurate two-sided normal p-value 2 * Phi(-|z|) = erfc(|z| / sqrt(2))."""
    return np.asarray(special.erfc(np.abs(z) / math.sqrt(2.0)), dtype=np.float64)


def _has_zero_submargin_after_blanking(
    obs: np.ndarray,
    m1_mask: np.ndarray,
    word_code: int,
    order: int,
) -> bool:
    """Return True iff blanking O(a) leaves any (r-1)-margin slice through ``a`` with sum 0."""
    coords = word_code_to_tuple(word_code, order)
    active_obs = np.where(m1_mask, obs, 0.0)
    for axis in range(order):
        idx = list(coords)
        idx[axis] = slice(None)
        if float(np.sum(active_obs[tuple(idx)])) <= 0.0:
            return True
    return False


# ---------------------------------------------------------------------------
# Descriptive Kirkwood log-ratio
# ---------------------------------------------------------------------------
def kirkwood_log_ratio_all(counts: np.ndarray, pseudocount: float = 0.5) -> np.ndarray:
    """Descriptive Mobius alternating sum of log marginal frequencies (NOT the MLE).

    For an ``r``-way table with smoothed joint probabilities ``p(x)``, computes
        ``sum_{A subseteq S} (-1)^(r - |A|) log p_A(x_A)``
    matching Karlin's relative abundance at ``r = 2`` and Kirkwood's
    superposition log-ratio at ``r >= 3``.
    """
    arr = np.asarray(counts, dtype=np.float64)
    if arr.ndim < 2:
        raise ValueError(f"counts must have ndim >= 2, got shape {arr.shape}")
    if np.any(arr < 0.0) or not np.all(np.isfinite(arr)):
        raise ValueError("counts must be finite and non-negative")
    if pseudocount < 0.0 or not math.isfinite(pseudocount):
        raise ValueError(f"pseudocount must be finite and >= 0, got {pseudocount}")

    smoothed = arr + float(pseudocount)
    total = float(np.sum(smoothed))
    if total <= 0.0:
        return np.zeros_like(arr, dtype=np.float64)

    prob = smoothed / total
    r = arr.ndim
    out = np.zeros_like(prob, dtype=np.float64)

    # A = empty has p_empty = 1 => log(1) = 0; sum over all non-empty subsets A <= {0..r-1}.
    with np.errstate(divide="ignore", invalid="ignore"):
        for size in range(1, r + 1):
            sign = 1.0 if ((r - size) % 2 == 0) else -1.0
            for subset in itertools.combinations(range(r), size):
                sum_axes = tuple(ax for ax in range(r) if ax not in subset)
                marg = prob if len(sum_axes) == 0 else prob.sum(axis=sum_axes, keepdims=True)
                out = out + sign * np.log(marg)
    return out


# ---------------------------------------------------------------------------
# T1: Mask-level likelihood-ratio goodness-of-fit test
# ---------------------------------------------------------------------------
def test_mask_t1(
    table: MaskCountTable,
    ipf_res: IPFResult,
    *,
    fisher: NullSpaceFisher | None = None,
) -> MaskTestResult:
    """Mask-level T1 likelihood-ratio test of top-order interaction beyond prior ``q``.

    On palindromic double-strand tables (``mask.is_palindromic and strand_mode == 'both'``),
    halves ``G^2`` and tests against ``chi^2`` with ``df = dim(ker(B_0) \\cap V_+)``
    (``d_+(r)`` on full support).
    """
    obs = np.asarray(table.counts, dtype=np.float64)
    exp = np.asarray(ipf_res.expected, dtype=np.float64)
    if obs.shape != exp.shape:
        raise ValueError(
            f"table.counts shape {obs.shape} does not match ipf_res.expected shape {exp.shape}"
        )

    is_pal_both = bool(table.mask.is_palindromic and table.strand_mode == "both")

    if fisher is not None:
        if fisher.is_palindromic_both_strand != is_pal_both:
            raise ValueError(
                "fisher.is_palindromic_both_strand does not match "
                "(table.mask.is_palindromic and table.strand_mode == 'both')"
            )
        if fisher.active_mask.size != obs.size:
            raise ValueError(
                f"fisher.active_mask size {fisher.active_mask.size} does not match table size {obs.size}"
            )
        g2_raw = _g2_masked(obs, exp, fisher.active_mask.reshape(obs.shape))
        df = int(fisher.effective_df)
    else:
        g2_raw = _g2_masked(obs, exp, None)
        if ipf_res.has_boundary_zeros or np.any(exp <= 0.0):
            total = float(np.sum(obs))
            zero_tol = 1e-11 * total / obs.size if (ipf_res.has_boundary_zeros and total > 0.0) else 0.0
            auto_fisher = build_null_space_fisher(
                exp,
                active_mask=None,
                is_palindromic_both_strand=is_pal_both,
                zero_tol=zero_tol,
            )
            df = int(auto_fisher.effective_df)
        elif is_pal_both:
            base_df = palindromic_sym_df(table.mask.order)
            if table.label_levels is not None:
                df = base_df * (len(table.label_levels) - 1)
            else:
                df = base_df
        else:
            df = int(math.prod(s - 1 for s in obs.shape))

    g2_adj = 0.5 * g2_raw if is_pal_both else g2_raw

    if df <= 0:
        p_val = 0.0 if math.isinf(g2_adj) else 1.0
    elif not math.isfinite(g2_adj):
        p_val = 0.0 if g2_adj == math.inf else float(np.nan)
    else:
        p_val = float(sp_stats.chi2.sf(max(0.0, g2_adj), df))

    return MaskTestResult(
        mask=table.mask,
        g2=float(g2_adj),
        df=int(df),
        p_value=p_val,
        rs_scale=None,
        df_eff=None,
        ipf=ipf_res,
    )


test_mask_t1.__test__ = False  # type: ignore[attr-defined]


# ---------------------------------------------------------------------------
# T2b: Per-word exact Haberman score & T2c deviance screen
# ---------------------------------------------------------------------------
def score_words_t2b(
    table: MaskCountTable,
    ipf_res: IPFResult,
    fisher: NullSpaceFisher,
    *,
    mask_idx: int = 0,
    rc_word_perm: np.ndarray | None = None,
    canonical_orbits_only: bool = True,
) -> WordScanTable:
    """Compute exact T2b Haberman adjusted residuals and T2c deviance bounds from one M_0 fit.

    On palindromic double-strand tables, returns one row per canonical reverse-complement
    orbit ``code <= rc(code)`` by default (matching ``CanonicalMaskMap.canonical_word_indices``),
    uses ``fisher.diag_var`` (already equal to ``Sigma_{a,a} + Sigma_{a,rc(a)}``), and halves
    the summed orbit deviance ``d_both(a) = 0.5 * sum_{x in O(a)} d(x)``.
    """
    if table.label_levels is not None:
        raise ValueError("score_words_t2b expects a background MaskCountTable (label_levels=None)")

    r = table.mask.order
    n_cells = ALPHABET_SIZE ** r
    obs = np.asarray(table.counts, dtype=np.float64)
    exp = np.asarray(ipf_res.expected, dtype=np.float64)
    if obs.shape != exp.shape:
        raise ValueError(f"table.counts shape {obs.shape} != ipf_res.expected shape {exp.shape}")

    is_pal_both = bool(table.mask.is_palindromic and table.strand_mode == "both")
    if fisher.is_palindromic_both_strand != is_pal_both:
        raise ValueError(
            "fisher.is_palindromic_both_strand does not match "
            "(table.mask.is_palindromic and table.strand_mode == 'both')"
        )
    if fisher.active_mask.size != n_cells:
        raise ValueError(f"fisher.active_mask size {fisher.active_mask.size} != {n_cells}")

    rc_perm = (
        build_rc_word_perm(r).astype(np.intp)
        if rc_word_perm is None
        else np.asarray(rc_word_perm, dtype=np.intp).ravel()
    )
    if rc_perm.size != n_cells:
        raise ValueError(f"rc_word_perm length {rc_perm.size} != {n_cells}")

    codes_all = np.arange(n_cells, dtype=np.intp)
    is_self_conj_all = rc_perm == codes_all

    if is_pal_both and canonical_orbits_only:
        sel = np.flatnonzero(codes_all <= rc_perm)
    else:
        sel = codes_all

    obs_flat = obs.ravel()
    exp_flat = exp.ravel()
    active_all = fisher.active_mask
    diag_var_all = fisher.diag_var

    # Effective variance ratio diag_var[a] / exp[a] (exact 1 - h_a on standard tables).
    lev_all = np.zeros(n_cells, dtype=np.float64)
    pos_exp = active_all & (exp_flat > 0.0)
    lev_all[pos_exp] = diag_var_all[pos_exp] / exp_flat[pos_exp]

    identifiable = pos_exp & (diag_var_all > 0.0) & (lev_all > _LEVERAGE_GUARD)

    # T2b Haberman score z_a
    z_all = np.zeros(n_cells, dtype=np.float64)
    z_all[identifiable] = (obs_flat[identifiable] - exp_flat[identifiable]) / np.sqrt(
        diag_var_all[identifiable]
    )
    p_all = np.ones(n_cells, dtype=np.float64)
    p_all[identifiable] = _norm_two_sided_p(z_all[identifiable])

    # 1-step Fisher-scoring effect size & M_0 standard error so delta_hat / se_delta == z_a.
    # For self-conjugate palindromic words, score = 0.5*(n-m) and I = 0.25*diag_var => scale = 2.
    score_scale = np.where(is_pal_both & is_self_conj_all, 2.0, 1.0)
    delta_all = np.zeros(n_cells, dtype=np.float64)
    se_all = np.full(n_cells, np.nan, dtype=np.float64)
    delta_all[identifiable] = (
        score_scale[identifiable] * (obs_flat[identifiable] - exp_flat[identifiable])
        / diag_var_all[identifiable]
    )
    se_all[identifiable] = score_scale[identifiable] / np.sqrt(diag_var_all[identifiable])
    delta_boundary_all = (~identifiable) | (obs_flat <= 0.0)

    # T2c deviance screen (halved orbit sum on palindromic double-strand tables).
    d_cell = _cell_deviance(obs_flat, exp_flat, active_all)
    if is_pal_both:
        d_bound_all = np.where(
            is_self_conj_all,
            0.5 * d_cell,
            0.5 * (d_cell + d_cell[rc_perm]),
        )
    else:
        d_bound_all = d_cell

    kirkwood_all = kirkwood_log_ratio_all(obs, pseudocount=0.5).ravel()

    n_rows = int(sel.size)
    word_dtype = np.uint16 if r <= 8 else np.uint32

    return WordScanTable(
        mask_idx=np.full(n_rows, int(mask_idx), dtype=np.int32),
        order=np.full(n_rows, r, dtype=np.uint8),
        word_code=sel.astype(word_dtype),
        obs=obs_flat[sel].copy(),
        exp=exp_flat[sel].copy(),
        delta_hat=delta_all[sel].copy(),
        delta_is_boundary=delta_boundary_all[sel].copy(),
        se_delta=se_all[sel].copy(),
        kirkwood_log_ratio=kirkwood_all[sel].copy(),
        z_score=z_all[sel].copy(),
        g2_1=np.full(n_rows, np.nan, dtype=np.float64),
        deviance_bound=d_bound_all[sel].copy(),
        leverage_1_minus_h=lev_all[sel].copy(),
        p_value=p_all[sel].copy(),
        p_min_tarone=np.full(n_rows, np.nan, dtype=np.float64),
        peel_step=np.zeros(n_rows, dtype=np.int16),
        is_self_conjugate=is_self_conj_all[sel].copy(),
        test_kind=np.full(n_rows, "T2b", dtype=object),
    )


# ---------------------------------------------------------------------------
# T2a: Exact warm-started orbit-blanked likelihood-ratio test
# ---------------------------------------------------------------------------
def test_word_t2a(
    table: MaskCountTable,
    word_code: int,
    m0_res: IPFResult,
    *,
    prior: np.ndarray | None = None,
    blank_mask: np.ndarray | None = None,
    rc_word_perm: np.ndarray | None = None,
    tol: float = 1e-10,
    max_iter: int = 2000,
    ipf_fn: Callable[..., IPFResult] | None = None,
) -> tuple[float, float, float, bool, IPFResult]:
    """Exact 1-df cell/orbit-indicator likelihood-ratio test T2a.

    Blanks cell ``a`` (or full conjugate orbit ``O(a) = {a, rc(a)}`` on palindromic
    double-strand tables), warm-starts ``M_1`` IPF at ``m0_res.expected``, computes
    ``signed_g2_1``, exact ``delta_hat = log(n_a / m1_extrap_a)`` from
    ``m1_res.extrapolated_expected``, and exact ``se_delta`` from the ``M_1``
    Fisher information (falling back to Haldane-Anscombe ``+0.5`` regularisation
    with ``delta_is_boundary=True`` when ``n_a == 0``, ``m1_extrap_a <= 0``, or
    a sub-margin empties).

    Returns ``(signed_g2_1, delta_hat, se_delta, delta_is_boundary, m1_res)``.
    """
    if table.label_levels is not None:
        raise ValueError("test_word_t2a expects a background MaskCountTable (label_levels=None)")

    solver = _resolve_ipf_fn(ipf_fn)
    r = table.mask.order
    n_cells = ALPHABET_SIZE ** r
    code = int(word_code)
    if not (0 <= code < n_cells):
        raise ValueError(f"word_code {word_code} out of range [0, {n_cells})")

    obs = np.asarray(table.counts, dtype=np.float64)
    obs_flat = obs.ravel()
    m0_exp = np.asarray(m0_res.expected, dtype=np.float64)
    if m0_exp.shape != obs.shape:
        raise ValueError(f"m0_res.expected shape {m0_exp.shape} != table.counts shape {obs.shape}")
    m0_flat = m0_exp.ravel()

    is_pal_both = bool(table.mask.is_palindromic and table.strand_mode == "both")
    rc_perm: np.ndarray | None = None
    if is_pal_both:
        rc_perm = (
            build_rc_word_perm(r).astype(np.intp)
            if rc_word_perm is None
            else np.asarray(rc_word_perm, dtype=np.intp).ravel()
        )
        if rc_perm.size != n_cells:
            raise ValueError(f"rc_word_perm length {rc_perm.size} != {n_cells}")
        rc_a = int(rc_perm[code])
        orbit: tuple[int, ...] = (code,) if rc_a == code else (code, rc_a)
    else:
        orbit = (code,)

    if blank_mask is None:
        base_mask = np.ones(obs.shape, dtype=bool)
    else:
        base_mask = np.asarray(blank_mask, dtype=bool).reshape(obs.shape).copy()
    base_mask_flat = base_mask.ravel()

    # Inactive or already blanked cell: unidentifiable.
    if any((not base_mask_flat[x]) or (m0_flat[x] <= 0.0) for x in orbit):
        return 0.0, 0.0, float(np.nan), True, m0_res

    m1_mask = base_mask.copy()
    m1_mask_flat = m1_mask.ravel()
    for x in orbit:
        m1_mask_flat[x] = False

    # Warm-start M_1 IPF at m0_res.expected (same exponential-family fibre u_S(m0) = u_S(q)).
    m1_res = solver(
        obs,
        prior=prior,
        mask=m1_mask,
        init=m0_exp,
        tol=tol,
        max_iter=max_iter,
    )

    # Exact LR statistic G^2_1 = G^2(M_0) - G^2(M_1) (halved on palindromic double-strand).
    g2_m0 = _g2_masked(obs, m0_exp, base_mask)
    g2_m1 = _g2_masked(obs, m1_res.expected, m1_mask)
    if math.isinf(g2_m0) and math.isfinite(g2_m1):
        raw_diff = float(np.inf)
    else:
        raw_diff = max(0.0, g2_m0 - g2_m1)

    g2_1_mag = 0.5 * raw_diff if is_pal_both else raw_diff
    diff_a = float(obs_flat[code] - m0_flat[code])
    if g2_1_mag == 0.0:
        signed_g2_1 = 0.0
    else:
        signed_g2_1 = g2_1_mag if diff_a >= 0.0 else -g2_1_mag

    # Exact delta_hat from m1_res.extrapolated_expected (NEVER m1_res.expected).
    n_a = float(obs_flat[code])
    m1_extrap_flat = np.asarray(m1_res.extrapolated_expected, dtype=np.float64).ravel()
    m1_extrap_a = float(m1_extrap_flat[code])

    zero_submargin = _has_zero_submargin_after_blanking(obs, m1_mask, code, r)
    if zero_submargin:
        m1_extrap_a = 0.0

    delta_is_boundary = (
        (n_a <= 0.0)
        or zero_submargin
        or (not math.isfinite(m1_extrap_a))
        or (m1_extrap_a <= _EXTRAP_ZERO_TOL)
    )

    # Build M_1 MLE table (expected on remaining active cells, n_x on orbit O(a)) for exact se_delta.
    m_full = np.asarray(m1_res.expected, dtype=np.float64).copy()
    m_full_flat = m_full.ravel()
    for x in orbit:
        if delta_is_boundary:
            m_full_flat[x] = max(float(obs_flat[x]), 0.0) + 0.5
        else:
            m_full_flat[x] = float(obs_flat[x])

    fisher_m1 = build_null_space_fisher(
        m_full,
        active_mask=base_mask,
        is_palindromic_both_strand=is_pal_both,
        rc_word_perm=rc_perm,
        zero_tol=0.0,
    )
    var_m1_a = float(fisher_m1.diag_var[code])
    m_full_a = float(m_full_flat[code])
    one_minus_h_m1 = (var_m1_a / m_full_a) if m_full_a > 0.0 else 0.0

    if one_minus_h_m1 <= _LEVERAGE_GUARD or var_m1_a <= 0.0:
        delta_is_boundary = True

    is_self_conj_pal = is_pal_both and (len(orbit) == 1)
    se_scale = 2.0 if is_self_conj_pal else 1.0

    if not delta_is_boundary:
        delta_hat = float(math.log(n_a / m1_extrap_a))
        se_delta = float(se_scale / math.sqrt(var_m1_a))
    else:
        # Haldane-Anscombe (+0.5) regularised fallback so min_effect_delta0 never gets NaN.
        if math.isfinite(m1_extrap_a) and m1_extrap_a >= 0.0:
            delta_hat = float(math.log((max(n_a, 0.0) + 0.5) / (m1_extrap_a + 0.5)))
        else:
            delta_hat = 0.0

        if var_m1_a > 0.0 and one_minus_h_m1 > _LEVERAGE_GUARD:
            se_delta = float(se_scale / math.sqrt(var_m1_a))
        else:
            var_factor = 2.0 if is_self_conj_pal else 1.0
            safe_extrap = max(m1_extrap_a, 0.0) if math.isfinite(m1_extrap_a) else 0.0
            se_delta = float(
                math.sqrt(var_factor * (1.0 / (max(n_a, 0.0) + 0.5) + 1.0 / (safe_extrap + 0.5)))
            )

    return float(signed_g2_1), delta_hat, se_delta, bool(delta_is_boundary), m1_res


test_word_t2a.__test__ = False  # type: ignore[attr-defined]


# ---------------------------------------------------------------------------
# Full mask scan with sequential orbit peeling
# ---------------------------------------------------------------------------
def scan_mask_with_peeling(
    table: MaskCountTable,
    *,
    prior: np.ndarray | None = None,
    mask_idx: int = 0,
    t2a_screen_z: float = 2.5,
    peel_alpha: float = 1e-3,
    max_peel: int = 16,
    tol: float = 1e-10,
    max_iter: int = 2000,
    ipf_fn: Callable[..., IPFResult] | None = None,
) -> tuple[MaskTestResult, WordScanTable, NullSpaceFisher]:
    """Run T1, T2b screening, T2a exact LR, and sequential orbit peeling on one mask.

    1. Fits initial ``M_0`` IPF, builds ``NullSpaceFisher``, and computes ``T1``.
    2. Iteratively peels up to ``max_peel`` active identifiable words
       (``1 - h_a > 1e-10``) whose exact ``T2a`` p-value is ``< peel_alpha``,
       recording each peeled word's ``peel_step`` and pre-blank test statistics,
       blanking its full conjugate orbit ``O(a) = {a, rc(a)}`` on palindromic
       double-strand tables, and refitting ``M_0`` (reusing ``m1_res``).
    3. Scores all remaining unpeeled words on the final refitted ``M_0`` with
       ``T2b`` and upgrades words with ``|z_a| >= t2a_screen_z`` (all active
       identifiable words when ``t2a_screen_z == 0.0``) to exact ``T2a``.

    Returns ``(mask_test_result, word_scan_table, initial_fisher)``.
    """
    if table.label_levels is not None:
        raise ValueError(
            "scan_mask_with_peeling expects a background MaskCountTable (label_levels=None)"
        )
    if t2a_screen_z < 0.0 or not math.isfinite(t2a_screen_z):
        raise ValueError(f"t2a_screen_z must be finite and >= 0, got {t2a_screen_z}")
    if not (0.0 < peel_alpha < 1.0):
        raise ValueError(f"peel_alpha must lie in (0, 1), got {peel_alpha}")
    if max_peel < 0:
        raise ValueError(f"max_peel must be >= 0, got {max_peel}")

    solver = _resolve_ipf_fn(ipf_fn)
    r = table.mask.order
    n_cells = ALPHABET_SIZE ** r
    obs = np.asarray(table.counts, dtype=np.float64)
    total_count = float(np.sum(obs))
    is_pal_both = bool(table.mask.is_palindromic and table.strand_mode == "both")
    rc_perm = build_rc_word_perm(r).astype(np.intp)

    # Initial unblanked M_0 fit, Fisher operator, and T1 result.
    m0_initial = solver(obs, prior=prior, mask=None, tol=tol, max_iter=max_iter)
    zero_tol_0 = (
        1e-11 * total_count / n_cells
        if (m0_initial.has_boundary_zeros and total_count > 0.0)
        else 0.0
    )
    fisher_initial = build_null_space_fisher(
        m0_initial.expected,
        active_mask=None,
        is_palindromic_both_strand=is_pal_both,
        rc_word_perm=rc_perm,
        zero_tol=zero_tol_0,
    )
    mask_res = test_mask_t1(table, m0_initial, fisher=fisher_initial)

    codes_all = np.arange(n_cells, dtype=np.intp)
    sel = np.flatnonzero(codes_all <= rc_perm) if is_pal_both else codes_all
    kirkwood_sel = kirkwood_log_ratio_all(obs, pseudocount=0.5).ravel()[sel]

    blank_mask = np.ones(obs.shape, dtype=bool)
    cur_m0 = m0_initial
    cur_fisher = fisher_initial

    peeled_records: dict[int, dict[str, Any]] = {}
    # Cache T2a results evaluated on the final (cur_m0, blank_mask) state so we
    # never run duplicate IPF fits when peeling terminates.
    final_t2a_cache: dict[int, tuple[float, float, float, bool, IPFResult]] = {}

    chi2_peel_crit = float(sp_stats.chi2.isf(peel_alpha, 1))
    # Peeling candidate pre-screen: catches both high-|z| spikes and zero-count
    # depletion spikes (where |z| can be slightly below chi2 critical sqrt).
    z_peel_gate = min(float(t2a_screen_z), 2.0)
    dev_peel_gate = 0.2 * chi2_peel_crit

    for step in range(1, max_peel + 1):
        if cur_fisher.effective_df <= 0:
            break

        cur_scan = score_words_t2b(
            table,
            cur_m0,
            cur_fisher,
            mask_idx=mask_idx,
            rc_word_perm=rc_perm,
        )
        identifiable_rows = cur_fisher.active_mask[sel] & (
            cur_scan.leverage_1_minus_h > _LEVERAGE_GUARD
        )
        if not np.any(identifiable_rows):
            break

        abs_z = np.abs(cur_scan.z_score)
        cand_mask = identifiable_rows & (
            (abs_z >= z_peel_gate) | (cur_scan.deviance_bound >= dev_peel_gate)
        )
        cand_rows = np.flatnonzero(cand_mask)

        # Always check at least the single largest-|z| active identifiable word if
        # its score is non-trivial, even when t2a_screen_z is large.
        if cand_rows.size == 0:
            active_rows = np.flatnonzero(identifiable_rows)
            top_row = int(active_rows[int(np.argmax(abs_z[active_rows]))])
            if abs_z[top_row] > 0.0 or cur_scan.deviance_bound[top_row] > 0.0:
                cand_rows = np.array([top_row], dtype=np.intp)
            else:
                break

        step_cache: dict[int, tuple[float, float, float, bool, IPFResult]] = {}
        best_row: int = -1
        best_p: float = 1.0
        best_g2_abs: float = -1.0
        best_z_abs: float = -1.0

        for row in cand_rows:
            row_i = int(row)
            code = int(sel[row_i])
            res_t2a = test_word_t2a(
                table,
                code,
                cur_m0,
                prior=prior,
                blank_mask=blank_mask,
                rc_word_perm=rc_perm,
                tol=tol,
                max_iter=max_iter,
                ipf_fn=solver,
            )
            step_cache[row_i] = res_t2a
            signed_g2_1 = res_t2a[0]
            g2_abs = abs(signed_g2_1)
            p_t2a = _chi2_1df_sf(g2_abs)
            z_abs = float(abs_z[row_i])

            is_better = False
            if best_row < 0:
                is_better = True
            elif p_t2a < best_p:
                is_better = True
            elif p_t2a == best_p and g2_abs > best_g2_abs:
                is_better = True
            elif p_t2a == best_p and g2_abs == best_g2_abs and z_abs > best_z_abs:
                is_better = True

            if is_better:
                best_row = row_i
                best_p = p_t2a
                best_g2_abs = g2_abs
                best_z_abs = z_abs

        if best_row < 0 or best_p >= peel_alpha:
            final_t2a_cache = step_cache
            break

        # Peel best_row: record its pre-blank statistics from step `step`.
        signed_g2_1, delta_hat, se_delta, delta_is_boundary, best_m1_res = step_cache[best_row]
        peeled_records[best_row] = {
            "obs": float(cur_scan.obs[best_row]),
            "exp": float(cur_scan.exp[best_row]),
            "delta_hat": float(delta_hat),
            "delta_is_boundary": bool(delta_is_boundary),
            "se_delta": float(se_delta),
            "z_score": float(cur_scan.z_score[best_row]),
            "g2_1": float(signed_g2_1),
            "deviance_bound": float(cur_scan.deviance_bound[best_row]),
            "leverage_1_minus_h": float(cur_scan.leverage_1_minus_h[best_row]),
            "p_value": float(best_p),
            "peel_step": int(step),
            "test_kind": "T2a",
        }

        # Blank the full conjugate orbit O(best_code) and reuse best_m1_res as new M_0.
        best_code = int(sel[best_row])
        blank_mask_flat = blank_mask.ravel()
        blank_mask_flat[best_code] = False
        if is_pal_both:
            blank_mask_flat[int(rc_perm[best_code])] = False

        cur_m0 = best_m1_res
        active_total = float(np.sum(obs[blank_mask])) if np.any(blank_mask) else 0.0
        zero_tol_cur = (
            1e-11 * active_total / max(1, int(np.count_nonzero(blank_mask)))
            if (cur_m0.has_boundary_zeros and active_total > 0.0)
            else 0.0
        )
        cur_fisher = build_null_space_fisher(
            cur_m0.expected,
            active_mask=blank_mask,
            is_palindromic_both_strand=is_pal_both,
            rc_word_perm=rc_perm,
            zero_tol=zero_tol_cur,
        )
        final_t2a_cache = {}

    # Final scoring of all unpeeled words on the post-peel M_0 fit.
    final_scan = score_words_t2b(
        table,
        cur_m0,
        cur_fisher,
        mask_idx=mask_idx,
        rc_word_perm=rc_perm,
    )
    final_scan.kirkwood_log_ratio[:] = kirkwood_sel

    # Upgrade unpeeled active identifiable words passing |z_a| >= t2a_screen_z to exact T2a.
    if cur_fisher.effective_df > 0:
        unpeeled_identifiable = cur_fisher.active_mask[sel] & (
            final_scan.leverage_1_minus_h > _LEVERAGE_GUARD
        )
        upgrade_rows = np.flatnonzero(
            unpeeled_identifiable & (np.abs(final_scan.z_score) >= t2a_screen_z)
        )
        for row in upgrade_rows:
            row_i = int(row)
            if row_i in peeled_records:
                continue
            code = int(sel[row_i])
            if row_i in final_t2a_cache:
                signed_g2_1, delta_hat, se_delta, delta_is_boundary, _ = final_t2a_cache[row_i]
            else:
                signed_g2_1, delta_hat, se_delta, delta_is_boundary, _ = test_word_t2a(
                    table,
                    code,
                    cur_m0,
                    prior=prior,
                    blank_mask=blank_mask,
                    rc_word_perm=rc_perm,
                    tol=tol,
                    max_iter=max_iter,
                    ipf_fn=solver,
                )
            final_scan.delta_hat[row_i] = delta_hat
            final_scan.delta_is_boundary[row_i] = delta_is_boundary
            final_scan.se_delta[row_i] = se_delta
            final_scan.g2_1[row_i] = signed_g2_1
            final_scan.p_value[row_i] = _chi2_1df_sf(abs(signed_g2_1))
            final_scan.test_kind[row_i] = "T2a"

    # Overlay recorded pre-blank statistics for all peeled words.
    for row_i, rec in peeled_records.items():
        final_scan.obs[row_i] = rec["obs"]
        final_scan.exp[row_i] = rec["exp"]
        final_scan.delta_hat[row_i] = rec["delta_hat"]
        final_scan.delta_is_boundary[row_i] = rec["delta_is_boundary"]
        final_scan.se_delta[row_i] = rec["se_delta"]
        final_scan.z_score[row_i] = rec["z_score"]
        final_scan.g2_1[row_i] = rec["g2_1"]
        final_scan.deviance_bound[row_i] = rec["deviance_bound"]
        final_scan.leverage_1_minus_h[row_i] = rec["leverage_1_minus_h"]
        final_scan.p_value[row_i] = rec["p_value"]
        final_scan.peel_step[row_i] = rec["peel_step"]
        final_scan.test_kind[row_i] = rec["test_kind"]

    return mask_res, final_scan, fisher_initial
