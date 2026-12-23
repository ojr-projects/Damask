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
  standard error ``se_delta`` (single-word PCG/Cholesky solve), and
  Haldane-Anscombe boundary fallback.
- Descriptive Kirkwood log-ratio (Mobius alternating sum of log marginal
  frequencies; not the MLE for ``r >= 3``).
- Sequential orbit peeling with ``1 - h_a > 1e-10`` identifiability guard,
  batched OpenMP IPF candidate evaluation, and configurable ``T2b -> T2a``
  screening (``t2a_screen_z``).
"""

from __future__ import annotations

import dataclasses
import functools
import inspect
import itertools
import math
from typing import Any, Callable

import numpy as np
from scipy import linalg as la
from scipy import special, stats as sp_stats

from damask._utils import _g2_masked, _norm_two_sided_p
from damask.masks import build_rc_word_perm, palindromic_sym_df, word_code_to_tuple
from damask.types import (
    ALPHABET_SIZE,
    IPFResult,
    MaskCountTable,
    MaskTestResult,
    NullSpaceFisher,
    PostPeelState,
    WordScanTable,
)

_LEVERAGE_GUARD: float = 1e-3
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


def _build_effective_basis(
    table_shape: tuple[int, ...],
    effective_active: np.ndarray,
    is_palindromic_both_strand: bool,
    rc_word_perm: np.ndarray | None,
) -> np.ndarray:
    """Compute orthonormal active-support basis ``B[S_+, :] @ N_0`` with ``N_0 = ker(B[S_0, :])``."""
    n_pos = int(np.count_nonzero(effective_active))
    if n_pos == 0:
        return np.empty((0, 0), dtype=np.float64)

    if is_palindromic_both_strand:
        rc_full = _resolve_rc_perm_for_shape(table_shape, rc_word_perm)
        default_rc = _default_rc_perm_for_shape(table_shape)
        if default_rc is not None and np.array_equal(rc_full, default_rc):
            b_base = _cached_default_symmetric_basis(table_shape)
        else:
            b_base = _compute_tau_symmetric_basis(contrast_basis_shape(table_shape), rc_full)
    else:
        b_base = contrast_basis_shape(table_shape)

    zero_set = ~effective_active
    if not np.any(zero_set):
        return np.array(b_base, dtype=np.float64, copy=True)

    b_zero = b_base[zero_set, :]
    _, s_vals, vt = la.svd(b_zero, full_matrices=True, check_finite=False)
    s_max = float(s_vals[0]) if s_vals.size > 0 else 0.0
    rank_tol = _SVD_RANK_TOL * max(1.0, s_max)
    rank = int(np.sum(s_vals > rank_tol))
    n_0 = vt[rank:, :].T
    if n_0.shape[1] == 0:
        return np.empty((n_pos, 0), dtype=np.float64)
    return np.ascontiguousarray(b_base[effective_active, :] @ n_0, dtype=np.float64)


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

    eff_basis = _build_effective_basis(
        table_shape, effective_active, bool(is_palindromic_both_strand), rc_word_perm
    )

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


def _compute_m1_word_var(
    m_full: np.ndarray,
    word_code: int,
    base_mask: np.ndarray,
    is_pal_both: bool,
    rc_perm: np.ndarray | None,
    fisher_m0: NullSpaceFisher | None = None,
) -> float:
    """Compute exact single-word M_1 Fisher diagonal variance ``(Sigma_1)_{a,a}``.

    Avoids the full ``|S_+|``-RHS triangular solve of ``build_null_space_fisher``:
    - Reuses ``fisher_m0.eff_basis`` when active support matches ``fisher_m0.active_mask``.
    - For ``effective_df > 32`` with a matching ``fisher_m0``, solves ``F_1 x = b_a`` to
      ``< 1e-12`` relative residual via Cholesky-preconditioned CG (typically 1-4 iterations,
      ``O(n * d)`` vs ``O(n * d^2 + d^3)``), falling back to exact single-RHS Cholesky if needed.
    """
    m_full_flat = np.asarray(m_full, dtype=np.float64).ravel()
    active_m1 = base_mask.ravel() & (m_full_flat > 0.0)
    if not active_m1[word_code]:
        return 0.0

    same_support = (
        fisher_m0 is not None
        and fisher_m0.is_palindromic_both_strand == is_pal_both
        and fisher_m0.active_mask.shape == active_m1.shape
        and bool(np.array_equal(active_m1, fisher_m0.active_mask))
    )

    if same_support and fisher_m0 is not None:
        eff_basis = fisher_m0.eff_basis
    else:
        eff_basis = _build_effective_basis(
            tuple(int(s) for s in m_full.shape), active_m1, is_pal_both, rc_perm
        )

    effective_df = int(eff_basis.shape[1])
    if effective_df == 0:
        return 0.0

    pos_idx = int(np.count_nonzero(active_m1[:word_code]))
    b_vec = eff_basis[pos_idx]
    m_pos = m_full_flat[active_m1]

    # Exact single-RHS dsyrk + Cholesky solve (PCG removed per Audit B S5).
    inv_sqrt_m = 1.0 / np.sqrt(m_pos)
    weighted_basis = np.ascontiguousarray(eff_basis * inv_sqrt_m[:, None], dtype=np.float64)
    fisher_mat = la.blas.dsyrk(1.0, weighted_basis.T, trans=0, lower=1)
    chol_l = _chol_lower_psd_safe(fisher_mat)
    z_sol = la.solve_triangular(chol_l, b_vec, lower=True, check_finite=False)
    var_a = float(np.dot(z_sol, z_sol))
    return 2.0 * var_a if is_pal_both else var_a


# ---------------------------------------------------------------------------
# Internal G^2 / deviance and IPF dispatch helpers
# ---------------------------------------------------------------------------
def _resolve_ipf_fn(ipf_fn: Callable[..., IPFResult] | None) -> Callable[..., IPFResult]:
    """Return injectable IPF solver or lazily import ``damask.ipf.ipf``."""
    if ipf_fn is not None:
        return ipf_fn
    from damask.ipf import ipf as default_ipf

    return default_ipf


def _resolve_default_ipf_batch(
    ipf_fn: Callable[..., IPFResult] | None,
) -> Callable[..., tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] | None:
    """Return ``damask.ipf.ipf_batch`` when using the default IPF solver, else ``None``."""
    try:
        from damask import ipf as ipf_mod
    except ImportError:
        return None
    if ipf_fn is None or ipf_fn is ipf_mod.ipf:
        return getattr(ipf_mod, "ipf_batch", None)
    return None


@functools.lru_cache(maxsize=32)
def _solver_kwarg_caps(solver: Callable[..., Any]) -> tuple[bool, bool]:
    """Inspect once whether ``solver`` accepts ``compute_diagnostics`` / ``return_log_potentials``."""
    try:
        params = inspect.signature(solver).parameters
    except (TypeError, ValueError):
        return False, False
    has_varkw = any(p.kind == inspect.Parameter.VAR_KEYWORD for p in params.values())
    return (
        has_varkw or ("compute_diagnostics" in params),
        has_varkw or ("return_log_potentials" in params),
    )


def _call_ipf_solver(
    solver: Callable[..., IPFResult],
    obs: np.ndarray,
    *,
    prior: np.ndarray | None,
    mask: np.ndarray | None,
    init: np.ndarray | None,
    tol: float,
    max_iter: int,
    fast: bool = False,
) -> IPFResult:
    """Invoke ``solver`` forwarding fast-path flags only when supported."""
    kwargs: dict[str, Any] = {
        "prior": prior,
        "mask": mask,
        "tol": tol,
        "max_iter": max_iter,
    }
    if init is not None:
        kwargs["init"] = init
    if fast:
        has_diag, has_pots = _solver_kwarg_caps(solver)
        if has_diag:
            kwargs["compute_diagnostics"] = False
        if has_pots:
            kwargs["return_log_potentials"] = False
    return solver(obs, **kwargs)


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


def _finalize_t2a_stats(
    obs: np.ndarray,
    m0_exp: np.ndarray,
    g2_m0: float,
    code: int,
    orbit: tuple[int, ...],
    base_mask: np.ndarray,
    m1_mask: np.ndarray,
    m1_res: IPFResult,
    is_pal_both: bool,
    rc_perm: np.ndarray | None,
    *,
    compute_se: bool,
    fisher_m0: NullSpaceFisher | None,
) -> tuple[float, float, float, bool, IPFResult]:
    """Compute (signed_g2_1, delta_hat, se_delta, delta_is_boundary, m1_res) from fitted M_1."""
    r = obs.ndim
    obs_flat = obs.ravel()
    m0_flat = m0_exp.ravel()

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

    if not compute_se:
        if not delta_is_boundary:
            delta_hat = float(math.log(n_a / m1_extrap_a))
        elif math.isfinite(m1_extrap_a) and m1_extrap_a >= 0.0:
            delta_hat = float(math.log((max(n_a, 0.0) + 0.5) / (m1_extrap_a + 0.5)))
        else:
            delta_hat = 0.0
        return float(signed_g2_1), delta_hat, float(np.nan), bool(delta_is_boundary), m1_res

    # Build M_1 MLE table (expected on remaining active cells, n_x on orbit O(a)) for exact se_delta.
    m_full = np.asarray(m1_res.expected, dtype=np.float64).copy()
    m_full_flat = m_full.ravel()
    for x in orbit:
        if delta_is_boundary:
            m_full_flat[x] = max(float(obs_flat[x]), 0.0) + 0.5
        else:
            m_full_flat[x] = float(obs_flat[x])

    var_m1_a = _compute_m1_word_var(
        m_full,
        code,
        base_mask,
        is_pal_both,
        rc_perm,
        fisher_m0=fisher_m0,
    )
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
            zero_tol = (
                1e-11 * total / obs.size
                if (ipf_res.has_boundary_zeros and total > 0.0)
                else 0.0
            )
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
    _kirkwood_sel: np.ndarray | None = None,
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

    # T2b Haberman score z_a (non-identifiable rows emit NaN so multiplicity
    # controllers exclude them from family_size instead of treating them as p=1).
    z_all = np.full(n_cells, np.nan, dtype=np.float64)
    z_all[identifiable] = (obs_flat[identifiable] - exp_flat[identifiable]) / np.sqrt(
        diag_var_all[identifiable]
    )
    p_all = np.full(n_cells, np.nan, dtype=np.float64)
    p_all[identifiable] = _norm_two_sided_p(z_all[identifiable])

    # 1-step Fisher-scoring effect size & M_0 standard error so delta_hat / se_delta == z_a.
    # For self-conjugate palindromic words, score = 0.5*(n-m) and I = 0.25*diag_var => scale = 2.
    score_scale = np.where(is_pal_both & is_self_conj_all, 2.0, 1.0)
    delta_all = np.full(n_cells, np.nan, dtype=np.float64)
    se_all = np.full(n_cells, np.nan, dtype=np.float64)
    delta_all[identifiable] = (
        score_scale[identifiable]
        * (obs_flat[identifiable] - exp_flat[identifiable])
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

    if _kirkwood_sel is not None:
        kirkwood_sel = _kirkwood_sel.copy()
    else:
        kirkwood_sel = kirkwood_log_ratio_all(obs, pseudocount=0.5).ravel()[sel].copy()

    n_rows = int(sel.size)
    word_dtype = np.uint16 if r <= 8 else np.uint32

    test_kind_arr = np.full(n_rows, "T2b", dtype=object)
    test_kind_arr[~identifiable[sel]] = "non_identifiable"
    return WordScanTable(
        mask_idx=np.full(n_rows, int(mask_idx), dtype=np.int32),
        order=np.full(n_rows, r, dtype=np.uint8),
        word_code=sel.astype(word_dtype),
        obs=obs_flat[sel].copy(),
        exp=exp_flat[sel].copy(),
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
    compute_se: bool = True,
    fisher_m0: NullSpaceFisher | None = None,
) -> tuple[float, float, float, bool, IPFResult]:
    """Exact 1-df cell/orbit-indicator likelihood-ratio test T2a.

    Blanks cell ``a`` (or full conjugate orbit ``O(a) = {a, rc(a)}`` on palindromic
    double-strand tables), warm-starts ``M_1`` IPF at ``m0_res.expected``, computes
    ``signed_g2_1``, exact ``delta_hat = log(n_a / m1_extrap_a)`` from
    ``m1_res.extrapolated_expected``, and (when ``compute_se=True``) exact ``se_delta``
    from the single-word ``M_1`` Fisher information (falling back to Haldane-Anscombe
    ``+0.5`` regularisation with ``delta_is_boundary=True`` when ``n_a == 0``,
    ``m1_extrap_a <= 0``, or a sub-margin empties).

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
    m1_res = _call_ipf_solver(
        solver,
        obs,
        prior=prior,
        mask=m1_mask,
        init=m0_exp,
        tol=tol,
        max_iter=max_iter,
        fast=True,
    )
    g2_m0 = _g2_masked(obs, m0_exp, base_mask)
    return _finalize_t2a_stats(
        obs,
        m0_exp,
        g2_m0,
        code,
        orbit,
        base_mask,
        m1_mask,
        m1_res,
        is_pal_both,
        rc_perm,
        compute_se=compute_se,
        fisher_m0=fisher_m0,
    )


test_word_t2a.__test__ = False  # type: ignore[attr-defined]


# ---------------------------------------------------------------------------
# Batched candidate M_1 IPF evaluation helper for scan_mask_with_peeling
# ---------------------------------------------------------------------------
def _evaluate_t2a_candidates(
    table: MaskCountTable,
    obs: np.ndarray,
    cand_rows: np.ndarray,
    sel: np.ndarray,
    cur_m0: IPFResult,
    cur_fisher: NullSpaceFisher,
    blank_mask: np.ndarray,
    is_pal_both: bool,
    rc_perm: np.ndarray,
    *,
    prior: np.ndarray | None,
    tol: float,
    max_iter: int,
    solver: Callable[..., IPFResult],
    ipf_batch_fn: Callable[..., tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]] | None,
    compute_se: bool,
) -> dict[int, tuple[float, float, float, bool, IPFResult, np.ndarray, tuple[int, ...]]]:
    """Evaluate ``T2a`` for a list of candidate rows, using ``ipf_batch`` when available."""
    n_cand = int(cand_rows.size)
    if n_cand == 0:
        return {}

    m0_exp = np.asarray(cur_m0.expected, dtype=np.float64)
    g2_m0 = _g2_masked(obs, m0_exp, blank_mask)
    n_cells = int(obs.size)
    results: dict[
        int, tuple[float, float, float, bool, IPFResult, np.ndarray, tuple[int, ...]]
    ] = {}

    if ipf_batch_fn is not None and n_cand >= 2:
        masks_batch = np.broadcast_to(blank_mask, (n_cand,) + obs.shape).copy()
        orbits: list[tuple[int, ...]] = []
        codes: list[int] = []
        for idx in range(n_cand):
            code = int(sel[int(cand_rows[idx])])
            codes.append(code)
            if is_pal_both:
                rc_a = int(rc_perm[code])
                orbit = (code,) if rc_a == code else (code, rc_a)
            else:
                orbit = (code,)
            orbits.append(orbit)
            m_flat = masks_batch[idx].ravel()
            for x in orbit:
                m_flat[x] = False

        exp_b, extrap_b, conv_b, n_iter_b = ipf_batch_fn(
            np.broadcast_to(obs, (n_cand,) + obs.shape),
            priors_batch=prior,
            masks_batch=masks_batch,
            inits_batch=m0_exp,
            tol=tol,
            max_iter=max_iter,
        )

        m0_pos = m0_exp > 0.0
        for idx in range(n_cand):
            row_i = int(cand_rows[idx])
            code = codes[idx]
            orbit = orbits[idx]
            m1_mask = masks_batch[idx]
            exp_i = exp_b[idx]
            active_total = float(np.sum(obs[m1_mask]))
            zero_tol_i = 1e-11 * active_total / n_cells if active_total > 0.0 else 0.0
            has_bdry = bool(np.any(m1_mask & m0_pos & (exp_i <= zero_tol_i)))
            m1_res = IPFResult(
                expected=exp_i,
                extrapolated_expected=extrap_b[idx],
                log_potentials=None,
                converged=bool(conv_b[idx]),
                n_iter=int(n_iter_b[idx]),
                max_margin_err=0.0,
                max_rel_change=0.0,
                has_boundary_zeros=has_bdry,
                disconnected=False,
                effective_df=max(0, cur_fisher.effective_df - 1),
                top_u_diff=None,
            )
            sg21, dh, se, bdry, m1_out = _finalize_t2a_stats(
                obs,
                m0_exp,
                g2_m0,
                code,
                orbit,
                blank_mask,
                m1_mask,
                m1_res,
                is_pal_both,
                rc_perm if is_pal_both else None,
                compute_se=compute_se,
                fisher_m0=cur_fisher,
            )
            results[row_i] = (sg21, dh, se, bdry, m1_out, m1_mask, orbit)
        return results

    # Single-candidate or custom-injected ipf_fn path.
    for row in cand_rows:
        row_i = int(row)
        code = int(sel[row_i])
        if is_pal_both:
            rc_a = int(rc_perm[code])
            orbit = (code,) if rc_a == code else (code, rc_a)
        else:
            orbit = (code,)
        m1_mask = blank_mask.copy()
        m1_flat = m1_mask.ravel()
        for x in orbit:
            m1_flat[x] = False

        sg21, dh, se, bdry, m1_out = test_word_t2a(
            table,
            code,
            cur_m0,
            prior=prior,
            blank_mask=blank_mask,
            rc_word_perm=rc_perm if is_pal_both else None,
            tol=tol,
            max_iter=max_iter,
            ipf_fn=solver,
            compute_se=compute_se,
            fisher_m0=cur_fisher,
        )
        results[row_i] = (sg21, dh, se, bdry, m1_out, m1_mask, orbit)
    return results


# ---------------------------------------------------------------------------
# Exact algebraic alias-class detection for peeling & residual inference
# ---------------------------------------------------------------------------
def _find_collinear_alias_groups(
    fisher: NullSpaceFisher,
    sel: np.ndarray,
    *,
    cos_tol: float = 1e-6,
    identifiable_mask: np.ndarray | None = None,
    rc_cell_perm: np.ndarray | None = None,
) -> dict[int, list[int]]:
    """Find connected components of algebraically collinear active canonical orbits.

    Two active identifiable canonical orbits ``i, j`` are exact algebraic aliases
    under the current margin/blanking constraints iff their whitened residual score
    directions ``u_i = z_i / ||z_i||`` (where ``Z = L^{-1} B_+^T``) satisfy
    ``|u_i . u_j| >= 1 - cos_tol``.

    Returns a mapping ``row_index -> sorted list of row indices in its alias class``
    for every row belonging to a class of size ``>= 2``.
    """
    n_rows = int(sel.size)
    if n_rows < 2 or fisher.effective_df <= 0 or not np.any(fisher.active_mask):
        return {}

    n_cells = int(fisher.active_mask.size)
    z_pos = la.solve_triangular(
        fisher.chol_inv_fisher,
        fisher.eff_basis.T,
        lower=True,
        check_finite=False,
    )
    z_full = np.zeros((fisher.effective_df, n_cells), dtype=np.float64)
    z_full[:, fisher.active_mask] = z_pos

    if fisher.is_palindromic_both_strand:
        if rc_cell_perm is not None:
            rc_perm = np.asarray(rc_cell_perm, dtype=np.intp).ravel()
        else:
            r = int(round(math.log(n_cells, ALPHABET_SIZE)))
            rc_perm = build_rc_word_perm(r).astype(np.intp)
        z_sel = z_full[:, sel] + z_full[:, rc_perm[sel]]
    else:
        z_sel = z_full[:, sel]

    norms = np.linalg.norm(z_sel, axis=0)
    ok = fisher.active_mask[sel] & (norms > 0.0)
    if identifiable_mask is not None:
        ok = ok & identifiable_mask
    ok_idx = np.flatnonzero(ok)
    if ok_idx.size < 2:
        return {}

    u_mat = z_sel[:, ok_idx] / norms[ok_idx][None, :]
    abs_cos = np.abs(u_mat.T @ u_mat)
    np.fill_diagonal(abs_cos, 0.0)
    thresh = 1.0 - float(cos_tol)
    edges_a, edges_b = np.nonzero(abs_cos >= thresh)
    if edges_a.size == 0:
        return {}

    parent = list(range(int(ok_idx.size)))

    def _find(x: int) -> int:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for a, b in zip(edges_a.tolist(), edges_b.tolist()):
        ra, rb = _find(a), _find(b)
        if ra != rb:
            parent[rb] = ra

    comps: dict[int, list[int]] = {}
    for pos in range(int(ok_idx.size)):
        root = _find(pos)
        comps.setdefault(root, []).append(int(ok_idx[pos]))

    out: dict[int, list[int]] = {}
    for members in comps.values():
        if len(members) >= 2:
            members.sort()
            for r_i in members:
                out[r_i] = members
    return out


# ---------------------------------------------------------------------------
# Full mask scan with sequential orbit peeling
# ---------------------------------------------------------------------------
def scan_mask_with_peeling(
    table: MaskCountTable,
    *,
    prior: np.ndarray | None = None,
    mask_idx: int = 0,
    t2a_screen_z: float = 2.5,
    peel_alpha: float = 1e-4,
    max_peel: int = 8,
    tol: float = 1e-10,
    max_iter: int = 2000,
    ipf_fn: Callable[..., IPFResult] | None = None,
    return_post_peel_state: bool = False,
    stop_half_df: bool = False,
) -> (
    tuple[MaskTestResult, WordScanTable, NullSpaceFisher]
    | tuple[MaskTestResult, WordScanTable, NullSpaceFisher, PostPeelState]
):
    """Run T1, T2b screening, T2a exact LR, and sequential orbit peeling on one mask.

    1. Fits initial ``M_0`` IPF, builds ``NullSpaceFisher``, and computes ``T1``.
    2. Iteratively peels up to ``max_peel`` active identifiable words
       (``1 - h_a > 1e-10``) whose exact ``T2a`` p-value is ``< peel_alpha``,
       recording each peeled word's ``peel_step`` and pre-blank test statistics,
       blanking its full conjugate orbit ``O(a) = {a, rc(a)}`` on palindromic
       double-strand tables, and refitting ``M_0`` (reusing ``m1_res``).
    3. Scores all remaining unpeeled words on the final refitted ``M_0`` with
       ``T2b`` and upgrades words with ``|z_a| >= t2a_screen_z`` (all active
       identifiable words when ``t2a_screen_z == 0.0``) to exact ``T2a`` with
       exact single-word ``M_1`` ``se_delta``.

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
    ipf_batch_fn = _resolve_default_ipf_batch(ipf_fn)
    r = table.mask.order
    n_cells = ALPHABET_SIZE ** r
    obs = np.asarray(table.counts, dtype=np.float64)
    total_count = float(np.sum(obs))
    is_pal_both = bool(table.mask.is_palindromic and table.strand_mode == "both")
    rc_perm = build_rc_word_perm(r).astype(np.intp)

    # Initial unblanked M_0 fit, Fisher operator, and T1 result.
    m0_initial = _call_ipf_solver(
        solver,
        obs,
        prior=prior,
        mask=None,
        init=None,
        tol=tol,
        max_iter=max_iter,
        fast=True,
    )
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

    # DMK-S1: snapshot step-0 unpeeled descriptive estimates for every word.
    scan_step0 = score_words_t2b(
        table,
        m0_initial,
        fisher_initial,
        mask_idx=mask_idx,
        rc_word_perm=rc_perm,
        _kirkwood_sel=kirkwood_sel,
    )
    unpeeled_delta_snap = np.asarray(scan_step0.delta_hat, dtype=np.float64).copy()
    unpeeled_z_snap = np.asarray(scan_step0.z_score, dtype=np.float64).copy()

    # DMK-S21: if initial M_0 IPF failed to converge, warn naming the mask and fail closed (NaN).
    if not m0_initial.converged:
        import warnings
        warnings.warn(
            f"IPF failed to converge for mask {table.mask.positions}; "
            "returning NaN mask and word tests (DMK-S21).",
            UserWarning,
            stacklevel=2,
        )
        mask_res = MaskTestResult(
            mask=mask_res.mask,
            g2=mask_res.g2,
            df=mask_res.df,
            p_value=float("nan"),
            rs_scale=mask_res.rs_scale,
            df_eff=mask_res.df_eff,
            ipf=mask_res.ipf,
        )
        scan_step0.p_value[:] = np.nan
        scan_step0.z_score[:] = np.nan
        scan_step0.alias_group_z = np.full(len(scan_step0), np.nan, dtype=np.float64)
        scan_step0.alias_group_p = np.full(len(scan_step0), np.nan, dtype=np.float64)
        scan_step0.unpeeled_delta_hat = unpeeled_delta_snap
        scan_step0.unpeeled_z_score = unpeeled_z_snap
        if return_post_peel_state:
            post_state = PostPeelState(
                cur_m0=m0_initial,
                cur_fisher=fisher_initial,
                blank_mask=np.ones(obs.shape, dtype=bool),
                g2_init=float(mask_res.g2),
                g2_res_trace=np.empty(0, dtype=np.float64),
                peel_g2_trace=np.empty(0, dtype=np.float64),
                n_aliased_peels=0,
                df_init=int(fisher_initial.effective_df),
            )
            return mask_res, scan_step0, fisher_initial, post_state
        return mask_res, scan_step0, fisher_initial

    def _detect_2v2_tie_line_stats(
        cur_sc: WordScanTable,
        cur_f: NullSpaceFisher,
        cur_m0_exp: np.ndarray,
        active_ident: np.ndarray,
        best_r: int,
        *,
        ratio_thresh: float = 1.05,
        min_member_z: float = 1.50,
    ) -> tuple[list[int], list[int], list[int], float, float] | None:
        """Detect a 2-fold degenerate 2-vs-2 split on a coordinate line through ``best_r`` (DMK-S1/DMK-S17)."""
        r_ord = table.mask.order
        code_to_row = {int(sel[i]): i for i in range(sel.size)}
        base_code = int(sel[best_r])
        act = cur_f.active_mask
        resid_all = obs.ravel() - cur_m0_exp.ravel()
        kappa_p = 2.0 if is_pal_both else 1.0
        n_act_cells = int(act.size)

        best_found: tuple[list[int], list[int], list[int], float, float] | None = None
        best_abs_z2 = -1.0
        for j in range(r_ord):
            shift = 2 * (r_ord - 1 - j)
            clear_mask = ~(0b11 << shift)
            rows_4: list[int] = []
            valid_line = True
            for base_val in range(ALPHABET_SIZE):
                wc = (base_code & clear_mask) | (base_val << shift)
                if is_pal_both:
                    rc_wc = int(rc_perm[wc])
                    wc = wc if wc <= rc_wc else rc_wc
                row_i = code_to_row.get(wc)
                if row_i is None or row_i in rows_4 or (not active_ident[row_i]) or (not math.isfinite(float(cur_sc.z_score[row_i]))):
                    valid_line = False
                    break
                rows_4.append(row_i)
            if not valid_line or len(rows_4) != 4:
                continue
            rows_sorted = sorted(rows_4, key=lambda ri: float(cur_sc.z_score[ri]), reverse=True)
            p_rows = rows_sorted[:2]
            n_rows = rows_sorted[2:]
            if not (float(cur_sc.z_score[p_rows[1]]) > 0.0 and float(cur_sc.z_score[n_rows[0]]) < 0.0):
                continue
            abs_z_4 = [abs(float(cur_sc.z_score[ri])) for ri in rows_sorted]
            max_z_indiv = max(abs_z_4)
            # DMK-S17: every member must individually depart from expectation.
            if min(abs_z_4) < min_member_z:
                continue
            cv_full = np.zeros(n_act_cells, dtype=np.float64)
            for ri in p_rows:
                c0 = int(sel[ri])
                if is_pal_both and int(rc_perm[c0]) != c0:
                    cv_full[c0] += 0.5
                    cv_full[int(rc_perm[c0])] += 0.5
                else:
                    cv_full[c0] += 1.0
            for ri in n_rows:
                c0 = int(sel[ri])
                if is_pal_both and int(rc_perm[c0]) != c0:
                    cv_full[c0] -= 0.5
                    cv_full[int(rc_perm[c0])] -= 0.5
                else:
                    cv_full[c0] -= 1.0
            cv_a = cv_full[act]
            num = float(cv_a @ resid_all[act])
            btv = cur_f.eff_basis.T @ cv_a
            wv = la.solve_triangular(cur_f.chol_inv_fisher, btv, lower=True, check_finite=False)
            var_2v2 = float(kappa_p * np.dot(wv, wv))
            if var_2v2 <= 1e-30 or not math.isfinite(var_2v2):
                continue
            z_2v2 = num / math.sqrt(var_2v2)
            # Compare against strongest 1-vs-1 pair contrast (strongest pos vs strongest neg).
            cv1_full = np.zeros(n_act_cells, dtype=np.float64)
            c_p0 = int(sel[rows_sorted[0]])
            if is_pal_both and int(rc_perm[c_p0]) != c_p0:
                cv1_full[c_p0] += 0.5
                cv1_full[int(rc_perm[c_p0])] += 0.5
            else:
                cv1_full[c_p0] += 1.0
            c_n0 = int(sel[rows_sorted[3]])
            if is_pal_both and int(rc_perm[c_n0]) != c_n0:
                cv1_full[c_n0] -= 0.5
                cv1_full[int(rc_perm[c_n0])] -= 0.5
            else:
                cv1_full[c_n0] -= 1.0
            cv1_a = cv1_full[act]
            num1 = float(cv1_a @ resid_all[act])
            wv1 = la.solve_triangular(cur_f.chol_inv_fisher, cur_f.eff_basis.T @ cv1_a, lower=True, check_finite=False)
            var1 = float(kappa_p * np.dot(wv1, wv1))
            z_1v1 = abs(num1) / math.sqrt(var1) if (var1 > 1e-30 and math.isfinite(var1)) else 0.0
            if abs(z_2v2) >= ratio_thresh * max(max_z_indiv, z_1v1) and abs(z_2v2) > best_abs_z2:
                best_abs_z2 = abs(z_2v2)
                p_raw = float(2.0 * sp_stats.norm.sf(abs(z_2v2)))
                p_grp = min(1.0, float(3 * r_ord) * p_raw)
                best_found = (rows_sorted, p_rows, n_rows, abs(z_2v2), p_grp)
        return best_found

    blank_mask = np.ones(obs.shape, dtype=bool)
    cur_m0 = m0_initial
    cur_fisher = fisher_initial

    peeled_records: dict[int, dict[str, Any]] = {}
    next_alias_id = 0
    df_init = int(fisher_initial.effective_df)
    g2_init = float(mask_res.g2)
    g2_prev = g2_init
    g2_res_trace: list[float] = []
    peel_g2_trace: list[float] = []
    n_aliased_peels = 0
    any_peel_nc = False
    pal_scale = 0.5 if is_pal_both else 1.0
    # Cache M_1 fits from the final peeling check (without SE) so step 5 never
    # reruns IPF for unpeeled words that pass t2a_screen_z.
    final_t2a_cache: dict[
        int, tuple[float, float, float, bool, IPFResult, np.ndarray, tuple[int, ...]]
    ] = {}
    final_scan_cached: WordScanTable | None = None

    chi2_peel_crit = float(sp_stats.chi2.isf(peel_alpha, 1))
    z_peel_crit = float(sp_stats.norm.isf(0.5 * peel_alpha))
    # Peeling candidate pre-screen: scales with peel_alpha so loose peel_alpha
    # (e.g. 0.05) never misses candidates while tight peel_alpha (1e-3) avoids
    # testing excess null words beyond t2a_screen_z.
    z_peel_gate = min(float(t2a_screen_z), 0.90 * z_peel_crit)
    dev_peel_gate = 0.25 * chi2_peel_crit

    for step in range(1, max_peel + 1):
        if cur_fisher.effective_df <= 0:
            break
        if stop_half_df and cur_fisher.effective_df <= df_init // 2:
            break

        cur_scan = (
            scan_step0
            if step == 1
            else score_words_t2b(
                table,
                cur_m0,
                cur_fisher,
                mask_idx=mask_idx,
                rc_word_perm=rc_perm,
                _kirkwood_sel=kirkwood_sel,
            )
        )
        identifiable_rows = cur_fisher.active_mask[sel] & (
            cur_scan.leverage_1_minus_h > _LEVERAGE_GUARD
        )
        if not np.any(identifiable_rows):
            final_scan_cached = cur_scan
            break

        abs_z = np.abs(cur_scan.z_score)
        cand_mask = identifiable_rows & (
            (abs_z >= z_peel_gate) | (cur_scan.deviance_bound >= dev_peel_gate)
        )
        cand_rows = np.flatnonzero(cand_mask)

        # Always check at least the single largest-|z| active identifiable word if
        # its score is non-trivial, even when t2a_screen_z and peel_alpha are strict.
        if cand_rows.size == 0:
            active_rows = np.flatnonzero(identifiable_rows)
            top_row = int(active_rows[int(np.argmax(abs_z[active_rows]))])
            if abs_z[top_row] > 0.0 or cur_scan.deviance_bound[top_row] > 0.0:
                cand_rows = np.array([top_row], dtype=np.intp)
            else:
                final_scan_cached = cur_scan
                break

        # Defer se_delta (compute_se=False) during peeling screening; compute it
        # only for the winning peeled word or unpeeled words passing t2a_screen_z.
        step_cache = _evaluate_t2a_candidates(
            table,
            obs,
            cand_rows,
            sel,
            cur_m0,
            cur_fisher,
            blank_mask,
            is_pal_both,
            rc_perm,
            prior=prior,
            tol=tol,
            max_iter=max_iter,
            solver=solver,
            ipf_batch_fn=ipf_batch_fn,
            compute_se=False,
        )

        best_row: int = -1
        best_p: float = 1.0
        best_g2_abs: float = -1.0
        best_z_abs: float = -1.0
        best_delta: float = -np.inf
        best_code_tie: int = 1 << 62

        for row in cand_rows:
            row_i = int(row)
            signed_g2_1, dh_cand = step_cache[row_i][0], step_cache[row_i][1]
            g2_abs = abs(signed_g2_1)
            p_t2a = _chi2_1df_sf(g2_abs)
            z_abs = float(abs_z[row_i])
            dh_val = float(dh_cand) if math.isfinite(dh_cand) else 0.0
            code_val = int(sel[row_i])

            is_better = False
            if best_row < 0:
                is_better = True
            elif p_t2a < best_p:
                is_better = True
            elif p_t2a == best_p and g2_abs > best_g2_abs:
                is_better = True
            elif p_t2a == best_p and g2_abs == best_g2_abs and z_abs > best_z_abs:
                is_better = True
            elif (
                p_t2a == best_p
                and g2_abs == best_g2_abs
                and z_abs == best_z_abs
                and (dh_val > 0.0) > (best_delta > 0.0)
            ):
                is_better = True
            elif (
                p_t2a == best_p
                and g2_abs == best_g2_abs
                and z_abs == best_z_abs
                and (dh_val > 0.0) == (best_delta > 0.0)
                and code_val < best_code_tie
            ):
                is_better = True

            if is_better:
                best_row = row_i
                best_p = p_t2a
                best_g2_abs = g2_abs
                best_z_abs = z_abs
                best_delta = dh_val
                best_code_tie = code_val

        if best_row < 0 or best_p >= peel_alpha:
            final_t2a_cache = step_cache
            final_scan_cached = cur_scan
            break

        # Detect exact/near algebraic collinear alias classes (e.g. C*AG {CAAG, CTAG} tie
        # or 2-vs-2 palindromic fibre symmetry). Exact-|G^2| and loose-tie guards removed
        # per Audit B S3 (0 firings in 34,400 simulated tables and E. coli).
        alias_map = _find_collinear_alias_groups(
            cur_fisher,
            sel,
            cos_tol=1e-6,
            identifiable_mask=identifiable_rows,
        )
        alias_members: set[int] = set(alias_map.get(best_row, [best_row]))
        _, _, _, _, best_m1_res, best_m1_mask, best_orbit = step_cache[best_row]

        tie_2v2 = None
        if len(alias_members) == 1:
            tie_2v2 = _detect_2v2_tie_line_stats(
                cur_scan,
                cur_fisher,
                np.asarray(cur_m0.expected, dtype=np.float64),
                identifiable_rows,
                best_row,
            )

        if tie_2v2 is not None or len(alias_members) >= 2:
            aid = next_alias_id
            next_alias_id += 1
            blank_mask_flat = blank_mask.ravel()
            if tie_2v2 is not None:
                members_l, p_rows_2v2, _, z_abs_2v2, p_grp_2v2 = tie_2v2
                p_set_2v2 = set(p_rows_2v2)
                for m_row in members_l:
                    m_code = int(sel[m_row])
                    sgn = 1.0 if m_row in p_set_2v2 else -1.0
                    own_z = float(cur_scan.z_score[m_row])
                    own_g2 = math.copysign(own_z * own_z, own_z) if math.isfinite(own_z) else float("nan")
                    # DMK-S17: keep per-word z_score/p_value; store group stats separately.
                    peeled_records[m_row] = {
                        "obs": float(cur_scan.obs[m_row]),
                        "exp": float(cur_scan.exp[m_row]),
                        "delta_hat": float(cur_scan.delta_hat[m_row]),
                        "delta_is_boundary": bool(cur_scan.delta_is_boundary[m_row]),
                        "se_delta": float(cur_scan.se_delta[m_row]),
                        "z_score": own_z,
                        "g2_1": own_g2,
                        "deviance_bound": float(cur_scan.deviance_bound[m_row]),
                        "leverage_1_minus_h": float(cur_scan.leverage_1_minus_h[m_row]),
                        "p_value": float(cur_scan.p_value[m_row]),
                        "peel_step": int(step),
                        "test_kind": "T2a_alias_group",
                        "alias_group": int(aid),
                        "alias_group_z": sgn * z_abs_2v2,
                        "alias_group_p": p_grp_2v2,
                    }
                    blank_mask_flat[m_code] = False
                    if is_pal_both:
                        blank_mask_flat[int(rc_perm[m_code])] = False
            else:
                # DMK-S23: collinear pairs share the larger (more conservative) finite p-value.
                fin_p_col = [
                    float(cur_scan.p_value[m_row])
                    for m_row in alias_members
                    if math.isfinite(float(cur_scan.p_value[m_row]))
                ]
                shared_p_col = max(fin_p_col) if fin_p_col else float("nan")
                for m_row in sorted(alias_members):
                    m_code = int(sel[m_row])
                    rec_z = float(cur_scan.z_score[m_row])
                    peeled_records[m_row] = {
                        "obs": float(cur_scan.obs[m_row]),
                        "exp": float(cur_scan.exp[m_row]),
                        "delta_hat": float(cur_scan.delta_hat[m_row]),
                        "delta_is_boundary": bool(cur_scan.delta_is_boundary[m_row]),
                        "se_delta": float(cur_scan.se_delta[m_row]),
                        "z_score": rec_z,
                        "g2_1": math.copysign(rec_z * rec_z, rec_z) if math.isfinite(rec_z) else float("nan"),
                        "deviance_bound": float(cur_scan.deviance_bound[m_row]),
                        "leverage_1_minus_h": float(cur_scan.leverage_1_minus_h[m_row]),
                        "p_value": shared_p_col,
                        "peel_step": int(step),
                        "test_kind": "T2a_aliased",
                        "alias_group": int(aid),
                        "alias_group_z": rec_z,
                        "alias_group_p": shared_p_col,
                    }
                    blank_mask_flat[m_code] = False
                    if is_pal_both:
                        blank_mask_flat[int(rc_perm[m_code])] = False

            cur_m0 = _call_ipf_solver(
                solver,
                obs,
                prior=prior,
                mask=blank_mask,
                init=cur_m0.expected,
                tol=tol,
                max_iter=max_iter,
                fast=True,
            )
            if not cur_m0.converged:
                import warnings
                any_peel_nc = True
                warnings.warn(
                    f"IPF failed to converge during peeling for mask {table.mask.positions}; "
                    "returning NaN mask and word tests (DMK-S21).",
                    UserWarning,
                    stacklevel=2,
                )
                nc_ipf = None if mask_res.ipf is None else dataclasses.replace(mask_res.ipf, converged=False)
                mask_res = MaskTestResult(
                    mask=mask_res.mask, g2=mask_res.g2, df=mask_res.df, p_value=float("nan"),
                    rs_scale=mask_res.rs_scale, df_eff=mask_res.df_eff, ipf=nc_ipf,
                )
                final_scan_cached = None
                break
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
            g2_after = max(0.0, pal_scale * _g2_masked(obs, cur_m0.expected, blank_mask))
            peel_g2_trace.append(max(0.0, g2_prev - g2_after))
            g2_res_trace.append(g2_after)
            g2_prev = g2_after
            n_aliased_peels += 1
            final_t2a_cache = {}
            final_scan_cached = None
            continue

        # Compute exact M_1 se_delta for the unique winning peeled word.
        best_code = int(sel[best_row])
        g2_m0_cur = _g2_masked(obs, cur_m0.expected, blank_mask)
        signed_g2_1, delta_hat, se_delta, delta_is_boundary, best_m1_res = _finalize_t2a_stats(
            obs,
            np.asarray(cur_m0.expected, dtype=np.float64),
            g2_m0_cur,
            best_code,
            best_orbit,
            blank_mask,
            best_m1_mask,
            best_m1_res,
            is_pal_both,
            rc_perm if is_pal_both else None,
            compute_se=True,
            fisher_m0=cur_fisher,
        )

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
            "alias_group": -1,
            "alias_group_z": float("nan"),
            "alias_group_p": float("nan"),
        }

        # Blank the full conjugate orbit O(best_code) and reuse best_m1_res as new M_0.
        blank_mask_flat = blank_mask.ravel()
        blank_mask_flat[best_code] = False
        if is_pal_both:
            blank_mask_flat[int(rc_perm[best_code])] = False

        cur_m0 = best_m1_res
        if not cur_m0.converged:
            import warnings
            any_peel_nc = True
            warnings.warn(
                f"IPF failed to converge during single-word peeling for mask {table.mask.positions}; "
                "returning NaN mask and word tests (DMK-S21).",
                UserWarning,
                stacklevel=2,
            )
            nc_ipf = None if mask_res.ipf is None else dataclasses.replace(mask_res.ipf, converged=False)
            mask_res = MaskTestResult(
                mask=mask_res.mask, g2=mask_res.g2, df=mask_res.df, p_value=float("nan"),
                rs_scale=mask_res.rs_scale, df_eff=mask_res.df_eff, ipf=nc_ipf,
            )
            final_scan_cached = None
            break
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
        g2_after = max(0.0, pal_scale * _g2_masked(obs, cur_m0.expected, blank_mask))
        peel_g2_trace.append(max(0.0, g2_prev - g2_after))
        g2_res_trace.append(g2_after)
        g2_prev = g2_after
        final_t2a_cache = {}
        final_scan_cached = None

    # Final scoring of all unpeeled words on the post-peel M_0 fit.
    if final_scan_cached is not None:
        final_scan = final_scan_cached
    else:
        final_scan = score_words_t2b(
            table,
            cur_m0,
            cur_fisher,
            mask_idx=mask_idx,
            rc_word_perm=rc_perm,
            _kirkwood_sel=kirkwood_sel,
        )

    # Mark any remaining collinear unpeeled alias groups on the final residual fit.
    if final_scan.alias_group is None:
        final_scan.alias_group = np.full(len(final_scan), -1, dtype=np.int32)
    final_ag_z = np.full(len(final_scan), np.nan, dtype=np.float64)
    final_ag_p = np.full(len(final_scan), np.nan, dtype=np.float64)
    if cur_fisher.effective_df > 0:
        unpeeled_ident = cur_fisher.active_mask[sel] & (
            final_scan.leverage_1_minus_h > _LEVERAGE_GUARD
        )
        rem_alias_map = _find_collinear_alias_groups(
            cur_fisher,
            sel,
            cos_tol=1e-6,
            identifiable_mask=unpeeled_ident,
        )
        seen_roots: set[tuple[int, ...]] = set()
        for members in rem_alias_map.values():
            key = tuple(members)
            if key in seen_roots:
                continue
            seen_roots.add(key)
            aid = next_alias_id
            next_alias_id += 1
            # DMK-S1: preserve finite pre-alias stats and share the single 1-df p-value.
            unp_members = [m_row for m_row in members if m_row not in peeled_records]
            if not unp_members:
                continue
            fin_p = [float(final_scan.p_value[m_row]) for m_row in unp_members if math.isfinite(float(final_scan.p_value[m_row]))]
            shared_p = max(fin_p) if fin_p else float("nan")
            for m_row in unp_members:
                final_scan.alias_group[m_row] = aid
                final_scan.p_value[m_row] = shared_p
                final_scan.test_kind[m_row] = "T2b_aliased"
                final_ag_z[m_row] = float(final_scan.z_score[m_row])
                final_ag_p[m_row] = shared_p

        # DMK-S1 (3.1) & DMK-S17: annotate unpeeled balanced 2-vs-2 groups passing
        # individual departure gates for any active ungrouped row with p <= 0.05.
        ungrouped_f = unpeeled_ident & (final_scan.alias_group < 0)
        for p_r in peeled_records:
            ungrouped_f[p_r] = False
        cand_f = np.flatnonzero(
            ungrouped_f & np.isfinite(final_scan.p_value) & np.isfinite(final_scan.z_score) & (final_scan.p_value <= 0.05)
        )
        if cand_f.size > 0:
            ord_f = cand_f[np.argsort(-np.abs(final_scan.z_score[cand_f]))]
            m0_exp_f = np.asarray(cur_m0.expected, dtype=np.float64)
            for r_i in ord_f.tolist():
                if not ungrouped_f[r_i]:
                    continue
                tie_post = _detect_2v2_tie_line_stats(
                    final_scan,
                    cur_fisher,
                    m0_exp_f,
                    ungrouped_f,
                    r_i,
                )
                if tie_post is None:
                    continue
                members_p, p_rows_p, _, z_abs_p, p_grp_p = tie_post
                aid_p = next_alias_id
                next_alias_id += 1
                p_set_p = set(p_rows_p)
                for m_row in members_p:
                    sgn = 1.0 if m_row in p_set_p else -1.0
                    final_scan.alias_group[m_row] = aid_p
                    final_scan.test_kind[m_row] = "T2a_alias_group"
                    final_ag_z[m_row] = sgn * z_abs_p
                    final_ag_p[m_row] = p_grp_p
                    ungrouped_f[m_row] = False

    # Upgrade unpeeled, unaliased, active identifiable words passing |z_a| >= t2a_screen_z to exact T2a.
    if cur_fisher.effective_df > 0:
        unpeeled_identifiable = (
            cur_fisher.active_mask[sel]
            & (final_scan.leverage_1_minus_h > _LEVERAGE_GUARD)
            & (final_scan.alias_group < 0)
        )
        upgrade_rows = np.flatnonzero(
            unpeeled_identifiable & (np.abs(final_scan.z_score) >= t2a_screen_z)
        )
        upgrade_rows = np.array(
            [int(row) for row in upgrade_rows if int(row) not in peeled_records],
            dtype=np.intp,
        )

        # Batch-solve any missing upgrade rows in one OpenMP ipf_batch call.
        missing_rows = np.array(
            [int(row) for row in upgrade_rows if int(row) not in final_t2a_cache],
            dtype=np.intp,
        )
        if missing_rows.size > 0:
            missing_eval = _evaluate_t2a_candidates(
                table,
                obs,
                missing_rows,
                sel,
                cur_m0,
                cur_fisher,
                blank_mask,
                is_pal_both,
                rc_perm,
                prior=prior,
                tol=tol,
                max_iter=max_iter,
                solver=solver,
                ipf_batch_fn=ipf_batch_fn,
                compute_se=False,
            )
            final_t2a_cache.update(missing_eval)

        if upgrade_rows.size > 0:
            m0_exp_final = np.asarray(cur_m0.expected, dtype=np.float64)
            g2_m0_final = _g2_masked(obs, m0_exp_final, blank_mask)
            for row in upgrade_rows:
                row_i = int(row)
                code = int(sel[row_i])
                _, _, _, _, m1_res, m1_mask, orbit = final_t2a_cache[row_i]
                if not m1_res.converged:
                    import warnings
                    any_peel_nc = True
                    warnings.warn(
                        f"IPF failed to converge during post-peel T2a upgrade for mask {table.mask.positions}; "
                        "returning NaN mask and word tests (DMK-S21).",
                        UserWarning,
                        stacklevel=2,
                    )
                    continue
                signed_g2_1, delta_hat, se_delta, delta_is_boundary, _ = _finalize_t2a_stats(
                    obs,
                    m0_exp_final,
                    g2_m0_final,
                    code,
                    orbit,
                    blank_mask,
                    m1_mask,
                    m1_res,
                    is_pal_both,
                    rc_perm if is_pal_both else None,
                    compute_se=True,
                    fisher_m0=cur_fisher,
                )
                final_scan.delta_hat[row_i] = delta_hat
                final_scan.delta_is_boundary[row_i] = delta_is_boundary
                final_scan.se_delta[row_i] = se_delta
                final_scan.g2_1[row_i] = signed_g2_1
                final_scan.p_value[row_i] = _chi2_1df_sf(abs(signed_g2_1))
                final_scan.test_kind[row_i] = "T2a"

    # Joint delta_hat re-estimation (P3-W6): when >= 2 unaliased words were
    # peeled, re-fit once with init=None (full prior support) so extrapolated_expected
    # is populated on ALL jointly blanked orbits, eliminating the warm-start-zero
    # skip and the ~-0.3 bias left on step-1 words in dual d_H=1 pairs.
    unaliased_peeled = [r_i for r_i, rec in peeled_records.items() if rec["alias_group"] < 0]
    if len(unaliased_peeled) >= 2:
        joint_m0 = _call_ipf_solver(
            solver,
            obs,
            prior=prior,
            mask=blank_mask,
            init=None,
            tol=tol,
            max_iter=max_iter,
            fast=True,
        )
        if joint_m0.extrapolated_expected is not None:
            extrap_flat = np.asarray(joint_m0.extrapolated_expected, dtype=np.float64).ravel()
            obs_flat = obs.ravel()
            for r_i in unaliased_peeled:
                c_idx = int(sel[r_i])
                ex_v = float(extrap_flat[c_idx])
                ob_v = float(obs_flat[c_idx])
                if math.isfinite(ex_v) and ex_v > 0.0:
                    if ob_v > 0.0:
                        peeled_records[r_i]["delta_hat"] = float(math.log(ob_v / ex_v))
                        peeled_records[r_i]["delta_is_boundary"] = False
                    else:
                        peeled_records[r_i]["delta_hat"] = float(math.log((ob_v + 0.5) / (ex_v + 0.5)))
                        peeled_records[r_i]["delta_is_boundary"] = True

    # Overlay recorded pre-blank statistics (and joint delta_hat / alias tags) for all peeled words.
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
        final_scan.alias_group[row_i] = rec["alias_group"]
        final_ag_z[row_i] = rec["alias_group_z"]
        final_ag_p[row_i] = rec["alias_group_p"]

    final_scan.alias_group_z = final_ag_z
    final_scan.alias_group_p = final_ag_p
    final_scan.unpeeled_delta_hat = unpeeled_delta_snap
    final_scan.unpeeled_z_score = unpeeled_z_snap

    if any_peel_nc or not cur_m0.converged:
        if not any_peel_nc:
            import warnings
            warnings.warn(
                f"IPF failed to converge for mask {table.mask.positions}; "
                "returning NaN mask and word tests (DMK-S21).",
                UserWarning,
                stacklevel=2,
            )
        final_scan.p_value[:] = np.nan
        final_scan.z_score[:] = np.nan
        final_scan.alias_group_p[:] = np.nan
        final_scan.alias_group_z[:] = np.nan
        nc_ipf = None if mask_res.ipf is None else dataclasses.replace(mask_res.ipf, converged=False)
        mask_res = MaskTestResult(
            mask=mask_res.mask, g2=mask_res.g2, df=mask_res.df, p_value=float("nan"),
            rs_scale=mask_res.rs_scale, df_eff=mask_res.df_eff, ipf=nc_ipf,
        )

    if return_post_peel_state:
        post_state = PostPeelState(
            cur_m0=cur_m0,
            cur_fisher=cur_fisher,
            blank_mask=blank_mask.copy(),
            g2_init=g2_init,
            g2_res_trace=np.asarray(g2_res_trace, dtype=np.float64),
            peel_g2_trace=np.asarray(peel_g2_trace, dtype=np.float64),
            n_aliased_peels=int(n_aliased_peels),
            df_init=df_init,
        )
        return mask_res, final_scan, fisher_initial, post_state
    return mask_res, final_scan, fisher_initial
