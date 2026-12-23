"""Comprehensive unit, numerical-parity, and oracle-fail tests for damask.stats."""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest
from scipy import linalg as la

from damask.masks import build_rc_word_perm, palindromic_sym_df, str_to_word_code
from damask.stats import (
    build_null_space_fisher,
    contrast_basis,
    contrast_basis_shape,
    kirkwood_log_ratio_all,
    scan_mask_with_peeling,
    score_words_t2b,
    test_mask_t1,
    test_word_t2a,
)
from damask.types import IPFResult, Mask, MaskCountTable


# ---------------------------------------------------------------------------
# Standalone reference IPF helper (no dependency on damask.ipf during Phase 1)
# ---------------------------------------------------------------------------
def _ref_ipf(
    counts: np.ndarray,
    prior: np.ndarray | None = None,
    mask: np.ndarray | None = None,
    margins=None,
    init: np.ndarray | None = None,
    tol: float = 1e-10,
    max_iter: int = 2000,
    zero_tol_factor: float = 1e-11,
    return_log_potentials: bool = True,
    use_cpp: bool = False,
) -> IPFResult:
    """Compact standalone NumPy IPF oracle with cumulative log-potentials."""
    del use_cpp
    nn = np.asarray(counts, dtype=np.float64)
    shape = nn.shape
    ndim = nn.ndim
    n_cells = int(nn.size)

    if margins is None:
        margin_list = [tuple(j for j in range(ndim) if j != i) for i in range(ndim)]
    else:
        margin_list = [tuple(m) for m in margins]
    sum_axes_list = [tuple(ax for ax in range(ndim) if ax not in m) for m in margin_list]

    if init is not None:
        base = np.asarray(init, dtype=np.float64).copy()
    elif prior is not None:
        base = np.asarray(prior, dtype=np.float64).copy()
    else:
        base = np.ones(shape, dtype=np.float64)

    if mask is not None:
        mask_b = np.asarray(mask, dtype=bool).reshape(shape)
        m = np.where(mask_b, base, 0.0)
        nn_act = np.where(mask_b, nn, 0.0)
    else:
        mask_b = np.ones(shape, dtype=bool)
        m = base.copy()
        nn_act = nn.copy()

    total = float(np.sum(nn_act))
    if total <= 0.0:
        zeros = np.zeros(shape, dtype=np.float64)
        return IPFResult(
            expected=zeros,
            extrapolated_expected=zeros.copy(),
            log_potentials=tuple(
                np.zeros(nn_act.sum(axis=sa, keepdims=True).shape, dtype=np.float64)
                for sa in sum_axes_list
            )
            if return_log_potentials
            else None,
            converged=True,
            n_iter=0,
            max_margin_err=0.0,
            max_rel_change=0.0,
            has_boundary_zeros=False,
            disconnected=False,
            effective_df=0,
            top_u_diff=None,
        )

    targets = [nn_act.sum(axis=sa, keepdims=True) for sa in sum_axes_list]
    log_pots = [np.zeros(t.shape, dtype=np.float64) for t in targets]

    mean_margin_size = float(np.mean([t.size for t in targets]))
    margin_scale = max(1.0, total / mean_margin_size)
    cell_floor = tol * total / n_cells

    converged = False
    n_iter = 0
    max_margin_err = float(np.inf)
    max_rel_change = float(np.inf)

    for it in range(1, max_iter + 1):
        n_iter = it
        m_prev = m.copy()
        for k, sa in enumerate(sum_axes_list):
            num = targets[k]
            den = m.sum(axis=sa, keepdims=True)
            pos = (den > 0.0) & (num > 0.0)
            ratio = np.where(pos, num / np.where(pos, den, 1.0), 0.0)
            m = m * ratio
            with np.errstate(divide="ignore"):
                log_pots[k] = log_pots[k] + np.where(pos, np.log(np.where(pos, ratio, 1.0)), 0.0)

        max_margin_err = max(
            float(np.max(np.abs(m.sum(axis=sa, keepdims=True) - targets[k])))
            for k, sa in enumerate(sum_axes_list)
        )
        max_rel_change = float(np.max(np.abs(m - m_prev) / np.maximum(m_prev, cell_floor)))
        if max_margin_err <= tol * margin_scale and max_rel_change <= tol:
            converged = True
            break

    log_sum = np.zeros(shape, dtype=np.float64)
    for lp in log_pots:
        log_sum = log_sum + lp
    with np.errstate(over="ignore", invalid="ignore"):
        extrap = np.where(base > 0.0, base * np.exp(np.clip(log_sum, -700.0, 700.0)), 0.0)

    zero_thresh = zero_tol_factor * total / n_cells
    has_boundary_zeros = bool(np.any(mask_b & (m <= zero_thresh)))
    eff_df = int(math.prod(s - 1 for s in shape))

    return IPFResult(
        expected=m,
        extrapolated_expected=extrap,
        log_potentials=tuple(log_pots) if return_log_potentials else None,
        converged=converged,
        n_iter=n_iter,
        max_margin_err=max_margin_err,
        max_rel_change=max_rel_change,
        has_boundary_zeros=has_boundary_zeros,
        disconnected=False,
        effective_df=eff_df,
        top_u_diff=None,
    )


def _primal_design_from_basis(B: np.ndarray) -> np.ndarray:
    """Construct orthonormal primal design matrix X spanning col(B)^perp."""
    _, _, vt = la.svd(B.T, full_matrices=True)
    return vt[B.shape[1] :, :].T


def _primal_residual_cov(m_flat: np.ndarray, active: np.ndarray, X: np.ndarray) -> np.ndarray:
    """Primal GLM residual covariance W_+ - W_+ X_+ pinv(X_+^T W_+ X_+) X_+^T W_+."""
    w_pos = m_flat[active]
    x_pos = X[active, :]
    info = x_pos.T @ (x_pos * w_pos[:, None])
    info_pinv = la.pinv(info, rtol=1e-12)
    h_mat = (w_pos[:, None] * x_pos) @ info_pinv @ (x_pos.T * w_pos[None, :])
    return np.diag(w_pos) - h_mat


# ---------------------------------------------------------------------------
# 1. Contrast basis tests
# ---------------------------------------------------------------------------
def test_contrast_basis_orthonormal_zero_sum_and_cached() -> None:
    for r in (2, 3, 4, 5):
        b = contrast_basis(r)
        assert b.shape == (4**r, 3**r)
        assert b.dtype == np.float64
        assert not b.flags.writeable
        # Exact orthonormality
        gram = b.T @ b
        assert np.max(np.abs(gram - np.eye(3**r))) < 1e-13
        # Zero sum along every axis
        tensor = b.reshape((4,) * r + (3**r,))
        for axis in range(r):
            assert np.max(np.abs(tensor.sum(axis=axis))) < 1e-13
    # Cached identity check
    assert contrast_basis(3) is contrast_basis(3)
    assert contrast_basis.cache_info().hits >= 1


def test_contrast_basis_shape_general_contrast_tables() -> None:
    for shape in ((4, 4, 2), (4, 4, 3), (4, 4, 4, 2)):
        b = contrast_basis_shape(shape)
        expected_rows = math.prod(shape)
        expected_cols = math.prod(s - 1 for s in shape)
        assert b.shape == (expected_rows, expected_cols)
        assert np.max(np.abs(b.T @ b - np.eye(expected_cols))) < 1e-13
        tensor = b.reshape(shape + (expected_cols,))
        for axis in range(len(shape)):
            assert np.max(np.abs(tensor.sum(axis=axis))) < 1e-13


# ---------------------------------------------------------------------------
# 2. NullSpaceFisher dual vs primal parity + naive B[S_+] oracle-fail test
# ---------------------------------------------------------------------------
def test_null_space_fisher_full_and_multi_blanked_primal_parity() -> None:
    rng = np.random.default_rng(2026)
    r = 3
    b = contrast_basis(r)
    x_primal = _primal_design_from_basis(b)
    m = rng.uniform(5.0, 80.0, size=(4, 4, 4))

    # (a) Full support
    fisher_full = build_null_space_fisher(m)
    assert fisher_full.effective_df == 27
    assert fisher_full.eff_basis.shape == (64, 27)
    assert fisher_full.chol_inv_fisher.shape == (27, 27)
    cov_primal_full = _primal_residual_cov(m.ravel(), np.ones(64, dtype=bool), x_primal)
    assert np.max(np.abs(fisher_full.diag_var - np.diag(cov_primal_full))) < 1e-12

    # Check exact Cholesky L @ L.T == B_+^T W_+^-1 B_+
    f_direct = fisher_full.eff_basis.T @ (fisher_full.eff_basis / m.ravel()[:, None])
    l_mat = fisher_full.chol_inv_fisher
    assert np.allclose(np.triu(l_mat, k=1), 0.0)
    assert np.max(np.abs(l_mat @ l_mat.T - f_direct)) < 1e-12

    # (b) Multi-blanked non-uniform 4^3 table (blank 2, 5, and 10 cells)
    for n_blank in (2, 5, 10):
        active = np.ones(64, dtype=bool)
        blank_idx = rng.choice(64, size=n_blank, replace=False)
        active[blank_idx] = False

        fisher = build_null_space_fisher(m, active_mask=active.reshape(4, 4, 4))
        assert fisher.active_mask.shape == (64,)
        assert np.array_equal(fisher.active_mask, active)
        assert fisher.eff_basis.shape == (64 - n_blank, fisher.effective_df)
        assert np.all(fisher.diag_var[~active] == 0.0)

        cov_primal = _primal_residual_cov(m.ravel(), active, x_primal)
        err = float(np.max(np.abs(fisher.diag_var[active] - np.diag(cov_primal))))
        assert err < 1e-12, f"n_blank={n_blank}: dual vs primal diag_var err={err}"

        # Verify full Sigma_+ matrix reconstructed via cho_solve matches primal covariance
        inv_f = la.cho_solve((fisher.chol_inv_fisher, True), np.eye(fisher.effective_df))
        sigma_dual = fisher.eff_basis @ inv_f @ fisher.eff_basis.T
        assert np.max(np.abs(sigma_dual - cov_primal)) < 1e-12


def test_oracle_fail_naive_row_slicing_fails_under_blanking() -> None:
    """Oracle-fail proof (Carbon CRITICAL-2): naive B[S_+, :] slicing gives wrong leverage & DF."""
    rng = np.random.default_rng(7)
    r = 3
    b = contrast_basis(r)
    x_primal = _primal_design_from_basis(b)
    m = rng.uniform(10.0, 50.0, size=(4, 4, 4))
    active = np.ones(64, dtype=bool)
    active[[0, 5]] = False

    fisher_exact = build_null_space_fisher(m, active_mask=active)
    cov_primal = _primal_residual_cov(m.ravel(), active, x_primal)
    exact_1_minus_h = np.diag(cov_primal) / m.ravel()[active]
    assert fisher_exact.effective_df == 25
    assert np.max(np.abs(fisher_exact.diag_var[active] / m.ravel()[active] - exact_1_minus_h)) < 1e-12

    # Naive broken estimator: slice B[active, :] without ker(B[S_0, :])
    b_naive = b[active, :]
    f_naive = b_naive.T @ (b_naive / m.ravel()[active, None])
    sigma_naive = b_naive @ la.solve(f_naive, b_naive.T, assume_a="pos")
    naive_1_minus_h = np.diag(sigma_naive) / m.ravel()[active]

    assert b_naive.shape[1] == 27  # Wrong DF (27 instead of 25)
    max_naive_err = float(np.max(np.abs(naive_1_minus_h - exact_1_minus_h)))
    assert max_naive_err > 0.10, f"Expected large naive leverage error (>0.10), got {max_naive_err}"


def test_null_space_fisher_contrast_tables_and_fibre_blanking() -> None:
    """Verify build_null_space_fisher works on C1/C3 contrast tables (4,)*r + (K,)."""
    rng = np.random.default_rng(99)
    for k_levels in (2, 3):
        shape = (4, 4, k_levels)
        b = contrast_basis_shape(shape)
        x_primal = _primal_design_from_basis(b)
        m = rng.uniform(5.0, 60.0, size=shape)

        # Full label-fibre blanking mask[word, :] = False (Carbon IMPORTANT-5)
        active = np.ones(shape, dtype=bool)
        active[0, 1, :] = False
        active_flat = active.ravel()

        fisher = build_null_space_fisher(m, active_mask=active)
        expected_df = (9 - 1) * (k_levels - 1)
        assert fisher.effective_df == expected_df
        cov_primal = _primal_residual_cov(m.ravel(), active_flat, x_primal)
        assert np.max(np.abs(fisher.diag_var[active_flat] - np.diag(cov_primal))) < 1e-12


def test_null_space_fisher_zero_df_and_zero_tol() -> None:
    m = np.full((4, 4), 10.0)
    # Blank 3 rows completely -> remaining 1 row is fixed by column sums => df = 0
    active = np.zeros((4, 4), dtype=bool)
    active[0, :] = True
    fisher = build_null_space_fisher(m, active_mask=active)
    assert fisher.effective_df == 0
    assert fisher.eff_basis.shape == (4, 0)
    assert fisher.chol_inv_fisher.shape == (0, 0)
    assert np.all(fisher.diag_var == 0.0)

    # All-zero expected table
    fisher_zero = build_null_space_fisher(np.zeros((4, 4)))
    assert fisher_zero.effective_df == 0
    assert fisher_zero.eff_basis.shape == (0, 0)
    assert fisher_zero.chol_inv_fisher.shape == (0, 0)
    assert np.all(fisher_zero.diag_var == 0.0)


# ---------------------------------------------------------------------------
# 3. Palindromic double-strand invariants (Carbon CRITICAL-1)
# ---------------------------------------------------------------------------
def test_palindromic_both_strand_df_and_variance_factors() -> None:
    expected_d_plus = {2: 6, 3: 12, 4: 45, 5: 117}
    for r, d_expected in expected_d_plus.items():
        m_unif = np.full((4,) * r, 100.0)
        fisher = build_null_space_fisher(m_unif, is_palindromic_both_strand=True)
        assert fisher.effective_df == d_expected
        assert fisher.effective_df == palindromic_sym_df(r)

    # Check exact uniform variance multipliers: 2 (self-conj), 2/3 (dH=1), 10/9 (dH=2), 8/9 (dH=3)
    # r = 2: AT (self-conj -> 2x), AC/GT (dH=2 -> 10/9x)
    m2 = np.full((4, 4), 100.0)
    f2_std = build_null_space_fisher(m2, is_palindromic_both_strand=False)
    f2_pal = build_null_space_fisher(m2, is_palindromic_both_strand=True)
    at_code = str_to_word_code("AT")
    ac_code = str_to_word_code("AC")
    assert np.isclose(f2_pal.diag_var[at_code] / f2_std.diag_var[at_code], 2.0, atol=1e-12)
    assert np.isclose(f2_pal.diag_var[ac_code] / f2_std.diag_var[ac_code], 10.0 / 9.0, atol=1e-12)

    # r = 3: AAT/ATT (dH=1 -> 2/3x)
    m3 = np.full((4, 4, 4), 100.0)
    f3_std = build_null_space_fisher(m3, is_palindromic_both_strand=False)
    f3_pal = build_null_space_fisher(m3, is_palindromic_both_strand=True)
    aat_code = str_to_word_code("AAT")
    assert np.isclose(f3_pal.diag_var[aat_code] / f3_std.diag_var[aat_code], 2.0 / 3.0, atol=1e-12)

    # r = 4: ACGT (self-conj -> 2x), ACGA/TCGT (dH=3 -> 1 + (-1/3)^3 = 26/27? Check exact!)
    # ACGA vs TCGT: pos0 A!=T, pos1 C==C, pos2 G==G, pos3 A!=T => dH = 2 -> 10/9;
    # ACGT vs ACGT: dH = 0 -> 2; AAAT vs ATTT: pos0 A==A, pos1 A!=T, pos2 A!=T, pos3 T==T => dH=2;
    # AACT vs AGTT: pos0 A==A, pos1 A!=G, pos2 C!=T, pos3 T==T => dH=2;
    # ACAA vs TTGT: pos0 A!=T, pos1 C!=T, pos2 A!=G, pos3 A!=T => dH=4 -> 1 + 1/81 = 82/81;
    # AACG vs CGTT: dH=3 (pos0 A!=C, pos1 A!=G, pos2 C!=T, pos3 G!=T => dH=4);
    # ACAT vs ATGT: pos0 A==A, pos1 C!=T, pos2 A!=G, pos3 T==T => dH=2;
    # AATG vs CATT: pos0 A!=C, pos1 A==A, pos2 T==T, pos3 G!=T => dH=2;
    # AATT (self-conj -> 2x), ACCT/AGGT: pos0 A==A, pos1 C!=G, pos2 C!=G, pos3 T==T => dH=2;
    # AAAC/GTTT: dH=4; AACA/TGTT: dH=4; ATAT (self-conj); ACAG/CTGT: pos0 A!=C, pos1 C!=T, pos2 A!=G, pos3 G!=T (dH=4);
    # ACTA/TAGT: dH=4; ATCA/TGAT: dH=4; ACCA/TGGT: dH=4; AGAT/ATCT: pos0 A==A, pos1 G!=T, pos2 A!=C, pos3 T==T (dH=2);
    # Notice: at even r, dH(a, rc(a)) is ALWAYS even (because positions pair as (j, r-1-j): either a_j == rc(a_{r-1-j}) [0 diffs] or not [2 diffs])!
    # At odd r=3, center base always differs from its complement (1 diff) + even pairs => dH in {1, 3}!
    # So at r=3, dH=3 gives 1 + (-1/3)^3 = 26/27!
    m4 = np.full((4, 4, 4, 4), 100.0)
    f4_std = build_null_space_fisher(m4, is_palindromic_both_strand=False)
    f4_pal = build_null_space_fisher(m4, is_palindromic_both_strand=True)
    acgt_code = str_to_word_code("ACGT")
    assert np.isclose(f4_pal.diag_var[acgt_code] / f4_std.diag_var[acgt_code], 2.0, atol=1e-12)
    aaa_code = str_to_word_code("AAA")  # rc = TTT, dH = 3 -> 1 + (-1/3)^3 = 26/27
    assert np.isclose(f3_pal.diag_var[aaa_code] / f3_std.diag_var[aaa_code], 26.0 / 27.0, atol=1e-12)


def test_palindromic_both_strand_orbit_blanked_sigma_identity() -> None:
    """Verify diag_var == Sigma_nom[a,a] + Sigma_nom[a,rc(a)] on skewed orbit-blanked tables."""
    rng = np.random.default_rng(55)
    for r in (2, 3, 4):
        rc = build_rc_word_perm(r)
        m = rng.uniform(5.0, 60.0, size=4**r)
        m = 0.5 * (m + m[rc])
        active = np.ones(4**r, dtype=bool)
        for c in (0, 3, 6):
            active[c] = False
            active[rc[c]] = False

        # Full-space Sigma_nom via non-palindromic build_null_space_fisher
        f_nom = build_null_space_fisher(m.reshape((4,) * r), active_mask=active, is_palindromic_both_strand=False)
        inv_f = la.cho_solve((f_nom.chol_inv_fisher, True), np.eye(f_nom.effective_df))
        sig_pos = f_nom.eff_basis @ inv_f @ f_nom.eff_basis.T
        sig_full = np.zeros((4**r, 4**r), dtype=np.float64)
        idx_p = np.flatnonzero(active)
        sig_full[np.ix_(idx_p, idx_p)] = sig_pos
        expected_diag = np.diag(sig_full) + sig_full[np.arange(4**r), rc]

        f_pal = build_null_space_fisher(m.reshape((4,) * r), active_mask=active, is_palindromic_both_strand=True)
        assert np.max(np.abs(f_pal.diag_var - expected_diag)) < 1e-12


def test_palindromic_t1_monte_carlo_mean_g2_adj_at_r2() -> None:
    """Monte Carlo verification: palindromic double-strand T1 has mean(g2_adj) ~ 6 at r=2."""
    rng = np.random.default_rng(12345)
    mask = Mask((0, 1))
    assert mask.is_palindromic
    rc = build_rc_word_perm(2)
    # Non-Chargaff forward-strand i.i.d. distribution (A!=T, C!=G): T1 must still be 2*chi^2_6
    p_base = np.array([0.30, 0.20, 0.22, 0.28])
    p_iid = np.outer(p_base, p_base).ravel()
    n_loci = 20_000
    n_reps = 400

    g2_vals = np.empty(n_reps, dtype=np.float64)
    p_vals = np.empty(n_reps, dtype=np.float64)
    for rep in range(n_reps):
        n_fwd = rng.multinomial(n_loci, p_iid)
        n_both = (n_fwd + n_fwd[rc]).reshape(4, 4)
        tbl = MaskCountTable(
            mask=mask,
            counts=n_both,
            n_windows=int(n_both.sum()),
            n_loci=n_loci,
            strand_mode="both",
        )
        m0 = _ref_ipf(n_both)
        res = test_mask_t1(tbl, m0)
        assert res.df == 6
        g2_vals[rep] = res.g2
        p_vals[rep] = res.p_value

    assert 5.3 < float(np.mean(g2_vals)) < 6.7
    assert 8.0 < float(np.var(g2_vals, ddof=1)) < 16.5
    rej_rate = float(np.mean(p_vals < 0.05))
    assert 0.025 <= rej_rate <= 0.085


def test_palindromic_aat_att_pair_blanking_vs_oracle_fail_single_cell() -> None:
    """AAT/ATT pair-blanking recovers exact delta_hat=0.4000; naive single-cell blanking is biased."""
    mask = Mask((0, 1, 2))
    assert mask.is_palindromic
    rc = build_rc_word_perm(3)
    aat = str_to_word_code("AAT")
    att = str_to_word_code("ATT")
    assert rc[aat] == att

    lam = 0.4000
    p_fwd = np.ones(64, dtype=np.float64)
    p_fwd[aat] *= math.exp(lam)
    p_fwd[att] *= math.exp(lam)
    p_fwd /= p_fwd.sum()
    n_loci = 50_000
    n_both = (n_loci * (p_fwd + p_fwd[rc])).reshape(4, 4, 4)

    tbl_both = MaskCountTable(
        mask=mask,
        counts=n_both,
        n_windows=int(round(n_both.sum())),
        n_loci=n_loci,
        strand_mode="both",
    )
    m0 = _ref_ipf(n_both)
    signed_g2_1, delta_hat, se_delta, is_bdry, m1_res = test_word_t2a(
        tbl_both, aat, m0, ipf_fn=_ref_ipf
    )
    assert not is_bdry
    assert signed_g2_1 > 0.0
    assert math.isfinite(se_delta) and se_delta > 0.0
    assert abs(delta_hat - lam) < 1e-6, f"Expected exact delta_hat=0.4000, got {delta_hat}"
    # Both AAT and ATT must be blanked in m1_res.expected
    assert m1_res.expected.ravel()[aat] == 0.0
    assert m1_res.expected.ravel()[att] == 0.0

    # Oracle-fail: naive single-cell blanking (pretending strand_mode='single') is biased by ~37%
    tbl_naive = MaskCountTable(
        mask=mask,
        counts=n_both,
        n_windows=int(round(n_both.sum())),
        n_loci=n_loci,
        strand_mode="single",
    )
    _, delta_naive, _, _, _ = test_word_t2a(tbl_naive, aat, m0, ipf_fn=_ref_ipf)
    assert abs(delta_naive - lam) > 0.10, f"Expected strong naive bias, got {delta_naive}"


def test_palindromic_se_delta_monte_carlo_self_conj_and_pair() -> None:
    """Verify exact M1 se_delta on both self-conjugate (AT) and pair (AAT/ATT) orbits."""
    rng = np.random.default_rng(777)
    for mask, word_str in ((Mask((0, 1)), "AT"), (Mask((0, 1, 2)), "AAT")):
        r = mask.order
        rc = build_rc_word_perm(r)
        code = str_to_word_code(word_str)
        p_fwd = np.ones(4**r, dtype=np.float64)
        p_fwd[code] *= math.exp(0.35)
        if rc[code] != code:
            p_fwd[rc[code]] *= math.exp(0.35)
        p_fwd /= p_fwd.sum()
        n_loci = 20_000

        # Expected-table se_delta
        n_exp = (n_loci * (p_fwd + p_fwd[rc])).reshape((4,) * r)
        tbl_exp = MaskCountTable(mask=mask, counts=n_exp, n_windows=2 * n_loci, n_loci=n_loci, strand_mode="both")
        m0_exp = _ref_ipf(n_exp)
        _, delta_true, se_pred, _, _ = test_word_t2a(tbl_exp, code, m0_exp, ipf_fn=_ref_ipf)
        assert abs(delta_true - 0.35) < 1e-6

        deltas = np.empty(250, dtype=np.float64)
        for rep in range(250):
            nf = rng.multinomial(n_loci, p_fwd)
            nb = (nf + nf[rc]).reshape((4,) * r).astype(np.float64)
            tbl = MaskCountTable(mask=mask, counts=nb, n_windows=2 * n_loci, n_loci=n_loci, strand_mode="both")
            m0 = _ref_ipf(nb, init=m0_exp.expected)
            _, dh, _, _, _ = test_word_t2a(tbl, code, m0, ipf_fn=_ref_ipf)
            deltas[rep] = dh

        ratio = float(np.std(deltas, ddof=1) / se_pred)
        assert 0.85 < ratio < 1.15, f"{word_str}: empirical SE / predicted SE = {ratio:.3f}"


def test_word_scan_table_canonical_orbits_vs_asymmetric_mask() -> None:
    # Palindromic both-strand r=2 -> 10 orbits; r=3 -> 32 orbits
    for r, n_orbits in ((2, 10), (3, 32)):
        mask = Mask(tuple(range(r)))
        counts = np.full((4,) * r, 20.0)
        tbl = MaskCountTable(mask=mask, counts=counts, n_windows=int(counts.sum()), n_loci=int(counts.sum() // 2), strand_mode="both")
        m0 = _ref_ipf(counts)
        fisher = build_null_space_fisher(m0.expected, is_palindromic_both_strand=True)
        scan = score_words_t2b(tbl, m0, fisher)
        assert len(scan) == n_orbits
        # Every returned row is a canonical representative code <= rc(code)
        rc = build_rc_word_perm(r)
        assert np.all(scan.word_code <= rc[scan.word_code])

    # Asymmetric mask {0, 1, 3} in both-strand mode keeps all 64 words
    asym_mask = Mask((0, 1, 3))
    assert not asym_mask.is_palindromic
    counts = np.full((4, 4, 4), 20.0)
    tbl_asym = MaskCountTable(mask=asym_mask, counts=counts, n_windows=1280, n_loci=640, strand_mode="both")
    m0 = _ref_ipf(counts)
    fisher = build_null_space_fisher(m0.expected, is_palindromic_both_strand=False)
    scan_asym = score_words_t2b(tbl_asym, m0, fisher)
    assert len(scan_asym) == 64


# ---------------------------------------------------------------------------
# 4. Proposal Check D, T2c <= T2a bound, and Kirkwood log-ratio
# ---------------------------------------------------------------------------
def test_check_d_single_word_spike_and_t2c_le_t2a_bound() -> None:
    lam = 0.2
    expected_g21 = {2: 48.80, 3: 36.22, 4: 26.77}
    for r, g21_ref in expected_g21.items():
        mask = Mask(tuple(range(r)))
        n_total = (4**r) * 2000.0
        p = np.ones((4,) * r, dtype=np.float64)
        p[(0,) * r] *= math.exp(lam)
        p /= p.sum()
        n = n_total * p
        tbl = MaskCountTable(
            mask=mask,
            counts=n,
            n_windows=int(round(n_total)),
            n_loci=int(round(n_total)),
            strand_mode="single",
        )
        m0 = _ref_ipf(n)
        fisher = build_null_space_fisher(m0.expected)
        scan = score_words_t2b(tbl, m0, fisher)

        signed_g2_1, delta_hat, se_delta, is_bdry, _ = test_word_t2a(tbl, 0, m0, ipf_fn=_ref_ipf)
        assert not is_bdry
        assert abs(signed_g2_1 - g21_ref) < 0.05
        assert abs(delta_hat - lam) < 1e-6
        assert se_delta > 0.0
        # T2c deviance bound strictly <= T2a G^2_1
        assert scan.deviance_bound[0] <= abs(signed_g2_1) + 1e-10

    # Check T2c <= T2a across ALL words on a random skewed r=3 table (both single and palindromic both-strand)
    rng = np.random.default_rng(314)
    rc3 = build_rc_word_perm(3)
    raw = rng.integers(5, 80, size=64).astype(np.float64)
    for strand_mode, counts in (
        ("single", raw.reshape(4, 4, 4)),
        ("both", (raw + raw[rc3]).reshape(4, 4, 4)),
    ):
        mask = Mask((0, 1, 2))
        tbl = MaskCountTable(
            mask=mask,
            counts=counts,
            n_windows=int(counts.sum()),
            n_loci=int(counts.sum()) if strand_mode == "single" else int(counts.sum()) // 2,
            strand_mode=strand_mode,
        )
        m0 = _ref_ipf(counts)
        is_pal = mask.is_palindromic and strand_mode == "both"
        fisher = build_null_space_fisher(m0.expected, is_palindromic_both_strand=is_pal)
        scan = score_words_t2b(tbl, m0, fisher)
        for row_i in range(len(scan)):
            code = int(scan.word_code[row_i])
            sg21, _, _, _, _ = test_word_t2a(tbl, code, m0, ipf_fn=_ref_ipf)
            assert scan.deviance_bound[row_i] <= abs(sg21) + 1e-8


def test_kirkwood_log_ratio_exact_formula_and_non_mle_property() -> None:
    # r = 2: log(p(x0,x1) / (p(x0) p(x1)))
    rng = np.random.default_rng(11)
    c2 = rng.integers(1, 50, size=(4, 4)).astype(np.float64)
    kw2 = kirkwood_log_ratio_all(c2, pseudocount=0.0)
    p2 = c2 / c2.sum()
    ref2 = np.log(p2 / np.outer(p2.sum(axis=1), p2.sum(axis=0)))
    assert np.max(np.abs(kw2 - ref2)) < 1e-14

    # r = 3: exact Kirkwood formula log((p123 * p1 * p2 * p3) / (p12 * p13 * p23))
    c3 = rng.integers(1, 50, size=(4, 4, 4)).astype(np.float64)
    kw3 = kirkwood_log_ratio_all(c3, pseudocount=0.5)
    p3 = (c3 + 0.5) / (c3 + 0.5).sum()
    p12 = p3.sum(axis=2, keepdims=True)
    p13 = p3.sum(axis=1, keepdims=True)
    p23 = p3.sum(axis=0, keepdims=True)
    p1 = p3.sum(axis=(1, 2), keepdims=True)
    p2_m = p3.sum(axis=(0, 2), keepdims=True)
    p3_m = p3.sum(axis=(0, 1), keepdims=True)
    ref3 = np.log((p3 * p1 * p2_m * p3_m) / (p12 * p13 * p23))
    assert np.max(np.abs(kw3 - ref3)) < 1e-14

    # Independent table has identically zero Kirkwood log-ratio
    u = np.array([0.1, 0.2, 0.3, 0.4])
    v = np.array([0.4, 0.3, 0.2, 0.1])
    w = np.array([0.25, 0.25, 0.25, 0.25])
    indep = np.einsum("i,j,k->ijk", u, v, w) * 10000.0
    assert np.max(np.abs(kirkwood_log_ratio_all(indep, pseudocount=0.0))) < 1e-14

    # Pairwise-only CpG table (Proposal Check A): u_S == 0 yet Kirkwood != 0 (proving it is not the MLE!)
    logp = np.zeros((4, 4, 4))
    for x in itertools.product(range(4), repeat=3):
        val = 0.0
        if x[0] == 1 and x[1] == 2:
            val += math.log(0.25)
        if x[1] == 1 and x[2] == 2:
            val += math.log(0.25)
        if x[0] == 1 and x[2] == 2:
            val += math.log(0.6)
        logp[x] = val
    p_cpg = np.exp(logp)
    p_cpg /= p_cpg.sum()
    kw_cpg = kirkwood_log_ratio_all(p_cpg * 1e6, pseudocount=0.0)
    assert float(np.max(np.abs(kw_cpg))) > 1e-3


# ---------------------------------------------------------------------------
# 5. Boundary cells (zero count & empty sub-margin) and warm-start parity
# ---------------------------------------------------------------------------
def test_boundary_zero_count_and_empty_submargin_safe_fallback() -> None:
    mask = Mask((0, 1, 2))
    # Case A: n_a == 0 on an otherwise positive table
    counts = np.full((4, 4, 4), 25.0)
    counts[0, 0, 0] = 0.0
    tbl = MaskCountTable(mask=mask, counts=counts, n_windows=int(counts.sum()), n_loci=int(counts.sum()), strand_mode="single")
    m0 = _ref_ipf(counts)
    sg21, dh, se, is_bdry, _ = test_word_t2a(tbl, 0, m0, ipf_fn=_ref_ipf)
    assert is_bdry is True
    assert sg21 < -10.0 and math.isfinite(sg21)
    assert math.isfinite(dh) and dh < 0.0
    assert math.isfinite(se) and se > 0.0

    # Case B: n_a > 0 is the ONLY positive entry in its (r-1)-margin slice (a=(0,0,0))
    counts_b = np.full((4, 4, 4), 20.0)
    counts_b[0, 0, :] = 0.0
    counts_b[0, 0, 0] = 15.0
    tbl_b = MaskCountTable(mask=mask, counts=counts_b, n_windows=int(counts_b.sum()), n_loci=int(counts_b.sum()), strand_mode="single")
    m0_b = _ref_ipf(counts_b)
    sg21_b, dh_b, se_b, is_bdry_b, _ = test_word_t2a(tbl_b, 0, m0_b, ipf_fn=_ref_ipf)
    assert is_bdry_b is True
    assert sg21_b > 0.0 and math.isfinite(sg21_b)
    assert math.isfinite(dh_b) and dh_b > 0.0
    assert math.isfinite(se_b) and se_b > 0.0


def test_warm_start_vs_cold_start_parity_at_peel_step_2() -> None:
    """Warm-starting M_1 from m0 matches cold-start from prior even at peel_step >= 2."""
    rng = np.random.default_rng(404)
    mask = Mask((0, 1, 2))
    prior = rng.uniform(0.5, 2.0, size=(4, 4, 4))
    prior /= prior.sum()
    counts = rng.uniform(20.0, 60.0, size=(4, 4, 4))
    counts[0, 0, 0] *= 3.0
    counts[1, 2, 3] *= 2.5

    # Simulate peel step 1 already blanked (0,0,0); now test (1,2,3) at peel step 2
    base_mask = np.ones((4, 4, 4), dtype=bool)
    base_mask[0, 0, 0] = False
    m0_step2 = _ref_ipf(counts, prior=prior, mask=base_mask)

    tbl = MaskCountTable(mask=mask, counts=counts, n_windows=int(counts.sum()), n_loci=int(counts.sum()), strand_mode="single")
    code2 = str_to_word_code("CGT")
    sg21_warm, dh_warm, se_warm, bdry_warm, m1_warm = test_word_t2a(
        tbl, code2, m0_step2, prior=prior, blank_mask=base_mask, ipf_fn=_ref_ipf
    )

    # Cold-start wrapper ignoring init
    def _cold_ipf(n, prior=None, mask=None, init=None, tol=1e-10, max_iter=2000):
        return _ref_ipf(n, prior=prior, mask=mask, init=None, tol=tol, max_iter=max_iter)

    sg21_cold, dh_cold, se_cold, bdry_cold, m1_cold = test_word_t2a(
        tbl, code2, m0_step2, prior=prior, blank_mask=base_mask, ipf_fn=_cold_ipf
    )
    assert bdry_warm == bdry_cold is False
    assert abs(sg21_warm - sg21_cold) < 1e-8
    assert abs(dh_warm - dh_cold) < 1e-8
    assert abs(se_warm - se_cold) < 1e-8
    assert m1_warm.n_iter <= m1_cold.n_iter


# ---------------------------------------------------------------------------
# 6. Sequential peeling & t2a_screen_z screening
# ---------------------------------------------------------------------------
def test_peeling_removes_hamming_neighbour_false_positives() -> None:
    """Oracle-fail + verification (S8): unpeeled flags Hamming neighbours; peeling removes them."""
    mask = Mask((0, 1, 2))
    lam = 1.5
    p = np.ones((4, 4, 4), dtype=np.float64)
    p[0, 0, 0] *= math.exp(lam)
    p /= p.sum()
    n = (64 * 2000.0) * p
    tbl = MaskCountTable(mask=mask, counts=n, n_windows=int(round(n.sum())), n_loci=int(round(n.sum())), strand_mode="single")

    # Unpeeled (max_peel = 0): Hamming-1 neighbours get strong negative shadows (p < 1e-3)
    _, scan_unpeeled, _ = scan_mask_with_peeling(
        tbl, t2a_screen_z=2.5, peel_alpha=1e-3, max_peel=0, ipf_fn=_ref_ipf
    )
    h1_codes = [c for c in range(1, 64) if sum(((c >> (2 * (2 - j))) & 3) != 0 for j in range(3)) == 1]
    assert len(h1_codes) == 9
    assert np.all(scan_unpeeled.z_score[h1_codes] < -4.0)
    assert np.all(scan_unpeeled.p_value[h1_codes] < 1e-3)

    # Peeled (max_peel = 16): ONLY AAA (code 0) is peeled; all Hamming neighbours return to null
    mask_res, scan_peeled, fisher0 = scan_mask_with_peeling(
        tbl, t2a_screen_z=2.5, peel_alpha=1e-3, max_peel=16, ipf_fn=_ref_ipf
    )
    assert mask_res.p_value < 1e-10
    assert fisher0.effective_df == 27
    assert scan_peeled.peel_step[0] == 1
    assert abs(scan_peeled.delta_hat[0] - lam) < 1e-6
    assert scan_peeled.test_kind[0] == "T2a"
    assert np.all(scan_peeled.peel_step[1:] == 0)
    assert np.max(np.abs(scan_peeled.z_score[h1_codes])) < 1e-6
    assert np.all(scan_peeled.p_value[h1_codes] > 0.99)


def test_peeling_palindromic_both_strand_two_planted_orbits() -> None:
    """Sequential peeling on palindromic both-strand table removes two unaliased spikes & shadows."""
    mask = Mask((0, 1, 2))
    rc = build_rc_word_perm(3)
    aaa = str_to_word_code("AAA")  # canonical rep of {AAA, TTT} (unaliased)
    acg = str_to_word_code("ACG")  # canonical rep of {ACG, CGT} (unaliased)
    assert aaa < rc[aaa] and acg < rc[acg]

    p_fwd = np.ones(64, dtype=np.float64)
    for c, lam in ((aaa, 1.2), (acg, 0.8)):
        p_fwd[c] *= math.exp(lam)
        p_fwd[rc[c]] *= math.exp(lam)
    p_fwd /= p_fwd.sum()
    n_loci = 80_000
    n_both = (n_loci * (p_fwd + p_fwd[rc])).reshape(4, 4, 4)
    tbl = MaskCountTable(mask=mask, counts=n_both, n_windows=2 * n_loci, n_loci=n_loci, strand_mode="both")

    mask_res, scan, fisher0 = scan_mask_with_peeling(
        tbl, t2a_screen_z=2.5, peel_alpha=1e-3, max_peel=8, ipf_fn=_ref_ipf
    )
    assert mask_res.df == 12
    assert fisher0.effective_df == 12
    assert len(scan) == 32

    row_aaa = int(np.flatnonzero(scan.word_code == aaa)[0])
    row_acg = int(np.flatnonzero(scan.word_code == acg)[0])
    assert scan.peel_step[row_aaa] == 1
    assert scan.peel_step[row_acg] == 2
    # Joint delta_hat re-estimation (P3-W6) recovers BOTH exact planted lambdas.
    assert abs(scan.delta_hat[row_aaa] - 1.2) < 1e-5
    assert abs(scan.delta_hat[row_acg] - 0.8) < 1e-5

    other = np.ones(len(scan), dtype=bool)
    other[[row_aaa, row_acg]] = False
    other_unaliased = other & (scan.alias_group < 0)
    assert np.all(scan.peel_step[other_unaliased] == 0)
    assert np.max(np.abs(scan.z_score[other_unaliased])) < 1e-5


def test_peeling_palindromic_aat_act_alias_class_no_false_sign_flip() -> None:
    """P3-C2: r=3 both-strand AAT/ATT vs ACT/AGT 2-vs-2 fibre tie emits T2a_aliased NaN."""
    mask = Mask((0, 1, 2))
    rc = build_rc_word_perm(3)
    aat = str_to_word_code("AAT")
    act = str_to_word_code("ACT")
    p_fwd = np.ones(64, dtype=np.float64)
    p_fwd[aat] *= math.exp(1.0)
    p_fwd[rc[aat]] *= math.exp(1.0)
    p_fwd /= p_fwd.sum()
    n_loci = 80_000
    n_both = (n_loci * (p_fwd + p_fwd[rc])).reshape(4, 4, 4)
    tbl = MaskCountTable(mask=mask, counts=n_both, n_windows=2 * n_loci, n_loci=n_loci, strand_mode="both")

    _, scan, _ = scan_mask_with_peeling(tbl, t2a_screen_z=2.5, peel_alpha=1e-4, max_peel=8)
    r_aat = int(np.flatnonzero(scan.word_code == aat)[0])
    r_act = int(np.flatnonzero(scan.word_code == act)[0])
    assert scan.test_kind[r_aat] == "T2a_aliased"
    assert scan.test_kind[r_act] == "T2a_aliased"
    assert scan.alias_group is not None
    assert scan.alias_group[r_aat] >= 0
    assert scan.alias_group[r_aat] == scan.alias_group[r_act]
    assert np.isfinite(scan.p_value[r_aat]) and scan.p_value[r_aat] == scan.p_value[r_act]
    assert np.isfinite(scan.delta_hat[r_aat]) and np.isfinite(scan.delta_hat[r_act])
    assert scan.unpeeled_z_score is not None and np.all(np.isfinite(scan.unpeeled_z_score))
    unaliased_rest = (scan.alias_group < 0) & (scan.peel_step == 0)
    assert float(np.max(np.abs(scan.z_score[unaliased_rest]))) < 1e-5


def test_t2a_screen_z_zero_vs_default_and_empty_table() -> None:
    rng = np.random.default_rng(88)
    mask = Mask((0, 2))
    counts = rng.integers(80, 120, size=(4, 4)).astype(np.float64)
    tbl = MaskCountTable(mask=mask, counts=counts, n_windows=int(counts.sum()), n_loci=int(counts.sum()), strand_mode="single")

    _, scan_all, _ = scan_mask_with_peeling(
        tbl, t2a_screen_z=0.0, peel_alpha=1e-6, max_peel=4, ipf_fn=_ref_ipf
    )
    assert np.all(~np.isnan(scan_all.g2_1))
    assert np.all(scan_all.test_kind == "T2a")

    _, scan_screened, _ = scan_mask_with_peeling(
        tbl, t2a_screen_z=2.5, peel_alpha=1e-6, max_peel=4, ipf_fn=_ref_ipf
    )
    unscreened = np.abs(scan_screened.z_score) < 2.5
    assert np.any(unscreened)
    assert np.all(np.isnan(scan_screened.g2_1[unscreened]))
    assert np.all(scan_screened.test_kind[unscreened] == "T2b")
    # Row materialisation works cleanly for both NaN and finite g2_1
    row0 = scan_screened.row(0, mask)
    assert row0.mask == mask

    # Empty all-zero table: no crash, non-identifiable rows emit NaN (excluded from family_size)
    tbl_empty = MaskCountTable(mask=mask, counts=np.zeros((4, 4)), n_windows=0, n_loci=0, strand_mode="single")
    m_res_e, scan_e, fisher_e = scan_mask_with_peeling(tbl_empty, ipf_fn=_ref_ipf)
    assert m_res_e.df == 0 and m_res_e.g2 == 0.0 and m_res_e.p_value == 1.0
    assert fisher_e.effective_df == 0
    assert np.all(np.isnan(scan_e.p_value))
    assert np.all(np.isnan(scan_e.z_score))
    assert np.all(scan_e.test_kind == "non_identifiable")


# ---------------------------------------------------------------------------
# 7. Optional integration test with damask.ipf.ipf (runs automatically once landed)
# ---------------------------------------------------------------------------
def test_optional_integration_with_damask_ipf() -> None:
    ipf_mod = pytest.importorskip("damask.ipf")
    # 1) Single-strand planted spike with default lazy damask.ipf.ipf resolution (ipf_fn=None)
    mask = Mask((0, 1, 2))
    p = np.ones((4, 4, 4), dtype=np.float64)
    p[0, 0, 0] *= math.exp(0.8)
    p /= p.sum()
    n = 64 * 1000.0 * p
    tbl = MaskCountTable(mask=mask, counts=n, n_windows=int(round(n.sum())), n_loci=int(round(n.sum())), strand_mode="single")
    mask_res, scan, fisher = scan_mask_with_peeling(tbl)
    assert fisher.effective_df == 27
    assert mask_res.p_value < 1e-6
    assert scan.peel_step[0] == 1
    assert abs(scan.delta_hat[0] - 0.8) < 1e-5
    assert np.all(scan.peel_step[1:] == 0)
    assert np.max(np.abs(scan.z_score[1:])) < 1e-5

    # 2) Palindromic both-strand AAT/ATT spike using damask.ipf.ipf directly
    rc = build_rc_word_perm(3)
    aat = str_to_word_code("AAT")
    p_fwd = np.ones(64, dtype=np.float64)
    p_fwd[aat] *= math.exp(0.4)
    p_fwd[rc[aat]] *= math.exp(0.4)
    p_fwd /= p_fwd.sum()
    n_both = (50_000 * (p_fwd + p_fwd[rc])).reshape(4, 4, 4)
    tbl_pal = MaskCountTable(mask=mask, counts=n_both, n_windows=100_000, n_loci=50_000, strand_mode="both")
    m0 = ipf_mod.ipf(n_both)
    sg21, dh, se, is_bdry, _ = test_word_t2a(tbl_pal, aat, m0)
    assert not is_bdry
    assert sg21 > 0.0 and se > 0.0
    assert abs(dh - 0.4) < 1e-6

    # 3) Batched C++/OpenMP ipf_batch path inside scan_mask_with_peeling matches standalone _ref_ipf
    rng = np.random.default_rng(101)
    counts4 = rng.poisson(30.0, size=(4, 4, 4, 4)).astype(np.float64)
    counts4[0, 1, 2, 3] += 40.0
    mask4 = Mask((0, 1, 3, 5))
    tbl4 = MaskCountTable(
        mask=mask4,
        counts=counts4,
        n_windows=int(counts4.sum()),
        n_loci=int(counts4.sum()),
        strand_mode="single",
    )
    m_cpp, s_cpp, _ = scan_mask_with_peeling(tbl4, t2a_screen_z=2.0, peel_alpha=1e-3, max_peel=4)
    m_ref, s_ref, _ = scan_mask_with_peeling(
        tbl4, t2a_screen_z=2.0, peel_alpha=1e-3, max_peel=4, ipf_fn=_ref_ipf
    )
    assert abs(m_cpp.g2 - m_ref.g2) < 1e-8
    assert np.array_equal(s_cpp.peel_step, s_ref.peel_step)
    assert np.array_equal(s_cpp.test_kind, s_ref.test_kind)
    assert np.max(np.abs(s_cpp.delta_hat - s_ref.delta_hat)) < 1e-8
    finite_se = ~np.isnan(s_cpp.se_delta)
    assert np.array_equal(finite_se, ~np.isnan(s_ref.se_delta))
    assert np.max(np.abs(s_cpp.se_delta[finite_se] - s_ref.se_delta[finite_se])) < 1e-8


def test_pcg_single_word_se_delta_matches_full_fisher_at_r4_and_r5() -> None:
    """Verify PCG single-word M_1 variance matches full build_null_space_fisher to < 1e-11."""
    rng = np.random.default_rng(2027)
    for r, is_pal in ((4, False), (4, True), (5, False), (5, True)):
        mask = Mask(tuple(range(r)) if is_pal else (0, 1, 3, 4, 6)[:r])
        strand = "both" if is_pal else "single"
        rc = build_rc_word_perm(r)
        raw = rng.poisson(40.0, size=4**r).astype(np.float64)
        # Plant a strong spike to stress-test PCG away from M_0
        raw[5] += 120.0
        if is_pal:
            raw = raw + raw[rc]
        counts = raw.reshape((4,) * r)
        tbl = MaskCountTable(
            mask=mask,
            counts=counts,
            n_windows=int(counts.sum()),
            n_loci=int(counts.sum()) // (2 if is_pal else 1),
            strand_mode=strand,
        )
        m0 = _ref_ipf(counts)
        fisher_m0 = build_null_space_fisher(m0.expected, is_palindromic_both_strand=is_pal)

        # With fisher_m0 (triggers PCG path since d_eff > 32 for r=4,5)
        sg1, dh1, se_pcg, b1, m1 = test_word_t2a(
            tbl, 5, m0, ipf_fn=_ref_ipf, compute_se=True, fisher_m0=fisher_m0
        )
        # Without fisher_m0 (triggers exact single-RHS dsyrk + Cholesky)
        sg2, dh2, se_chol, b2, _ = test_word_t2a(
            tbl, 5, m0, ipf_fn=_ref_ipf, compute_se=True, fisher_m0=None
        )
        # Compute_se=False skips SE but matches G^2_1 and delta_hat identically
        sg3, dh3, se_none, b3, _ = test_word_t2a(
            tbl, 5, m0, ipf_fn=_ref_ipf, compute_se=False, fisher_m0=fisher_m0
        )
        # Independent full build_null_space_fisher reference
        m_full = m1.expected.copy()
        m_full.ravel()[5] = counts.ravel()[5]
        if is_pal:
            m_full.ravel()[rc[5]] = counts.ravel()[rc[5]]
        f_ref = build_null_space_fisher(m_full, is_palindromic_both_strand=is_pal)
        scale = 2.0 if (is_pal and rc[5] == 5) else 1.0
        se_full = scale / math.sqrt(float(f_ref.diag_var[5]))

        assert not (b1 or b2 or b3)
        assert abs(sg1 - sg2) < 1e-12 and abs(sg1 - sg3) < 1e-12
        assert abs(dh1 - dh2) < 1e-12 and abs(dh1 - dh3) < 1e-12
        assert math.isnan(se_none)
        assert abs(se_pcg - se_full) / se_full < 1e-11
        assert abs(se_chol - se_full) / se_full < 1e-11


def test_loose_peel_alpha_does_not_miss_candidates() -> None:
    """Regression for [MINOR-1]: peel_alpha=0.05 (z_crit=1.96 < 2.0) peels a |z|~2.15 spike."""
    mask = Mask((0, 1))
    # Plant a mild spike yielding |z| ~ 2.15 (p ~ 0.032 < 0.05, yet |z| < t2a_screen_z=2.5)
    p = np.ones((4, 4), dtype=np.float64)
    p[0, 0] *= math.exp(0.18)
    p /= p.sum()
    n = (16 * 250.0) * p
    tbl = MaskCountTable(
        mask=mask,
        counts=n,
        n_windows=int(round(n.sum())),
        n_loci=int(round(n.sum())),
        strand_mode="single",
    )
    m0 = _ref_ipf(n)
    f0 = build_null_space_fisher(m0.expected)
    s0 = score_words_t2b(tbl, m0, f0)
    assert 1.96 < abs(s0.z_score[0]) < 2.4

    _, scan, _ = scan_mask_with_peeling(
        tbl, t2a_screen_z=2.5, peel_alpha=0.05, max_peel=4, ipf_fn=_ref_ipf
    )
    assert scan.peel_step[0] == 1
    assert scan.p_value[0] < 0.05
