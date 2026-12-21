"""Comprehensive unit, GLM-parity, edge-case, and C++-parity tests for damask.ipf."""

from __future__ import annotations

import itertools

import numpy as np
import pytest

from damask.ipf import _has_cpp_ipf, g2_statistic, ipf, ipf_batch, top_interaction


def _poisson_glm_mle(
    counts: np.ndarray,
    prior: np.ndarray | None,
    mask: np.ndarray,
    margins: tuple[tuple[int, ...], ...],
) -> tuple[np.ndarray, np.ndarray]:
    """Independent reference Poisson log-linear MLE via BFGS for small tables.

    Returns ``(expected, extrapolated_expected)`` matching the fitted ``margins``
    on active cells (``mask == True``), using ``log(prior)`` as offset.
    """
    shape = counts.shape
    ndim = counts.ndim
    n_cells = counts.size
    q = np.ones(shape, dtype=np.float64) if prior is None else np.asarray(prior, dtype=np.float64)
    offset = np.log(q.ravel())

    # Build explicit margin-indicator design matrix X
    cols: list[np.ndarray] = []
    coords = np.unravel_index(np.arange(n_cells), shape)
    for kept in margins:
        if len(kept) == 0:
            cols.append(np.ones((n_cells, 1), dtype=np.float64))
            continue
        m_shape = tuple(shape[ax] for ax in kept)
        m_size = int(np.prod(m_shape))
        keys = np.zeros(n_cells, dtype=np.int64)
        for ax in kept:
            keys = keys * shape[ax] + coords[ax]
        mat = np.zeros((n_cells, m_size), dtype=np.float64)
        mat[np.arange(n_cells), keys] = 1.0
        cols.append(mat)
    x_full = np.concatenate(cols, axis=1)

    active = mask.ravel()
    x_act = x_full[active]
    # Reduce to full column rank basis via SVD on active rows
    u, s, vt = np.linalg.svd(x_act, full_matrices=False)
    keep = s > 1e-10
    basis_full = x_full @ vt[keep].T
    basis_act = basis_full[active]
    y_act = counts.ravel()[active]
    off_act = offset[active]

    def neg_ll_and_grad(beta: np.ndarray) -> tuple[float, np.ndarray]:
        eta = off_act + basis_act @ beta
        mu = np.exp(eta)
        val = float(np.sum(mu - y_act * eta))
        grad = basis_act.T @ (mu - y_act)
        return val, grad

    # Exact damped Newton-Raphson (IRLS) for Poisson log-linear MLE to machine precision
    beta = np.zeros(basis_act.shape[1], dtype=np.float64)
    # Initial guess from log(y_act) - off_act
    beta, *_ = np.linalg.lstsq(basis_act, np.log(np.maximum(y_act, 0.5)) - off_act, rcond=None)
    for _ in range(50):
        val, grad = neg_ll_and_grad(beta)
        if float(np.max(np.abs(grad))) < 1e-11:
            break
        mu = np.exp(off_act + basis_act @ beta)
        hess = basis_act.T @ (mu[:, None] * basis_act)
        step = np.linalg.solve(hess, grad)
        alpha = 1.0
        while alpha > 1e-8:
            cand = beta - alpha * step
            cand_val, _ = neg_ll_and_grad(cand)
            if cand_val <= val + 1e-12:
                beta = cand
                break
            alpha *= 0.5
    _, final_grad = neg_ll_and_grad(beta)
    assert float(np.max(np.abs(final_grad))) < 1e-10
    eta_full = offset + basis_full @ beta
    extrap = np.exp(eta_full).reshape(shape)
    expected = np.where(mask, extrap, 0.0)
    return expected, extrap


def test_ipf_uniform_prior_and_log_potentials() -> None:
    rng = np.random.default_rng(42)
    counts = rng.integers(5, 200, size=(4, 4, 4)).astype(np.float64)

    res = ipf(counts, use_cpp=False)
    assert res.converged
    assert res.n_iter > 0
    assert not res.has_boundary_zeros
    assert not res.disconnected
    assert res.effective_df == 3 ** 3
    assert res.top_u_diff is None

    # All (r-1)-margins matched
    for ax in range(3):
        assert np.allclose(res.expected.sum(axis=ax), counts.sum(axis=ax), atol=1e-8)

    # Zero top-order interaction under uniform prior
    assert float(np.max(np.abs(top_interaction(np.log(res.expected))))) < 1e-11

    # Log-potentials shapes and exact reconstruction
    assert res.log_potentials is not None
    assert len(res.log_potentials) == 3
    assert res.log_potentials[0].shape == (1, 4, 4)
    assert res.log_potentials[1].shape == (4, 1, 4)
    assert res.log_potentials[2].shape == (4, 4, 1)

    recon = np.exp(sum(res.log_potentials))
    assert np.allclose(recon, res.expected, rtol=1e-12, atol=1e-12)
    assert np.allclose(res.extrapolated_expected, res.expected, rtol=1e-12, atol=1e-12)


def test_ipf_skewed_prior_preserves_top_interaction() -> None:
    rng = np.random.default_rng(123)
    counts = rng.gamma(shape=2.0, scale=50.0, size=(4, 4, 4))
    # Strongly skewed prior with nontrivial 3-way interaction
    raw_q = np.exp(rng.normal(0.0, 1.5, size=(4, 4, 4)))
    q = raw_q / raw_q.sum()

    res = ipf(counts, prior=q, use_cpp=False)
    assert res.converged
    assert res.top_u_diff is not None
    assert res.top_u_diff < 1e-12
    assert res.effective_df == 27
    assert not res.has_boundary_zeros
    assert not res.disconnected

    for ax in range(3):
        assert np.allclose(res.expected.sum(axis=ax), counts.sum(axis=ax), atol=1e-8)

    assert res.log_potentials is not None
    recon = q * np.exp(sum(res.log_potentials))
    assert np.allclose(recon, res.expected, rtol=1e-12, atol=1e-12)


def test_ipf_positive_margin_4x4x4_boundary_zeros() -> None:
    # Construct a 4^3 table where ALL 48 two-way margins are strictly positive (>= 10),
    # yet linear margin identity I0*J0*K0 + (1-I0)*(1-J0)*(1-K0) = 0 forces 28 cells
    # ((0,0,0) and all (i>0, j>0, k>0)) to 0 in the extended MLE.
    counts = np.zeros((4, 4, 4), dtype=np.float64)
    for i, j, k in itertools.product(range(4), repeat=3):
        n_zeros = (i == 0) + (j == 0) + (k == 0)
        if n_zeros in (1, 2):
            counts[i, j, k] = 10.0

    # Verify all 2-way margins are strictly positive
    for ax in range(3):
        assert float(counts.sum(axis=ax).min()) >= 10.0

    # Run IPF: no NaNs, forced-zero cells decay smoothly toward 0
    res = ipf(counts, max_iter=500, use_cpp=False)
    assert np.all(np.isfinite(res.expected))
    assert np.all(np.isfinite(res.extrapolated_expected))
    assert res.expected[0, 0, 0] < 0.005
    assert res.expected[1, 1, 1] < 0.005
    # Non-zero cells approach exact target 10.0
    assert np.allclose(res.expected[0, 0, 1], 10.0, atol=0.05)

    # With a looser zero_tol_factor capturing algebraic decay, boundary zeros are flagged
    res_flagged = ipf(counts, max_iter=500, zero_tol_factor=1e-3, use_cpp=False)
    assert res_flagged.has_boundary_zeros
    assert res_flagged.effective_df < 27


def test_ipf_face_and_margin_zeros_converge_without_stalling() -> None:
    # Zero margin face in 4^3: n[0, 0, :] = 0, rest strictly positive
    rng = np.random.default_rng(7)
    counts = rng.integers(10, 80, size=(4, 4, 4)).astype(np.float64)
    counts[0, 0, :] = 0.0

    res = ipf(counts, use_cpp=False)
    assert res.converged
    assert res.n_iter < 100
    assert res.has_boundary_zeros
    assert not res.disconnected
    assert np.all(res.expected[0, 0, :] == 0.0)
    assert np.all(res.extrapolated_expected[0, 0, :] == 0.0)
    # 4 cells fixed to 0 via one zero 2-margin -> drops df by 3 (since 4 cells share 1 constraint)
    assert res.effective_df == 24

    # Blanked cell whose removal leaves a zero sub-margin:
    # n[0, 0, 0] = 50 is the ONLY count in margin (0, 0, +)
    counts2 = rng.integers(10, 80, size=(4, 4, 4)).astype(np.float64)
    counts2[0, 0, :] = 0.0
    counts2[0, 0, 0] = 50.0
    mask = np.ones((4, 4, 4), dtype=bool)
    mask[0, 0, 0] = False

    res2 = ipf(counts2, mask=mask, use_cpp=False)
    assert res2.converged
    assert res2.expected[0, 0, 0] == 0.0
    # Predicted count for blanked cell from remaining active cells in (0, 0, +) is 0
    assert res2.extrapolated_expected[0, 0, 0] == 0.0
    assert np.all(np.isfinite(res2.expected))
    assert np.all(np.isfinite(res2.extrapolated_expected))


def test_ipf_single_and_multi_cell_blanking_matches_glm_mle() -> None:
    rng = np.random.default_rng(99)
    counts = rng.integers(15, 150, size=(4, 4, 4)).astype(np.float64)
    q = np.exp(rng.normal(0.0, 0.5, size=(4, 4, 4)))
    q /= q.sum()

    # Multi-cell blanking simulating peel_step >= 2 (4 blanked cells)
    blanked_cells = [(0, 0, 0), (1, 2, 3), (0, 1, 2), (3, 3, 1)]
    mask = np.ones((4, 4, 4), dtype=bool)
    for cell in blanked_cells:
        mask[cell] = False

    res = ipf(counts, prior=q, mask=mask, tol=1e-12, use_cpp=False)
    assert res.converged
    assert res.effective_df == 27 - len(blanked_cells)

    glm_exp, glm_extrap = _poisson_glm_mle(
        counts, q, mask, ((1, 2), (0, 2), (0, 1))
    )
    assert np.allclose(res.expected, glm_exp, rtol=1e-8, atol=1e-8)
    assert np.allclose(res.extrapolated_expected, glm_extrap, rtol=1e-8, atol=1e-8)
    for cell in blanked_cells:
        assert res.expected[cell] == 0.0
        assert res.extrapolated_expected[cell] > 0.0
        assert np.isclose(
            res.extrapolated_expected[cell], glm_extrap[cell], rtol=1e-8, atol=1e-8
        )


def test_ipf_warm_start_parity_and_speedup() -> None:
    rng = np.random.default_rng(2026)
    # Build a realistic strongly skewed lower-order table (strong 1-way & 2-way effects)
    # where cold-start IPF requires many iterations while warm-start from m0 converges fast.
    u01 = rng.normal(0.0, 1.4, size=(4, 4, 1))
    u02 = rng.normal(0.0, 1.4, size=(4, 1, 4))
    u12 = rng.normal(0.0, 1.4, size=(1, 4, 4))
    log_mu = u01 + u02 + u12
    q = np.exp(rng.normal(0.0, 0.4, size=(4, 4, 4)))
    q /= q.sum()
    base = q * np.exp(log_mu)
    counts = (base / base.sum()) * 10000.0
    # Add realistic sampling noise + small cell perturbation
    counts = np.maximum(1.0, counts + rng.normal(0.0, np.sqrt(counts) * 0.2))
    counts[0, 0, 0] *= 1.15

    # Step 0: unblanked fit M0
    m0 = ipf(counts, prior=q, tol=1e-11, use_cpp=False)
    assert m0.converged

    # Step 1: blank orbit (2 cells), compare cold start vs warm start from m0.expected
    mask1 = np.ones((4, 4, 4), dtype=bool)
    mask1[0, 0, 0] = False
    mask1[3, 3, 3] = False

    m1_cold = ipf(counts, prior=q, mask=mask1, init=None, tol=1e-11, use_cpp=False)
    m1_warm = ipf(counts, prior=q, mask=mask1, init=m0.expected, tol=1e-11, use_cpp=False)

    assert m1_cold.converged and m1_warm.converged
    assert m1_warm.n_iter < m1_cold.n_iter
    assert np.allclose(m1_warm.expected, m1_cold.expected, rtol=1e-10, atol=1e-10)
    assert np.allclose(
        m1_warm.extrapolated_expected,
        m1_cold.extrapolated_expected,
        rtol=1e-10,
        atol=1e-10,
    )

    # Step 2 (peel_step=2): blank another cell; warm-starting from m1_warm.extrapolated_expected
    # preserves extrapolated predictions on ALL blanked cells (old and new).
    mask2 = mask1.copy()
    mask2[1, 2, 0] = False
    m2_cold = ipf(counts, prior=q, mask=mask2, init=None, tol=1e-11, use_cpp=False)
    m2_warm = ipf(
        counts,
        prior=q,
        mask=mask2,
        init=m1_warm.extrapolated_expected,
        tol=1e-11,
        use_cpp=False,
    )
    assert m2_cold.converged and m2_warm.converged
    assert m2_warm.n_iter < m2_cold.n_iter
    assert np.allclose(m2_warm.expected, m2_cold.expected, rtol=1e-10, atol=1e-10)
    assert np.allclose(
        m2_warm.extrapolated_expected,
        m2_cold.extrapolated_expected,
        rtol=1e-10,
        atol=1e-10,
    )


def test_ipf_c3_k3_full_fibre_blanking_and_rungs_1_to_3() -> None:
    rng = np.random.default_rng(314)
    # r = 3, K = 3 contrast table: shape (4, 4, 4, 3)
    counts = rng.integers(10, 100, size=(4, 4, 4, 3)).astype(np.float64)
    # Plant differential 3-way interaction on word a=(0,1,2) across K=3 classes
    counts[0, 1, 2, 0] *= 2.2
    counts[0, 1, 2, 2] *= 0.5

    rung1 = ((3,), (0, 1, 2))
    rung2 = ((0, 3), (1, 3), (2, 3), (0, 1, 2))
    rung3 = None  # all 3-subsets

    # Check full-support effective_df for Rungs 1, 2, 3
    m0_r1 = ipf(counts, margins=rung1, tol=1e-11, use_cpp=False)
    m0_r2 = ipf(counts, margins=rung2, tol=1e-11, use_cpp=False)
    m0_r3 = ipf(counts, margins=rung3, tol=1e-11, use_cpp=False)

    assert m0_r1.converged and m0_r2.converged and m0_r3.converged
    assert m0_r1.effective_df == (64 - 1) * 2
    assert m0_r2.effective_df == (64 - 1 - 9) * 2
    assert m0_r3.effective_df == 27 * 2

    # Full-fibre blanking mask[a, :] = False drops df by K - 1 = 2 on EVERY rung
    mask = np.ones_like(counts, dtype=bool)
    mask[0, 1, 2, :] = False

    m1_r1 = ipf(counts, mask=mask, margins=rung1, init=m0_r1.expected, tol=1e-11, use_cpp=False)
    m1_r2 = ipf(counts, mask=mask, margins=rung2, init=m0_r2.expected, tol=1e-11, use_cpp=False)
    m1_r3 = ipf(counts, mask=mask, margins=rung3, init=m0_r3.expected, tol=1e-11, use_cpp=False)

    assert m1_r1.converged and m1_r2.converged and m1_r3.converged
    assert m0_r1.effective_df - m1_r1.effective_df == 2
    assert m0_r2.effective_df - m1_r2.effective_df == 2
    assert m0_r3.effective_df - m1_r3.effective_df == 2

    # Nested deviance ordering: G^2(Rung 1) >= G^2(Rung 2) >= G^2(Rung 3)
    g2_r1 = g2_statistic(counts, m0_r1.expected)
    g2_r2 = g2_statistic(counts, m0_r2.expected)
    g2_r3 = g2_statistic(counts, m0_r3.expected)
    assert g2_r1 >= g2_r2 - 1e-8 >= g2_r3 - 1e-8

    # Verify exact parity against Poisson GLM on smaller (4, 4, 3) K=3 full-fibre blanking
    c_small = rng.integers(15, 120, size=(4, 4, 3)).astype(np.float64)
    c_small[0, 1, 0] *= 2.5
    mask_small = np.ones_like(c_small, dtype=bool)
    mask_small[0, 1, :] = False

    m0_s = ipf(c_small, tol=1e-12, use_cpp=False)
    m1_s = ipf(c_small, mask=mask_small, init=m0_s.expected, tol=1e-12, use_cpp=False)
    m1_s_cold = ipf(c_small, mask=mask_small, tol=1e-12, use_cpp=False)
    assert m1_s.n_iter <= m1_s_cold.n_iter

    glm_exp, glm_extrap = _poisson_glm_mle(
        c_small, None, mask_small, ((1, 2), (0, 2), (0, 1))
    )
    assert np.allclose(m1_s.expected, glm_exp, rtol=1e-8, atol=1e-8)

    # Pooled word potential alpha_L(a) has 0/0 arbitrary gauge, but differential
    # contrast log-odds across labels l vs l' are gauge-invariant and exact!
    for ell in (1, 2):
        ipf_log_or = np.log(c_small[0, 1, ell] / c_small[0, 1, 0]) - np.log(
            m1_s.extrapolated_expected[0, 1, ell] / m1_s.extrapolated_expected[0, 1, 0]
        )
        cold_log_or = np.log(c_small[0, 1, ell] / c_small[0, 1, 0]) - np.log(
            m1_s_cold.extrapolated_expected[0, 1, ell]
            / m1_s_cold.extrapolated_expected[0, 1, 0]
        )
        glm_log_or = np.log(c_small[0, 1, ell] / c_small[0, 1, 0]) - np.log(
            glm_extrap[0, 1, ell] / glm_extrap[0, 1, 0]
        )
        assert np.isclose(ipf_log_or, cold_log_or, rtol=1e-10, atol=1e-10)
        assert np.isclose(ipf_log_or, glm_log_or, rtol=1e-8, atol=1e-8)

    # Exact G^2_1 LR statistic matches GLM
    m1_filled = m1_s.expected.copy()
    m1_filled[0, 1, :] = c_small[0, 1, :]
    glm_filled = glm_exp.copy()
    glm_filled[0, 1, :] = c_small[0, 1, :]
    g2_ipf = g2_statistic(c_small, m0_s.expected) - g2_statistic(c_small, m1_filled)
    g2_glm = g2_statistic(c_small, m0_s.expected) - g2_statistic(c_small, glm_filled)
    assert np.isclose(g2_ipf, g2_glm, rtol=1e-8, atol=1e-8)


def test_ipf_disconnected_and_zero_table() -> None:
    # 1. Block-diagonal 4x4 table with structural-zero mask -> 2 disconnected components
    block2d = np.zeros((4, 4), dtype=np.float64)
    block2d[:2, :2] = [[10.0, 20.0], [15.0, 25.0]]
    block2d[2:, 2:] = [[30.0, 12.0], [18.0, 40.0]]
    mask2d = block2d > 0.0
    res2d = ipf(block2d, mask=mask2d, use_cpp=False)
    assert res2d.converged
    assert res2d.disconnected
    assert not res2d.has_boundary_zeros
    # Each 2x2 block has 1 df -> total 2 df
    assert res2d.effective_df == 2

    # 2. Unmasked block-diagonal 4x4x4 table -> zero cross-block 2-margins disconnect blocks
    rng = np.random.default_rng(13)
    block3d = np.zeros((4, 4, 4), dtype=np.float64)
    block3d[:2, :2, :2] = rng.integers(10, 50, size=(2, 2, 2))
    block3d[2:, 2:, 2:] = rng.integers(10, 50, size=(2, 2, 2))
    res3d = ipf(block3d, use_cpp=False)
    assert res3d.converged
    assert res3d.disconnected
    assert res3d.has_boundary_zeros
    # Each 2x2x2 block has 1 df -> total 2 df
    assert res3d.effective_df == 2

    # 3. All-zero table handled without division by zero or NaN
    zeros = np.zeros((4, 4), dtype=np.float64)
    res_z = ipf(zeros, use_cpp=False)
    assert res_z.converged
    assert res_z.n_iter == 0
    assert np.all(res_z.expected == 0.0)
    assert np.all(res_z.extrapolated_expected == 0.0)
    assert res_z.effective_df == 0


def test_g2_statistic_guards_and_identities() -> None:
    # Exact 0 when obs == exp (including zeros)
    obs = np.array([0.0, 10.0, 25.0, 0.0])
    exp = np.array([0.0, 10.0, 25.0, 0.0])
    assert g2_statistic(obs, exp) == 0.0

    # 0 * log(0 / m) = 0 with matching totals
    obs2 = np.array([0.0, 10.0])
    exp2 = np.array([2.0, 8.0])
    assert np.isclose(g2_statistic(obs2, exp2), 2.0 * 10.0 * np.log(10.0 / 8.0), rtol=1e-13)

    # +inf when obs > 0 and exp <= 0
    assert np.isinf(g2_statistic(np.array([1.0, 5.0]), np.array([0.0, 5.0])))

    # Single-cell Poisson deviance (unequal totals) stays non-negative
    assert np.isclose(
        g2_statistic(np.array([10.0]), np.array([12.0])),
        2.0 * (10.0 * np.log(10.0 / 12.0) - (10.0 - 12.0)),
        rtol=1e-13,
    )

    with pytest.raises(ValueError):
        g2_statistic(np.array([-1.0, 2.0]), np.array([1.0, 2.0]))
    with pytest.raises(ValueError):
        g2_statistic(np.array([1.0, 2.0]), np.array([1.0]))


def test_ipf_batch_matches_single_ipf_across_modes() -> None:
    rng = np.random.default_rng(77)
    batch_size = 8
    counts_batch = rng.integers(10, 120, size=(batch_size, 4, 4, 4)).astype(np.float64)
    priors_batch = np.exp(rng.normal(0.0, 0.4, size=(batch_size, 4, 4, 4)))
    priors_batch /= priors_batch.sum(axis=(1, 2, 3), keepdims=True)
    masks_batch = np.ones((batch_size, 4, 4, 4), dtype=bool)
    for b in range(batch_size):
        masks_batch[b, b % 4, (b + 1) % 4, (b + 2) % 4] = False

    exp_b, extrap_b, conv_b, nit_b = ipf_batch(
        counts_batch,
        priors_batch=priors_batch,
        masks_batch=masks_batch,
        tol=1e-11,
        use_cpp=False,
    )
    assert exp_b.shape == counts_batch.shape
    assert extrap_b.shape == counts_batch.shape
    assert conv_b.dtype == np.bool_ and np.all(conv_b)
    assert nit_b.dtype == np.int32 and np.all(nit_b > 0)

    for b in range(batch_size):
        single = ipf(
            counts_batch[b],
            prior=priors_batch[b],
            mask=masks_batch[b],
            tol=1e-11,
            use_cpp=False,
        )
        assert np.allclose(exp_b[b], single.expected, rtol=1e-13, atol=1e-13)
        assert np.allclose(
            extrap_b[b], single.extrapolated_expected, rtol=1e-13, atol=1e-13
        )
        assert conv_b[b] == single.converged
        assert nit_b[b] == single.n_iter

    # Empty batch edge case
    e0, x0, c0, n0 = ipf_batch(np.empty((0, 4, 4), dtype=np.float64), use_cpp=False)
    assert e0.shape == (0, 4, 4) and x0.shape == (0, 4, 4)
    assert c0.shape == (0,) and n0.shape == (0,)


@pytest.mark.skipif(
    not _has_cpp_ipf(),
    reason="damask._core does not yet expose ipf_single/ipf_batch (pre-link)",
)
def test_ipf_cpp_vs_numpy_parity() -> None:
    rng = np.random.default_rng(555)

    # 1. Single-table skewed prior + multi-blanking (single-sum-axis fast path)
    counts = rng.integers(5, 200, size=(4, 4, 4, 4)).astype(np.float64)
    prior = np.exp(rng.normal(0.0, 0.5, size=(4, 4, 4, 4)))
    prior /= prior.sum()
    mask = np.ones((4, 4, 4, 4), dtype=bool)
    mask[0, 1, 2, 3] = False
    mask[3, 2, 1, 0] = False

    res_py = ipf(counts, prior=prior, mask=mask, tol=1e-11, use_cpp=False)
    res_cpp = ipf(counts, prior=prior, mask=mask, tol=1e-11, use_cpp=True)

    assert res_py.converged == res_cpp.converged
    assert np.allclose(res_py.expected, res_cpp.expected, rtol=1e-11, atol=1e-11)
    assert np.allclose(
        res_py.extrapolated_expected,
        res_cpp.extrapolated_expected,
        rtol=1e-11,
        atol=1e-11,
    )
    assert res_py.log_potentials is not None and res_cpp.log_potentials is not None
    for a_py, a_cpp in zip(res_py.log_potentials, res_cpp.log_potentials):
        assert np.allclose(a_py, a_cpp, rtol=1e-11, atol=1e-11)

    # 2. Custom multi-axis margins (Rung 1 & Rung 2 on (4, 4, 4, 3) with fibre blanking)
    c_k3 = rng.integers(10, 100, size=(4, 4, 4, 3)).astype(np.float64)
    m_k3 = np.ones_like(c_k3, dtype=bool)
    m_k3[1, 1, 1, :] = False
    for margins in (((3,), (0, 1, 2)), ((0, 3), (1, 3), (2, 3), (0, 1, 2))):
        r_py = ipf(c_k3, mask=m_k3, margins=margins, tol=1e-11, use_cpp=False)
        r_cpp = ipf(c_k3, mask=m_k3, margins=margins, tol=1e-11, use_cpp=True)
        assert r_py.converged == r_cpp.converged
        assert np.allclose(r_py.expected, r_cpp.expected, rtol=1e-11, atol=1e-11)
        assert np.allclose(
            r_py.extrapolated_expected,
            r_cpp.extrapolated_expected,
            rtol=1e-11,
            atol=1e-11,
        )

    # 3. Batched OpenMP path vs NumPy across 16 blanked tables with broadcast init
    counts_b = np.broadcast_to(counts[None, ...], (16, 4, 4, 4, 4)).copy()
    masks_b = np.ones((16, 4, 4, 4, 4), dtype=bool)
    for b in range(16):
        masks_b[b, b // 4, b % 4, 0, 1] = False

    e_py, x_py, c_py, n_py = ipf_batch(
        counts_b, priors_batch=prior, masks_batch=masks_b, tol=1e-11, use_cpp=False
    )
    e_cpp, x_cpp, c_cpp, n_cpp = ipf_batch(
        counts_b, priors_batch=prior, masks_batch=masks_b, tol=1e-11, use_cpp=True
    )
    assert np.array_equal(c_py, c_cpp)
    assert np.allclose(e_py, e_cpp, rtol=1e-11, atol=1e-11)
    assert np.allclose(x_py, x_cpp, rtol=1e-11, atol=1e-11)
    assert np.all(np.abs(n_py - n_cpp) <= 1)


def test_ipf_compute_diagnostics_false_fast_path() -> None:
    rng = np.random.default_rng(808)
    counts = rng.integers(10, 150, size=(4, 4, 4, 4)).astype(np.float64)
    prior = np.exp(rng.normal(0.0, 0.3, size=(4, 4, 4, 4)))
    prior /= prior.sum()
    mask = np.ones((4, 4, 4, 4), dtype=bool)
    mask[0, 1, 2, 3] = False
    mask[3, 2, 1, 0] = False

    r_full = ipf(counts, prior=prior, mask=mask, tol=1e-10, compute_diagnostics=True)
    r_fast = ipf(counts, prior=prior, mask=mask, tol=1e-10, compute_diagnostics=False)

    assert r_fast.converged == r_full.converged
    assert r_fast.n_iter == r_full.n_iter
    assert r_fast.has_boundary_zeros == r_full.has_boundary_zeros
    assert r_fast.effective_df == r_full.effective_df
    assert r_fast.disconnected is False
    assert r_fast.top_u_diff is None
    assert np.array_equal(r_fast.expected, r_full.expected)
    assert np.array_equal(r_fast.extrapolated_expected, r_full.extrapolated_expected)

    # On an unblanked table with prior, compute_diagnostics=True populates top_u_diff
    # while compute_diagnostics=False leaves it None.
    r_u_full = ipf(counts, prior=prior, tol=1e-10, compute_diagnostics=True)
    r_u_fast = ipf(counts, prior=prior, tol=1e-10, compute_diagnostics=False)
    assert r_u_full.top_u_diff is not None and r_u_full.top_u_diff < 1e-11
    assert r_u_fast.top_u_diff is None
    assert np.array_equal(r_u_fast.expected, r_u_full.expected)

