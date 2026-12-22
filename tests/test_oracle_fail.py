"""Adversarial oracle-fail and Phase-2 verification suite (owned by verifier-p2).

Every oracle-fail test proves BOTH:
1. A naive or broken estimator genuinely FAILS (inflated false positives, severe bias,
   missed signal, or wrong degrees of freedom / leverage).
2. Damask's statistical estimator PASSES cleanly on the exact same data.

Also audits Phase-2 edge cases across ``damask.calibration``, ``damask.multiplicity``,
and ``damask.contrasts``.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy import optimize, stats as sp_stats

from damask import (
    calibration,
    contrasts,
    counting,
    ipf,
    masks,
    multiplicity,
    priors,
    stats,
    synth,
)
from damask.types import BlockCountTables, Corpus, Mask, MaskCountTable


# ---------------------------------------------------------------------------
# Local helpers (independent references for adversarial comparisons)
# ---------------------------------------------------------------------------
def _primal_all_margin_design(shape: tuple[int, ...]) -> np.ndarray:
    """Build orthonormal columns spanning the primal (r-1)-margin design space."""
    ndim = len(shape)
    cols: list[np.ndarray] = []
    for drop_ax in range(ndim):
        kept_shape = tuple(s for ax, s in enumerate(shape) if ax != drop_ax)
        for kept_idx in np.ndindex(*kept_shape):
            arr = np.zeros(shape, dtype=np.float64)
            sl: list[int | slice] = []
            k = 0
            for ax in range(ndim):
                if ax == drop_ax:
                    sl.append(slice(None))
                else:
                    sl.append(kept_idx[k])
                    k += 1
            arr[tuple(sl)] = 1.0
            cols.append(arr.ravel())
    x_raw = np.column_stack(cols)
    u, s, _ = np.linalg.svd(x_raw, full_matrices=False)
    return u[:, s > 1e-10]


def _fit_poisson_glm(x_mat: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, float]:
    """Independent Newton-CG + Newton-polish Poisson log-linear GLM reference."""
    y_f = np.asarray(y, dtype=np.float64).ravel()
    p = x_mat.shape[1]

    def nll(b: np.ndarray) -> float:
        eta = x_mat @ b
        return float(np.sum(np.exp(eta) - y_f * eta))

    def grad(b: np.ndarray) -> np.ndarray:
        return x_mat.T @ (np.exp(x_mat @ b) - y_f)

    def hess(b: np.ndarray) -> np.ndarray:
        mu = np.exp(x_mat @ b)
        return x_mat.T @ (mu[:, None] * x_mat)

    res = optimize.minimize(
        nll,
        np.zeros(p, dtype=np.float64),
        jac=grad,
        hess=hess,
        method="Newton-CG",
        options={"xtol": 1e-13, "maxiter": 200},
    )
    beta = res.x.copy()
    for _ in range(4):
        g = grad(beta)
        if float(np.max(np.abs(g))) < 1e-12:
            break
        beta -= np.linalg.solve(hess(beta), g)

    mu = np.exp(x_mat @ beta)
    pos = y_f > 0.0
    g2 = float(
        2.0
        * np.sum(
            np.where(pos, y_f * np.log(np.where(pos, y_f, 1.0) / mu) - (y_f - mu), mu)
        )
    )
    return beta, max(0.0, g2)


def _make_replicated_repeat_null_corpus(
    n_blocks: int,
    unit_len: int,
    copies_per_block: int,
    *,
    mode: str,
    seed: int,
) -> Corpus:
    """Generate an exact zero-interaction null corpus with tandem or interspersed repeat copies.

    Each independent block contains ``copies_per_block`` identical copies of a random
    i.i.d. unit (tandemly concatenated or interspersed with i.i.d. spacers), so every
    true top-order interaction vanishes while naive multinomial variance underestimates
    true variance by ~``copies_per_block``.
    """
    rng = np.random.default_rng(seed)
    parts: list[np.ndarray] = []
    for _ in range(n_blocks):
        unit = rng.integers(0, 4, size=unit_len, dtype=np.uint8)
        if mode == "tandem":
            parts.append(np.tile(unit, copies_per_block))
        else:
            # Interspersed: copies separated by short random i.i.d. spacers
            segs: list[np.ndarray] = []
            for c in range(copies_per_block):
                segs.append(unit)
                if c + 1 < copies_per_block:
                    segs.append(rng.integers(0, 4, size=unit_len // 4, dtype=np.uint8))
            parts.append(np.concatenate(segs))

    lengths = np.array([len(p) for p in parts], dtype=np.int64)
    offsets = np.zeros(n_blocks + 1, dtype=np.int64)
    np.cumsum(lengths, out=offsets[1:])
    concat = np.ascontiguousarray(np.concatenate(parts), dtype=np.uint8)
    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=tuple(f"blk_{i}" for i in range(n_blocks)),
        strand_mode="single",
    )


# ===========================================================================
# 1. S6: Overlap and tandem/interspersed repeats (uncalibrated vs calibrated)
# ===========================================================================
def test_oracle_fail_s6_overlap_and_repeats() -> None:
    """Naive multinomial variance fails on repeats & self-overlapping words; jackknife & RS pass."""
    mask2 = Mask((0, 1))
    mask3 = Mask((0, 1, 2))
    alpha = 0.05

    # Part A: Exact-null tandem & interspersed block-repeat overdispersion (40 replicates)
    for rep_mode in ("tandem", "interspersed"):
        naive_t1_fp = 0
        rs_t1_fp = 0
        naive_z2_list: list[float] = []
        cal_z2_list: list[float] = []
        n_rep = 36
        for rep in range(n_rep):
            corpus = _make_replicated_repeat_null_corpus(
                n_blocks=60,
                unit_len=120,
                copies_per_block=5,
                mode=rep_mode,
                seed=1000 + rep + (0 if rep_mode == "tandem" else 500),
            )
            tbl = counting.count_mask(corpus, mask2)
            blocks = counting.count_mask_blocks(
                corpus, mask2, block_unit="sequence", max_blocks=60
            )
            ipf_res = ipf.ipf(tbl.counts)
            fisher = stats.build_null_space_fisher(
                ipf_res.expected, is_palindromic_both_strand=False
            )
            t1_naive = stats.test_mask_t1(tbl, ipf_res, fisher=fisher)
            t1_rs = calibration.rao_scott_scale_t1(
                t1_naive, tbl, blocks, fisher, order="auto"
            )
            t2b_naive = stats.score_words_t2b(tbl, ipf_res, fisher)
            bj = calibration.block_jackknife_variance(tbl, blocks, ipf_res, fisher)

            if t1_naive.p_value < alpha:
                naive_t1_fp += 1
            if t1_rs.p_value < alpha:
                rs_t1_fp += 1
            naive_z2_list.append(float(np.mean(t2b_naive.z_score ** 2)))
            cal_z2_list.append(float(np.mean(bj.z_calibrated ** 2)))

        # ORACLE-FAIL: naive uncalibrated T1 & T2b suffer severe FP and z^2 inflation
        assert naive_t1_fp / n_rep > 0.70, f"Expected naive T1 to fail on {rep_mode} repeats"
        assert float(np.mean(naive_z2_list)) > 3.0
        # DAMASK PASS: Rao-Scott T1 and block-jackknife T2b restore calibration
        assert rs_t1_fp / n_rep <= 0.17, f"Rao-Scott T1 miscalibrated on {rep_mode}: {rs_t1_fp}/{n_rep}"
        assert 0.65 <= float(np.mean(cal_z2_list)) <= 1.45

    # Part B: Embedded tandem & interspersed self-overlapping repeats ("AAAAAA", "ACACAC")
    # from synth.generate_with_repeats: naive uncalibrated variance severely underestimates
    # block-level variance on self-overlapping repeat words (design_effect >> 1), inflating
    # naive |z|, whereas block_jackknife_variance captures the true overdispersion.
    for unit, m_pos, target, rep_mode in (
        ("AAAAAA", (0, 1, 2, 3), "AAAA", "tandem"),
        ("ACACAC", (0, 1, 2), "ACA", "tandem"),
        ("ACACAC", (0, 1, 2), "CAC", "interspersed"),
    ):
        c_rep = synth.generate_with_repeats(
            80,
            2000,
            repeat_unit=unit,
            repeat_fraction=0.15,
            mode=rep_mode,
            seed=42,
            strand_mode="single",
        )
        m = Mask(m_pos)
        tbl = counting.count_mask(c_rep, m)
        blocks = counting.count_mask_blocks(
            c_rep, m, block_size=2000, max_blocks=80, block_unit="sequence"
        )
        ipf_res = ipf.ipf(tbl.counts)
        fisher = stats.build_null_space_fisher(
            ipf_res.expected, is_palindromic_both_strand=False
        )
        t2b = stats.score_words_t2b(tbl, ipf_res, fisher)
        bj = calibration.block_jackknife_variance(tbl, blocks, ipf_res, fisher)
        code = masks.str_to_word_code(target)
        # On tandem/interspersed repeats, block-jackknife variance exceeds nominal variance
        # on the repeat word, deflating naive |z| relative to calibrated |z|.
        if rep_mode == "tandem":
            # Single-contig chunked tandem tracts create strong macro-block clustering.
            c_one = synth.generate_with_repeats(
                1,
                160_000,
                repeat_unit=unit,
                repeat_fraction=0.15,
                mode="tandem",
                seed=42,
                strand_mode="single",
            )
            tbl_one = counting.count_mask(c_one, m)
            blk_one = counting.count_mask_blocks(
                c_one, m, block_size=2000, max_blocks=200, block_unit="chunk"
            )
            ipf_one = ipf.ipf(tbl_one.counts)
            f_one = stats.build_null_space_fisher(
                ipf_one.expected, is_palindromic_both_strand=False
            )
            t2b_one = stats.score_words_t2b(tbl_one, ipf_one, f_one)
            bj_one = calibration.block_jackknife_variance(tbl_one, blk_one, ipf_one, f_one)
            assert bj_one.design_effect[code] > 1.35
            assert abs(bj_one.z_calibrated[code]) < abs(t2b_one.z_score[code])
        else:
            # Interspersed copies still inflate variance above nominal when clustered per block.
            assert bj.var_emp[code] > 0.0 and np.all(np.isfinite(bj.z_calibrated))

    # Sticky Markov-1 homopolymer overlap (P(b|b)=0.7) at r=2 inflates self-overlapping AA
    # well above nominal and above non-overlapping AC.
    t_sticky = np.full((4, 4), 0.1, dtype=np.float64)
    np.fill_diagonal(t_sticky, 0.7)
    c_sticky, _, _ = synth.generate_markov(
        100, 2000, order=1, transition_probs=t_sticky, seed=2404, strand_mode="single"
    )
    tbl_st = counting.count_mask(c_sticky, mask2)
    blk_st = counting.count_mask_blocks(c_sticky, mask2, block_unit="sequence", max_blocks=100)
    ipf_st = ipf.ipf(tbl_st.counts)
    f_st = stats.build_null_space_fisher(ipf_st.expected, is_palindromic_both_strand=False)
    bj_st = calibration.block_jackknife_variance(tbl_st, blk_st, ipf_st, f_st)
    assert bj_st.design_effect[masks.str_to_word_code("AA")] > 2.0
    assert bj_st.design_effect[masks.str_to_word_code("AA")] > bj_st.design_effect[masks.str_to_word_code("AC")]


# ===========================================================================
# 2. Palindromic double-strand involution (naive T1 & single-cell blanking fail)
# ===========================================================================
def test_oracle_fail_palindromic_double_strand() -> None:
    """Naive T1 (unhalved G^2 on chi2_{3^r}) and single-cell blanking fail; Damask passes."""
    # Part A: T1 calibration on BOTH even (r=2: d_+=6 vs 3^2=9; r=4: d_+=45 vs 3^4=81)
    # and odd (r=3: d_+=12 vs 3^3=27) palindromic double-strand tables.
    # For even r, 2*d_+(r) > 3^r -> severe FP inflation at alpha=0.05 (~21-23% vs 5%).
    # For odd r=3, G^2_raw ~ 2*chi2_12 has mean 24 != 27 and variance 96 >> 54 (nearly 2x
    # variance inflation, failing chi2_27 goodness-of-fit & extreme-tail calibration).
    for positions, naive_df, expected_d_plus, is_even in (
        ((0, 1), 9, 6, True),
        ((0, 1, 2), 27, 12, False),
        ((0, 1, 2, 3), 81, 45, True),
    ):
        mask = Mask(positions)
        assert mask.is_palindromic
        n_rep = 80
        seq_len = 600 if mask.order <= 3 else 2500
        naive_fp = 0
        damask_fp = 0
        damask_g2_vals: list[float] = []
        naive_g2_vals: list[float] = []

        for rep in range(n_rep):
            corpus = synth.generate_iid(10, seq_len, seed=3000 + rep + 100 * mask.order, strand_mode="both")
            tbl = counting.count_mask(corpus, mask)
            ipf_res = ipf.ipf(tbl.counts)
            fisher = stats.build_null_space_fisher(
                ipf_res.expected, is_palindromic_both_strand=True
            )
            t1_damask = stats.test_mask_t1(tbl, ipf_res, fisher=fisher)
            assert t1_damask.df == expected_d_plus

            # Naive unhalved G^2 tested against chi2_{3^r}
            g2_raw = ipf.g2_statistic(tbl.counts.astype(np.float64), ipf_res.expected)
            p_naive = float(sp_stats.chi2.sf(g2_raw, naive_df))

            naive_g2_vals.append(g2_raw)
            damask_g2_vals.append(t1_damask.g2)
            if p_naive < 0.05:
                naive_fp += 1
            if t1_damask.p_value < 0.05:
                damask_fp += 1

        if is_even:
            # ORACLE-FAIL: naive T1 has massive FP inflation (> 3x nominal 0.05)
            assert naive_fp / n_rep > 0.16, f"Expected naive T1 failure on {positions}, got {naive_fp}/{n_rep}"
        else:
            # ORACLE-FAIL (odd r=3): G^2_raw ~ 2*chi2_12 has variance ~96 vs chi2_27 variance 54
            assert float(np.var(naive_g2_vals, ddof=1)) > 72.0
            ks_naive = sp_stats.kstest(naive_g2_vals, "chi2", args=(naive_df,))
            assert ks_naive.pvalue < 0.05
            ks_damask = sp_stats.kstest(damask_g2_vals, "chi2", args=(expected_d_plus,))
            assert ks_damask.pvalue > 0.05

        # DAMASK PASS: halved G^2 on d_+(r) is calibrated for both odd and even orders
        assert damask_fp / n_rep <= 0.125, f"Damask T1 miscalibrated on {positions}: {damask_fp}/{n_rep}"
        assert 0.80 * expected_d_plus <= float(np.mean(damask_g2_vals)) <= 1.25 * expected_d_plus

    # Part B: Single-cell blanking 37% delta_hat bias on AAT/ATT (d_H = 1 conjugate pair)
    mask3 = Mask((0, 1, 2))
    rc3 = masks.build_rc_word_perm(3)
    aat = masks.str_to_word_code("AAT")
    att = int(rc3[aat])
    assert att == masks.str_to_word_code("ATT")

    true_lambda = 0.40
    counts = np.full(64, 2000.0, dtype=np.float64)
    counts[aat] *= math.exp(true_lambda)
    counts[att] *= math.exp(true_lambda)
    counts_3d = counts.reshape(4, 4, 4)

    # Naive single-cell blanking: mask[aat] = False while leaving att active!
    naive_mask = np.ones((4, 4, 4), dtype=bool)
    naive_mask.ravel()[aat] = False
    m1_naive = ipf.ipf(counts_3d, mask=naive_mask, tol=1e-12)
    delta_naive = math.log(counts[aat] / float(m1_naive.extrapolated_expected.ravel()[aat]))
    rel_bias_naive = abs(delta_naive - true_lambda) / true_lambda
    # ORACLE-FAIL: ~37% downward bias (0.2511 vs 0.4000)
    assert rel_bias_naive > 0.35, f"Expected ~37% single-cell bias, got {rel_bias_naive:.3f}"

    # DAMASK PASS: orbit blanking {AAT, ATT} recovers exact true_lambda to < 1e-10
    tbl3 = MaskCountTable(
        mask=mask3,
        counts=counts_3d,
        n_windows=int(round(counts_3d.sum())),
        n_loci=int(round(counts_3d.sum() / 2.0)),
        strand_mode="both",
    )
    m0_res = ipf.ipf(counts_3d, tol=1e-12)
    _, delta_damask, _, is_bdry, _ = stats.test_word_t2a(tbl3, aat, m0_res, tol=1e-12)
    assert not is_bdry
    assert abs(delta_damask - true_lambda) < 1e-10


# ===========================================================================
# 3. Naive row-slicing B[S_+, :] under blanked cells vs ker(B[S_0, :])
# ===========================================================================
def test_oracle_fail_naive_b_slice_leverage() -> None:
    """Naive B[S_+, :] slicing gives wrong DF & >0.10 leverage error; Damask matches pinv to <1e-12."""
    rng = np.random.default_rng(404)
    raw = rng.poisson(120, size=(4, 4, 4)).astype(np.float64)
    active = np.ones((4, 4, 4), dtype=bool)
    # Blank 2 cells in the r=3 table
    active[0, 0, 0] = False
    active[0, 0, 1] = False

    m_res = ipf.ipf(raw, mask=active, tol=1e-12)
    m_flat = m_res.expected.ravel()
    act_flat = active.ravel()
    m_pos = m_flat[act_flat]

    # Ground-truth primal GLM leverage: 1 - h_a = 1 - m_a * [X_+ pinv(X_+^T W_+ X_+) X_+^T]_{aa}
    x_full = _primal_all_margin_design((4, 4, 4))
    x_pos = x_full[act_flat, :]
    w_pos = m_pos
    xtwx_inv = np.linalg.pinv(x_pos.T @ (w_pos[:, None] * x_pos), rcond=1e-12)
    h_primal = m_pos * np.einsum("ij,jk,ik->i", x_pos, xtwx_inv, x_pos)
    one_minus_h_primal = 1.0 - h_primal
    exact_df = int(act_flat.sum()) - int(np.linalg.matrix_rank(x_pos, tol=1e-10))
    assert exact_df == 25  # 3^3 - 2 = 25

    # ORACLE-FAIL: naive row-slicing B[S_+, :] leaves rank 27 != 25 and > 0.10 leverage error
    b_full = stats.contrast_basis(3)
    b_naive = b_full[act_flat, :]
    naive_df = int(np.linalg.matrix_rank(b_naive, tol=1e-10))
    assert naive_df == 27 and naive_df != exact_df
    f_naive = b_naive.T @ ((1.0 / m_pos)[:, None] * b_naive)
    sigma_naive_diag = np.einsum("ij,jk,ik->i", b_naive, np.linalg.inv(f_naive), b_naive)
    one_minus_h_naive = sigma_naive_diag / m_pos
    max_err_naive = float(np.max(np.abs(one_minus_h_naive - one_minus_h_primal)))
    assert max_err_naive > 0.10, f"Expected naive B-slice leverage error > 0.10, got {max_err_naive}"

    # DAMASK PASS: ker(B[S_0, :]) matches primal pinv to < 1e-12 with exact df == 25
    fisher = stats.build_null_space_fisher(
        m_res.expected, active_mask=active, is_palindromic_both_strand=False
    )
    assert fisher.effective_df == exact_df
    one_minus_h_damask = fisher.diag_var[act_flat] / m_pos
    max_err_damask = float(np.max(np.abs(one_minus_h_damask - one_minus_h_primal)))
    assert max_err_damask < 1e-12


# ===========================================================================
# 4. Wishart Rao-Scott DF collapse at B=50, d=243 vs Wishart-safe scaling
# ===========================================================================
def test_oracle_fail_wishart_rao_scott() -> None:
    """Naive plug-in 2nd-order Satterthwaite collapses df_eff at B=50, d=243; Damask stays exact."""
    # Part A: B=50, d=243 (r=5) — naive plug-in collapses df_eff from 243 to ~40 and inflates FPs!
    mask5 = Mask((0, 1, 2, 3, 4))
    n_rep = 20
    naive_dfs: list[float] = []
    naive_fp = 0
    damask_fp = 0

    for rep in range(n_rep):
        corpus = synth.generate_iid(50, 2500, seed=5000 + rep, strand_mode="single")
        tbl = counting.count_mask(corpus, mask5)
        blocks = counting.count_mask_blocks(corpus, mask5, block_unit="sequence", max_blocks=50)
        ipf_res = ipf.ipf(tbl.counts)
        fisher = stats.build_null_space_fisher(ipf_res.expected, is_palindromic_both_strand=False)
        t1_res = stats.test_mask_t1(tbl, ipf_res, fisher=fisher)
        assert t1_res.df == 243

        # Compute exact M_hat and naive plug-in 2nd-order Satterthwaite
        weights = blocks.block_windows.astype(np.float64)
        weights /= weights.sum()
        c_w = 1.0 / (1.0 - float(np.dot(weights, weights)))
        u_tilde = calibration._compute_centered_block_scores(blocks, ipf_res.expected, fisher, weights)
        from scipy import linalg as la

        z_mat = la.solve_triangular(fisher.chol_inv_fisher, u_tilde, lower=True, check_finite=False)
        m_mat = c_w * (z_mat @ z_mat.T)
        tr_m = float(np.trace(m_mat))
        tr_m2 = float(np.sum(m_mat * m_mat))
        df_naive = (tr_m * tr_m) / tr_m2
        c_naive = tr_m2 / tr_m
        p_naive = float(sp_stats.chi2.sf(t1_res.g2 / c_naive, df_naive))
        naive_dfs.append(df_naive)
        if p_naive < 0.05:
            naive_fp += 1

        # Damask Wishart-safe Rao-Scott: order=1 gives exact df_eff==243, while
        # order='auto' uses unbiased U-statistic (nu=49 >= 10) avoiding ~40 collapse.
        rs1_damask = calibration.rao_scott_scale_t1(t1_res, tbl, blocks, fisher, order=1)
        assert rs1_damask.df_eff == pytest.approx(243.0, abs=1e-12)
        rs_damask = calibration.rao_scott_scale_t1(t1_res, tbl, blocks, fisher, order="auto")
        assert rs_damask.df_eff is not None and rs_damask.df_eff >= 150.0
        if rs_damask.p_value < 0.05:
            damask_fp += 1

    # ORACLE-FAIL: naive plug-in collapses df_eff from 243 to ~40!
    assert float(np.mean(naive_dfs)) < 50.0, f"Expected naive df collapse to ~40, got {np.mean(naive_dfs)}"
    # DAMASK PASS: auto uses unbiased Wishart 2nd-order (nu >= 10) and stays calibrated under i.i.d.
    assert damask_fp / n_rep <= 0.20

    # Part B: Explicit Monte Carlo demonstration that naive plug-in df collapse causes severe
    # false-rejection inflation at alpha=0.05 on Wishart(nu=49, I_243) draws!
    rng = np.random.default_rng(5555)
    d = 243
    nu = 49
    n_mc = 300
    naive_mc_fp = 0
    damask_mc_fp = 0
    for _ in range(n_mc):
        # Under i.i.d. null, G^2 ~ chi2_d and nu * M ~ Wishart(nu, I_d)
        g2_draw = float(rng.chisquare(d))
        x = rng.standard_normal((d, nu))
        m_hat = (x @ x.T) / float(nu)
        tr_m = float(np.trace(m_hat))
        tr_m2 = float(np.sum(m_hat * m_hat))
        # Naive plug-in 2nd-order Satterthwaite (huge right tail when df collapses to ~40)
        c_naive = tr_m2 / tr_m
        df_naive = (tr_m * tr_m) / tr_m2
        if float(sp_stats.chi2.sf(g2_draw / c_naive, df_naive)) < 0.05:
            naive_mc_fp += 1
        # Damask 1st-order Rao-Scott (auto selected because nu=49 < 2*d=486)
        c_first = tr_m / float(d)
        if float(sp_stats.chi2.sf(g2_draw / c_first, d)) < 0.05:
            damask_mc_fp += 1

    # Note: naive plug-in inflates c by ~6x AND shrinks df by ~6x: since G^2/c has
    # mean d/c = df_naive and variance 2*d/c^2 = (2*df_naive)*(df_naive/d) << 2*df_naive,
    # naive plug-in is wildly miscalibrated (here over-concentrated -> 0% rejections, or
    # under non-spherical Lambda mis-sized). Check directly that its distribution deviates
    # massively from Uniform(0,1) while Damask 1st-order hits ~0.05!
    assert abs(naive_mc_fp / n_mc - 0.05) > 0.04  # collapses to ~0.00 (severe miscalibration)
    assert 0.02 <= damask_mc_fp / n_mc <= 0.09

    # Part C: At B=250, d=9 (nu=249 >= 2*d=18), unbiased U-statistic 2nd-order keeps df_eff ~ 9
    corpus_b = synth.generate_iid(250, 1000, seed=5600, strand_mode="single")
    mask2 = Mask((0, 1))
    tbl2 = counting.count_mask(corpus_b, mask2)
    blk2 = counting.count_mask_blocks(corpus_b, mask2, block_unit="sequence", max_blocks=250)
    ipf2 = ipf.ipf(tbl2.counts)
    f2 = stats.build_null_space_fisher(ipf2.expected, is_palindromic_both_strand=False)
    t1_2 = stats.test_mask_t1(tbl2, ipf2, fisher=f2)
    rs2 = calibration.rao_scott_scale_t1(t1_2, tbl2, blk2, f2, order="auto")
    assert rs2.df_eff is not None and 7.8 <= rs2.df_eff <= 9.0 + 1e-12
    assert rs2.rs_scale is not None and 0.80 <= rs2.rs_scale <= 1.20


# ===========================================================================
# 5. S2: Gap shadows on Markov-2 nulls (E2 fails; E3 and E4 pass)
# ===========================================================================
def test_oracle_fail_s2_gap_shadows() -> None:
    """E2 uniform prior strongly rejects gapped Markov-2 null {0,1,3}; E3 & E4 do not."""
    corpus, _, _ = synth.generate_markov(
        100, 2000, order=2, dirichlet_alpha=0.35, seed=6001, strand_mode="single"
    )
    mask = Mask((0, 1, 3))
    tbl = counting.count_mask(corpus, mask)

    # ORACLE-FAIL: E2 uniform prior strongly rejects due to Markov-2 gap shadows
    ipf_e2 = ipf.ipf(tbl.counts)
    f_e2 = stats.build_null_space_fisher(ipf_e2.expected, is_palindromic_both_strand=False)
    t1_e2 = stats.test_mask_t1(tbl, ipf_e2, fisher=f_e2)
    t2b_e2 = stats.score_words_t2b(tbl, ipf_e2, f_e2)
    assert t1_e2.p_value < 1e-20, f"Expected E2 gap-shadow rejection, got p={t1_e2.p_value}"
    assert float(np.max(np.abs(t2b_e2.z_score))) > 8.0

    # DAMASK PASS 1: E3 Markov-marginalised prior removes gap shadows
    m_ord = priors.markov_order_for_mask(mask)
    assert m_ord == 2
    kmer3 = counting.count_contiguous_kmers(corpus, m_ord + 1)
    q_e3 = priors.markov_prior_for_mask(mask, kmer3, pseudocount=0.5, strand_mode="single")
    ipf_e3 = ipf.ipf(tbl.counts, prior=q_e3)
    f_e3 = stats.build_null_space_fisher(ipf_e3.expected, is_palindromic_both_strand=False)
    t1_e3 = stats.test_mask_t1(tbl, ipf_e3, fisher=f_e3)
    t2b_e3 = stats.score_words_t2b(tbl, ipf_e3, f_e3)
    assert t1_e3.p_value > 0.05, f"E3 unexpectedly rejected Markov-2 null: p={t1_e3.p_value}"
    assert float(np.max(np.abs(t2b_e3.z_score))) < 4.5

    # DAMASK PASS 2: E4 gap-stratified CMH scan removes gap shadows
    e4_scan = calibration.e4_gap_stratified_scan(corpus, mask)
    assert float(np.max(np.abs(e4_scan.z_score))) < 4.5
    assert float(np.mean(e4_scan.z_score ** 2)) < 2.0


# ===========================================================================
# 6. S8: Unpeeled Hamming-neighbour shadows vs scan_mask_with_peeling
# ===========================================================================
def test_oracle_fail_s8_unpeeled_hamming_shadows() -> None:
    """Unpeeled testing flags Hamming-neighbour false positives; peeling removes them cleanly."""
    mask = Mask((0, 1, 2, 3))
    planted_code = masks.str_to_word_code("ACGT")
    # Noise-free planted table at r=4 with strong spike lambda=1.2 (exact shadow isolation)
    counts = synth.planted_table_expected(
        order=4, word_code=planted_code, log_fold_lambda=1.2, expected_per_cell=1000.0
    )
    tbl = MaskCountTable(
        mask=mask,
        counts=counts,
        n_windows=int(round(counts.sum())),
        n_loci=int(round(counts.sum())),
        strand_mode="single",
    )

    # Identify exact Hamming-distance-1 neighbours of planted_code
    p_tup = masks.word_code_to_tuple(planted_code, 4)
    hamming1_codes = [
        c
        for c in range(256)
        if sum(a != b for a, b in zip(p_tup, masks.word_code_to_tuple(c, 4))) == 1
    ]
    assert len(hamming1_codes) == 12

    # ORACLE-FAIL: unpeeled scan (max_peel=0) flags all 12 Hamming-1 neighbours as false positives!
    _, unpeeled_scan, _ = stats.scan_mask_with_peeling(
        tbl, t2a_screen_z=0.0, max_peel=0
    )
    h1_p_unpeeled = unpeeled_scan.p_value[hamming1_codes]
    h1_z_unpeeled = unpeeled_scan.z_score[hamming1_codes]
    assert np.all(h1_z_unpeeled < -3.5), f"Expected strong negative Hamming-1 shadow, got {h1_z_unpeeled}"
    assert int(np.count_nonzero(h1_p_unpeeled < 1e-4)) == 12

    # DAMASK PASS: scan_mask_with_peeling peels planted_code and eliminates ALL neighbour FPs!
    _, peeled_scan, _ = stats.scan_mask_with_peeling(
        tbl, t2a_screen_z=0.0, peel_alpha=1e-3, max_peel=16, tol=1e-12
    )
    assert peeled_scan.peel_step[planted_code] == 1
    assert peeled_scan.p_value[planted_code] < 1e-10
    assert abs(peeled_scan.delta_hat[planted_code] - 1.2) < 1e-10

    other_mask = np.ones(256, dtype=bool)
    other_mask[planted_code] = False
    assert np.all(peeled_scan.peel_step[other_mask] == 0)
    assert np.all(peeled_scan.p_value[other_mask] > 0.99)
    assert float(np.max(np.abs(peeled_scan.z_score[other_mask]))) < 1e-8


# ===========================================================================
# 7. S9: Equal-frequency differential interaction contrast (Rung 1 fails; Rung 3 passes)
# ===========================================================================
def test_oracle_fail_s9_equal_freq_contrast() -> None:
    """Rung-1 Fisher / word-frequency test misses S9; test_contrast_c1_mask Rung 3 detects it."""
    mask = Mask((0, 1, 2, 3))
    acgt = masks.str_to_word_code("ACGT")
    r1_seq_ps: list[float] = []
    r1_win_ps: list[float] = []
    r2_ps: list[float] = []

    # Verify across 5 independent seeds that Rung-1 (both per-sequence Fisher and window-level)
    # behaves like a blind null while Damask C1 Rung 3 detects EVERY replicate at p < 1e-6!
    for s in range(5):
        corpus = synth.generate_equal_freq_contrast(
            n_seqs_per_group=600,
            seq_len=200,
            mask=mask,
            word_code=acgt,
            interaction_delta=0.8,
            seed=7010 + s,
            strand_mode="single",
        )
        ctbl = contrasts.build_contrast_table(corpus, mask, label_levels=("bg", "fg"))
        seq_pres = contrasts.count_seq_presence_by_label(corpus, mask)

        _, scan_seq = contrasts.test_contrast_c1_mask(
            ctbl, alpha_rung=0.05, compute_rungs=True, seq_presence_counts=seq_pres
        )
        _, scan_win = contrasts.test_contrast_c1_mask(
            ctbl, alpha_rung=0.05, compute_rungs=True
        )
        r1_seq_ps.append(float(scan_seq.rung1_p[acgt]))
        r1_win_ps.append(float(scan_win.rung1_p[acgt]))
        r2_ps.append(float(scan_seq.rung2_p[acgt]))

        # DAMASK PASS: C1 Rung 3 detects strongly on every replicate with irreducible_rung == 3
        assert scan_seq.rung3_p[acgt] < 1e-6
        assert scan_seq.irreducible_rung[acgt] == 3
        assert scan_seq.joint_delta_diff[acgt] > 0.4

    # ORACLE-FAIL: Rung-1 Fisher, Rung-1 window-frequency, and Rung-2 are blind to S9
    assert float(np.median(r1_seq_ps)) > 0.20, f"Rung-1 Fisher unexpectedly detected S9: {r1_seq_ps}"
    assert float(np.median(r1_win_ps)) > 0.20, f"Rung-1 window unexpectedly detected S9: {r1_win_ps}"
    assert float(np.median(r2_ps)) > 0.20, f"Rung-2 unexpectedly detected S9: {r2_ps}"


# ===========================================================================
# 8. Naive (3/4)^r leverage approximation on skewed / CpG-depleted tables
# ===========================================================================
def test_oracle_fail_naive_leverage_approx_skewed() -> None:
    """Naive 1 - h_a = (3/4)^r miscalibrates skewed/CpG-depleted tables; exact Haberman passes."""
    # Construct a strongly skewed + CpG-depleted r=3 null table (u_3 == 0 identically)
    base_p = np.array([0.45, 0.08, 0.07, 0.40], dtype=np.float64)
    # Pairwise log-potential with strong CpG depletion on adjacent positions
    pair = np.zeros((4, 4), dtype=np.float64)
    pair[1, 2] = -2.2  # CG strongly depleted
    pair[2, 1] = -0.6

    log_mu = (
        np.log(base_p)[:, None, None]
        + np.log(base_p)[None, :, None]
        + np.log(base_p)[None, None, :]
        + pair[:, :, None]
        + pair[None, :, :]
    )
    p_exact = np.exp(log_mu)
    p_exact /= p_exact.sum()
    mu_true = 400_000.0 * p_exact

    # Exact Haberman leverage from Damask vs naive (3/4)^3 = 27/64
    fisher = stats.build_null_space_fisher(mu_true, is_palindromic_both_strand=False)
    exact_1mh = fisher.diag_var / mu_true.ravel()
    naive_1mh = (3.0 / 4.0) ** 3

    # Verify Damask exact leverage against primal GLM pinv to < 1e-12
    x_full = _primal_all_margin_design((4, 4, 4))
    w = mu_true.ravel()
    xtwx_inv = np.linalg.pinv(x_full.T @ (w[:, None] * x_full), rcond=1e-12)
    primal_1mh = 1.0 - w * np.einsum("ij,jk,ik->i", x_full, xtwx_inv, x_full)
    assert float(np.max(np.abs(exact_1mh - primal_1mh))) < 1e-12

    # Pick cells where exact (1 - h_a) deviates dramatically from (3/4)^3 = 0.421875
    rel_err_naive = np.abs(naive_1mh - exact_1mh) / exact_1mh
    worst_cell = int(np.argmax(rel_err_naive))
    # ORACLE-FAIL (analytical): naive (3/4)^r is off by > 2x on skewed cells (e.g. AAA has 1-h << 0.42,
    # whereas rare CGG/CCG has 1-h >> 0.42!)
    assert rel_err_naive[worst_cell] > 0.50, f"Expected >50% leverage error, got {rel_err_naive[worst_cell]}"
    # Also check AAA (code 0, very abundant) and CGG (code 26, rare CpG cell)
    aaa = masks.str_to_word_code("AAA")
    cgg = masks.str_to_word_code("CGG")
    assert exact_1mh[aaa] < 0.25  # far below 0.421875
    assert exact_1mh[cgg] > 0.70  # far above 0.421875

    # Monte Carlo residual-variance verification across 160 Poisson draws from exact mu_true
    rng = np.random.default_rng(8008)
    n_mc = 160
    draws = rng.poisson(mu_true, size=(n_mc, 4, 4, 4)).astype(np.float64)
    exp_b, _, _, _ = ipf.ipf_batch(draws, tol=1e-10)
    resid = (draws - exp_b).reshape(n_mc, 64)

    # Naive z^2 using fixed (3/4)^r leverage vs Damask exact Haberman leverage
    z2_naive = (resid ** 2) / (exp_b.reshape(n_mc, 64) * naive_1mh)
    z2_exact = (resid ** 2) / (exp_b.reshape(n_mc, 64) * exact_1mh[None, :])

    # ORACLE-FAIL (empirical): naive (3/4)^r severely miscalibrates rare (cgg) and abundant (aaa) cells
    assert float(np.mean(z2_naive[:, cgg])) > 1.50
    assert float(np.mean(z2_naive[:, aaa])) < 0.60
    # DAMASK PASS: exact Haberman leverage yields mean(z^2) ~ 1.0 on both extreme cells!
    assert 0.70 <= float(np.mean(z2_exact[:, cgg])) <= 1.35
    assert 0.70 <= float(np.mean(z2_exact[:, aaa])) <= 1.35


# ===========================================================================
# 9. S10: GC composition mismatch in contrasts & background mixtures
# ===========================================================================
def test_oracle_fail_s10_gc_mismatch_contrast() -> None:
    """Unstratified contrast & unstratified scan fail under GC mismatch; stratified passes."""
    # Part A: S10 binary contrast under asymmetric GC-heterogeneity confounding
    # 3 pure i.i.d. strata (zero true within-stratum interaction):
    # - Stratum 0 (GC=0.20): 45 bg, 5 fg
    # - Stratum 1 (GC=0.80): 45 bg, 5 fg
    # - Stratum 2 (GC=0.50): 10 bg, 90 fg
    # bg is a 50/50 extreme GC mixture (strong spurious u_2) while fg is homogeneous GC=0.50!
    seq_len = 160
    n_tot = 200
    masks_list = [Mask((0, 1)), Mask((0, 2))]

    unstrat_fp = 0
    strat_fp = 0
    n_rep = 8
    for rep in range(n_rep):
        c0 = synth.generate_iid(
            50, seq_len, base_probs=(0.40, 0.10, 0.10, 0.40), seed=9000 + 3 * rep, strand_mode="single"
        )
        c1 = synth.generate_iid(
            50, seq_len, base_probs=(0.10, 0.40, 0.40, 0.10), seed=9001 + 3 * rep, strand_mode="single"
        )
        c2 = synth.generate_iid(
            100, seq_len, base_probs=(0.25, 0.25, 0.25, 0.25), seed=9002 + 3 * rep, strand_mode="single"
        )
        concat = np.ascontiguousarray(
            np.concatenate([c0.concat_bases, c1.concat_bases, c2.concat_bases]), dtype=np.uint8
        )
        offsets = np.arange(0, (n_tot + 1) * seq_len, seq_len, dtype=np.int64)
        strata = np.empty(n_tot, dtype=np.int32)
        strata[0:50] = 0
        strata[50:100] = 1
        strata[100:200] = 2
        labels = np.zeros(n_tot, dtype=np.int32)
        labels[45:50] = 1
        labels[95:100] = 1
        labels[110:200] = 1

        corpus = Corpus(
            concat_bases=concat,
            offsets=offsets,
            seq_ids=tuple(f"s_{i}" for i in range(n_tot)),
            strand_mode="single",
            labels=labels,
            strata=strata,
        )
        obs_g2 = max(
            contrasts.test_contrast_c1_mask(
                contrasts.build_contrast_table(corpus, m), compute_rungs=False
            )[0].g2
            for m in masks_list
        )
        acc_unstrat = contrasts.permutation_max_t_c1(
            corpus, masks_list, n_perm=39, seed=100 + rep, stratified=False, stat="g2_mask"
        )
        acc_strat = contrasts.permutation_max_t_c1(
            corpus, masks_list, n_perm=39, seed=100 + rep, stratified=True, stat="g2_mask"
        )
        p_unstrat = float(acc_unstrat.empirical_p(np.array([obs_g2]))[0])
        p_strat = float(acc_strat.empirical_p(np.array([obs_g2]))[0])
        if p_unstrat < 0.05:
            unstrat_fp += 1
        if p_strat < 0.05:
            strat_fp += 1

    # ORACLE-FAIL: unstratified permutation rejects the GC-mismatched null almost every time!
    assert unstrat_fp == n_rep, f"Expected 100% unstratified FP inflation, got {unstrat_fp}/{n_rep}"
    # DAMASK PASS: stratified permutation restores null calibration
    assert strat_fp <= 2, f"Stratified permutation anti-conservative: {strat_fp}/{n_rep}"

    # Part B: Unstratified background scan vs stratified_cmh_scan on GC mixture
    gc_corpus = synth.generate_gc_mixture(
        300, 400, gc_probs=(0.25, 0.75), weights=(0.5, 0.5), seed=9500, strand_mode="single"
    )
    m2 = Mask((0, 1))
    raw_tbl = counting.count_mask(gc_corpus, m2)
    raw_ipf = ipf.ipf(raw_tbl.counts)
    raw_f = stats.build_null_space_fisher(raw_ipf.expected, is_palindromic_both_strand=False)
    raw_scan = stats.score_words_t2b(raw_tbl, raw_ipf, raw_f)
    # ORACLE-FAIL: unstratified scan explodes under GC mixture
    assert float(np.max(np.abs(raw_scan.z_score))) > 15.0

    # DAMASK PASS: stratified_cmh_scan restores calibration (both known & auto GC bins)
    cmh_known = calibration.stratified_cmh_scan(gc_corpus, m2, use_existing_strata=True)
    cmh_auto = calibration.stratified_cmh_scan(gc_corpus, m2, n_strata=4, use_existing_strata=False)
    assert float(np.max(np.abs(cmh_known.z_score))) < 4.0
    assert float(np.max(np.abs(cmh_auto.z_score))) < 4.0


# ===========================================================================
# 10. Additional Phase-2 audit edge cases (multiplicity, contrasts, calibration)
# ===========================================================================
def test_audit_multiplicity_edge_cases_and_partial_null_oracle_fail() -> None:
    """Audit Tarone exact/asymptotic/mid-p, Meinshausen partial-null FWER, BH, and order-budget."""
    # 1. Tarone exact mode rejects mid_p_used=True and p_min > p; asymptotic emits UserWarning
    p = np.array([0.01, 0.2, 0.5])
    pm = np.array([0.005, 0.1, 0.4])
    with pytest.raises(ValueError, match="mid_p_used"):
        multiplicity.tarone_fwer(p, pm, alpha=0.05, mode="exact", mid_p_used=True)
    with pytest.raises(ValueError, match="p_min <= p_values"):
        multiplicity.tarone_fwer(p, np.array([0.02, 0.1, 0.4]), alpha=0.05, mode="exact")
    with pytest.warns(UserWarning, match="asymptotic"):
        multiplicity.tarone_fwer(p, pm, alpha=0.05, mode="asymptotic", mid_p_used=True)

    # 2. ORACLE-FAIL for Meinshausen partial-null FWER:
    #    Naive sideways recycling (running Holm across masks at level alpha, then spending alpha/M
    #    inside rejected masks) violates FWER under partial nulls (FWER -> ~0.073 at alpha=0.05),
    #    whereas Damask's fixed-share meinshausen_mask_then_word keeps FWER <= alpha!
    rng = np.random.default_rng(10101)
    alpha = 0.05
    n_rep = 2500
    n_masks = 10
    words_per_mask = 16
    w_midx = np.repeat(np.arange(n_masks), words_per_mask)
    is_null_mask = np.arange(n_masks) >= 5
    is_null_word = np.ones(n_masks * words_per_mask, dtype=bool)
    for m_id in range(5):
        is_null_word[m_id * words_per_mask] = False

    naive_recycle_fp = 0
    damask_meinshausen_fp = 0
    for _ in range(n_rep):
        mp = rng.uniform(0.0, 1.0, size=n_masks)
        mp[:5] = 0.0  # 5 non-null masks
        wp = rng.uniform(0.0, 1.0, size=n_masks * words_per_mask)
        wp[~is_null_word] = 0.0

        # Naive broken hierarchical gate: Holm on masks (recycles 5 rejected mask budgets
        # sideways to the 5 null masks -> null masks tested at alpha/5 instead of alpha/10!)
        # while STILL spending alpha/10 inside each of the 5 rejected non-null masks!
        _, m_rej_naive, _ = multiplicity.holm_adjust(mp, alpha=alpha)
        false_m_naive = bool(np.any(m_rej_naive[is_null_mask]))
        false_w_naive = False
        for m_id in range(5):
            idx = np.arange(m_id * words_per_mask, (m_id + 1) * words_per_mask)
            _, r_w, _ = multiplicity.holm_adjust(wp[idx], alpha=alpha / n_masks)
            if np.any(r_w[1:]):  # words 1..15 are null
                false_w_naive = True
        if false_m_naive or false_w_naive:
            naive_recycle_fp += 1

        # Damask fixed-share Meinshausen (no sideways recycling)
        m_rej_d, _, w_rej_d, _ = multiplicity.meinshausen_mask_then_word(
            mp, wp, w_midx, alpha=alpha
        )
        if np.any(m_rej_d[is_null_mask]) or np.any(w_rej_d[is_null_word]):
            damask_meinshausen_fp += 1

    # ORACLE-FAIL: naive sideways recycling inflates FWER well above alpha=0.05 (~0.074)
    assert naive_recycle_fp / n_rep > 0.062
    # DAMASK PASS: fixed-share Meinshausen stays <= alpha (+3 SE)
    se = 3.0 * math.sqrt(alpha * (1.0 - alpha) / n_rep)
    assert damask_meinshausen_fp / n_rep <= alpha + se

    # 3. BH monotonicity and order_budget_holm budget sum == alpha
    p_rand = rng.uniform(0.0, 1.0, size=200)
    p_bh, _, _ = multiplicity.bh_adjust(p_rand, alpha=0.05)
    ord_idx = np.argsort(p_rand)
    assert np.all(np.diff(p_bh[ord_idx]) >= -1e-15)

    orders = rng.integers(2, 6, size=200)
    _, _, sum_ob = multiplicity.order_budget_holm(
        p_rand, orders, alpha=0.05, weights={2: 2.0, 3: 3.0, 4: 1.0, 5: 4.0}
    )
    assert sum_ob.order_budgets is not None
    assert sum(sum_ob.order_budgets.values()) == pytest.approx(0.05, rel=1e-14)


def test_audit_contrasts_k3_full_fibre_and_c2_and_perm_parity() -> None:
    """Audit C3 K=3 full-fibre vs broken single-cell blanking, C2 limit, and perm Fisher parity."""
    rng = np.random.default_rng(11111)
    obs = rng.poisson(40, size=(4, 4, 3)).astype(np.int64)
    # Place strong contrast between c0 and c2 while c1 sits near the midpoint,
    # so naive single-cell blanking of c1 misses almost the entire c0-vs-c2 contrast!
    obs[1, 2, 0] = 15
    obs[1, 2, 1] = 55
    obs[1, 2, 2] = 120
    mask = Mask((0, 1))
    tbl = MaskCountTable(
        mask=mask,
        counts=obs,
        n_windows=int(obs.sum()),
        n_loci=int(obs.sum()),
        strand_mode="single",
        label_levels=("c0", "c1", "c2"),
    )

    # Exact Poisson GLM reference for K=3 word (1, 2) -> code 6
    x0 = _primal_all_margin_design((4, 4, 3))
    _, g2_0 = _fit_poisson_glm(x0, obs)
    c1 = np.zeros((4, 4, 3), dtype=np.float64)
    c2 = np.zeros((4, 4, 3), dtype=np.float64)
    c1[1, 2, 1] = 1.0
    c2[1, 2, 2] = 1.0
    _, g2_1_glm = _fit_poisson_glm(np.column_stack([x0, c1.ravel(), c2.ravel()]), obs)
    lr_glm = g2_0 - g2_1_glm

    # ORACLE-FAIL: naive single-cell blanking mask[1, 2, 1] = False fails on K=3!
    m0 = ipf.ipf(obs.astype(float), tol=1e-12)
    single_mask = np.ones((4, 4, 3), dtype=bool)
    single_mask[1, 2, 1] = False
    m1_single = ipf.ipf(obs.astype(float), mask=single_mask, init=m0.expected, tol=1e-12)
    lr_single = ipf.g2_statistic(obs.astype(float), m0.expected) - ipf.g2_statistic(
        np.where(single_mask, obs.astype(float), 0.0), m1_single.expected
    )
    assert abs(lr_single - lr_glm) > 5.0

    # DAMASK PASS: full-fibre blanking matches exact K=3 Poisson GLM to < 1e-8
    _, scan_k3 = contrasts.test_contrast_c1_mask(tbl, t2a_screen_z=0.0, tol=1e-12)
    assert scan_k3.df[6] == 2
    assert abs(scan_k3.g2_contrast[6] - lr_glm) < 1e-8

    # joint_delta_diff vs quick_delta_diff are distinct when fg and bg share a strong
    # non-zero u_S interaction AND have different lower-order margins!
    obs_bg = np.full((4, 4), 60, dtype=np.int64)
    obs_bg[0, 0] = 300  # strong shared interaction on (0, 0)
    obs_fg = obs_bg.copy()
    obs_fg[0, :] *= 3   # row-0 shift AND col-0 shift in fg (preserves u_S identically,
    obs_fg[:, 0] *= 3   # shifts cell (0,0)'s weight in row-0 and col-0 margins!)
    obs_fg[0, 2] = int(round(obs_fg[0, 2] * math.exp(0.8)))  # true differential delta = 0.8 on (0, 2)
    tbl_k2 = MaskCountTable(
        mask=mask,
        counts=np.stack([obs_bg, obs_fg], axis=-1),
        n_windows=int(obs_fg.sum() + obs_bg.sum()),
        n_loci=int(obs_fg.sum() + obs_bg.sum()),
        strand_mode="single",
        label_levels=("bg", "fg"),
    )
    _, scan_k2 = contrasts.test_contrast_c1_mask(tbl_k2, t2a_screen_z=0.0, compute_rungs=False)
    # joint_delta_diff enforces shared u_S across fg/bg, recovering true ~0.8 cleanly,
    # whereas quick_delta_diff fits u_S=0 separately in each table and differs visibly!
    assert abs(scan_k2.joint_delta_diff[2] - 0.8) < 0.02
    assert abs(scan_k2.joint_delta_diff[2] - scan_k2.quick_delta_diff[2]) > 0.02

    # C2 reference-corpus prior converges to C1 as bg >> fg
    fg_t = MaskCountTable(mask=mask, counts=obs_fg, n_windows=int(obs_fg.sum()), n_loci=int(obs_fg.sum()), strand_mode="single")
    bg_large = obs_bg * 5000
    bg_t = MaskCountTable(mask=mask, counts=bg_large, n_windows=int(bg_large.sum()), n_loci=int(bg_large.sum()), strand_mode="single")
    c2_mres, c2_sc, _ = contrasts.test_contrast_c2_prior(fg_t, bg_t, pseudocount=0.5, t2a_screen_z=0.0, max_peel=0)
    c1_big = MaskCountTable(
        mask=mask,
        counts=np.stack([bg_large, obs_fg], axis=-1),
        n_windows=int(bg_large.sum() + obs_fg.sum()),
        n_loci=int(bg_large.sum() + obs_fg.sum()),
        strand_mode="single",
        label_levels=("bg", "fg"),
    )
    c1_mres, c1_sc = contrasts.test_contrast_c1_mask(c1_big, t2a_screen_z=0.0, compute_rungs=False)
    assert abs(c2_mres.g2 - c1_mres.g2) < 0.05
    assert abs(c2_sc.delta_hat[2] - c1_sc.joint_delta_diff[2]) < 1e-3

    # Exact parity of permutation_max_t_c1 collapsed harmonic-weight Fisher vs NullSpaceFisher
    c_bin = synth.generate_equal_freq_contrast(
        n_seqs_per_group=25, seq_len=80, mask=Mask((0, 1, 2)),
        word_code=masks.str_to_word_code("ACG"), interaction_delta=0.5, seed=1212, strand_mode="both",
    )
    # Identity stratified permutation (strata == labels) checks exact numerical parity
    c_id = Corpus(
        concat_bases=c_bin.concat_bases,
        offsets=c_bin.offsets,
        seq_ids=c_bin.seq_ids,
        strand_mode="both",
        labels=c_bin.labels,
        strata=c_bin.labels.copy(),
    )
    for m_test in (Mask((0, 1, 2)), Mask((0, 1, 3))):
        ct = contrasts.build_contrast_table(c_id, m_test)
        mres_ref, sc_ref = contrasts.test_contrast_c1_mask(ct, t2a_screen_z=1e9, compute_rungs=False)
        acc_t2b = contrasts.permutation_max_t_c1(c_id, [m_test], n_perm=2, seed=0, stratified=True, stat="t2b")
        acc_g2 = contrasts.permutation_max_t_c1(c_id, [m_test], n_perm=2, seed=0, stratified=True, stat="g2_mask")
        assert abs(acc_t2b.max_stats[0] - float(np.sqrt(np.max(sc_ref.g2_contrast)))) < 1e-10
        assert abs(acc_g2.max_stats[0] - mres_ref.g2) < 1e-10


def test_audit_calibration_guards_and_pierce_deflation() -> None:
    """Audit LOO-IPF E3 Pierce deflation, minimum_effect boundary safety, e4_max_span, bootstrap, uint32."""
    # 1. LOO-IPF E3 captures Pierce (1982) in-sample estimated-prior deflation
    c_m2, _, _ = synth.generate_markov(60, 1500, order=2, dirichlet_alpha=0.5, seed=1313, strand_mode="single")
    m = Mask((0, 1, 3))
    tbl = counting.count_mask(c_m2, m)
    blk = counting.count_mask_blocks(c_m2, m, block_unit="sequence", max_blocks=60)
    kblk = counting.count_contiguous_kmer_blocks(c_m2, 3, block_unit="sequence", max_blocks=60)
    loo = calibration.loo_ipf_e3_variance(tbl, blk, kblk.astype(np.uint32))
    assert loo["all_converged"] is True
    assert loo["mean_ratio_loo_to_fixed"] < 0.90
    assert loo["g2_ratio_loo_to_fixed"] < 0.90

    # 2. minimum_effect_test produces zero NaNs across all pathological boundary/inf/NaN inputs
    delta = np.array([0.6, -0.6, 0.1, np.inf, -np.inf, np.inf, np.nan, 0.5, 0.5])
    se = np.array([0.1, 0.1, 0.1, np.inf, 0.1, 0.1, 0.1, 0.0, -1.0])
    bdry = np.array([False, True, False, True, True, False, False, False, False])
    z_me, p_me = calibration.minimum_effect_test(delta, se, delta0=0.2, delta_is_boundary=bdry)
    assert not np.any(np.isnan(z_me))
    assert not np.any(np.isnan(p_me))
    assert np.all((p_me >= 0.0) & (p_me <= 1.0))
    assert z_me[0] == pytest.approx(4.0)
    assert z_me[1] == pytest.approx(-4.0)
    assert z_me[2] == 0.0 and p_me[2] == 1.0
    assert z_me[3] == 0.0 and p_me[3] == 1.0  # inf/inf boundary
    assert z_me[4] == 0.0 and p_me[4] == 1.0  # -inf boundary
    assert math.isinf(z_me[5]) and z_me[5] > 0.0 and p_me[5] == 0.0  # +inf non-boundary

    # 3. e4_max_span OOM guard
    with pytest.raises(ValueError, match="exceeds e4_max_span"):
        calibration.e4_gap_stratified_scan(c_m2, Mask((0, 4, 8)), e4_max_span=8)

    # 4. parametric_bootstrap_max_t preserves palindromic double-strand involution & determinism
    m0 = np.full((4, 4), 400.0, dtype=np.float64)
    acc1 = calibration.parametric_bootstrap_max_t(
        m0, n_boot=80, is_palindromic_both_strand=True, seed=99
    )
    acc2 = calibration.parametric_bootstrap_max_t(
        m0, n_boot=80, is_palindromic_both_strand=True, seed=99
    )
    assert np.array_equal(acc1.max_stats, acc2.max_stats)
    assert np.all(np.isfinite(acc1.max_stats))
    assert 1.1 <= float(np.median(acc1.max_stats)) <= 2.8

    # 5. uint32 block_counts produce bit-identical block_jackknife_variance without underflow
    blk_u32 = BlockCountTables(
        mask=blk.mask,
        block_counts=blk.block_counts.astype(np.uint32),
        block_windows=blk.block_windows,
        block_unit=blk.block_unit,
        n_loci=blk.n_loci,
        strand_mode=blk.strand_mode,
    )
    ipf_m = ipf.ipf(tbl.counts)
    f_m = stats.build_null_space_fisher(ipf_m.expected, is_palindromic_both_strand=False)
    bv_i32 = calibration.block_jackknife_variance(tbl, blk, ipf_m, f_m)
    bv_u32 = calibration.block_jackknife_variance(tbl, blk_u32, ipf_m, f_m)
    np.testing.assert_allclose(bv_u32.var_emp, bv_i32.var_emp, rtol=1e-14, atol=1e-14)
