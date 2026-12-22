"""Unit and oracle-fail tests for damask.decomposition (Phase 4A Wave 4A-1)."""

from __future__ import annotations

import itertools
import json
import math

import numpy as np
import pytest
from scipy import linalg as la
from scipy import stats as sp_stats

from damask import calibration, contrasts, counting, ipf, stats
from damask.decomposition import (
    aggregate_geometry_families,
    amari_order_decomposition,
    apply_decomposition_fwer,
    assign_geometry_family,
    build_tau_adapted_wh_basis,
    check_g8_exchangeability,
    classify_mask_regime,
    compute_f_peel_star,
    compute_neff_cell,
    compute_unbiased_neff_wh,
    decompose_background_mask,
    decompose_contrast_mask,
    downsampling_stability_check,
    excess_spectrum_and_phase_contrast,
    fit_rank1_factor_peakedness,
    lowdin_whiten_wh_scores,
    mask_rms_effect_size,
    post_peel_rao_projections,
    relational_sector_test,
    test_mask_min_effect as min_effect_test,
    wh_coordinate_max_scan,
)
from damask.masks import build_rc_word_perm, palindromic_sym_df, tuple_to_word_code
from damask.types import (
    BlockCountTables,
    DecompositionConfig,
    Mask,
    MaskCountTable,
)


def _c_sw() -> np.ndarray:
    return np.array([-0.5, 0.5, 0.5, -0.5], dtype=np.float64)


def _c_ry() -> np.ndarray:
    return np.array([0.5, -0.5, 0.5, -0.5], dtype=np.float64)


def _c_km() -> np.ndarray:
    return np.array([0.5, 0.5, -0.5, -0.5], dtype=np.float64)


def _kron_all(vecs: list[np.ndarray]) -> np.ndarray:
    out = vecs[0]
    for v in vecs[1:]:
        out = np.kron(out, v)
    return out


def _make_sw_table(r: int, n_total: float, eps: float) -> np.ndarray:
    """Expected table for uniform prior tilted by eps * c_SW^{otimes r}."""
    sw = _kron_all([_c_sw()] * r).reshape((4,) * r)
    # Note: for c_SW in {+-0.5}, 2^r * sw in {+-1} so all (r-1)-margins stay identically uniform.
    probs = np.exp(eps * (2.0 ** r) * sw)
    probs /= probs.sum()
    return n_total * probs


def _make_bg_table(
    counts: np.ndarray,
    mask: Mask,
    strand_mode: str = "single",
) -> MaskCountTable:
    n_win = int(round(float(np.sum(counts))))
    n_loci = n_win // 2 if strand_mode == "both" else n_win
    return MaskCountTable(
        mask=mask,
        counts=np.asarray(counts, dtype=np.float64),
        n_windows=n_win,
        n_loci=n_loci,
        strand_mode=strand_mode,  # type: ignore[arg-type]
    )


def _make_contrast_table(
    counts_fg_bg: np.ndarray,
    mask: Mask,
    strand_mode: str = "single",
    levels: tuple[str, ...] = ("bg", "fg"),
) -> MaskCountTable:
    n_win = int(round(float(np.sum(counts_fg_bg))))
    n_loci = n_win // 2 if strand_mode == "both" else n_win
    return MaskCountTable(
        mask=mask,
        counts=np.asarray(counts_fg_bg, dtype=np.float64),
        n_windows=n_win,
        n_loci=n_loci,
        strand_mode=strand_mode,  # type: ignore[arg-type]
        label_levels=levels,
    )


# ---------------------------------------------------------------------------
# 1. Effect size, min-effect test, down-sampling stability, f*_peel, N_eff
# ---------------------------------------------------------------------------
def test_mask_rms_effect_size_and_min_effect_oracle13() -> None:
    # Oracle #13: G^2 = 500 at N = 5e6 -> eps ~ 0.00915 < delta0 = 0.03
    eps = mask_rms_effect_size(500.0, df_eff=81.0, n_eff=5_000_000.0, cal_scale=1.0)
    assert math.isclose(eps, math.sqrt((500.0 - 81.0) / 5_000_000.0), rel_tol=1e-12)
    assert eps < 0.03

    eps_t, p_min, (ci_lo, ci_hi) = min_effect_test(
        500.0, df_eff=81.0, n_eff=5_000_000.0, delta0_mask=0.03, cal_scale=1.0
    )
    assert math.isclose(eps_t, eps, rel_tol=1e-12)
    assert p_min > 0.99
    assert 0.0 <= ci_lo <= eps_t <= ci_hi < 0.03

    # Fallback when delta0_mask == 0 -> central chi2.sf
    _, p_zero, (z_lo, z_hi) = min_effect_test(
        500.0, df_eff=81.0, n_eff=5_000_000.0, delta0_mask=0.0, cal_scale=1.0
    )
    assert math.isclose(p_zero, float(sp_stats.chi2.sf(500.0, df=81.0)), rel_tol=1e-12)
    assert z_lo <= eps_t <= z_hi

    # Floor at 0 when g2 / cal_scale <= df_eff
    assert mask_rms_effect_size(50.0, df_eff=81.0, n_eff=1000.0, cal_scale=1.0) == 0.0
    assert mask_rms_effect_size(200.0, df_eff=81.0, n_eff=1000.0, cal_scale=3.0) == 0.0

    # Validation guards
    with pytest.raises(ValueError):
        mask_rms_effect_size(100.0, df_eff=10.0, n_eff=100.0, cal_scale=0.0)
    with pytest.raises(ValueError):
        min_effect_test(100.0, df_eff=10.0, n_eff=100.0, delta0_mask=-0.01)


def test_downsampling_stability_check() -> None:
    # Strong genuine SW^4 signal stays stable under 4x and 16x down-sampling
    strong = _make_sw_table(4, 2_000_000.0, eps=0.05)
    assert downsampling_stability_check(strong, factors=(4, 16), delta0_mask=0.03) is True

    # Weak effect (eps ~ 0.01) fails delta0=0.03 and even fails delta0=0.0 under 16x
    weak = _make_sw_table(4, 500_000.0, eps=0.01)
    assert downsampling_stability_check(weak, factors=(4, 16), delta0_mask=0.03) is False
    # Tiny G2 just above df collapses at 16x
    tiny = _make_sw_table(4, 100_000.0, eps=0.01)
    assert downsampling_stability_check(tiny, factors=(4, 16), delta0_mask=0.0) is False


def test_compute_f_peel_star_oracle14() -> None:
    # Oracle #14: single word spike at G2_init / df = 2.0 (df=81, g2_init=162, peel_g2=[80])
    # Raw f_peel(1) = 80 / 162 = 0.494 (fails 0.70), debiased f*_peel(1) = 79 / 81 = 0.975!
    f1, fk = compute_f_peel_star([80.0], g2_init=162.0, df_eff=81.0, cal_scale=1.0)
    assert f1 > 0.95
    assert math.isclose(f1, 79.0 / 81.0, rel_tol=1e-12)
    assert math.isclose(fk, f1, rel_tol=1e-12)

    # Empty trace -> (0, 0)
    assert compute_f_peel_star([], g2_init=200.0, df_eff=81.0, cal_scale=1.0) == (0.0, 0.0)

    # With overdispersion cal_scale = 2.0
    f1_c, fk_c = compute_f_peel_star([100.0, 50.0], g2_init=400.0, df_eff=80.0, cal_scale=2.0)
    expected_f1 = (100.0 - 2.0) / (400.0 - 160.0)
    expected_fk = (98.0 + 48.0) / 240.0
    assert math.isclose(f1_c, expected_f1, rel_tol=1e-12)
    assert math.isclose(fk_c, expected_fk, rel_tol=1e-12)


def test_compute_unbiased_neff_wh() -> None:
    # Pure 1-direction signal with unit-variance null coordinates (E[z^2]=1): N_eff ≈ 1.0
    z_spike = np.ones(81, dtype=np.float64)
    z_spike[0] = 20.0
    neff, (lo, hi) = compute_unbiased_neff_wh(z_spike)
    assert math.isfinite(neff)
    assert 0.8 <= neff <= 1.2
    assert lo <= neff <= hi

    # Equal 16-direction signal with unit-variance null coordinates: N_eff ≈ 16
    z_diff = np.ones(81, dtype=np.float64)
    z_diff[:16] = 6.0
    neff_d, (lo_d, hi_d) = compute_unbiased_neff_wh(z_diff)
    assert math.isfinite(neff_d)
    assert 13.0 <= neff_d <= 19.0
    assert lo_d <= neff_d <= hi_d

    # Pure noise -> suppressed to (nan, (nan, nan))
    rng = np.random.default_rng(42)
    z_null = rng.standard_normal(81)
    neff_n, (lo_n, hi_n) = compute_unbiased_neff_wh(z_null)
    assert math.isnan(neff_n) and math.isnan(lo_n) and math.isnan(hi_n)

    # Weak signal whose S4 CI covers zero -> suppressed
    z_weak = np.full(81, 1.2)
    neff_w, _ = compute_unbiased_neff_wh(z_weak)
    assert math.isnan(neff_w)

    # Block jackknife CI path
    blocks = np.tile(z_diff[:, None], (1, 20)) + rng.normal(0.0, 0.1, size=(81, 20))
    neff_b, (lo_b, hi_b) = compute_unbiased_neff_wh(z_diff, block_z_sym=blocks)
    assert math.isfinite(neff_b)
    assert lo_b <= neff_b <= hi_b


def test_compute_neff_cell_background_and_contrast_fix() -> None:
    # Uniform (SW)^4 -> ~4^4 = 256 (exact to O(eps^2) Poisson deviance skewness)
    obs_sw = _make_sw_table(4, 100_000.0, eps=0.04)
    exp_unif = np.full((4, 4, 4, 4), 100_000.0 / 256.0)
    neff_bg = compute_neff_cell(obs_sw, exp_unif)
    assert math.isclose(neff_bg, 256.0, rel_tol=1e-3)

    # Binary contrast (4^4 x 2) with equal opposite (SW)^4 matches background (Carbon [IMPORTANT-1])
    fg = _make_sw_table(4, 50_000.0, eps=+0.04)
    bg = _make_sw_table(4, 50_000.0, eps=-0.04)
    obs_c = np.stack([bg, fg], axis=-1)
    exp_c = np.full_like(obs_c, 50_000.0 / 256.0)
    neff_c = compute_neff_cell(obs_c, exp_c)
    assert math.isclose(neff_c, 256.0, rel_tol=1e-3)
    assert neff_c > 250.0  # Would be ~128 or ~512 under factor-of-2 bug

    # Zero deviance -> 0.0
    assert compute_neff_cell(exp_unif, exp_unif) == 0.0


# ---------------------------------------------------------------------------
# 2. G8 Exchangeability & cumulant sign pattern
# ---------------------------------------------------------------------------
def test_check_g8_exchangeability() -> None:
    def _dummy_card(eps: float, r: int = 4) -> object:
        class _C:
            epsilon_rms = eps
            order = r

        return _C()

    # Flat across geometries -> exchangeable & compositional_domain
    flat = [_dummy_card(0.05), _dummy_card(0.051), _dummy_card(0.049), _dummy_card(0.052)]
    res_flat = check_g8_exchangeability(flat)  # type: ignore[arg-type]
    assert res_flat["exchangeable"] is True
    assert res_flat["is_compositional_domain"] is True
    assert float(res_flat["geom_cv"]) < 0.25

    # Strongly non-flat across geometries -> passes G8
    peaked = [_dummy_card(0.15), _dummy_card(0.01), _dummy_card(0.005), _dummy_card(0.008)]
    res_peak = check_g8_exchangeability(peaked)  # type: ignore[arg-type]
    assert res_peak["exchangeable"] is False
    assert res_peak["is_compositional_domain"] is False
    assert float(res_peak["geom_cv"]) > 0.25

    # Smooth decay + symmetric-mixture SW_all cumulant signs (+, ~0, -, ~0) -> compositional_domain
    res_cum = check_g8_exchangeability(
        peaked,  # type: ignore[arg-type]
        sw_z_by_order={2: 12.0, 3: 0.4, 4: -9.5, 5: -0.3},
    )
    assert res_cum["cumulant_match"] is True
    assert res_cum["is_compositional_domain"] is True


# ---------------------------------------------------------------------------
# 3. Closed-form tau-adapted WH basis, Löwdin whitening & rank-1 peakedness
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("r,expected_pal_df", [(2, 6), (3, 12), (4, 45), (5, 117)])
def test_build_tau_adapted_wh_basis_exact(r: int, expected_pal_df: int) -> None:
    rc_perm = build_rc_word_perm(r).astype(np.intp)

    # Single-strand basis
    b_single = build_tau_adapted_wh_basis(r, is_palindromic_both_strand=False)
    assert b_single.shape == (4 ** r, 3 ** r)
    np.testing.assert_allclose(b_single.T @ b_single, np.eye(3 ** r), atol=1e-12)
    # Every column sums to zero along every axis
    b_nd = b_single.reshape((4,) * r + (3 ** r,))
    for ax in range(r):
        np.testing.assert_allclose(b_nd.sum(axis=ax), 0.0, atol=1e-12)

    # Palindromic both-strand basis: exact d_+(r), orthonormal, exact +1 eigenvector of P_tau
    b_pal = build_tau_adapted_wh_basis(r, is_palindromic_both_strand=True)
    assert b_pal.shape == (4 ** r, expected_pal_df)
    assert expected_pal_df == palindromic_sym_df(r)
    np.testing.assert_allclose(b_pal.T @ b_pal, np.eye(expected_pal_df), atol=1e-12)
    np.testing.assert_allclose(b_pal[rc_perm, :], b_pal, atol=1e-12)
    # Exact same column span as stats._cached_default_symmetric_basis
    b_ref = stats._cached_default_symmetric_basis((4,) * r)
    proj = b_ref.T @ b_pal
    np.testing.assert_allclose(proj.T @ proj, np.eye(expected_pal_df), atol=1e-12)


@pytest.mark.parametrize("is_pal", [False, True])
def test_lowdin_whiten_wh_scores_background_and_contrast(is_pal: bool) -> None:
    r = 3
    mask = Mask((0, 1, 2))
    sw = _kron_all([_c_sw()] * r).reshape((4,) * r)
    # Add small non-palindromic component only when single-strand
    obs_bg = 1000.0 * np.exp(0.15 * sw)
    if is_pal:
        rc = build_rc_word_perm(r).astype(np.intp)
        obs_bg = 0.5 * (obs_bg.ravel() + obs_bg.ravel()[rc]).reshape((4,) * r)
    m0 = ipf.ipf(obs_bg)
    fisher = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=is_pal)
    z_sym, b_wh = lowdin_whiten_wh_scores(obs_bg, m0.expected, fisher, is_pal)
    kappa = 2.0 if is_pal else 1.0
    u_dual = la.solve_triangular(
        fisher.chol_inv_fisher,
        fisher.eff_basis.T @ ((obs_bg.ravel() - m0.expected.ravel()) / m0.expected.ravel()),
        lower=True,
    )
    chi2_ref = float(np.dot(u_dual, u_dual)) / kappa
    assert math.isclose(float(np.dot(z_sym, z_sym)), chi2_ref, rel_tol=1e-10)
    assert b_wh.shape == (4 ** r, z_sym.size)

    # Binary contrast table 4^r x 2
    obs_fg = 500.0 * np.exp(+0.12 * sw)
    obs_bg2 = 500.0 * np.exp(-0.12 * sw)
    if is_pal:
        rc = build_rc_word_perm(r).astype(np.intp)
        obs_fg = 0.5 * (obs_fg.ravel() + obs_fg.ravel()[rc]).reshape((4,) * r)
        obs_bg2 = 0.5 * (obs_bg2.ravel() + obs_bg2.ravel()[rc]).reshape((4,) * r)
    obs_c = np.stack([obs_bg2, obs_fg], axis=-1)
    m0_c = ipf.ipf(obs_c)
    f_c = stats.build_null_space_fisher(m0_c.expected, is_palindromic_both_strand=is_pal)
    z_c, _ = lowdin_whiten_wh_scores(obs_c, m0_c.expected, f_c, is_pal)
    u_c = la.solve_triangular(
        f_c.chol_inv_fisher,
        f_c.eff_basis.T @ ((obs_c.ravel() - m0_c.expected.ravel()) / m0_c.expected.ravel()),
        lower=True,
    )
    chi2_c_ref = float(np.dot(u_c, u_c)) / kappa
    assert math.isclose(float(np.dot(z_c, z_c)), chi2_c_ref, rel_tol=1e-10)
    assert mask.is_palindromic


def test_fit_rank1_factor_peakedness_oracle17() -> None:
    # 1-vs-3 focal word: pi_j = 1.0
    e_a = np.array([0.75, -0.25, -0.25, -0.25])
    e_a /= np.linalg.norm(e_a)
    u_focal = 5.0 * _kron_all([e_a] * 4)
    res_f = fit_rank1_factor_peakedness(u_focal, 4)
    assert float(res_f["rank1_var_frac"]) > 0.999
    assert all(math.isclose(p, 1.0, abs_tol=1e-6) for p in res_f["pos_peakedness"])  # type: ignore[union-attr]
    assert math.isclose(float(res_f["pred_best_word_share"]), 1.0, abs_tol=1e-6)
    assert res_f["is_degenerate_iupac"] is False

    # 1-vs-1 contrast: pi_j = 2/3
    c_1v1 = np.array([1.0, -1.0, 0.0, 0.0]) / math.sqrt(2.0)
    u_1v1 = 4.0 * _kron_all([c_1v1] * 3)
    res_1v1 = fit_rank1_factor_peakedness(u_1v1, 3)
    assert float(res_1v1["rank1_var_frac"]) > 0.999
    assert all(math.isclose(p, 2.0 / 3.0, abs_tol=1e-6) for p in res_1v1["pos_peakedness"])  # type: ignore[union-attr]
    assert res_1v1["is_degenerate_iupac"] is False

    # Oracle #17: 2-vs-2 / WWWW degenerate IUPAC: pi_j = 1/3 -> is_degenerate_iupac = True
    u_wwww = 6.0 * _kron_all([_c_sw()] * 4)
    res_w = fit_rank1_factor_peakedness(u_wwww, 4)
    assert float(res_w["rank1_var_frac"]) > 0.999
    assert all(math.isclose(p, 1.0 / 3.0, abs_tol=1e-6) for p in res_w["pos_peakedness"])  # type: ignore[union-attr]
    assert math.isclose(float(res_w["pred_best_word_share"]), (1.0 / 3.0) ** 4, abs_tol=1e-6)
    assert res_w["is_degenerate_iupac"] is True

    # Zero tensor safe guard
    res_0 = fit_rank1_factor_peakedness(np.zeros(256), 4)
    assert res_0["rank1_var_frac"] == 0.0
    assert res_0["is_degenerate_iupac"] is False


# ---------------------------------------------------------------------------
# 4. Post-peel Rao projections, WH max scan, relational sector, Amari
# ---------------------------------------------------------------------------
def test_post_peel_rao_projections_templates_and_oracle10() -> None:
    # r = 2 pure WC_pair -> R^2(WC_pair) ~ 1.0 and GU_wobble_orth == 0.0 (Oracle #10)
    mask2 = Mask((0, 3))
    wc = np.kron(_c_sw(), _c_sw()) - np.kron(_c_ry(), _c_ry()) - np.kron(_c_km(), _c_km())
    obs2 = 2000.0 * np.exp(0.15 * wc).reshape(4, 4)
    m0_2 = ipf.ipf(obs2)
    f_2 = stats.build_null_space_fisher(m0_2.expected, is_palindromic_both_strand=False)
    rao2 = post_peel_rao_projections(obs2, m0_2, f_2, mask2, strand_mode="single")
    t2 = rao2["templates"]
    assert rao2["top_phys_axis"] == "WC_pair"
    assert float(t2["WC_pair"]["r2"]) > 0.99  # type: ignore[index]
    assert abs(float(t2["GU_wobble_orth"]["z"])) < 1e-10  # type: ignore[index]
    assert 0.0 <= float(rao2["top_phys_r2"]) <= 1.0

    # r = 4 symmetric pair mask {0,1,6,7} -> WC_stack present and NO WC_pair
    mask4 = Mask((0, 1, 6, 7))
    wc_m = np.full((4, 4), -0.25)
    wc_m[0, 3] = wc_m[3, 0] = wc_m[1, 2] = wc_m[2, 1] = 0.75
    wc_stack = np.zeros((4, 4, 4, 4))
    for a, b, c, d in itertools.product(range(4), repeat=4):
        wc_stack[a, b, c, d] = wc_m[a, d] * wc_m[b, c]
    obs4 = 1000.0 * np.exp(0.4 * wc_stack)
    m0_4 = ipf.ipf(obs4)
    f_4 = stats.build_null_space_fisher(m0_4.expected, is_palindromic_both_strand=False)
    rao4 = post_peel_rao_projections(
        obs4, m0_4, f_4, mask4, strand_mode="single", rung1_log_odds=np.array([0.2, -0.1, -0.1, 0.0])
    )
    t4 = rao4["templates"]
    assert "WC_pair" not in t4  # type: ignore[operator]
    assert "WC_stack" in t4  # type: ignore[operator]
    assert "GU_stack_orth" in t4  # type: ignore[operator]
    assert "CpG_coupling" in t4  # type: ignore[operator]
    assert rao4["top_phys_axis"] == "WC_stack"
    assert float(t4["WC_stack"]["r2"]) > 0.99  # type: ignore[index]
    assert math.isfinite(float(rao4["global_epistasis_r2"]))

    # Odd-r palindromic both-strand auto-masks RY_all & KM_all
    mask3 = Mask((0, 1, 2))
    obs3 = np.full((4, 4, 4), 100.0)
    m0_3 = ipf.ipf(obs3)
    f_3 = stats.build_null_space_fisher(m0_3.expected, is_palindromic_both_strand=True)
    rao3 = post_peel_rao_projections(obs3, m0_3, f_3, mask3, strand_mode="both")
    t3 = rao3["templates"]
    assert t3["RY_all"]["identifiable"] is False  # type: ignore[index]
    assert math.isnan(float(t3["RY_all"]["p"]))  # type: ignore[index]
    assert t3["KM_all"]["identifiable"] is False  # type: ignore[index]
    assert t3["SW_all"]["identifiable"] is True  # type: ignore[index]
    assert int(rao3["n_active_templates"]) == 1


def test_post_peel_vs_pre_peel_focal_leakage_oracle9() -> None:
    # Oracle #9: strong focal spike CTAG on r=4 single-strand.
    # Pre-peel projects strongly onto SW_all/RY_all/KM_all; post-peel blanks CTAG -> |z| < 1e-6!
    mask4 = Mask((0, 1, 2, 3))
    obs = np.full((4, 4, 4, 4), 1000.0)
    ctag = tuple_to_word_code((1, 3, 0, 2))
    obs.ravel()[ctag] += 10_000.0
    tbl = _make_bg_table(obs, mask4, "single")
    _, _, f_init, post = stats.scan_mask_with_peeling(
        tbl, max_peel=2, peel_alpha=1e-4, return_post_peel_state=True
    )
    m0_init = ipf.ipf(obs)
    rao_pre = post_peel_rao_projections(obs, m0_init, f_init, mask4, strand_mode="single")
    rao_post = post_peel_rao_projections(obs, post.cur_m0, post.cur_fisher, mask4, strand_mode="single")
    assert abs(float(rao_pre["templates"]["SW_all"]["z"])) > 6.0  # type: ignore[index]
    assert float(rao_pre["templates"]["SW_all"]["p_adj"]) < 1e-7  # type: ignore[index]
    assert abs(float(rao_post["templates"]["SW_all"]["z"])) < 1e-6  # type: ignore[index]
    assert abs(float(rao_post["templates"]["RY_all"]["z"])) < 1e-6  # type: ignore[index]
    assert abs(float(rao_post["templates"]["KM_all"]["z"])) < 1e-6  # type: ignore[index]


def test_wh_coordinate_max_scan() -> None:
    z = np.array([0.1, -0.5, 5.0, 0.2, np.nan])
    max_z, p_adj = wh_coordinate_max_scan(z)
    assert max_z == 5.0
    p1 = float(sp_stats.norm.sf(5.0) * 2.0)
    assert math.isclose(p_adj, 1.0 - (1.0 - p1) ** 4, rel_tol=1e-6)
    assert wh_coordinate_max_scan(np.array([np.nan])) == (0.0, 1.0)


@pytest.mark.parametrize("r,expected_dim", [(2, 3), (3, 6), (4, 21), (5, 60)])
def test_relational_sector_test_dims(r: int, expected_dim: int) -> None:
    exp = np.full((4,) * r, 1000.0)
    f = stats.build_null_space_fisher(exp, is_palindromic_both_strand=False)
    # Plant a V_4-invariant interaction: SW^r for even r, SW^{r-2}⊗RY⊗KM for odd r
    if r % 2 == 0:
        vecs = [_c_sw()] * r
    else:
        vecs = [_c_sw()] * (r - 2) + [_c_ry(), _c_km()]
    pat = _kron_all(vecs).reshape((4,) * r)
    probs = np.exp(0.08 * (2.0 ** r) * pat)
    probs /= probs.sum()
    obs = (1000.0 * (4 ** r)) * probs
    m0 = ipf.ipf(obs)
    stat, df_rel, p_val = relational_sector_test(obs, m0, f, r, is_palindromic_both_strand=False)
    assert df_rel == expected_dim
    assert stat > 0.0
    assert p_val < 1e-4

    # For odd r, SW_all is NOT V_4-invariant -> relational sector gives stat ≈ 0, p ≈ 1
    if r % 2 == 1:
        obs_sw = _make_sw_table(r, 1000.0 * (4 ** r), eps=0.08)
        m0_sw = ipf.ipf(obs_sw)
        stat_sw, _, p_sw = relational_sector_test(obs_sw, m0_sw, f, r, is_palindromic_both_strand=False)
        assert stat_sw < 1e-8
        assert p_sw > 0.99


def test_amari_order_decomposition_pythagorean() -> None:
    # Background 4^3: sum(KL_1..3) == D_KL(p || uniform)
    rng = np.random.default_rng(7)
    counts_bg = rng.uniform(50.0, 200.0, size=(4, 4, 4))
    kl_bg = amari_order_decomposition(counts_bg)
    assert len(kl_bg) == 3
    p = counts_bg / counts_bg.sum()
    u = np.full_like(p, 1.0 / p.size)
    total_kl = float(np.sum(p * np.log(p / u)))
    assert math.isclose(sum(kl_bg), total_kl, rel_tol=1e-7, abs_tol=1e-10)

    # Pure top-order SW^3 background: KL_1 == KL_2 == 0, all mass in KL_3
    sw3 = _make_sw_table(3, 10_000.0, eps=0.2)
    kl_sw3 = amari_order_decomposition(sw3)
    assert kl_sw3[0] < 1e-10
    assert kl_sw3[1] < 1e-10
    assert kl_sw3[2] > 1e-3

    # Contrast 4^3 x 2: sum(KL_1..3) == I(X_S; L)
    fg = _make_sw_table(3, 5000.0, eps=+0.15)
    bg = _make_sw_table(3, 5000.0, eps=-0.15)
    counts_c = np.stack([bg, fg], axis=-1)
    kl_c = amari_order_decomposition(counts_c, is_contrast=True)
    assert len(kl_c) == 3
    assert kl_c[0] < 1e-10
    assert kl_c[1] < 1e-10
    assert kl_c[2] > 1e-3
    pc = counts_c / counts_c.sum()
    indep = pc.sum(axis=-1, keepdims=True) * pc.sum(axis=(0, 1, 2), keepdims=True)
    mi = float(np.sum(pc * np.log(pc / indep)))
    assert math.isclose(sum(kl_c), mi, rel_tol=1e-7, abs_tol=1e-10)


# ---------------------------------------------------------------------------
# 5. Excess spectrum, geometry families, 8-leaf tree & FWER
# ---------------------------------------------------------------------------
def test_excess_spectrum_no_double_df_division() -> None:
    masks = [Mask((0, d)) for d in range(1, 10)]
    df_vals = np.full(len(masks), 9.0)
    cal_scales = np.full(len(masks), 2.0)
    # Plant strong 3-bp periodicity: d % 3 == 0 has E = 1.0 (g2 = 2 * 9 * 2 = 36), others E = 0.0 (g2 = 18)
    g2_vals = np.array([36.0 if d % 3 == 0 else 18.0 for d in range(1, 10)])
    perm_mat = np.full((len(masks), 50), 18.0)
    rng = np.random.default_rng(1)
    perm_mat += rng.normal(0.0, 0.5, size=perm_mat.shape)

    res = excess_spectrum_and_phase_contrast(
        masks, g2_vals, df_vals, cal_scales, perm_matrix=perm_mat
    )
    e = np.asarray(res["excess_e"])
    # Check NO double-df division: on-frame E ≈ 1.0 (NOT ~9.0 or ~0.11)
    assert math.isclose(float(e[2]), 1.0, abs_tol=0.1)
    assert math.isclose(float(e[0]), 0.0, abs_tol=0.1)
    assert math.isclose(float(res["phase_contrast"]), 1.0, abs_tol=0.1)
    assert float(res["phase_p"]) < 0.05
    assert int(res["n_on_frame"]) == 3
    assert int(res["n_off_frame"]) == 6
    assert 0 in res["gap_profile"]  # type: ignore[operator]

    # Block jackknife path
    blk_mat = np.tile(g2_vals[:, None], (1, 10)) + rng.normal(0.0, 0.5, size=(len(masks), 10))
    res_b = excess_spectrum_and_phase_contrast(
        masks, g2_vals, df_vals, cal_scales, block_g2_matrix=blk_mat
    )
    assert float(res_b["phase_p"]) < 0.01


def test_assign_geometry_family() -> None:
    assert assign_geometry_family(Mask((0, 1, 2))) == "contiguous"
    assert assign_geometry_family(Mask((0, 2))) == "pair_lag_d"
    assert assign_geometry_family(Mask((0, 3))) == "3bp_frame"
    assert assign_geometry_family(Mask((0, 1, 6, 7))) == "antiparallel_stack"
    assert assign_geometry_family(Mask((0, 2, 6, 8))) == "variable_spacer_dyad"
    assert assign_geometry_family(Mask((0, 3, 6))) == "3bp_frame"
    assert assign_geometry_family(Mask((0, 1, 4))) == "gapped_general"


def test_classify_mask_regime_all_8_leaves() -> None:
    base_flags = {
        "g0_hygiene": True,
        "g1_min_effect": True,
        "g2_rung3": True,
        "g3_strat_jk": True,
        "g4_e4_or_c10": True,
        "g5_full_4r": True,
        "g6_post_peel": True,
        "g7_order_specific": True,
        "g8_exchangeable": True,
    }
    kw = dict(
        p_mask_adj=1e-6,
        alpha_m=0.05,
        epsilon_rms=0.08,
        delta0_mask=0.03,
        downsampling_stable=True,
        g8_is_compositional_domain=False,
        p_res_cal=1e-6,
        f_peel_star_1=0.05,
        f_peel_star_kmax=0.10,
        k_peeled=0,
        rank1_var_frac=0.95,
        pos_peakedness=(1.0 / 3.0,) * 4,
        n_eff_wh=10.0,
        df_eff=81.0,
        top_phys_p_adj=1e-6,
        top_phys_r2=0.90,
        admissibility_flags=base_flags,
    )
    # 1. null
    assert classify_mask_regime(**{**kw, "p_mask_adj": 0.2}) == ("null", "none")
    # 2. below_min_effect (eps <= delta0 and downsampling_stable=False)
    assert classify_mask_regime(**{**kw, "epsilon_rms": 0.01}) == ("below_min_effect", "none")
    assert classify_mask_regime(**{**kw, "downsampling_stable": False}) == ("below_min_effect", "none")
    # 3. compositional_domain
    assert classify_mask_regime(**{**kw, "g8_is_compositional_domain": True}) == (
        "compositional_domain",
        "none",
    )
    # 4. focal & multi_motif
    assert classify_mask_regime(**{**kw, "p_res_cal": 0.5, "k_peeled": 1, "f_peel_star_1": 0.9}) == (
        "focal",
        "none",
    )
    assert classify_mask_regime(
        **{**kw, "p_res_cal": 0.5, "k_peeled": 3, "f_peel_star_1": 0.4, "f_peel_star_kmax": 0.9}
    ) == ("multi_motif", "none")
    # 5. diffuse subtypes: degenerate_iupac, structured_low_rank, isotropic_cloud
    assert classify_mask_regime(**kw) == ("diffuse", "degenerate_iupac")
    assert classify_mask_regime(**{**kw, "rank1_var_frac": 0.3}) == (
        "diffuse",
        "structured_low_rank",
    )
    assert classify_mask_regime(
        **{**kw, "rank1_var_frac": 0.2, "n_eff_wh": 60.0, "top_phys_r2": 0.05}
    ) == ("diffuse", "isotropic_cloud")
    # 6. hybrid
    assert classify_mask_regime(**{**kw, "f_peel_star_kmax": 0.6, "k_peeled": 1}) == (
        "hybrid",
        "none",
    )
    # 7. unresolved (failed gate or f_peel_star_kmax >= 0.70 with significant residual)
    assert classify_mask_regime(**{**kw, "f_peel_star_kmax": 0.75, "k_peeled": 2}) == (
        "unresolved",
        "none",
    )
    bad_flags = {**base_flags, "g3_strat_jk": False}
    assert classify_mask_regime(**{**kw, "admissibility_flags": bad_flags}) == (
        "unresolved",
        "none",
    )


# ---------------------------------------------------------------------------
# 6. End-to-end orchestrators, FWER allocation & family aggregation
# ---------------------------------------------------------------------------
def test_decompose_background_focal_vs_diffuse_and_fwer() -> None:
    mask4 = Mask((0, 1, 2, 3))

    # Pure (SW)^4 -> diffuse (degenerate_iupac)
    obs_sw = _make_sw_table(4, 150_000.0, eps=0.04)
    tbl_sw = _make_bg_table(obs_sw, mask4, "single")
    cfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)
    card_sw = decompose_background_mask(tbl_sw, config=cfg)
    assert card_sw.regime == "diffuse"
    assert card_sw.diffuse_subtype == "degenerate_iupac"
    assert card_sw.top_phys_axis == "SW_all"
    assert card_sw.top_phys_r2 > 0.90
    # JSON round-trip check
    json.dumps(card_sw.to_dict())

    # Single-word spike -> focal
    obs_sp = np.full((4, 4, 4, 4), 1000.0)
    obs_sp.ravel()[tuple_to_word_code((1, 3, 0, 2))] += 1200.0
    tbl_sp = _make_bg_table(obs_sp, mask4, "single")
    card_sp = decompose_background_mask(tbl_sp, config=cfg)
    assert card_sp.regime == "focal"
    assert card_sp.k_peeled == 1
    assert card_sp.f_peel_star_1 > 0.95

    # FWER allocation & geometry-family aggregation
    cards_fwer = apply_decomposition_fwer([card_sw, card_sp], alpha=0.05)
    assert len(cards_fwer) == 2
    assert cards_fwer[0].regime == "diffuse"
    assert cards_fwer[1].regime == "focal"
    fams = aggregate_geometry_families(cards_fwer)
    assert len(fams) == 1
    assert fams[0].family == "contiguous"
    assert fams[0].n_masks == 2
    assert fams[0].n_diffuse == 1

    # joint_fwer_split path
    cards_j = apply_decomposition_fwer([card_sw, card_sp], alpha=0.05, joint_fwer_split=(0.75, 0.25))
    assert cards_j[0].p_mask_adj >= cards_fwer[0].p_mask_adj


def test_decompose_background_odd_r_palindromic_alias_oracle8() -> None:
    # Oracle #8: odd-r palindromic both-strand alias spike (+AAT/ATT and +ACT/AGT)
    mask3 = Mask((0, 1, 2))
    obs = np.full((4, 4, 4), 2000.0)
    aat = tuple_to_word_code((0, 0, 3))
    rc_aat = int(build_rc_word_perm(3)[aat])
    obs.ravel()[aat] += 600.0
    obs.ravel()[rc_aat] += 600.0
    tbl = _make_bg_table(obs, mask3, "both")
    card = decompose_background_mask(tbl, config=DecompositionConfig(peel_alpha_decomp=1e-4))
    assert card.regime == "focal"
    assert card.alias_flag is True
    assert card.n_aliased_peels >= 1
    assert card.f_peel_star_1 > 0.95


def test_decompose_contrast_mask_diffuse_sw() -> None:
    # r = 4 pure (SW)^4 contrast: K_max = 8 < 2^4 = 16, so post-peel residual remains strongly diffuse
    mask4 = Mask((0, 1, 2, 3))
    fg = _make_sw_table(4, 100_000.0, eps=+0.04)
    bg = _make_sw_table(4, 100_000.0, eps=-0.04)
    tbl = _make_contrast_table(np.stack([bg, fg], axis=-1), mask4, "single")
    card = decompose_contrast_mask(tbl, config=DecompositionConfig(min_effect_mask_delta0=0.0))
    assert card.regime == "diffuse"
    assert card.top_phys_axis == "SW_all"
    assert card.top_phys_r2 > 0.85
    assert math.isclose(card.n_eff_cell, 256.0, rel_tol=5e-2)
    assert card.amari_order_kl[0] < 1e-8
    assert card.amari_order_kl[1] < 1e-8
    assert card.amari_order_kl[2] < 1e-8
    assert card.amari_order_kl[3] > 1e-4
    json.dumps(card.to_dict())
