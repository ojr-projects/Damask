"""Unit tests for Phase 4A Wave 4A-0 contracts and prerequisite hooks."""

from __future__ import annotations

import math

import numpy as np
import pytest

from damask import (
    calibration,
    contrasts,
    counting,
    ipf,
    masks as masks_mod,
    stats,
    synth,
)
from damask.types import (
    Corpus,
    DecompositionConfig,
    Mask,
    MaskCountTable,
    PostPeelState,
)


def test_decomposition_config_validation() -> None:
    cfg = DecompositionConfig(min_effect_mask_delta0=0.03, joint_fwer_split=(0.75, 0.25))
    assert cfg.suppress_diffuse_words is True
    with pytest.raises(ValueError, match="sum to 1.0"):
        DecompositionConfig(joint_fwer_split=(0.5, 0.4))
    with pytest.raises(ValueError, match="peel_alpha_decomp"):
        DecompositionConfig(peel_alpha_decomp=1.2)


def test_scan_mask_with_peeling_post_peel_state_and_alias_telescoping() -> None:
    # Single spike on palindromic r=3 both-strand AAT (2-orbit collinear tie with ACT).
    mask = Mask((0, 1, 2))
    obs = np.full((4, 4, 4), 2000.0, dtype=np.float64)
    aat = masks_mod.str_to_word_code("AAT")
    att = masks_mod.str_to_word_code("ATT")
    obs[masks_mod.word_code_to_tuple(aat, 3)] *= math.exp(0.8)
    obs[masks_mod.word_code_to_tuple(att, 3)] *= math.exp(0.8)
    tbl = MaskCountTable(mask, obs, int(round(obs.sum())), int(round(obs.sum())), "both")

    m_res, scan, _, state = stats.scan_mask_with_peeling(
        tbl, peel_alpha=1e-4, max_peel=4, return_post_peel_state=True, stop_half_df=True
    )
    assert isinstance(state, PostPeelState)
    assert state.n_aliased_peels == 1
    assert state.peel_g2_trace.size == 1
    assert state.g2_res_trace[-1] < 1e-6
    assert abs((state.g2_init - state.g2_res_trace[-1]) - float(np.sum(state.peel_g2_trace))) < 1e-6
    assert m_res.g2 == pytest.approx(state.g2_init, rel=1e-12)
    # Word-level output remains safely aliased (NaN + shared alias_group)
    r_aat = int(np.flatnonzero(scan.word_code == aat)[0])
    assert scan.test_kind[r_aat] == "T2a_aliased"
    assert np.isnan(scan.p_value[r_aat])


def test_block_variance_exposes_v_mat_and_rao_scott_catches_anisotropic_spike() -> None:
    # Verify BlockVarianceResult.v_mat shape and exact anisotropic 1-direction
    # overdispersion (lambda_1 >> 1 at B=50, d=81; nu=49 < 2*d=162) where order=1
    # fails to shrink df_eff while order='auto' (Wishart U-statistic, nu >= 10) catches it!
    from damask.types import BlockCountTables

    mask = Mask((0, 1, 2, 3))
    r = 4
    n_cells = 4 ** r
    n_blocks = 50
    base = 5000.0
    rng = np.random.default_rng(4101)
    # Build SW^4 direction (norm = 1 across 256 cells).
    c_sw = np.array([-0.5, 0.5, 0.5, -0.5], dtype=np.float64)
    v_sw = np.kron(np.kron(c_sw, c_sw), np.kron(c_sw, c_sw))
    # Inject strong blockwise variance purely along v_sw (lambda_1 ~ 50, others ~ 1).
    block_counts = np.empty((n_blocks,) + (4,) * r, dtype=np.int32)
    for b in range(n_blocks):
        lam = base + rng.normal(0.0, 600.0) * v_sw
        probs = np.clip(lam, 1.0, None)
        probs /= probs.sum()
        block_counts[b] = rng.multinomial(int(base * n_cells), probs).reshape((4,) * r).astype(np.int32)
    tot_counts = block_counts.sum(axis=0).astype(np.int64)
    n_win = int(tot_counts.sum())
    tbl = MaskCountTable(mask, tot_counts, n_win, n_win, "single")
    blk = BlockCountTables(
        mask=mask,
        block_counts=block_counts,
        block_windows=np.full(n_blocks, n_win // n_blocks, dtype=np.int64),
        block_unit="sequence",
        n_loci=n_win,
        strand_mode="single",
    )
    m0 = ipf.ipf(tbl.counts)
    fisher = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=False)
    bv = calibration.block_jackknife_variance(tbl, blk, m0, fisher)
    assert bv.v_mat is not None
    assert bv.v_mat.shape == (fisher.effective_df, blk.n_blocks)

    t1 = stats.test_mask_t1(tbl, m0, fisher=fisher)
    rs1 = calibration.rao_scott_scale_t1(t1, tbl, blk, fisher, order=1)
    rs_auto = calibration.rao_scott_scale_t1(t1, tbl, blk, fisher, order="auto")
    assert rs1.df_eff == pytest.approx(81.0, abs=1e-12)
    assert rs_auto.df_eff is not None and rs_auto.df_eff < 25.0
    assert rs_auto.rs_scale is not None and rs_auto.rs_scale > rs1.rs_scale * 3.0


def test_stratified_q_cmh_gc_and_e4_modes() -> None:
    corpus = synth.generate_gc_mixture(
        80, 1500, gc_probs=(0.30, 0.70), weights=(0.5, 0.5), seed=4102, strand_mode="single"
    )
    m = Mask((0, 1, 3))
    q_gc = calibration.stratified_q_cmh(
        corpus, m, mode="gc_cmh", n_strata=8, gc_window_bp=1500, explainer="E2", block_size=1500
    )
    assert q_gc.df == 27
    assert q_gc.g2 < 60.0
    assert q_gc.p_value > 0.01

    q_e4 = calibration.stratified_q_cmh(
        corpus, m, mode="e4_gc_cmh", n_strata=8, gc_window_bp=1500, e4_max_span=6
    )
    assert q_e4.df == 27
    assert q_e4.g2 < 60.0


def test_permutation_max_t_c1_g2_mask_z_matrix_and_strict_strata_guard() -> None:
    c_s9 = synth.generate_equal_freq_contrast(
        30, 200, Mask((0, 1)), masks_mod.str_to_word_code("CG"), interaction_delta=0.6, seed=4103
    )
    # Missing strata with stratified=True MUST raise ValueError (Carbon [CRITICAL-3]).
    with pytest.raises(ValueError, match="corpus.strata is None"):
        contrasts.permutation_max_t_c1(
            c_s9, [Mask((0, 1))], n_perm=19, seed=0, stratified=True, stat="g2_mask_z"
        )
    # auto_gc_strata + stratify_gc_var + return_perm_matrix work cleanly across orders.
    acc, pmat = contrasts.permutation_max_t_c1(
        c_s9,
        [Mask((0, 1)), Mask((0, 1, 2, 3))],
        n_perm=29,
        seed=4104,
        stratified=True,
        auto_gc_strata=True,
        stratify_gc_var=True,
        stat="g2_mask_z",
        return_perm_matrix=True,
    )
    assert pmat.shape == (2, 29)
    assert acc.max_stats.shape == (29,)
    assert np.all(np.isfinite(acc.max_stats))
    # Pivotalized max_stats should lie on a ~standard normal extreme scale, not ~81..120!
    assert float(np.median(acc.max_stats)) < 5.0


def test_peel_contrast_mask_curve_k2_and_k3_and_behrens_fisher() -> None:
    # K=2 single planted differential word
    c_s9 = synth.generate_equal_freq_contrast(
        40, 300, Mask((0, 1, 2)), masks_mod.str_to_word_code("ACG"), interaction_delta=0.9, seed=4105
    )
    tbl2 = contrasts.build_contrast_table(c_s9, Mask((0, 1, 2)))
    _, scan2, f2 = contrasts.test_contrast_c1_mask(tbl2, return_fisher=True)
    assert f2.effective_df == 27
    st2 = contrasts.peel_contrast_mask_curve(tbl2, peel_alpha=1e-4)
    assert st2.peel_g2_trace.size >= 1
    assert abs((st2.g2_init - st2.g2_res_trace[-1]) - float(np.sum(st2.peel_g2_trace))) < 1e-6

    # K=3 multi-class table
    obs3 = np.full((4, 4, 3), 1000.0, dtype=np.float64)
    obs3[0, 1, 2] *= math.exp(0.9)
    tbl3 = MaskCountTable(
        Mask((0, 1)), obs3, int(round(obs3.sum())), int(round(obs3.sum())), "single", ("A", "B", "C")
    )
    st3 = contrasts.peel_contrast_mask_curve(tbl3, peel_alpha=1e-4)
    assert st3.peel_g2_trace.size == 1
    assert st3.g2_res_trace[-1] < 1e-6

    # E4 gap-stratified binary contrast & Behrens-Fisher dispersion check
    q_c1 = contrasts.e4_gap_stratified_contrast_c1(c_s9, Mask((0, 1, 3)), e4_max_span=6)
    assert q_c1.df == 27
    bf = contrasts.check_behrens_fisher_dispersion(c_s9, Mask((0, 1, 2)), max_blocks=32)
    assert "ratio" in bf and "flag" in bf
