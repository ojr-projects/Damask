"""Multi-seed end-to-end oracle-fail suite for Phase 4A + Opus 5.6 remediation (P4-B23).

Runs through the public ``scan_background`` / ``scan_contrast`` / ``explore``
APIs, honours ``SEED_OFFSET`` env var (verified across >= 5 seed streams),
asserts rates over multiple seeds (never tuned to one draw), and kills Audit F's
previously surviving mutants (M01, M07, M13, M14, M16, M20, M21, M25).
"""

from __future__ import annotations

import math
import os
import warnings

import numpy as np
import pytest
from scipy import linalg as la

from damask import calibration, contrasts, counting, decomposition, io, ipf, pipeline, stats, surrogates, synth
from damask.masks import build_rc_word_perm, str_to_word_code
from damask.types import DecompositionConfig, Mask, MaskCountTable, ScanConfig


def _seed(base: int) -> int:
    off = int(os.environ.get("SEED_OFFSET", "0"))
    return int(base + off * 10007)


def _c_sw() -> np.ndarray:
    return np.array([-0.5, 0.5, 0.5, -0.5], dtype=np.float64)


# ---------------------------------------------------------------------------
# 1. P4-B1 / Mutant M16: stratified gc_cmh & E4 MUST reach 'focal' post-peel
# ---------------------------------------------------------------------------
def test_oracle_p4_b1_m16_stratified_focal_recovery() -> None:
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)
    m4 = Mask((0, 1, 2, 3))
    m_gap = Mask((0, 1, 3))
    gc_focal = 0
    e4_focal = 0
    n_reps = 5
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        for s in range(n_reps):
            base = synth.generate_iid(20, 4_000, seed=_seed(5100 + s), strand_mode="single")
            p4 = synth.plant_word(base, m4, str_to_word_code("CTAG"), log_fold_lambda=1.2, seed=_seed(5120 + s))
            r_gc = pipeline.run_background_scan(
                p4, ScanConfig(max_span=4, orders=(4,), explainer="E2", strand_mode="single"),
                masks=[m4], calibration_mode="gc_cmh", decomposition=dcfg,
            )
            assert r_gc.decomposition_cards is not None
            c_gc = r_gc.decomposition_cards[0]
            gc_focal += int(c_gc.regime in ("focal", "multi_motif") and c_gc.f_peel_star_1 > 0.70)

            pg = synth.plant_word(base, m_gap, str_to_word_code("ACG"), log_fold_lambda=1.2, seed=_seed(5140 + s))
            r_e4 = pipeline.run_background_scan(
                pg, ScanConfig(max_span=4, orders=(3,), explainer="E4", strand_mode="single", e4_max_span=4),
                masks=[m_gap], calibration_mode="gc_cmh", decomposition=dcfg,
            )
            assert r_e4.decomposition_cards is not None
            c_e4 = r_e4.decomposition_cards[0]
            e4_focal += int(c_e4.regime in ("focal", "multi_motif") and c_e4.f_peel_star_1 > 0.70)

    assert gc_focal >= 4, f"Expected >=4/5 focal under gc_cmh (kills M16), got {gc_focal}/{n_reps}"
    assert e4_focal >= 4, f"Expected >=4/5 focal under E4 (kills M16), got {e4_focal}/{n_reps}"


# ---------------------------------------------------------------------------
# 2. P4-B2 & P4-B3 / Mutant M20: sparse + 1:5 tandem repeat contrast max-T
# ---------------------------------------------------------------------------
def test_oracle_p4_b2_b3_m20_contrast_sparse_and_tandem() -> None:
    # (a) 1:5 imbalanced tandem repeat null: word FWER stays controlled via sqrt(c_BF)
    m3 = Mask((0, 1, 2))
    fwer_tand = 0
    n_reps = 12
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        for s in range(n_reps):
            rng = np.random.default_rng(_seed(5200 + s))
            seqs = [np.tile(rng.integers(0, 4, size=500, dtype=np.uint8), 4) for _ in range(40)]
            seqs += [rng.integers(0, 4, size=2000, dtype=np.uint8) for _ in range(200)]
            labels = np.array([1] * 40 + [0] * 200, dtype=np.int32)
            corp = io.corpus_from_sequences(seqs, strand_mode="single", labels=labels)
            r = pipeline.scan_contrast(
                corp, ScanConfig(max_span=3, orders=(3,), strand_mode="single", seed=_seed(5220 + s)),
                masks=[m3], n_perm=99, stratified=False,
            )
            fwer_tand += int(np.any(r.rejected))
    assert fwer_tand <= 3, f"1:5 tandem C1 max-T inflated: {fwer_tand}/{n_reps}"

    # (b) Mutant M20 (kappa=1 in BF studentiser): palindromic both-strand tandem null
    # Must keep exact factor-of-2 variance accounting on palindromic mask.
    fwer_pal = 0
    for s in range(12):
        rng = np.random.default_rng(_seed(5250 + s))
        seqs = [np.tile(rng.integers(0, 4, size=400, dtype=np.uint8), 4) for _ in range(20)]
        seqs += [rng.integers(0, 4, size=1600, dtype=np.uint8) for _ in range(20)]
        corp = io.corpus_from_sequences(
            seqs, strand_mode="both", labels=np.array([1] * 20 + [0] * 20, dtype=np.int32)
        )
        pr = contrasts.permutation_max_t_c1(
            corp, [Mask((0, 1, 2, 3))], n_perm=99, seed=_seed(5270 + s), stratified=False, min_expected_cell=0.0
        )
        fwer_pal += int(float(pr.mask_p_adj[0]) <= 0.05)
    assert fwer_pal <= 3, f"Palindromic BF max-T inflated (kills M20): {fwer_pal}/12"


# ---------------------------------------------------------------------------
# 3. Mutant M01: kappa=2 in palindromic Rao projections
# ---------------------------------------------------------------------------
def test_oracle_m01_palindromic_rao_kappa2_exact() -> None:
    m4 = Mask((0, 1, 2, 3))
    sw4 = np.einsum("i,j,k,l->ijkl", _c_sw(), _c_sw(), _c_sw(), _c_sw())
    obs = 1000.0 * np.exp(0.10 * 16.0 * sw4)
    rc = build_rc_word_perm(4).astype(np.intp)
    obs = 0.5 * (obs.ravel() + obs.ravel()[rc]).reshape(4, 4, 4, 4)
    m0 = ipf.ipf(obs)
    f_pal = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=True)
    rao = decomposition.post_peel_rao_projections(obs, m0, f_pal, m4, strand_mode="both")
    z_sw = float(rao["templates"]["SW_all"]["z"])  # type: ignore[index]
    chi2_adj = float(rao["chi2_score_adj"])
    # On exact pure SW^4, z_SW^2 MUST equal chi2_score_adj (NOT 2x chi2_score_adj if kappa=1!).
    assert math.isclose(z_sw * z_sw, chi2_adj, rel_tol=1e-6), (
        f"M01 killed: z_SW^2={z_sw**2:.3f} != chi2_score_adj={chi2_adj:.3f}"
    )


# ---------------------------------------------------------------------------
# 4. Mutant M21: kappa=2 in palindromic E4 contrast CMH
# ---------------------------------------------------------------------------
def test_oracle_m21_palindromic_e4_contrast_cmh_null_level() -> None:
    m_gap = Mask((0, 2, 4))
    rej = 0
    n_reps = 24
    for s in range(n_reps):
        c_null = synth.generate_equal_freq_contrast(
            30, 500, m_gap, str_to_word_code("ACG"), interaction_delta=0.0,
            seed=_seed(5300 + s), strand_mode="both",
        )
        res = contrasts.e4_gap_stratified_contrast_c1(c_null, m_gap, e4_max_span=6)
        rej += int(res.p_value <= 0.05)
    # With kappa=1 bug, palindromic E4 Q_CMH doubles -> ~10-18/24 rejections.
    assert rej <= 4, f"M21 killed: palindromic E4 contrast CMH inflated {rej}/{n_reps}"


# ---------------------------------------------------------------------------
# 5. Mutant M07 & M14: block-calibrated peel gate & post-peel block residual
# ---------------------------------------------------------------------------
def test_oracle_m07_m14_block_calibrated_peel_and_residual() -> None:
    # (a) M14: 4x tandem repeat null with block_tables MUST NOT peel spurious words.
    m3 = Mask((0, 1, 2))
    peeled_null = 0
    for s in range(10):
        rng = np.random.default_rng(_seed(5400 + s))
        seqs = [np.tile(rng.integers(0, 4, size=1000, dtype=np.uint8), 4) for _ in range(24)]
        corp = io.corpus_from_sequences(seqs, strand_mode="single")
        tbl = counting.count_mask(corp, m3)
        blk = counting.count_mask_blocks(corp, m3, block_size=4000, max_blocks=24)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            card = decomposition.decompose_background_mask(
                tbl, block_tables=blk, admissibility_overrides={"calibrated": True}
            )
        peeled_null += int(card.k_peeled > 0)
    assert peeled_null <= 3, f"M14 killed: uncalibrated peeling on tandem null {peeled_null}/10"

    # (b) M07: strong focal spike on top of mildly overdispersed blocks -> post-peel
    # residual MUST drop cleanly (NOT reuse pre-peel T1 -> must label 'focal').
    focal_cnt = 0
    for s in range(5):
        rng = np.random.default_rng(_seed(5450 + s * 13))
        seqs = [rng.integers(0, 4, size=2000, dtype=np.uint8) for _ in range(24)]
        base = io.corpus_from_sequences(seqs, strand_mode="single")
        planted = synth.plant_word(base, m3, str_to_word_code("ACG"), log_fold_lambda=1.1, seed=_seed(5451 + s * 13))
        tbl_p = counting.count_mask(planted, m3)
        blk_p = counting.count_mask_blocks(planted, m3, block_size=2000, max_blocks=24)
        card_p = decomposition.decompose_background_mask(
            tbl_p, block_tables=blk_p, admissibility_overrides={"calibrated": True}
        )
        focal_cnt += int(card_p.regime == "focal")
    assert focal_cnt >= 3, f"M07 killed: expected >=3/5 focal, got {focal_cnt}/5"


# ---------------------------------------------------------------------------
# 6. Mutant M13 & M25: order-balanced FWER weighting & joint_fwer_split
# ---------------------------------------------------------------------------
def test_oracle_m13_m25_order_fwer_weight_and_joint_split() -> None:
    m2 = Mask((0, 1))
    m3_a = Mask((0, 1, 2))
    m3_b = Mask((0, 1, 3))
    c2 = decomposition.decompose_background_mask(
        MaskCountTable(m2, np.full((4, 4), 100.0), 1600, 1600, "single"),
        admissibility_overrides={"calibrated": True},
    )
    c3a = decomposition.decompose_background_mask(
        MaskCountTable(m3_a, np.full((4, 4, 4), 100.0), 6400, 6400, "single"),
        admissibility_overrides={"calibrated": True},
    )
    c3b = decomposition.decompose_background_mask(
        MaskCountTable(m3_b, np.full((4, 4, 4), 100.0), 6400, 6400, "single"),
        admissibility_overrides={"calibrated": True},
    )
    # Force exact p_mask_cal = 0.02 on all three
    c2 = type(c2)(**{**c2.__dict__, "p_mask_cal": 0.02})
    c3a = type(c3a)(**{**c3a.__dict__, "p_mask_cal": 0.02})
    c3b = type(c3b)(**{**c3b.__dict__, "p_mask_cal": 0.02})

    # M13: 2 orders; order-2 weight = 1/2 -> p_adj = 0.04; order-3 weight = 1/4 -> p_adj = 0.08
    out = decomposition.apply_decomposition_fwer([c2, c3a, c3b], alpha=0.05)
    assert math.isclose(out[0].p_mask_adj, 0.04, rel_tol=1e-9), "M13 killed: order-2 weight wrong"
    assert math.isclose(out[1].p_mask_adj, 0.08, rel_tol=1e-9), "M13 killed: order-3 weight wrong"
    assert out[0].regime != "null" and out[1].regime == "null"

    # M25: joint_fwer_split=(0.5, 0.5) lowers decomp eff_alpha from 0.05 to 0.025 -> c2 becomes 'null'!
    out_split = decomposition.apply_decomposition_fwer(
        [c2, c3a, c3b], alpha=0.05, joint_fwer_split=(0.5, 0.5)
    )
    assert out_split[0].regime == "null", "M25 killed: joint_fwer_split ignored!"


# ---------------------------------------------------------------------------
# 7. P4-B4, B5, B6, B13, B15, B16, B17 end-to-end multi-seed checks
# ---------------------------------------------------------------------------
def test_oracle_p4_b6_b5_gcrep_and_fewblocks_delta0() -> None:
    p_lo = np.array([0.40, 0.10, 0.10, 0.40], dtype=np.float64)
    p_hi = np.array([0.10, 0.40, 0.40, 0.10], dtype=np.float64)
    m3 = Mask((0, 1, 2))
    nom_k = cal_k = 0
    for s in range(10):
        rng = np.random.default_rng(_seed(5500 + s))
        seqs = [np.tile(rng.choice(4, size=2500, p=p_lo if i < 20 else p_hi).astype(np.uint8), 4) for i in range(40)]
        corp = io.corpus_from_sequences(seqs, strand_mode="single")
        cfg = ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", block_size=10_000)
        nom_k += int(np.any(pipeline.explore(corp, cfg, masks=[m3]).rejected))
        cal_k += int(np.any(pipeline.scan_background(corp, cfg, masks=[m3]).rejected))
    assert nom_k >= 8 and cal_k <= 2

    # Few blocks (B=10) + tiny delta0=1e-6 must stay t-calibrated
    few_k = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        for s in range(12):
            c = synth.generate_iid(10, 8_000, seed=_seed(5550 + s), strand_mode="single")
            r = pipeline.run_background_scan(
                c, ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", block_size=8_000, min_effect_delta0=1e-6),
                masks=[m3], calibration_mode="gc_block_jackknife",
            )
            few_k += int(np.any(r.rejected))
    assert few_k <= 3, f"P4-B5 failed on fewblocks+delta0=1e-6: {few_k}/12"


def test_oracle_p4_b22_rank1_dominant_direction_wb_level() -> None:
    """P4-B22: studentized Rademacher WB holds level at alpha=0.05 & 0.01 under rank-1 null."""
    d = 81
    B = 24
    k_05 = k_01 = 0
    n_reps = 200
    rng = np.random.default_rng(_seed(5600))
    for rep in range(n_reps):
        z_raw = rng.standard_normal((d, B))
        z_raw[0, :] += math.sqrt(5000.0) * np.tanh(rng.normal(0.0, 0.11, size=B))
        u = z_raw.sum(axis=1) / math.sqrt(B)
        q_obs = float(np.dot(u, u))
        z_c = (z_raw - z_raw.mean(axis=1, keepdims=True)) / math.sqrt(B)
        p = calibration._studentized_rademacher_wb_p(z_c, np.full(B, 1.0 / B), q_obs, n_boot=999, seed=_seed(5650 + rep))
        k_05 += int(p <= 0.05)
        k_01 += int(p <= 0.01)
    assert k_05 <= 20, f"P4-B22 WB inflated at a=0.05: {k_05}/{n_reps}"
    assert k_01 <= 8, f"P4-B22 WB inflated at a=0.01: {k_01}/{n_reps}"


def test_oracle_p4_b17_b19_b20_controls() -> None:
    # P4-B19: back-off Markov surrogate GC accuracy at m=5 on GC=0.25 5 kb blocks
    rng = np.random.default_rng(_seed(5700))
    p25 = np.array([0.375, 0.125, 0.125, 0.375])
    c_25 = io.corpus_from_sequences([rng.choice(4, size=5000, p=p25).astype(np.uint8) for _ in range(30)])
    surr = surrogates.generate_local_block_markov_surrogate(c_25, order=5, block_bp=5000, seed=_seed(5701))
    gc_real = float(np.mean((c_25.concat_bases == 1) | (c_25.concat_bases == 2)))
    gc_surr = float(np.mean((surr.concat_bases == 1) | (surr.concat_bases == 2)))
    assert abs(gc_surr - gc_real) < 0.01

    # P4-B20: spike-in at epsilon=0 is a calibrated null (disjoint without-replacement)
    rej0 = 0
    for s in range(20):
        c_big = io.corpus_from_sequences([rng.integers(0, 4, size=120, dtype=np.uint8) for _ in range(100)])
        sp0 = surrogates.generate_importance_resampled_spike_in(
            c_big, Mask((0, 1)), score_fn=lambda w: (w[:, 0] == 0).astype(float), epsilon=0.0, seed=_seed(5720 + s)
        )
        tbl = contrasts.build_contrast_table(sp0.combined_corpus(), Mask((0, 1)))
        mr, _ = contrasts.test_contrast_c1_mask(tbl, compute_rungs=False)
        rej0 += int(mr.p_value <= 0.05)
    assert rej0 <= 5, f"P4-B20 epsilon=0 spike-in inflated: {rej0}/20"


# ---------------------------------------------------------------------------
# 8. Pass-7 Carbon remediation regression tests ([CRITICAL-1..3], [IMPORTANT-1..4])
# ---------------------------------------------------------------------------
def test_pass7_critical1_gc_bj_peels_ctag_no_shadows() -> None:
    """CRITICAL-1: default scan_background (gc_block_jackknife) peels CTAG with 0 shadow FPs."""
    m4 = Mask((0, 1, 2, 3))
    ctag = str_to_word_code("CTAG")
    base = synth.generate_iid(25, 4_000, seed=_seed(6100), strand_mode="single")
    planted = synth.plant_word(base, m4, ctag, log_fold_lambda=1.5, seed=_seed(6101))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        res = pipeline.scan_background(
            planted,
            ScanConfig(max_span=4, orders=(4,), explainer="E2", strand_mode="single", block_size=4_000),
            masks=[m4],
        )
    row_ctag = int(np.flatnonzero(res.words.word_code == ctag)[0])
    assert int(res.words.peel_step[row_ctag]) >= 1, "CTAG must be peeled under gc_block_jackknife"
    assert bool(res.rejected[row_ctag]), "CTAG must be rejected"
    # Verify ZERO Hamming-1 shadow FPs around CTAG (was 15-28 before fix).
    ctag_s = "CTAG"
    from damask.masks import word_code_to_str
    shadow_fps = [
        word_code_to_str(int(res.words.word_code[i]), 4)
        for i in np.flatnonzero(res.rejected)
        if int(res.words.word_code[i]) != ctag
        and sum(a != b for a, b in zip(word_code_to_str(int(res.words.word_code[i]), 4), ctag_s)) == 1
    ]
    assert len(shadow_fps) == 0, f"Expected 0 Hamming-1 shadow FPs after peeling CTAG, got {shadow_fps}"
    assert int(np.sum(res.rejected)) <= 2, f"Expected <=2 total rejections, got {int(np.sum(res.rejected))}"


def test_pass7_critical2_max_span12_ctag_not_starved_by_mc_floor() -> None:
    """CRITICAL-2: max_span=12 orders=(2,3,4) CTAG lambda=2.0 on B=25 rejects r=4 card."""
    m4 = Mask((0, 1, 2, 3))
    ctag = str_to_word_code("CTAG")
    base = synth.generate_iid(25, 4_000, seed=_seed(6200), strand_mode="single")
    planted = synth.plant_word(base, m4, ctag, log_fold_lambda=2.0, seed=_seed(6201))
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        res = pipeline.scan_background(
            planted,
            ScanConfig(max_span=12, orders=(2, 3, 4), explainer="E2", strand_mode="single", block_size=4_000),
            decomposition=dcfg,
        )
    assert res.decomposition_cards is not None
    card_4 = [c for c in res.decomposition_cards if c.mask == m4][0]
    assert math.isfinite(card_4.p_mask_adj) and card_4.p_mask_adj <= 0.05, (
        f"Expected r=4 CTAG card rejected under max_span=12 FWER, got p_mask_adj={card_4.p_mask_adj}"
    )
    assert card_4.regime in ("focal", "multi_motif"), f"Expected focal/multi_motif, got {card_4.regime}"


def test_pass7_critical3_stratified_cmh_decomposition_and_pythagorean() -> None:
    """CRITICAL-3: bimodal GC+CTAG & Markov-2+ACG (E4) both classify focal; CMH metric exact."""
    m4 = Mask((0, 1, 2, 3))
    ctag = str_to_word_code("CTAG")
    rng = np.random.default_rng(_seed(6300))
    p_lo = np.array([0.375, 0.125, 0.125, 0.375], dtype=np.float64)
    p_hi = np.array([0.125, 0.375, 0.375, 0.125], dtype=np.float64)
    seqs = [rng.choice(4, size=4_000, p=p_lo if i < 12 else p_hi).astype(np.uint8) for i in range(24)]
    c_mix = io.corpus_from_sequences(seqs, strand_mode="single")
    p_mix = synth.plant_word(c_mix, m4, ctag, log_fold_lambda=1.4, seed=_seed(6301))
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        r_gc = pipeline.scan_background(
            p_mix,
            ScanConfig(max_span=4, orders=(4,), explainer="E2", strand_mode="single", block_size=4_000),
            masks=[m4],
            decomposition=dcfg,
        )
    assert r_gc.decomposition_cards is not None
    c_gc = r_gc.decomposition_cards[0]
    assert c_gc.regime in ("focal", "multi_motif", "hybrid") and c_gc.f_peel_star_1 >= 0.80, (
        f"Expected focal-dominant GC-mix+CTAG (f1>=0.80), got {c_gc.regime} (f1={c_gc.f_peel_star_1:.3f})"
    )
    assert c_gc.g2_res_kmax < 0.45 * c_gc.g2_init, (
        f"Expected post-peel residual drop on GC-mix+CTAG, got g2_init={c_gc.g2_init:.1f}, g2_res={c_gc.g2_res_kmax:.1f}"
    )

    # (b) Markov-2 + planted ACG on gapped (0,1,3) (multi-seed rate check per P4R-6:
    # avoids n=1 flake on alpha=0.05 null tail draws).
    m_gap = Mask((0, 1, 3))
    e4_dom = 0
    e4_null_diff = 0
    for rep in range(6):
        c_mk2, *_ = synth.generate_markov(24, 4_000, order=2, seed=_seed(6310 + rep * 37), strand_mode="single")
        p_mk2 = synth.plant_word(c_mk2, m_gap, str_to_word_code("ACG"), log_fold_lambda=1.4, seed=_seed(6311 + rep * 37))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            r_e4 = pipeline.scan_background(
                p_mk2,
                ScanConfig(max_span=4, orders=(3,), explainer="E4", strand_mode="single", e4_max_span=4, block_size=4_000),
                masks=[m_gap],
                decomposition=dcfg,
            )
            r_e2_oracle = pipeline.scan_background(
                p_mk2,
                ScanConfig(max_span=4, orders=(3,), explainer="E2", strand_mode="single", block_size=4_000),
                masks=[m_gap],
                decomposition=dcfg,
            )
            r_e4_null = pipeline.scan_background(
                c_mk2,
                ScanConfig(max_span=4, orders=(3,), explainer="E4", strand_mode="single", e4_max_span=4, block_size=4_000),
                masks=[m_gap],
                decomposition=dcfg,
            )
        assert r_e4.decomposition_cards is not None and r_e2_oracle.decomposition_cards is not None
        c_e4 = r_e4.decomposition_cards[0]
        c_e2 = r_e2_oracle.decomposition_cards[0]
        e4_dom += int(c_e4.regime in ("focal", "multi_motif", "hybrid") and c_e4.f_peel_star_1 > 0.45 and c_e4.g2_init < c_e2.g2_init)
        e4_null_diff += int(r_e4_null.decomposition_cards is not None and r_e4_null.decomposition_cards[0].regime == "diffuse")
    assert e4_dom >= 4, f"Expected >=4/6 E4 dominant ACG recovery on Markov-2, got {e4_dom}/6"
    assert e4_null_diff <= 2, f"Expected <=2/6 E4 Markov-2 null diffuse flags, got {e4_null_diff}/6"

    # (c) Exact Cauchy-Schwarz & Pythagorean identity check on CMH Rao metric.
    cmh = calibration.stratified_cmh_core(p_mix, m4, mode="gc_cmh", n_strata=4, compute_blocks=False)
    assert cmh.b0_basis is not None
    rao_cmh, _ = decomposition._stratified_cmh_pre_peel_rao_and_subtype(
        m4, cmh.u_cmh, cmh.sigma_cmh, cmh.b0_basis, strand_mode="single", is_pal_both=False
    )
    chi2_val = float(rao_cmh["chi2_score_adj"])
    assert chi2_val > 0.0
    for name, entry in rao_cmh["templates"].items():  # type: ignore[union-attr]
        if entry["identifiable"] and math.isfinite(float(entry["z"])):
            z_v = float(entry["z"])
            assert z_v * z_v <= chi2_val * (1.0 + 1e-9), (
                f"Cauchy-Schwarz violated for {name}: z^2={z_v*z_v} > chi2={chi2_val}"
            )
    # Full WH basis spans b0 on single-strand -> ||z_wh||^2 == chi2_score_adj.
    evals, evecs = la.eigh(0.5 * (cmh.sigma_cmh + cmh.sigma_cmh.T))
    keep = evals > 1e-10 * max(1.0, float(np.max(evals)))
    ev_k, evec_k = evals[keep], evecs[:, keep]
    z_cmh = (evec_k.T @ cmh.u_cmh) / np.sqrt(ev_k)
    b_wh = decomposition.build_tau_adapted_wh_basis(4, is_palindromic_both_strand=False)
    m_wh = (evec_k.T @ (cmh.b0_basis.T @ b_wh)) * np.sqrt(ev_k)[:, None]
    f_wh = 0.5 * (m_wh.T @ m_wh + (m_wh.T @ m_wh).T)
    ew, evw = la.eigh(f_wh)
    kw = ew > 1e-12 * float(np.max(ew))
    inv_sqrt_ew = np.zeros_like(ew)
    inv_sqrt_ew[kw] = 1.0 / np.sqrt(ew[kw])
    z_wh = evw @ (inv_sqrt_ew * (evw.T @ (m_wh.T @ z_cmh)))
    assert abs(float(np.dot(z_wh, z_wh)) - chi2_val) <= 1e-6 * max(1.0, chi2_val)


def test_pass7_important1_tandem_contrast_forwards_cal_scale() -> None:
    """IMPORTANT-1 / P4R-3: 4x tandem contrast forwards mask_c_bf and flags BF uncalibrated."""
    m4 = Mask((0, 1, 2, 3))
    ctag = str_to_word_code("CTAG")
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)
    n_focal = 0
    for rep in range(6):
        rng = np.random.default_rng(_seed(6400 + rep * 29))
        fg_base = io.corpus_from_sequences(
            [rng.integers(0, 4, size=1_500, dtype=np.uint8) for _ in range(30)], strand_mode="single"
        )
        fg_planted = synth.plant_word(fg_base, m4, ctag, log_fold_lambda=1.8, seed=_seed(6401 + rep * 29))
        fg_tand = [np.tile(fg_planted.seq_view(i), 4) for i in range(fg_planted.n_seqs)]
        bg_tand = [np.tile(rng.integers(0, 4, size=1_500, dtype=np.uint8), 4) for _ in range(30)]
        corp = io.corpus_from_sequences(
            bg_tand + fg_tand,
            strand_mode="single",
            labels=np.array([0] * 30 + [1] * 30, dtype=np.int32),
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            res = pipeline.scan_contrast(
                corp,
                ScanConfig(max_span=4, orders=(4,), strand_mode="single", seed=_seed(6402 + rep * 29)),
                masks=[m4],
                n_perm=99,
                stratified=False,
                decomposition=dcfg,
            )
        assert res.decomposition_cards is not None
        card = res.decomposition_cards[0]
        assert card.cal_scale > 1.5, f"Expected forwarded cal_scale > 1.5 on 4x tandem, got {card.cal_scale}"
        n_focal += int(card.regime in ("focal", "multi_motif", "hybrid"))
    assert n_focal >= 4, f"Expected >=4/6 focal-family on 4x tandem+CTAG contrast, got {n_focal}/6"

    # P4R-3: behrens_fisher_flag=True MUST fail closed to 'uncalibrated'.
    reg, sub = decomposition.classify_mask_regime(
        p_mask_adj=0.001,
        alpha_m=0.05,
        p_min_effect=0.001,
        delta0_mask=0.0,
        g8_is_compositional_domain=False,
        p_res_cal=0.001,
        f_peel_star_1=0.1,
        k_peeled=0,
        admissibility_flags={"calibrated": True, "behrens_fisher_flag": True},
    )
    assert (reg, sub) == ("uncalibrated", "none")


def test_p4r6_kills_n06_mask_cbf_and_n07_pal_kappa_cbf() -> None:
    """P4R-6: explicitly kill mut2.py survivors N06_mask_no_cbf and N07_cbf_pal_kappa1."""
    # N06: 1:5 tandem repeat contrast mask-level max-T must stay calibrated (kills u_all = g2_all.copy()).
    m3 = Mask((0, 1, 2))
    hm = 0
    for s in range(12):
        rng = np.random.default_rng(_seed(6800 + s))
        seqs = [np.tile(rng.integers(0, 4, size=400, dtype=np.uint8), 4) for _ in range(40)]
        seqs += [rng.integers(0, 4, size=1600, dtype=np.uint8) for _ in range(200)]
        corp = io.corpus_from_sequences(
            seqs, strand_mode="single", labels=np.array([1] * 40 + [0] * 200, dtype=np.int32)
        )
        pr = contrasts.permutation_max_t_c1(
            corp, [m3, Mask((0, 1, 2, 3))], n_perm=99, seed=_seed(6820 + s), stratified=False
        )
        hm += int(float(np.nanmin(pr.mask_p_adj)) <= 0.05)
    assert hm <= 3, f"N06 survived: mask-level c_BF missing on 1:5 tandem ({hm}/12)"

    # N07: palindromic double-strand i.i.d. contrast must have c_BF near 1.0 (not ~0.5 when kappa=1).
    m4 = Mask((0, 1, 2, 3))
    cbfs = []
    for s in range(5):
        rng = np.random.default_rng(_seed(6850 + s))
        seqs = [rng.integers(0, 4, size=1000, dtype=np.uint8) for _ in range(40)]
        corp = io.corpus_from_sequences(
            seqs, strand_mode="both", labels=np.array([1] * 20 + [0] * 20, dtype=np.int32)
        )
        pr = contrasts.permutation_max_t_c1(corp, [m4], n_perm=19, seed=_seed(6870 + s), stratified=False)
        cbfs.append(float(pr.mask_c_bf[0]))
    med_cbf = float(np.median(cbfs))
    assert 0.70 <= med_cbf <= 1.40, f"N07 survived: palindromic c_BF median={med_cbf:.3f} (expected ~1.0)"


def test_pass7_important2_k3_decomposition_and_k4_wh_guards() -> None:
    """IMPORTANT-2: K=3 contrast + decomposition raises ValueError; K=4 WH raises ValueError."""
    rng = np.random.default_rng(_seed(6500))
    corp_k3 = io.corpus_from_sequences(
        [rng.integers(0, 4, size=200, dtype=np.uint8) for _ in range(30)],
        strand_mode="single",
        labels=np.array([0] * 10 + [1] * 10 + [2] * 10, dtype=np.int32),
    )
    with pytest.raises(ValueError, match="binary"):
        pipeline.scan_contrast(
            corp_k3,
            ScanConfig(max_span=2, orders=(2,), strand_mode="single"),
            masks=[Mask((0, 1))],
            n_perm=20,
            decomposition=DecompositionConfig(),
        )
    obs_k4 = np.full((4, 4, 4), 10.0, dtype=np.float64)
    f_dummy = stats.build_null_space_fisher(np.full((4, 4), 10.0, dtype=np.float64))
    with pytest.raises(ValueError, match="binary"):
        decomposition.lowdin_whiten_wh_scores(obs_k4, obs_k4, f_dummy, is_contrast=True)


def test_pass7_important3_nan_budget_and_explore_e4_uncalibrated() -> None:
    """IMPORTANT-3: NaN r=2 cards excluded from FWER budget; explore(E4) stays uncalibrated."""
    c_r2_nan = decomposition.MaskDecompositionCard(
        mask=Mask((0, 1)), order=2, span=2, gaps=0, geometry_family="pair",
        g2_init=0.0, df_eff=9.0, cal_scale=1.0, p_mask_cal=float("nan"), p_mask_adj=float("nan"),
        epsilon_rms=0.0, p_min_effect=float("nan"), delta0_mask=0.0, amari_order_kl=(0.0, 0.0),
        f_peel_star_1=0.0, f_peel_star_kmax=0.0, k_peeled=0, n_aliased_peels=0, alias_flag=False,
        g2_res_kmax=0.0, p_res_cal=float("nan"), k_max_used=3, sw_all_share=0.0, sw_all_sign=0.0,
        top_phys_axis=None, top_phys_z=float("nan"), top_phys_p_adj=float("nan"), top_phys_share=0.0,
        regime="null", diffuse_subtype="none", geometry_concentration=0.0,
        admissibility_flags={"calibrated": True},
    )
    c_r3 = decomposition.MaskDecompositionCard(
        mask=Mask((0, 1, 2)), order=3, span=3, gaps=0, geometry_family="triad",
        g2_init=120.0, df_eff=27.0, cal_scale=1.0, p_mask_cal=0.02, p_mask_adj=0.02,
        epsilon_rms=0.1, p_min_effect=0.02, delta0_mask=0.0, amari_order_kl=(0.0, 0.0, 0.0),
        f_peel_star_1=0.9, f_peel_star_kmax=0.9, k_peeled=1, n_aliased_peels=0, alias_flag=False,
        g2_res_kmax=10.0, p_res_cal=0.9, k_max_used=4, sw_all_share=0.0, sw_all_sign=0.0,
        top_phys_axis=None, top_phys_z=float("nan"), top_phys_p_adj=float("nan"), top_phys_share=0.0,
        regime="focal", diffuse_subtype="none", geometry_concentration=0.0,
        admissibility_flags={"calibrated": True},
    )
    out = decomposition.apply_decomposition_fwer([c_r2_nan, c_r3], alpha=0.05)
    assert math.isnan(out[0].p_mask_adj)
    # Only order 3 is testable -> w_m = 1.0 -> p_mask_adj == 0.02 (NOT 0.04!).
    assert abs(out[1].p_mask_adj - 0.02) < 1e-12

    m_gap = Mask((0, 1, 3))
    c_base = synth.generate_iid(12, 1_500, seed=_seed(6600), strand_mode="single")
    p_gap = synth.plant_word(c_base, m_gap, str_to_word_code("ACG"), log_fold_lambda=1.5, seed=_seed(6601))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        r_exp = pipeline.explore(
            p_gap,
            ScanConfig(max_span=4, orders=(3,), explainer="E4", strand_mode="single", e4_max_span=4),
            masks=[m_gap],
            decomposition=DecompositionConfig(min_effect_mask_delta0=0.0),
        )
    assert r_exp.decomposition_cards is not None
    assert r_exp.decomposition_cards[0].admissibility_flags["calibrated"] is False
    assert r_exp.decomposition_cards[0].regime == "uncalibrated"


def test_pass7_important4_e4_contrast_non01_labels_and_warning() -> None:
    """IMPORTANT-4: binary {1,2} labels + E4 warns about mask_results-only and matches {0,1}."""
    m_gap = Mask((0, 1, 3))
    c01 = synth.generate_equal_freq_contrast(
        20, 400, m_gap, str_to_word_code("ACG"), interaction_delta=0.7, seed=_seed(6700), strand_mode="single"
    )
    labels_12 = np.asarray(c01.labels, dtype=np.int32) + 1
    c12 = io.corpus_from_sequences(
        [c01.seq_view(i) for i in range(c01.n_seqs)], strand_mode="single", labels=labels_12
    )
    cfg = ScanConfig(max_span=4, orders=(3,), explainer="E4", strand_mode="single", e4_max_span=4, seed=_seed(6701))
    with pytest.warns(UserWarning, match="mask_results only"):
        r01 = pipeline.run_contrast_scan(c01, cfg, masks=[m_gap], multiplicity_mode="holm", compute_rungs=False)
    with pytest.warns(UserWarning, match="mask_results only"):
        r12 = pipeline.run_contrast_scan(c12, cfg, masks=[m_gap], multiplicity_mode="holm", compute_rungs=False)
    assert abs(float(r01.mask_results[0].g2) - float(r12.mask_results[0].g2)) < 1e-10
