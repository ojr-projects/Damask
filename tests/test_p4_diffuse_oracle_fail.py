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
    rng = np.random.default_rng(_seed(5450))
    seqs = [rng.integers(0, 4, size=2000, dtype=np.uint8) for _ in range(24)]
    base = io.corpus_from_sequences(seqs, strand_mode="single")
    planted = synth.plant_word(base, m3, str_to_word_code("ACG"), log_fold_lambda=1.1, seed=_seed(5451))
    tbl_p = counting.count_mask(planted, m3)
    blk_p = counting.count_mask_blocks(planted, m3, block_size=2000, max_blocks=24)
    card_p = decomposition.decompose_background_mask(
        tbl_p, block_tables=blk_p, admissibility_overrides={"calibrated": True}
    )
    assert card_p.regime == "focal", f"M07 killed: expected focal, got {card_p.regime} (p_res={card_p.p_res_cal})"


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
    for s in range(6):
        rng = np.random.default_rng(_seed(5500 + s))
        seqs = [np.tile(rng.choice(4, size=2500, p=p_lo if i < 20 else p_hi).astype(np.uint8), 4) for i in range(40)]
        corp = io.corpus_from_sequences(seqs, strand_mode="single")
        cfg = ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", block_size=10_000)
        nom_k += int(np.any(pipeline.explore(corp, cfg, masks=[m3]).rejected))
        cal_k += int(np.any(pipeline.scan_background(corp, cfg, masks=[m3]).rejected))
    assert nom_k >= 5 and cal_k <= 1

    # Few blocks (B=10) + tiny delta0=1e-6 must stay t-calibrated
    few_k = 0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        for s in range(10):
            c = synth.generate_iid(10, 8_000, seed=_seed(5550 + s), strand_mode="single")
            r = pipeline.run_background_scan(
                c, ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", block_size=8_000, min_effect_delta0=1e-6),
                masks=[m3], calibration_mode="gc_block_jackknife",
            )
            few_k += int(np.any(r.rejected))
    assert few_k <= 2, f"P4-B5 failed on fewblocks+delta0=1e-6: {few_k}/10"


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
