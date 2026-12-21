"""Regression tests for Phase 3 interim external audit fixes (P3-C1..C3, P3-M1/M2/M6, P3-W6)."""

from __future__ import annotations

import inspect
import math
import warnings
from pathlib import Path

import numpy as np
import pytest

from damask import (
    calibration,
    contrasts,
    counting,
    io,
    ipf,
    masks as masks_mod,
    multiplicity,
    pipeline,
    priors,
    stats,
    synth,
)
from damask.types import Corpus, Mask, MaskCountTable, ScanConfig


def test_p3_c1_block_jackknife_uses_t_reference_and_warns_few_blocks() -> None:
    """P3-C1: BJ uses t_{df_t} instead of N(0,1), preventing Holm explosion at B=4."""
    mask = Mask((0, 1, 2, 3))
    n_reps = 12
    fwer_t = 0
    fwer_norm = 0
    for seed in range(n_reps):
        corpus = synth.generate_iid(4, 20_000, seed=7100 + seed, strand_mode="single")
        tbl = counting.count_mask(corpus, mask)
        blk = counting.count_mask_blocks(corpus, mask, block_unit="sequence", max_blocks=4)
        m0 = ipf.ipf(tbl.counts)
        fisher = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=False)
        with pytest.warns(UserWarning, match="effective_blocks"):
            bv = calibration.block_jackknife_variance(tbl, blk, m0, fisher, min_blocks_warn=20)
        assert bv.df_t is not None and abs(bv.df_t - 3.0) < 1e-9
        _, rej_t, _ = multiplicity.holm_adjust(bv.p_calibrated, alpha=0.05)
        fwer_t += int(np.any(rej_t))
        p_norm = calibration._norm_two_sided_p(bv.z_calibrated)
        _, rej_n, _ = multiplicity.holm_adjust(p_norm, alpha=0.05)
        fwer_norm += int(np.any(rej_n))

    assert fwer_norm >= 10, f"Oracle-fail expected Normal BJ to blow up at B=4, got {fwer_norm}/{n_reps}"
    assert fwer_t <= 2, f"t_3 BJ should control Holm FWER at B=4, got {fwer_t}/{n_reps}"


def test_p3_c2_ecoli_ctag_caag_alias_class_no_false_enrichment() -> None:
    """P3-C2: On real E. coli r=4 contiguous E3 (max_peel=16), {CAAG, CTAG} is T2a_aliased NaN."""
    ecoli_path = Path("/home/oliver/code/geno_data/Escherichia_coli_str_K-12_substr._MG1655.fna")
    if not ecoli_path.exists():
        pytest.skip("E. coli K-12 genome not available")

    corpus = io.load_corpus(ecoli_path, strand_mode="both")
    m4 = Mask((0, 1, 2, 3))
    cfg = ScanConfig(max_span=4, orders=(4,), explainer="E3", strand_mode="both", peel_alpha=1e-3)
    res = pipeline.run_background_scan(corpus, cfg, masks=[m4], max_peel=16)
    w = res.words
    caag = masks_mod.str_to_word_code("CAAG")
    ctag = masks_mod.str_to_word_code("CTAG")
    r_caag = int(np.flatnonzero(w.word_code == caag)[0])
    r_ctag = int(np.flatnonzero(w.word_code == ctag)[0])

    # Neither CAAG nor CTAG may be reported as an unaliased Holm rejection with reversed sign!
    assert w.test_kind[r_caag] == "T2a_aliased"
    assert w.test_kind[r_ctag] == "T2a_aliased"
    assert w.alias_group is not None
    assert w.alias_group[r_caag] >= 0
    assert w.alias_group[r_caag] == w.alias_group[r_ctag]
    assert np.isnan(w.p_value[r_caag]) and np.isnan(w.p_value[r_ctag])
    assert not res.rejected[r_caag] and not res.rejected[r_ctag]
    # Aliased words are excluded from Holm family size.
    assert res.multiplicity.family_size_raw == int(np.sum(~np.isnan(w.p_value)))
    assert res.multiplicity.family_size_raw < len(w)


def test_p3_w6_joint_delta_reestimation_dual_dh1() -> None:
    """P3-W6: Dual d_H=1 spikes recover both exact lambdas via joint re-estimation."""
    mask = Mask((0, 1, 2, 3))
    acgt = masks_mod.str_to_word_code("ACGT")
    acga = masks_mod.str_to_word_code("ACGA")
    obs = np.full((4, 4, 4, 4), 1000.0, dtype=np.float64)
    obs[masks_mod.word_code_to_tuple(acgt, 4)] *= math.exp(1.3)
    obs[masks_mod.word_code_to_tuple(acga, 4)] *= math.exp(0.9)
    tbl = MaskCountTable(mask, obs, int(round(obs.sum())), int(round(obs.sum())), "single")

    _, scan, _ = stats.scan_mask_with_peeling(tbl, peel_alpha=1e-4, max_peel=8, tol=1e-12)
    r1 = int(np.flatnonzero(scan.word_code == acgt)[0])
    r2 = int(np.flatnonzero(scan.word_code == acga)[0])
    assert scan.peel_step[r1] == 1 and scan.peel_step[r2] == 2
    assert abs(scan.delta_hat[r1] - 1.3) < 1e-6
    assert abs(scan.delta_hat[r2] - 0.9) < 1e-6


def test_p3_m1_gc_cmh_chunks_long_mixed_contigs_automatically() -> None:
    """P3-M1: stratified_cmh_scan chunks 10 long mixed-GC contigs without caller pre-chunking."""
    rng = np.random.default_rng(7201)
    seqs = []
    # 10 long 100 kbp contigs, each containing a 50 kbp 25% GC half and 50 kbp 75% GC half.
    p_low = np.array([0.375, 0.125, 0.125, 0.375], dtype=np.float64)
    p_high = np.array([0.125, 0.375, 0.375, 0.125], dtype=np.float64)
    for _ in range(10):
        a = rng.choice(4, size=50_000, p=p_low).astype(np.uint8)
        b = rng.choice(4, size=50_000, p=p_high).astype(np.uint8)
        seqs.append(np.concatenate([a, b]))
    corpus = io.corpus_from_sequences(seqs, strand_mode="single")
    m2 = Mask((0, 1))

    # Oracle-fail: disabling window chunking reproduces massive unstratified inflation.
    cmh_no_chunk = calibration.stratified_cmh_scan(
        corpus, m2, n_strata=8, gc_window_bp=None
    )
    lam_no_chunk = float(np.median(cmh_no_chunk.z_score ** 2) / 0.454936423119572)

    # Fixed default chunks to 5 kb automatically.
    cmh_auto = calibration.stratified_cmh_scan(corpus, m2, n_strata=8)
    lam_auto = float(np.median(cmh_auto.z_score ** 2) / 0.454936423119572)

    assert lam_no_chunk > 500.0
    assert lam_auto < 4.0


def test_p3_m2_mixture_aware_e3_calibrated_on_asymmetric_both_strand() -> None:
    """P3-M2: Mixture-aware E3 eliminates strand-mixture inflation in strand_mode='both'."""
    m = Mask((0, 1, 3))
    rej_pooled = 0
    rej_mix = 0
    for seed in range(6):
        corpus_s, _, _ = synth.generate_markov(
            1, 80_000, order=2, dirichlet_alpha=0.25, seed=7300 + seed, strand_mode="single"
        )
        corpus_b = Corpus(
            concat_bases=corpus_s.concat_bases,
            offsets=corpus_s.offsets,
            seq_ids=corpus_s.seq_ids,
            strand_mode="both",
        )
        # Oracle-fail: old pooled-both-strand Markov fit
        k3_both = counting.count_contiguous_kmers(corpus_b, 3)
        q_bad = priors.markov_prior_for_mask(m, k3_both, strand_mode="both")
        tbl = counting.count_mask(corpus_b, m)
        _, s_bad, _ = stats.scan_mask_with_peeling(tbl, prior=q_bad, max_peel=0)
        _, r_bad, _ = multiplicity.holm_adjust(s_bad.p_value, alpha=0.05)
        rej_pooled += int(np.any(r_bad))

        # Fixed default mixture-aware E3 in pipeline
        res_ok = pipeline.run_background_scan(
            corpus_b,
            ScanConfig(max_span=4, orders=(3,), explainer="E3", strand_mode="both"),
            masks=[m],
            max_peel=0,
        )
        rej_mix += int(np.any(res_ok.rejected))

    assert rej_pooled == 6
    assert rej_mix <= 1


def test_p3_c3_sparse_e2_guard_and_default_c1_max_t() -> None:
    """P3-C3: Sparse E2 masks exp<5 cells; binary C1 defaults to GC-stratified max_t."""
    sparse_corpus = synth.generate_iid(1, 3_000, seed=7401, strand_mode="single")
    m5 = Mask((0, 1, 2, 3, 4))
    with pytest.warns(UserWarning, match="min_expected_cell"):
        res_guarded = pipeline.run_background_scan(
            sparse_corpus,
            ScanConfig(max_span=5, orders=(5,), explainer="E2", strand_mode="single"),
            masks=[m5],
        )
    assert int(np.sum(res_guarded.words.test_kind == "sparse_untested")) > 900
    assert res_guarded.multiplicity.family_size_raw == 0
    assert not np.any(res_guarded.rejected)

    # Binary C1 with multiplicity_mode=None defaults to GC-stratified max_t without error.
    c_s9 = synth.generate_equal_freq_contrast(
        30, 300, Mask((0, 1, 2)), masks_mod.str_to_word_code("ACG"), interaction_delta=0.8, seed=7402
    )
    res_c1 = pipeline.run_contrast_scan(
        c_s9, ScanConfig(max_span=3, orders=(3,), strand_mode="single", seed=7403), mode="C1", n_perm=49
    )
    assert isinstance(res_c1, pipeline.ContrastScanResult)
    assert res_c1.multiplicity.family_size_raw == 64


def test_p3_m6_e4_composable_with_gc_cmh() -> None:
    """P3-M6: E4 + gc_cmh runs GC x gap CMH on bimodal GC mixture without inflating."""
    corpus = synth.generate_gc_mixture(
        100, 400, gc_probs=(0.3, 0.7), weights=(0.5, 0.5), seed=7501, strand_mode="single"
    )
    m = Mask((0, 1, 3))
    cfg = ScanConfig(max_span=4, orders=(3,), explainer="E4", strand_mode="single", e4_max_span=4)
    res = pipeline.run_background_scan(corpus, cfg, masks=[m], calibration_mode="gc_cmh", n_strata=4)
    assert np.all(res.words.test_kind == "E4_GC_CMH")
    assert not np.any(res.rejected)


def test_p3_c2_exact_symmetry_tie_acgc_acgg_flagged_aliased() -> None:
    """S8 exact symmetry tie: equal ACGT+ACGA creates exact |G^2_1| tie on ACGC vs ACGG."""
    mask = Mask((0, 1, 2, 3))
    acgt = masks_mod.str_to_word_code("ACGT")
    acga = masks_mod.str_to_word_code("ACGA")
    acgc = masks_mod.str_to_word_code("ACGC")
    acgg = masks_mod.str_to_word_code("ACGG")
    obs = np.full((4, 4, 4, 4), 2000.0, dtype=np.float64)
    obs[masks_mod.word_code_to_tuple(acgt, 4)] *= math.exp(1.0)
    obs[masks_mod.word_code_to_tuple(acga, 4)] *= math.exp(1.0)
    tbl = MaskCountTable(mask, obs, int(round(obs.sum())), int(round(obs.sum())), "single")

    _, scan, _ = stats.scan_mask_with_peeling(tbl, peel_alpha=1e-4, max_peel=8, tol=1e-12)
    r_c = int(np.flatnonzero(scan.word_code == acgc)[0])
    r_g = int(np.flatnonzero(scan.word_code == acgg)[0])
    assert scan.test_kind[r_c] == "T2a_aliased"
    assert scan.test_kind[r_g] == "T2a_aliased"
    assert scan.alias_group is not None
    assert scan.alias_group[r_c] >= 0 and scan.alias_group[r_c] == scan.alias_group[r_g]
    assert np.isnan(scan.p_value[r_c]) and np.isnan(scan.p_value[r_g])
    assert np.isnan(scan.delta_hat[r_c]) and np.isnan(scan.delta_hat[r_g])


def test_p3_c1_block_jackknife_leverage_guard_masks_nonidentifiable() -> None:
    """S1 fix: direct block_jackknife_variance masks leverage <= 1e-10 cells as NaN."""
    corpus, _, _ = synth.generate_markov(
        20, 1000, order=1, dirichlet_alpha=0.1, seed=7601, strand_mode="single"
    )
    mask = Mask((0, 1, 2, 3))
    tbl = counting.count_mask(corpus, mask)
    blk = counting.count_mask_blocks(corpus, mask, block_unit="sequence", max_blocks=20)
    m0 = ipf.ipf(tbl.counts)
    fisher = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=False)
    t2b = stats.score_words_t2b(tbl, m0, fisher)
    bv = calibration.block_jackknife_variance(tbl, blk, m0, fisher)
    non_ident = t2b.test_kind == "non_identifiable"
    assert np.all(np.isnan(bv.z_calibrated[non_ident]))
    assert np.all(np.isnan(bv.p_calibrated[non_ident]))


def test_p5_independent_equal_spikes_dh_ge_2_peel_sequentially() -> None:
    """Pass 5 [IMPORTANT-1]: equal |G^2_1| at d_H >= 2 must NOT be flagged T2a_aliased."""
    mask = Mask((0, 1, 2, 3))
    aaaa = masks_mod.str_to_word_code("AAAA")
    cccc = masks_mod.str_to_word_code("CCCC")
    obs = np.full((4, 4, 4, 4), 2000.0, dtype=np.float64)
    obs[masks_mod.word_code_to_tuple(aaaa, 4)] *= math.exp(1.0)
    obs[masks_mod.word_code_to_tuple(cccc, 4)] *= math.exp(1.0)
    tbl = MaskCountTable(mask, obs, int(round(obs.sum())), int(round(obs.sum())), "single")

    _, scan, _ = stats.scan_mask_with_peeling(tbl, peel_alpha=1e-4, max_peel=8, tol=1e-12)
    r_a = int(np.flatnonzero(scan.word_code == aaaa)[0])
    r_c = int(np.flatnonzero(scan.word_code == cccc)[0])
    assert scan.test_kind[r_a] == "T2a"
    assert scan.test_kind[r_c] == "T2a"
    assert scan.alias_group is not None
    assert scan.alias_group[r_a] == -1 and scan.alias_group[r_c] == -1
    assert abs(float(scan.delta_hat[r_a]) - 1.0) < 1e-6
    assert abs(float(scan.delta_hat[r_c]) - 1.0) < 1e-6


def test_p5_c2_min_effect_preserves_nan_and_sparse_guard_and_defaults() -> None:
    """Pass 5 [IMPORTANT-2]: C2 preserves NaN across min_effect_delta0, guards sparse fg, updates defaults."""
    sig = inspect.signature(contrasts.test_contrast_c2_prior)
    assert sig.parameters["peel_alpha"].default == 1e-4
    assert sig.parameters["max_peel"].default == 8

    # Both-strand palindromic r=3 mask always yields 8 exact alias/non-identifiable NaN rows.
    base = synth.generate_iid(40, 200, seed=7701, strand_mode="both")
    labels = np.array([0] * 30 + [1] * 10, dtype=np.int32)
    corpus = Corpus(
        concat_bases=base.concat_bases,
        offsets=base.offsets,
        seq_ids=base.seq_ids,
        strand_mode="both",
        labels=labels,
    )
    m3 = Mask((0, 1, 2))
    cfg0 = ScanConfig(
        orders=(3,),
        max_span=3,
        strand_mode="both",
        min_effect_delta0=0.0,
        min_expected_cell=0.0,
    )
    cfg1 = ScanConfig(
        orders=(3,),
        max_span=3,
        strand_mode="both",
        min_effect_delta0=0.1,
        min_expected_cell=0.0,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        res0 = pipeline.run_contrast_scan(corpus, cfg0, mode="C2", masks=[m3])
        res1 = pipeline.run_contrast_scan(corpus, cfg1, mode="C2", masks=[m3])
    n_nan0 = int(np.sum(np.isnan(res0.words.p_value)))
    n_nan1 = int(np.sum(np.isnan(res1.words.p_value)))
    assert n_nan0 > 0
    assert n_nan1 == n_nan0
    assert res1.multiplicity.family_size_raw == res0.multiplicity.family_size_raw

    # Sparse foreground mask under C2 triggers mask_nan guard.
    base_s = synth.generate_iid(32, 60, seed=7703, strand_mode="single")
    tiny_fg_labels = np.array([0] * 30 + [1] * 2, dtype=np.int32)
    tiny_corpus = Corpus(
        concat_bases=base_s.concat_bases,
        offsets=base_s.offsets,
        seq_ids=base_s.seq_ids,
        strand_mode="single",
        labels=tiny_fg_labels,
    )
    cfg_sparse = ScanConfig(
        orders=(3,),
        max_span=3,
        strand_mode="single",
        min_expected_cell=5.0,
        sparse_policy="mask_nan",
    )
    with pytest.warns(UserWarning, match="Masked .* sparse foreground"):
        res_sparse = pipeline.run_contrast_scan(tiny_corpus, cfg_sparse, mode="C2", masks=[m3])
    assert np.all(np.isnan(res_sparse.words.p_value))
    assert np.all(res_sparse.words.test_kind == "sparse_untested")


def test_p5_concat_alias_groups_unique_across_masks_and_e1_has_alias_col() -> None:
    """Pass 5 [MINOR-1]: multi-mask concat offsets positive alias_group IDs; E1 populates -1."""
    mask0 = Mask((0, 1, 2))
    mask1 = Mask((0, 2, 4))
    corpus = synth.generate_iid(40, 200, seed=7702, strand_mode="both")
    cfg_e1 = ScanConfig(
        orders=(3,),
        max_span=5,
        strand_mode="both",
        explainer="E1",
    )
    res_e1 = pipeline.run_background_scan(corpus, cfg_e1, masks=[mask0])
    assert res_e1.words.alias_group is not None
    assert np.all(res_e1.words.alias_group == -1)

    t0 = counting.count_mask(corpus, mask0)
    t1 = counting.count_mask(corpus, mask1)
    _, w0, _ = stats.scan_mask_with_peeling(t0, peel_alpha=1e-4, max_peel=8, tol=1e-12)
    _, w1, _ = stats.scan_mask_with_peeling(t1, peel_alpha=1e-4, max_peel=8, tol=1e-12)
    w0.mask_idx[:] = 0
    w1.mask_idx[:] = 1
    cat = pipeline._concat_word_scan_tables([w0, w1])
    assert cat.alias_group is not None
    g0 = set(int(x) for x in cat.alias_group[(cat.mask_idx == 0) & (cat.alias_group >= 0)])
    g1 = set(int(x) for x in cat.alias_group[(cat.mask_idx == 1) & (cat.alias_group >= 0)])
    assert g0 and g1 and g0.isdisjoint(g1)


def test_p5_bj_exact_20_blocks_no_spurious_warning() -> None:
    """Pass 5 [MINOR-2]: 20 equal-weight blocks must not warn about effective_blocks < 20."""
    corpus, _, _ = synth.generate_markov(
        20, 1000, order=1, dirichlet_alpha=0.1, seed=7601, strand_mode="single"
    )
    mask = Mask((0, 1, 2, 3))
    tbl = counting.count_mask(corpus, mask)
    blk = counting.count_mask_blocks(corpus, mask, block_unit="sequence", max_blocks=20)
    m0 = ipf.ipf(tbl.counts)
    fisher = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=False)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        calibration.block_jackknife_variance(tbl, blk, m0, fisher)
    assert not any("effective_blocks" in str(w.message) for w in caught)
