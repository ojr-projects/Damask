"""Wave B audit remediation tests (DMK-S3..S7, DMK-S13..S16, signed C7)."""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

from damask import contrasts, io, masks, pipeline, surrogates, synth
from damask.types import DecompositionConfig, Mask, ScanConfig


def test_dmk_s3_short_corpus_autoscale_and_insufficient_blocks_fail_closed() -> None:
    rng = np.random.default_rng(11)
    # 1 kb single sequence cannot form >= 4 blocks of >= 500 bp -> fail closed to NaN.
    c_tiny = io.corpus_from_sequences([rng.integers(0, 4, size=1_000, dtype=np.uint8)], strand_mode="both")
    with pytest.warns(UserWarning, match="DMK-S3"):
        r_tiny = pipeline.scan_background(
            c_tiny, ScanConfig(max_span=3, orders=(3,), explainer="E2"), masks=[Mask((0, 1, 2))]
        )
    assert r_tiny.calibration_applied == "insufficient_blocks"
    assert np.all(np.isnan(r_tiny.words.p_value))
    assert math.isnan(r_tiny.mask_results[0].p_value)

    # 75 kb ACGT auto-scales blocks and retains power.
    b = rng.integers(0, 4, size=75_000, dtype=np.uint8)
    c75 = io.corpus_from_sequences([b], strand_mode="both")
    cp = synth.plant_word(c75, Mask((0, 1, 2, 3)), masks.str_to_word_code("ACGT"), log_fold_lambda=1.1, seed=12)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        r75 = pipeline.scan_background(
            cp, ScanConfig(max_span=4, orders=(4,), explainer="E2"), masks=[Mask((0, 1, 2, 3))]
        )
    assert r75.calibration_applied != "insufficient_blocks"
    assert np.any(r75.rejected)


def test_dmk_s4_e1_forbidden_in_scan_background() -> None:
    c = io.corpus_from_sequences([np.random.default_rng(1).integers(0, 4, size=500, dtype=np.uint8)], strand_mode="single")
    with pytest.raises(ValueError, match="DMK-S4"):
        pipeline.scan_background(c, ScanConfig(max_span=3, orders=(3,), explainer="E1"))


def test_dmk_s5_r2_contrast_descriptive_and_within_seq_shuffle() -> None:
    rng = np.random.default_rng(22)
    seqs = [rng.integers(0, 4, size=300, dtype=np.uint8) for _ in range(30)]
    c = io.corpus_from_sequences(seqs, labels=np.array([0] * 15 + [1] * 15, dtype=np.int32), strand_mode="both")
    with pytest.warns(UserWarning, match="DMK-S5"):
        res = pipeline.scan_contrast(c, ScanConfig(max_span=2, orders=(2,)), masks=[Mask((0, 1))], n_perm=49)
    assert math.isnan(res.mask_results[0].p_value)
    assert np.all(np.isnan(res.p_adj))

    # Within-sequence base shuffle preserves exact per-sequence base counts and N positions.
    raw = rng.integers(0, 4, size=100, dtype=np.uint8)
    raw[[5, 17, 63]] = 255
    c_raw = io.corpus_from_sequences([raw], strand_mode="single")
    c_shuf = surrogates.generate_within_seq_base_shuffle_surrogate(c_raw, seed=7)
    s0 = c_shuf.seq_view(0)
    assert np.array_equal(s0 == 255, raw == 255)
    assert np.array_equal(np.bincount(s0[s0 < 4], minlength=4), np.bincount(raw[raw < 4], minlength=4))


def test_dmk_s6_and_signed_c7_direction() -> None:
    rng = np.random.default_rng(33)
    seqs = [rng.integers(0, 4, size=1500, dtype=np.uint8) for _ in range(20)]
    base = io.corpus_from_sequences(seqs, strand_mode="single")
    c_fwd = synth.plant_word(base, Mask((0, 1, 2)), masks.str_to_word_code("ACG"), log_fold_lambda=1.0, seed=34)
    c_rev = synth.plant_word(base, Mask((0, 1, 2)), masks.str_to_word_code("CGT"), log_fold_lambda=1.0, seed=34)
    rw_fwd = contrasts.within_sequence_strand_c7(c_fwd, [Mask((0, 1, 2))], n_boot=99, seed=35)
    rw_rev = contrasts.within_sequence_strand_c7(c_rev, [Mask((0, 1, 2))], n_boot=99, seed=35)
    r_acg = int(np.flatnonzero(rw_fwd.word_codes[0] == masks.str_to_word_code("ACG"))[0])
    t_acg_fwd = float(rw_fwd.word_obs_t[0][r_acg])
    t_acg_rev = float(rw_rev.word_obs_t[0][r_acg])
    assert t_acg_fwd > 0.0 and t_acg_rev < 0.0


def test_dmk_s7_sparse_r5_mask_omnibus_untested() -> None:
    rng = np.random.default_rng(44)
    p20 = np.array([0.4, 0.1, 0.1, 0.4])
    c5 = io.corpus_from_sequences([rng.choice(4, size=50_000, p=p20).astype(np.uint8)], strand_mode="single")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        r5 = pipeline.scan_background(
            c5,
            ScanConfig(max_span=5, orders=(5,), explainer="E2"),
            masks=[Mask((0, 1, 2, 3, 4))],
            decomposition=DecompositionConfig(),
        )
    assert math.isnan(r5.mask_results[0].p_value)
    assert r5.decomposition_cards is not None and r5.decomposition_cards[0].regime == "untested"


def test_dmk_s7_post_peel_residual_ignores_structural_zero_peeled_cells() -> None:
    """Peeled cells have structural exp=0; DMK-S7 floor must apply only to active cells."""
    rng = np.random.default_rng(77)
    n = 120_000
    seq = rng.integers(0, 4, size=n, dtype=np.uint8)
    m4 = Mask((0, 1, 2, 3))
    # Plant a strong focal spike (ACGT) plus a diffuse cloud of 24 distinct 4-mers
    # so peeling removes >= 1 cell while leaving a significant diffuse residual.
    corp = io.corpus_from_sequences([seq], strand_mode="single")
    corp = synth.plant_word(corp, m4, masks.str_to_word_code("ACGT"), log_fold_lambda=1.1, seed=78)
    cloud_codes = rng.choice(np.delete(np.arange(256), masks.str_to_word_code("ACGT")), size=24, replace=False)
    for j, wc in enumerate(cloud_codes):
        corp = synth.plant_word(corp, m4, int(wc), log_fold_lambda=0.45, seed=100 + j)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        res = pipeline.scan_background(
            corp,
            ScanConfig(max_span=4, orders=(4,), explainer="E2", strand_mode="single"),
            masks=[m4],
            decomposition=DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4),
        )
    assert res.decomposition_cards is not None
    card = res.decomposition_cards[0]
    assert card.k_peeled >= 1
    assert math.isfinite(card.p_res_cal)
    assert card.p_res_cal <= 0.05
    assert card.f_peel_star_1 < 0.50
    assert card.regime == "diffuse"


def test_dmk_s14_s15_s16_surrogate_pool_c3_warn_and_strand_inherit() -> None:
    rng = np.random.default_rng(55)
    # DMK-S14: short reads < block_bp auto-pool with warning.
    c_short = io.corpus_from_sequences([rng.integers(0, 4, size=60, dtype=np.uint8) for _ in range(40)], strand_mode="single")
    with pytest.warns(UserWarning, match="DMK-S14"):
        surrogates.generate_local_block_markov_surrogate(c_short, order=2, block_bp=5_000, seed=1)

    # DMK-S15: K=8 pairwise C3 with n_perm=200 warns.
    seqs_k8 = [rng.integers(0, 4, size=200, dtype=np.uint8) for _ in range(32)]
    lbl_k8 = np.repeat(np.arange(8, dtype=np.int32), 4)
    c_k8 = io.corpus_from_sequences(seqs_k8, labels=lbl_k8, strand_mode="single")
    with pytest.warns(UserWarning, match="DMK-S15"):
        contrasts.permutation_max_t_c1(c_k8, [Mask((0, 1, 2))], n_perm=200, stratified=False, alpha=0.05)

    # DMK-S16: ScanConfig(strand_mode=None) inherits corpus.strand_mode='single'.
    c_s = io.corpus_from_sequences([rng.integers(0, 4, size=2000, dtype=np.uint8) for _ in range(8)], strand_mode="single")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        r_s = pipeline.scan_background(c_s, ScanConfig(max_span=3, orders=(3,), explainer="E2"), masks=[Mask((0, 1, 2))])
    assert r_s.config.strand_mode == "single"

    # DMK-S16: deprecated max_peel warning in scan_contrast.
    c_bin = io.corpus_from_sequences(
        [rng.integers(0, 4, size=200, dtype=np.uint8) for _ in range(20)],
        labels=np.array([0] * 10 + [1] * 10, dtype=np.int32),
        strand_mode="single",
    )
    with pytest.warns(UserWarning, match="deprecated"):
        pipeline.scan_contrast(c_bin, ScanConfig(max_span=3, orders=(3,)), masks=[Mask((0, 1, 2))], n_perm=19, max_peel=4)
