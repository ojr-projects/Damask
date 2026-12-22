"""End-to-end tests for damask.pipeline (background scans, contrast scans, and annotations)."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from damask import masks as masks_mod
from damask import pipeline, synth
from damask.masks import build_rc_word_perm, family_size, str_to_word_code
from damask.pipeline import (
    BackgroundScanResult,
    ContrastScanResult,
    annotate_lowest_irreducible_order,
    run_background_scan,
    run_contrast_scan,
)
from damask.types import Corpus, Mask, ScanConfig, WordScanTable


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _make_word_table(
    rows: list[tuple[int, int, int]],
    *,
    p_values: list[float] | None = None,
) -> WordScanTable:
    """Construct a minimal valid WordScanTable from (mask_idx, order, word_code) tuples."""
    n = len(rows)
    m_idx = np.array([r[0] for r in rows], dtype=np.int32)
    ord_arr = np.array([r[1] for r in rows], dtype=np.uint8)
    w_code = np.array([r[2] for r in rows], dtype=np.uint16)
    p_arr = (
        np.ones(n, dtype=np.float64)
        if p_values is None
        else np.array(p_values, dtype=np.float64)
    )
    return WordScanTable(
        mask_idx=m_idx,
        order=ord_arr,
        word_code=w_code,
        obs=np.full(n, 100.0, dtype=np.float64),
        exp=np.full(n, 100.0, dtype=np.float64),
        delta_hat=np.zeros(n, dtype=np.float64),
        delta_is_boundary=np.zeros(n, dtype=bool),
        se_delta=np.ones(n, dtype=np.float64),
        kirkwood_log_ratio=np.zeros(n, dtype=np.float64),
        z_score=np.zeros(n, dtype=np.float64),
        g2_1=np.full(n, np.nan, dtype=np.float64),
        deviance_bound=np.zeros(n, dtype=np.float64),
        leverage_1_minus_h=np.full(n, 0.5, dtype=np.float64),
        p_value=p_arr,
        p_min_tarone=np.full(n, np.nan, dtype=np.float64),
        peel_step=np.zeros(n, dtype=np.int16),
        is_self_conjugate=np.zeros(n, dtype=bool),
        test_kind=np.full(n, "T2b", dtype=object),
    )


def _find_word_row(
    res: BackgroundScanResult | ContrastScanResult,
    target_mask: Mask,
    word_code: int,
) -> int:
    """Locate the row index matching (target_mask, word_code) or its canonical RC."""
    table = res.words if isinstance(res, BackgroundScanResult) else res.contrasts
    strand = res.config.strand_mode
    rc_perm = build_rc_word_perm(target_mask.order)
    mir = target_mask.mirror()

    target_idx = None
    target_code = word_code
    for idx, m in enumerate(res.masks):
        if m == target_mask:
            target_idx = idx
            if strand == "both" and m.is_palindromic:
                target_code = min(word_code, int(rc_perm[word_code]))
            break
    if target_idx is None and strand == "both":
        for idx, m in enumerate(res.masks):
            if m == mir:
                target_idx = idx
                target_code = int(rc_perm[word_code])
                break
    assert target_idx is not None, f"Mask {target_mask} not found in scan masks"
    hits = np.flatnonzero(
        (table.mask_idx == target_idx) & (table.word_code == target_code)
    )
    assert hits.size == 1, f"Expected 1 row for ({target_mask}, {target_code}), got {hits}"
    return int(hits[0])


# ---------------------------------------------------------------------------
# 1. Hypothesis family-size parity across strand modes & explainers
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("strand_mode", ["single", "both"])
@pytest.mark.parametrize("explainer", ["E1", "E2", "E3", "E4"])
def test_hypothesis_count_matches_family_size(strand_mode: str, explainer: str) -> None:
    corpus = synth.generate_iid(10, 400, seed=11, strand_mode=strand_mode)
    cfg = ScanConfig(
        max_span=5,
        orders=(2, 3),
        explainer=explainer,
        strand_mode=strand_mode,
        e4_max_span=5,
        min_expected_cell=0.0,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        res = run_background_scan(corpus, cfg, calibration_mode="none")

    expected_n = family_size(5, (2, 3), strand_mode=strand_mode)
    assert isinstance(res, BackgroundScanResult)
    assert len(res.words) == expected_n
    assert res.p_adj.shape == (expected_n,)
    assert res.rejected.shape == (expected_n,)
    assert res.lowest_irreducible_order.shape == (expected_n,)
    assert res.lowest_irreducible_order.dtype == np.int8
    assert res.multiplicity.family_size_raw == int(np.sum(~np.isnan(res.words.p_value)))
    if strand_mode == "single" or explainer == "E1":
        assert res.multiplicity.family_size_raw == expected_n
    else:
        assert res.multiplicity.family_size_raw <= expected_n
        assert np.all(res.words.alias_group[np.isnan(res.words.p_value)] >= 0)
    assert len(res.mask_results) == len(res.masks)
    assert res.elapsed_sec >= 0.0


def test_contrast_hypothesis_count_matches_family_size_both_strand() -> None:
    mask = Mask((0, 1, 3))
    code = str_to_word_code("ACG")
    corpus = synth.generate_equal_freq_contrast(
        20, 300, mask, code, interaction_delta=0.5, seed=7, strand_mode="both"
    )
    cfg = ScanConfig(max_span=5, orders=(2, 3), strand_mode="both")
    res = run_contrast_scan(corpus, cfg, mode="C1", compute_rungs=False)
    assert isinstance(res, ContrastScanResult)
    expected_n = family_size(5, (2, 3), strand_mode="both")
    assert len(res.contrasts) == expected_n
    assert res.p_adj.shape == (expected_n,)
    assert res.rejected.shape == (expected_n,)
    assert res.multiplicity.family_size_raw == expected_n
    assert res.multiplicity.family_size_raw == int(np.sum(~np.isnan(res.contrasts.rung3_p)))


# ---------------------------------------------------------------------------
# 2. All four explainers (E1, E2, E3, E4) end-to-end
# ---------------------------------------------------------------------------
def test_e1_single_strand_and_palindromic_warning() -> None:
    mask = Mask((0, 1, 3))
    code = str_to_word_code("ACG")
    base = synth.generate_iid(20, 1000, seed=101, strand_mode="single")
    planted = synth.plant_word(base, mask, code, log_fold_lambda=0.8, seed=102)

    cfg_single = ScanConfig(max_span=4, orders=(2, 3), explainer="E1", strand_mode="single")
    res_s = run_background_scan(planted, cfg_single, multiplicity_mode="tarone")
    row = _find_word_row(res_s, mask, code)
    assert res_s.rejected[row]
    assert res_s.words.test_kind[row] == "E1_fibre"
    assert np.all(np.isfinite(res_s.words.p_min_tarone))
    assert np.all(res_s.words.p_min_tarone <= res_s.words.p_value + 1e-12)
    assert np.all(np.isfinite(res_s.words.delta_hat))
    assert np.all(np.isfinite(res_s.words.kirkwood_log_ratio))
    assert res_s.multiplicity.family_size_tarone is not None

    # Both-strand with palindromic mask emits UserWarning and leaves p_min_tarone NaN on palindromic masks.
    pal_mask = Mask((0, 2))
    asym_mask = Mask((0, 1, 3))
    corpus_b = synth.generate_iid(10, 500, seed=103, strand_mode="both")
    cfg_both = ScanConfig(max_span=4, orders=(2, 3), explainer="E1", strand_mode="both")
    with pytest.warns(UserWarning, match="palindromic"):
        res_b = run_background_scan(corpus_b, cfg_both, masks=[pal_mask, asym_mask])
    pal_rows = res_b.words.mask_idx == 0
    asym_rows = res_b.words.mask_idx == 1
    assert np.all(res_b.words.test_kind[pal_rows] == "E1_fibre_approx")
    assert np.all(np.isnan(res_b.words.p_min_tarone[pal_rows]))
    assert np.all(res_b.words.test_kind[asym_rows] == "E1_fibre")
    assert np.all(np.isfinite(res_b.words.p_min_tarone[asym_rows]))


def test_e2_vs_e3_vs_e4_on_markov_gap_shadows() -> None:
    # Strong order-1 Markov corpus creates massive E2 gap shadows on gapped mask (0, 2),
    # while E3 and E4 remove those gap shadows.
    corpus, _, _ = synth.generate_markov(
        40, 2000, order=1, dirichlet_alpha=0.25, seed=202, strand_mode="single"
    )
    gapped_mask = Mask((0, 2))

    res_e2 = run_background_scan(
        corpus,
        ScanConfig(max_span=4, orders=(2,), explainer="E2", strand_mode="single", min_expected_cell=0.0),
        masks=[gapped_mask],
        calibration_mode="none",
    )
    res_e3 = run_background_scan(
        corpus,
        ScanConfig(max_span=4, orders=(2,), explainer="E3", strand_mode="single", min_expected_cell=0.0),
        masks=[gapped_mask],
        calibration_mode="none",
    )
    res_e4 = run_background_scan(
        corpus,
        ScanConfig(
            max_span=4,
            orders=(2,),
            explainer="E4",
            strand_mode="single",
            e4_max_span=4,
            min_expected_cell=0.0,
        ),
        masks=[gapped_mask],
        calibration_mode="none",
    )

    assert int(res_e2.rejected.sum()) >= 4, "E2 should reject strong Markov gap shadows"
    assert int(res_e3.rejected.sum()) == 0, "E3 Markov prior should remove order-1 gap shadows"
    assert int(res_e4.rejected.sum()) == 0, "E4 gap-stratified CMH should remove order-1 gap shadows"
    assert np.all(res_e4.words.test_kind == "E4_CMH")

    # E3 still detects a genuinely planted gapped interaction on top of the Markov background.
    target_code = str_to_word_code("AT")
    planted = synth.plant_word(corpus, gapped_mask, target_code, rate=0.04, seed=203)
    res_e3_planted = run_background_scan(
        planted,
        ScanConfig(max_span=4, orders=(2,), explainer="E3", strand_mode="single"),
        masks=[gapped_mask],
        calibration_mode="none",
    )
    row = _find_word_row(res_e3_planted, gapped_mask, target_code)
    assert res_e3_planted.rejected[row]


def test_e4_enforces_e4_max_span() -> None:
    corpus = synth.generate_iid(5, 200, seed=1, strand_mode="single")
    cfg = ScanConfig(max_span=6, orders=(2,), explainer="E4", strand_mode="single", e4_max_span=4)
    with pytest.raises(ValueError, match="e4_max_span"):
        run_background_scan(corpus, cfg)


# ---------------------------------------------------------------------------
# 3. Calibration modes: block_jackknife (+/- rao_scott) & gc_cmh
# ---------------------------------------------------------------------------
def test_block_jackknife_with_and_without_rao_scott() -> None:
    # Tandem repeat tracts inside longer sequences create strong block-to-block
    # heterogeneity when block_size < seq_len (some blocks contain the tract, others do not).
    corpus = synth.generate_with_repeats(
        20,
        2000,
        repeat_unit="ACGTAC",
        repeat_fraction=0.15,
        mode="tandem",
        seed=301,
        strand_mode="single",
    )
    masks = [Mask((0, 1)), Mask((0, 1, 2))]
    cfg = ScanConfig(
        max_span=4,
        orders=(2, 3),
        explainer="E2",
        strand_mode="single",
        block_size=400,
        max_blocks=128,
    )

    res_nom = run_background_scan(corpus, cfg, masks=masks, calibration_mode="none")
    res_bj = run_background_scan(
        corpus, cfg, masks=masks, calibration_mode="block_jackknife", rao_scott=False
    )
    res_bj_rs = run_background_scan(
        corpus, cfg, masks=masks, calibration_mode="block_jackknife", rao_scott=True
    )

    assert res_nom.calibration_applied == "none"
    assert res_bj.calibration_applied == "block_jackknife"
    assert res_bj_rs.calibration_applied == "block_jackknife+rao_scott"

    # Without Rao-Scott, rs_scale / df_eff remain None; with Rao-Scott, both are populated.
    for mr in res_bj.mask_results:
        assert mr.rs_scale is None
        assert mr.df_eff is None
    for mr in res_bj_rs.mask_results:
        assert mr.rs_scale is not None and mr.rs_scale > 1.0
        assert mr.df_eff is not None and mr.df_eff > 0.0

    # Block jackknife updates z_score / se_delta / p_value and keeps valid finite values
    # on tested rows while masking sparse/non-identifiable rows as NaN.
    tested = ~np.isnan(res_bj.words.p_value)
    assert np.any(tested)
    assert not np.allclose(res_nom.words.z_score[tested], res_bj.words.z_score[tested])
    assert np.all(np.isfinite(res_bj.words.z_score[tested]))
    assert np.all(np.isfinite(res_bj.words.p_value[tested]))
    assert np.all((res_bj.words.p_value[tested] >= 0.0) & (res_bj.words.p_value[tested] <= 1.0))

    # On clustered tandem-repeat tracts, block jackknife inflates SEs and shrinks |z| on repeat words.
    assert float(np.max(np.abs(res_bj.words.z_score[tested]))) < float(
        np.max(np.abs(res_nom.words.z_score[tested]))
    )
    # Word-level results match identically between rao_scott=False and rao_scott=True.
    np.testing.assert_allclose(res_bj.words.z_score, res_bj_rs.words.z_score)
    np.testing.assert_allclose(res_bj.words.p_value, res_bj_rs.words.p_value)


def test_gc_cmh_calibration_on_gc_mixture() -> None:
    corpus = synth.generate_gc_mixture(
        60, 1000, gc_probs=(0.25, 0.75), weights=(0.5, 0.5), seed=401, strand_mode="both"
    )
    masks = [Mask((0, 1)), Mask((0, 2))]

    cfg_e2 = ScanConfig(max_span=3, orders=(2,), explainer="E2", strand_mode="both")
    res_uncal = run_background_scan(corpus, cfg_e2, masks=masks, calibration_mode="none")
    # P4-B4: r=2 under GC stratification with delta0=0 emits warning and marks rows descriptive NaN.
    with pytest.warns(UserWarning, match="descriptive"):
        res_cmh_e2 = run_background_scan(corpus, cfg_e2, masks=masks, calibration_mode="gc_cmh")
    assert res_cmh_e2.calibration_applied == "gc_cmh"
    assert np.all(res_cmh_e2.words.test_kind == "descriptive_r2_gc")
    assert np.all(np.isnan(res_cmh_e2.words.p_value))
    assert int(res_cmh_e2.rejected.sum()) == 0

    # With min_effect_delta0 > 0, r=2 is tested normally under GC stratification.
    cfg_e2_me = ScanConfig(
        max_span=3, orders=(2,), explainer="E2", strand_mode="both", min_effect_delta0=0.05
    )
    res_cmh_e2_me = run_background_scan(corpus, cfg_e2_me, masks=masks, calibration_mode="gc_cmh")
    assert np.all(res_cmh_e2_me.words.test_kind == "CMH_E2")
    assert int(res_cmh_e2_me.rejected.sum()) == 0

    # r=3 is tested normally under GC stratification with delta0=0.
    masks3 = [Mask((0, 1, 2))]
    cfg_e3_r3 = ScanConfig(max_span=3, orders=(3,), explainer="E3", strand_mode="both")
    res_cmh_e3 = run_background_scan(corpus, cfg_e3_r3, masks=masks3, calibration_mode="gc_cmh")
    assert np.all(np.isin(res_cmh_e3.words.test_kind, ["CMH_E3", "T2b_aliased"]))
    assert int(np.count_nonzero(res_cmh_e3.words.test_kind == "CMH_E3")) >= len(res_cmh_e3.words) // 2

    # GC mixture produces strong spurious CC/GG/AA/TT homodimer association under uncalibrated E2,
    # whereas GC-stratified CMH removes the compositional confounding.
    assert int(res_uncal.rejected.sum()) >= 2
    assert int(res_cmh_e3.rejected.sum()) == 0


# ---------------------------------------------------------------------------
# 4. Minimum-effect null (config.min_effect_delta0 > 0)
# ---------------------------------------------------------------------------
def test_minimum_effect_null_suppresses_tiny_keeps_large() -> None:
    mask = Mask((0, 1, 2))
    tiny_code = str_to_word_code("AAA")
    large_code = str_to_word_code("CGT")

    # Large corpus so even a tiny effect (delta ~ 0.12) is nominally rejected,
    # while delta0 = 0.35 suppresses tiny_code and retains large_code (delta ~ 0.85).
    corpus = synth.generate_iid(40, 4000, seed=501, strand_mode="single")
    corpus = synth.plant_word(corpus, mask, tiny_code, log_fold_lambda=0.14, seed=502)
    corpus = synth.plant_word(corpus, mask, large_code, log_fold_lambda=0.85, seed=503)

    cfg_nom = ScanConfig(
        max_span=3, orders=(3,), explainer="E2", strand_mode="single", min_effect_delta0=0.0
    )
    cfg_me = ScanConfig(
        max_span=3, orders=(3,), explainer="E2", strand_mode="single", min_effect_delta0=0.35
    )

    res_nom = run_background_scan(corpus, cfg_nom, masks=[mask], calibration_mode="none")
    res_me = run_background_scan(corpus, cfg_me, masks=[mask], calibration_mode="none")

    r_tiny = _find_word_row(res_nom, mask, tiny_code)
    r_large = _find_word_row(res_nom, mask, large_code)

    assert res_nom.rejected[r_tiny]
    assert res_nom.rejected[r_large]

    assert not res_me.rejected[r_tiny]
    assert res_me.rejected[r_large]
    assert np.all(np.isfinite(res_me.words.z_score))
    assert np.all(np.isfinite(res_me.words.p_value))


# ---------------------------------------------------------------------------
# 5. All five background multiplicity modes
# ---------------------------------------------------------------------------
def test_all_background_multiplicity_modes() -> None:
    mask2 = Mask((0, 1))
    mask3 = Mask((0, 1, 3))
    code3 = str_to_word_code("CGT")
    corpus = synth.generate_iid(15, 800, seed=601, strand_mode="single")
    corpus = synth.plant_word(corpus, mask3, code3, log_fold_lambda=0.9, seed=602)
    masks = [mask2, mask3]

    cfg_e2 = ScanConfig(max_span=4, orders=(2, 3), explainer="E2", strand_mode="single")
    res_holm = run_background_scan(corpus, cfg_e2, masks=masks, multiplicity_mode="holm")
    res_bh = run_background_scan(corpus, cfg_e2, masks=masks, multiplicity_mode="bh")

    row = _find_word_row(res_holm, mask3, code3)
    assert res_holm.rejected[row]
    assert res_bh.rejected[row]

    assert res_bh.multiplicity.bh_cutoff_p is not None

    # Exact Tarone on E1 with sparse higher-order table (prunes untestable cells so family_size_tarone < raw).
    sparse_corpus = synth.generate_iid(4, 35, seed=603, strand_mode="single")
    mask4 = Mask((0, 1, 2, 3))
    cfg_e1 = ScanConfig(max_span=4, orders=(2, 3, 4), explainer="E1", strand_mode="single")
    res_tarone_e1 = run_background_scan(
        sparse_corpus, cfg_e1, masks=[mask2, mask3, mask4], multiplicity_mode="tarone"
    )
    assert res_tarone_e1.multiplicity.family_size_tarone is not None
    assert res_tarone_e1.multiplicity.family_size_tarone < res_tarone_e1.multiplicity.family_size_raw

    # Asymptotic Tarone on E2 emits UserWarning and populates p_min_tarone.
    with pytest.warns(UserWarning, match="asymptotic"):
        res_tarone_e2 = run_background_scan(
            sparse_corpus,
            ScanConfig(max_span=4, orders=(2, 3, 4), explainer="E2", strand_mode="single"),
            masks=[mask2, mask3, mask4],
            multiplicity_mode="tarone",
        )
    assert np.all(np.isfinite(res_tarone_e2.words.p_min_tarone))
    assert res_tarone_e2.multiplicity.family_size_tarone is not None

    # Optional compute_exact_fibre=True on E2 populates p_min_tarone on non-palindromic masks.
    res_cf = run_background_scan(
        corpus, cfg_e2, masks=masks, multiplicity_mode="holm", compute_exact_fibre=True
    )
    assert np.all(np.isfinite(res_cf.words.p_min_tarone))


# ---------------------------------------------------------------------------
# 6. annotate_lowest_irreducible_order (pure r=3 vs r=2-explained & RC lookup)
# ---------------------------------------------------------------------------
def test_annotate_lowest_irreducible_order_pure_r3_not_gated() -> None:
    # Construct a pure 3-way interaction corpus (sum(x0, x1, x2) % 4 == 0 mixture):
    # every 1-mer and 2-mer marginal is identically uniform (zero r=2 interaction),
    # while r=3 has a strong pure 3-way interaction -> NOT gated, annotated as 3!
    rng = np.random.default_rng(701)
    n_seqs, n_triples = 20, 400
    seq_len = 3 * n_triples
    b0 = rng.integers(0, 4, size=(n_seqs, n_triples), dtype=np.uint8)
    b1 = rng.integers(0, 4, size=(n_seqs, n_triples), dtype=np.uint8)
    b2_unif = rng.integers(0, 4, size=(n_seqs, n_triples), dtype=np.uint8)
    b2_parity = (-(b0.astype(np.int16) + b1.astype(np.int16))) % 4
    use_parity = rng.random(size=(n_seqs, n_triples)) < 0.45
    b2 = np.where(use_parity, b2_parity.astype(np.uint8), b2_unif)
    triples = np.stack([b0, b1, b2], axis=-1).reshape(n_seqs, seq_len)
    corpus = Corpus(
        concat_bases=np.ascontiguousarray(triples.ravel(), dtype=np.uint8),
        offsets=np.arange(0, (n_seqs + 1) * seq_len, seq_len, dtype=np.int64),
        seq_ids=tuple(f"p3_{i}" for i in range(n_seqs)),
        strand_mode="single",
    )

    mask2 = Mask((0, 1))
    mask2g = Mask((0, 2))
    mask3 = Mask((0, 1, 2))
    cfg = ScanConfig(max_span=3, orders=(2, 3), explainer="E2", strand_mode="single")
    res = run_background_scan(corpus, cfg, masks=[mask2, mask2g, mask3])

    r2_rows = res.words.order == 2
    r3_rows = res.words.order == 3
    assert int(res.rejected[r2_rows].sum()) == 0, "Pure 3-way parity interaction has flat r=2 margins"
    assert int(res.rejected[r3_rows].sum()) >= 8, "Pure r=3 words must be detected without r=2 gating"
    assert np.all(res.lowest_irreducible_order[r3_rows & res.rejected] == 3)
    assert np.all(res.lowest_irreducible_order[~res.rejected] == 0)


def test_annotate_lowest_irreducible_order_subword_and_rc_canonical() -> None:
    # Synthetic unit test covering:
    # 1. r=2 rejected word -> gets 2
    # 2. r=3 rejected word whose anchored r=2 sub-word is rejected -> gets 2
    # 3. r=3 rejected word whose r=2 sub-word is canonicalised to RC on palindromic (0,1)
    #    (word AGG on (0,1,2) has shifted sub-word GG on (0,1); canonical orbit is CC = rc(GG))
    # 4. r=4 rejected word on (0,1,3,4) whose sub-mask (1,3,4)->(0,2,3) mirrors to canonical (0,1,3)
    #    with RC sub-word: A C . G T -> (1,3,4) is C G T on (0,2,3) -> mirror (0,1,3) with rc(CGT)=ACG!
    # 5. Pure r=3 rejected word with no rejected sub-words -> gets 3
    m_01 = Mask((0, 1))
    m_012 = Mask((0, 1, 2))
    m_013 = Mask((0, 1, 3))
    m_0134 = Mask((0, 1, 3, 4))
    masks = [m_01, m_012, m_013, m_0134]

    rows = [
        (0, 2, str_to_word_code("CC")),    # 0: rejected r=2 canonical orbit for {CC, GG}
        (1, 3, str_to_word_code("AGG")),   # 1: rejected r=3; sub (1,2)->(0,1) is GG -> rc=CC -> 2!
        (1, 3, str_to_word_code("CCC")),   # 2: rejected r=3; direct sub (0,1) is CC -> 2!
        (1, 3, str_to_word_code("ATA")),   # 3: rejected r=3; no rejected r=2 sub-word -> 3!
        (2, 3, str_to_word_code("ACG")),   # 4: rejected r=3 on canonical (0,1,3) -> 3!
        (3, 4, str_to_word_code("ACGT")),  # 5: rejected r=4 on (0,1,3,4); sub (1,3,4)->(0,2,3) CGT mirrors to ((0,1,3), ACG) -> 3!
        (3, 4, str_to_word_code("AAAA")),  # 6: NOT rejected -> 0!
    ]
    tbl = _make_word_table(rows)
    rejected = np.array([True, True, True, True, True, True, False], dtype=bool)

    # Works both with explicit strand_mode="both" and inferred strand_mode=None.
    ann_both = annotate_lowest_irreducible_order(masks, tbl, rejected, strand_mode="both")
    ann_auto = annotate_lowest_irreducible_order(masks, tbl, rejected)
    expected = np.array([2, 2, 2, 3, 3, 3, 0], dtype=np.int8)
    assert ann_both.dtype == np.int8
    np.testing.assert_array_equal(ann_both, expected)
    np.testing.assert_array_equal(ann_auto, expected)


def test_annotate_lowest_irreducible_order_single_strand_no_rc_leak() -> None:
    # In single-strand mode, rejecting AA on (0,1) must NOT annotate TTT on (0,1,2) as order 2.
    m_01 = Mask((0, 1))
    m_012 = Mask((0, 1, 2))
    masks = [m_01, m_012]
    rows = [
        (0, 2, str_to_word_code("AA")),
        (0, 2, str_to_word_code("TT")),
        (1, 3, str_to_word_code("TTT")),
    ]
    tbl = _make_word_table(rows)
    rejected = np.array([True, False, True], dtype=bool)

    ann_single = annotate_lowest_irreducible_order(masks, tbl, rejected, strand_mode="single")
    ann_auto = annotate_lowest_irreducible_order(masks, tbl, rejected)
    np.testing.assert_array_equal(ann_single, np.array([2, 0, 3], dtype=np.int8))
    np.testing.assert_array_equal(ann_auto, np.array([2, 0, 3], dtype=np.int8))


def test_annotate_lowest_irreducible_order_end_to_end_both_strand_rc() -> None:
    # Plant strong r=2 CC/GG on (0,1) AND r=3 AGG on (0,1,2) in both-strand mode:
    # Canonical orbit for {CC, GG} is CC; canonical orbit for {AGG, CCT} is AGG.
    # AGG's shifted (1,2)->(0,1) sub-word is GG (non-canonical!), which must match CC -> order 2.
    m2 = Mask((0, 1))
    m3 = Mask((0, 1, 2))
    corpus = synth.generate_iid(20, 1200, seed=710, strand_mode="both")
    corpus = synth.plant_word(corpus, m2, str_to_word_code("GG"), log_fold_lambda=0.6, seed=711)
    corpus = synth.plant_word(corpus, m3, str_to_word_code("AGG"), log_fold_lambda=0.9, seed=712)

    cfg = ScanConfig(max_span=3, orders=(2, 3), explainer="E2", strand_mode="both")
    res = run_background_scan(corpus, cfg, masks=[m2, m3], calibration_mode="none")

    row_cc = _find_word_row(res, m2, str_to_word_code("CC"))
    row_agg = _find_word_row(res, m3, str_to_word_code("AGG"))
    assert res.rejected[row_cc]
    assert res.rejected[row_agg]
    assert int(res.lowest_irreducible_order[row_cc]) == 2
    assert int(res.lowest_irreducible_order[row_agg]) == 2


def test_config_default_and_compute_exact_fibre_both_strand() -> None:
    corpus_s = synth.generate_iid(6, 200, seed=720, strand_mode="single")
    res_def = run_background_scan(corpus_s, masks=[Mask((0, 1))])
    assert res_def.config.strand_mode == "single"
    assert len(res_def.words) == 16

    corpus_b = synth.generate_iid(6, 200, seed=721, strand_mode="both")
    pal = Mask((0, 2))
    asym = Mask((0, 1, 3))
    res_cf = run_background_scan(
        corpus_b,
        ScanConfig(max_span=4, orders=(2, 3), explainer="E3", strand_mode="both"),
        masks=[pal, asym],
        compute_exact_fibre=True,
    )
    pal_rows = res_cf.words.mask_idx == 0
    asym_rows = res_cf.words.mask_idx == 1
    assert np.all(np.isnan(res_cf.words.p_min_tarone[pal_rows]))
    assert np.all(np.isfinite(res_cf.words.p_min_tarone[asym_rows]))


# ---------------------------------------------------------------------------
# 7. run_contrast_scan: C1 (holm, tarone, max_t on S9, K=3) & C2
# ---------------------------------------------------------------------------
def test_contrast_c1_s9_holm_tarone_and_max_t() -> None:
    mask = Mask((0, 1, 3))
    code = str_to_word_code("ACG")
    corpus = synth.generate_equal_freq_contrast(
        40,
        400,
        mask,
        code,
        interaction_delta=0.85,
        seed=801,
        strand_mode="single",
    )
    cfg = ScanConfig(max_span=4, orders=(3,), strand_mode="single", seed=802)

    # C1 with Holm
    res_holm = run_contrast_scan(
        corpus, cfg, masks=[mask], mode="C1", multiplicity_mode="holm", compute_rungs=True
    )
    assert isinstance(res_holm, ContrastScanResult)
    row = _find_word_row(res_holm, mask, code)
    assert res_holm.rejected[row], "C1 Holm should detect planted S9 differential interaction"
    assert res_holm.contrasts.rung3_p[row] < 1e-4
    assert res_holm.contrasts.rung1_p[row] > 0.05, "Rung 1 should miss equal-frequency S9 contrast"
    assert int(res_holm.contrasts.irreducible_rung[row]) == 3

    # C1 with Tarone (K=2)
    with pytest.warns(UserWarning, match="asymptotic"):
        res_tar = run_contrast_scan(
            corpus, cfg, masks=[mask], mode="C1", multiplicity_mode="tarone", compute_rungs=False
        )
    assert isinstance(res_tar, ContrastScanResult)
    assert res_tar.rejected[row]
    assert res_tar.multiplicity.family_size_tarone is not None
    assert np.all(np.isnan(res_tar.contrasts.rung1_p))

    # C1 with Westfall-Young max-T permutation (unstratified matches homogeneous S9 synthetic)
    res_maxt = run_contrast_scan(
        corpus,
        cfg,
        masks=[mask],
        mode="C1",
        multiplicity_mode="max_t",
        n_perm=99,
        stratified_perm=False,
        compute_rungs=False,
    )
    assert isinstance(res_maxt, ContrastScanResult)
    assert res_maxt.rejected[row], "C1 Westfall-Young max-T should detect S9 differential interaction"
    assert res_maxt.p_adj[row] == pytest.approx(1.0 / 100.0)


def test_contrast_c1_multiclass_k3_and_holm_bh() -> None:
    c0 = synth.generate_iid(15, 300, seed=901, strand_mode="single")
    c1 = synth.generate_iid(15, 300, seed=902, strand_mode="single")
    m = Mask((0, 1))
    code = str_to_word_code("CG")
    c2 = synth.plant_word(
        synth.generate_iid(15, 300, seed=903, strand_mode="single"),
        m,
        code,
        log_fold_lambda=0.9,
        seed=904,
    )
    concat = np.ascontiguousarray(
        np.concatenate([c0.concat_bases, c1.concat_bases, c2.concat_bases]), dtype=np.uint8
    )
    n_tot = c0.n_seqs + c1.n_seqs + c2.n_seqs
    offsets = np.arange(0, (n_tot + 1) * 300, 300, dtype=np.int64)
    labels = np.array([0] * 15 + [1] * 15 + [2] * 15, dtype=np.int32)
    corpus = Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=tuple(f"s_{i}" for i in range(n_tot)),
        strand_mode="single",
        labels=labels,
    )

    cfg = ScanConfig(max_span=3, orders=(2, 3), strand_mode="single")
    res_h = run_contrast_scan(corpus, cfg, mode="C1", multiplicity_mode="holm")
    res_bh = run_contrast_scan(corpus, cfg, mode="C1", multiplicity_mode="bh")
    assert isinstance(res_h, ContrastScanResult)
    assert isinstance(res_bh, ContrastScanResult)
    row = _find_word_row(res_h, m, code)
    assert res_h.rejected[row]
    assert res_bh.rejected[row]
    assert int(res_h.contrasts.df[row]) == 2
    assert res_bh.multiplicity.bh_cutoff_p is not None


# ---------------------------------------------------------------------------
# 8. Empty-mask safety & validation errors
# ---------------------------------------------------------------------------
def test_empty_masks_and_empty_corpus_safety() -> None:
    corpus = synth.generate_iid(5, 100, seed=1, strand_mode="single")
    cfg = ScanConfig(max_span=4, orders=(2,), explainer="E2", strand_mode="single")

    res_bg = run_background_scan(corpus, cfg, masks=[])
    assert len(res_bg.masks) == 0
    assert len(res_bg.mask_results) == 0
    assert len(res_bg.words) == 0
    assert res_bg.p_adj.shape == (0,)
    assert res_bg.rejected.shape == (0,)
    assert res_bg.lowest_irreducible_order.shape == (0,)
    assert res_bg.lowest_irreducible_order.dtype == np.int8
    assert res_bg.multiplicity.family_size_raw == 0

    labeled = Corpus(
        concat_bases=corpus.concat_bases,
        offsets=corpus.offsets,
        seq_ids=corpus.seq_ids,
        strand_mode="single",
        labels=np.array([0, 0, 1, 1, 1], dtype=np.int32),
    )
    res_c1 = run_contrast_scan(labeled, cfg, masks=[], mode="C1", multiplicity_mode="max_t", n_perm=10)
    assert isinstance(res_c1, ContrastScanResult)
    assert len(res_c1.contrasts) == 0
    assert res_c1.p_adj.shape == (0,)

    # Empty corpus (0 bases) with non-empty masks does not crash.
    empty_corpus = Corpus(
        concat_bases=np.empty(0, dtype=np.uint8),
        offsets=np.zeros(1, dtype=np.int64),
        seq_ids=(),
        strand_mode="single",
    )
    for exp_mode in ("E1", "E2", "E3", "E4"):
        res_empty = run_background_scan(
            empty_corpus,
            ScanConfig(max_span=3, orders=(2,), explainer=exp_mode, strand_mode="single", e4_max_span=3),
            masks=[Mask((0, 1))],
        )
        assert len(res_empty.words) == 16
        assert not np.any(res_empty.rejected)


def test_validation_errors() -> None:
    corpus = synth.generate_iid(6, 100, seed=1, strand_mode="single")
    cfg = ScanConfig(max_span=3, orders=(2,), explainer="E1", strand_mode="single")

    with pytest.raises(ValueError, match="calibration_mode"):
        run_background_scan(corpus, cfg, calibration_mode="invalid")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="multiplicity_mode"):
        run_background_scan(corpus, cfg, multiplicity_mode="invalid")  # type: ignore[arg-type]
    # E4 + gc_cmh is now composable (P3-M6); E4 + block_jackknife still raises.
    res_e4_gc = run_background_scan(
        corpus,
        ScanConfig(max_span=3, orders=(2,), explainer="E4", strand_mode="single", e4_max_span=3),
        calibration_mode="gc_cmh",
    )
    assert len(res_e4_gc.words) == 32
    with pytest.raises(ValueError, match="block_jackknife"):
        run_background_scan(corpus, cfg, calibration_mode="block_jackknife")
    with pytest.raises(ValueError, match="alpha"):
        run_background_scan(corpus, cfg, alpha=0.0)

    # Contrast validation errors
    with pytest.raises(ValueError, match="corpus.labels"):
        run_contrast_scan(corpus, cfg, mode="C1")

    labeled = Corpus(
        concat_bases=corpus.concat_bases,
        offsets=corpus.offsets,
        seq_ids=corpus.seq_ids,
        strand_mode="single",
        labels=np.array([0, 0, 0, 1, 1, 1], dtype=np.int32),
    )
    with pytest.raises(ValueError, match="n_perm"):
        run_contrast_scan(labeled, cfg, mode="C1", multiplicity_mode="max_t", n_perm=0)
    with pytest.raises(ValueError, match="C1"):
        run_contrast_scan(labeled, cfg, mode="C2")  # type: ignore[arg-type]

    labeled_k3 = Corpus(
        concat_bases=corpus.concat_bases,
        offsets=corpus.offsets,
        seq_ids=corpus.seq_ids,
        strand_mode="single",
        labels=np.array([0, 0, 1, 1, 2, 2], dtype=np.int32),
    )
    with pytest.raises(ValueError, match="K=2"):
        run_contrast_scan(labeled_k3, cfg, mode="C1", multiplicity_mode="tarone")

    # annotate_lowest_irreducible_order validation
    tbl = _make_word_table([(0, 2, 0)])
    with pytest.raises(ValueError, match="rejected"):
        annotate_lowest_irreducible_order([Mask((0, 1))], tbl, np.array([True, False]))


def test_pass4_c1_max_t_uses_exact_t2b_obs_stats() -> None:
    """Pass 4 [IMPORTANT-1]: C1 max_t obs_stats must match permutation_max_t_c1(stat='t2b')."""
    from damask import contrasts, multiplicity

    mask = Mask((0, 1, 2))
    corpus = synth.generate_gc_mixture(
        40, 200, gc_probs=(0.2, 0.2), weights=(1.0, 0.0), seed=901, strand_mode="single"
    )
    # Assign balanced random binary labels so sparse boundary cells differ between T2b and T2a.
    rng = np.random.default_rng(902)
    labels = rng.permutation(np.array([0] * 20 + [1] * 20, dtype=np.int32))
    labeled = Corpus(
        concat_bases=corpus.concat_bases,
        offsets=corpus.offsets,
        seq_ids=corpus.seq_ids,
        strand_mode="single",
        labels=labels,
    )
    cfg = ScanConfig(max_span=3, orders=(3,), strand_mode="single", t2a_screen_z=2.5, seed=903, min_expected_cell=0.0)
    res = run_contrast_scan(
        labeled, cfg, masks=[mask], mode="C1", multiplicity_mode="max_t", n_perm=49, stratified_perm=False
    )
    pr = contrasts.permutation_max_t_c1(
        labeled, [mask], n_perm=49, seed=903, stratified=False, min_expected_cell=0.0
    )
    assert np.allclose(res.p_adj, pr.word_p_adj[0], atol=1e-12, rtol=1e-12, equal_nan=True)


def test_pass4_block_jackknife_prevents_uncalibrated_null_peeling() -> None:
    """Pass 4 [IMPORTANT-2]: block_jackknife gates peeling on calibrated M_0 p-values."""
    base = synth.generate_iid(40, 2000, seed=911, strand_mode="single")
    # Build a 4x local tandem segmental duplication null (zero true interaction, ~4x variance).
    dup_chunks = [np.tile(base.seq_view(i), 4) for i in range(base.n_seqs)]
    concat = np.concatenate(dup_chunks)
    offsets = np.zeros(len(dup_chunks) + 1, dtype=np.int64)
    offsets[1:] = np.cumsum([len(c) for c in dup_chunks])
    dup_corpus = Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=base.seq_ids,
        strand_mode="single",
    )
    mask = Mask((0, 1, 2))
    cfg = ScanConfig(
        max_span=3,
        orders=(3,),
        explainer="E2",
        strand_mode="single",
        block_size=8000,
        peel_alpha=1e-3,
    )
    res_cal = run_background_scan(
        dup_corpus,
        cfg,
        masks=[mask],
        calibration_mode="block_jackknife",
        max_peel=16,
    )
    assert int(np.sum(res_cal.words.peel_step > 0)) == 0
    assert int(np.sum(res_cal.rejected)) == 0


def test_pass4_gc_cmh_n_strata_forwarded() -> None:
    """Pass 4 [MINOR-1]: n_strata=8 default is forwarded to stratified_cmh_scan."""
    corpus = synth.generate_gc_mixture(
        40, 1000, gc_probs=(0.25, 0.75), weights=(0.5, 0.5), seed=921, strand_mode="single"
    )
    mask = Mask((0, 1, 2))
    cfg = ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single")
    res = run_background_scan(
        corpus, cfg, masks=[mask], calibration_mode="gc_cmh", n_strata=8
    )
    assert int(np.sum(res.rejected)) == 0


# ---------------------------------------------------------------------------
# 9. Opus 5.6 M3 Regression Tests (P4-B3..B6, B9, B11, B12, W1, X5, X6)
# ---------------------------------------------------------------------------
def test_m3_p4_b6_gcrep_simultaneous_gc_and_repeats() -> None:
    """P4-B6: Default scan_background (gc_block_jackknife) controls GC mixture + tandem repeats."""
    from damask import io

    p_lo = np.array([0.40, 0.10, 0.10, 0.40], dtype=np.float64)
    p_hi = np.array([0.10, 0.40, 0.40, 0.10], dtype=np.float64)
    m2 = Mask((0, 1))
    m3 = Mask((0, 1, 2))

    nom3 = bj3 = cmh3 = gbj3 = 0
    nom2 = bj2 = gbj2 = 0
    n_reps = 6
    for s in range(n_reps):
        rng = np.random.default_rng(1001 + s)
        seqs = []
        for i in range(40):
            base = rng.choice(4, size=10_000, p=p_lo if i < 20 else p_hi).astype(np.uint8)
            seqs.append(np.tile(base[:2500], 4))
        corpus = io.corpus_from_sequences(seqs, strand_mode="single")
        cfg3 = ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", block_size=10_000)
        cfg2 = ScanConfig(
            max_span=2, orders=(2,), explainer="E2", strand_mode="single", block_size=10_000, min_effect_delta0=0.05
        )
        r_nom3 = pipeline.explore(corpus, cfg3, masks=[m3])
        r_gbj3 = pipeline.scan_background(corpus, cfg3, masks=[m3])
        if s == 0:
            assert r_nom3.calibration_applied == "nominal_uncalibrated"
            assert r_nom3.bh_q is not None and r_nom3.bh_q.shape == (len(r_nom3.words),)
            assert r_gbj3.calibration_applied == "gc_block_jackknife+rao_scott"
            assert r_gbj3.bh_q is not None and r_gbj3.bh_q.shape == (len(r_gbj3.words),)
        nom3 += int(np.any(r_nom3.rejected))
        bj3 += int(np.any(run_background_scan(corpus, cfg3, masks=[m3], calibration_mode="block_jackknife").rejected))
        cmh3 += int(np.any(run_background_scan(corpus, cfg3, masks=[m3], calibration_mode="gc_cmh").rejected))
        gbj3 += int(np.any(r_gbj3.rejected))

        nom2 += int(np.any(pipeline.explore(corpus, cfg2, masks=[m2]).rejected))
        bj2 += int(np.any(run_background_scan(corpus, cfg2, masks=[m2], calibration_mode="block_jackknife").rejected))
        gbj2 += int(np.any(pipeline.scan_background(corpus, cfg2, masks=[m2]).rejected))

    # Oracle-fail: explore, gc_cmh (r=3), and block_jackknife (r=2) all inflate.
    assert nom3 >= 5 and cmh3 >= 5
    assert nom2 >= 5 and bj2 >= 5
    # Unified default gc_block_jackknife controls BOTH simultaneously.
    assert gbj3 <= 1 and gbj2 <= 1


def test_m3_p4_b5_fewblocks_min_effect_uses_t_tail_and_jk_se() -> None:
    """P4-B5: min_effect_delta0=1e-6 with B=10 preserves jackknife t_{df_t} calibration."""
    mask = Mask((0, 1, 2))
    fwer_bj = 0
    fwer_gbj = 0
    n_reps = 12
    for seed in range(n_reps):
        corpus = synth.generate_iid(10, 8_000, seed=1100 + seed, strand_mode="single")
        cfg = ScanConfig(
            max_span=3,
            orders=(3,),
            explainer="E2",
            strand_mode="single",
            block_size=8_000,
            min_effect_delta0=1e-6,
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            res_bj = run_background_scan(corpus, cfg, masks=[mask], calibration_mode="block_jackknife")
            res_gbj = run_background_scan(corpus, cfg, masks=[mask], calibration_mode="gc_block_jackknife")
        fwer_bj += int(np.any(res_bj.rejected))
        fwer_gbj += int(np.any(res_gbj.rejected))
    assert fwer_bj <= 2, f"Expected BJ+min_effect FWER controlled at B=10, got {fwer_bj}/{n_reps}"
    assert fwer_gbj <= 2, f"Expected GC-BJ+min_effect FWER controlled at B=10, got {fwer_gbj}/{n_reps}"


def test_m3_p4_b3_imbalanced_tandem_repeats_contrast_max_t() -> None:
    """P4-B3: 1:5 imbalanced tandem repeats null stays controlled under scan_contrast."""
    from damask import io
    mask = Mask((0, 1, 2))
    n_reps = 12
    fwer = 0
    for seed in range(n_reps):
        rng = np.random.default_rng(1200 + seed)
        seqs = []
        labels = []
        # Small class (n=20): 4x tandem-duplicated sequences.
        for _ in range(20):
            s = rng.integers(0, 4, size=500, dtype=np.uint8)
            seqs.append(np.tile(s, 4))
            labels.append(1)
        # Large class (n=100): i.i.d. sequences.
        for _ in range(100):
            seqs.append(rng.integers(0, 4, size=2000, dtype=np.uint8))
            labels.append(0)
        corpus = io.corpus_from_sequences(seqs, strand_mode="single", labels=np.array(labels, dtype=np.int32))
        cfg = ScanConfig(max_span=3, orders=(3,), strand_mode="single", seed=1300 + seed)
        res = pipeline.scan_contrast(corpus, cfg, masks=[mask], n_perm=99, stratified=False)
        assert res.bh_q is not None and res.bh_q.shape == (len(res.contrasts),)
        fwer += int(np.any(res.rejected))
    assert fwer <= 3, f"Expected imbalanced tandem C1 max-T FWER controlled, got {fwer}/{n_reps}"


def test_m3_p4_b11_k3_defaults_to_max_t_and_e4_contrast() -> None:
    """P4-B11 & P4-W1: K=3 defaults to max_t; explainer='E4' wires E4 omnibus on binary C1."""
    from damask import io
    c0 = synth.generate_iid(15, 400, seed=1401, strand_mode="single")
    c1 = synth.generate_iid(15, 400, seed=1402, strand_mode="single")
    c2 = synth.generate_iid(15, 400, seed=1403, strand_mode="single")
    corpus_k3 = io.corpus_from_sequences(
        [c0.seq_view(i) for i in range(15)]
        + [c1.seq_view(i) for i in range(15)]
        + [c2.seq_view(i) for i in range(15)],
        strand_mode="single",
        labels=np.array([0] * 15 + [1] * 15 + [2] * 15, dtype=np.int32),
    )
    m = Mask((0, 1, 2))
    cfg = ScanConfig(max_span=3, orders=(3,), strand_mode="single", seed=1404)
    res_k3 = run_contrast_scan(corpus_k3, cfg, masks=[m], n_perm=49)
    # P4-B11: default multiplicity_mode is max_t even for K=3 (order-statistics p_adj on grid k/50).
    assert np.all(np.isclose((res_k3.p_adj[np.isfinite(res_k3.p_adj)] * 50.0) % 1.0, 0.0, atol=1e-9))

    # P4-W1: min_effect_delta0 > 0 rejected in run_contrast_scan; explainer='E4' works on binary C1.
    with pytest.raises(ValueError, match="min_effect_delta0"):
        run_contrast_scan(
            corpus_k3, ScanConfig(max_span=3, orders=(3,), min_effect_delta0=0.1), masks=[m]
        )
    c_bin = synth.generate_equal_freq_contrast(
        20, 400, Mask((0, 2)), str_to_word_code("CG"), interaction_delta=0.0, seed=1405
    )
    res_e4_c1 = run_contrast_scan(
        c_bin,
        ScanConfig(max_span=3, orders=(2,), explainer="E4", strand_mode="single", e4_max_span=4),
        masks=[Mask((0, 2))],
        n_perm=49,
    )
    assert len(res_e4_c1.mask_results) == 1
    assert res_e4_c1.mask_results[0].df >= 1


def test_m3_p4_b12_direct_block_jackknife_sparse_guard() -> None:
    """P4-B12: Direct block_jackknife_variance masks sparse tables when min_expected_cell=5.0."""
    from damask import calibration, counting, ipf, stats
    sparse_corpus = synth.generate_iid(4, 150, seed=1501, strand_mode="single")
    m4 = Mask((0, 1, 2, 3))
    tbl = counting.count_mask(sparse_corpus, m4)
    blk = counting.count_mask_blocks(sparse_corpus, m4, block_unit="sequence", max_blocks=4)
    m0 = ipf.ipf(tbl.counts)
    fisher = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        bv_guarded = calibration.block_jackknife_variance(tbl, blk, m0, fisher)
        bv_open = calibration.block_jackknife_variance(tbl, blk, m0, fisher, min_expected_cell=0.0)
    assert np.all(np.isnan(bv_guarded.p_calibrated))
    assert np.any(np.isfinite(bv_open.p_calibrated))
