"""Unit and calibration tests for Phase 2 ``damask.calibration``."""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy import stats as sp_stats

from damask import calibration, counting, ipf, masks, priors, stats, synth
from damask.types import BlockCountTables, Corpus, Mask, MaxTAccumulator, WordScanTable


def _fit_mask_baseline(
    corpus: Corpus,
    mask: Mask,
    *,
    prior: np.ndarray | None = None,
    block_size: int = 50_000,
    max_blocks: int = 256,
    block_unit: str = "sequence",
):
    """Helper to count table + blocks, fit IPF, build Fisher, and run T1."""
    table = counting.count_mask(corpus, mask)
    blocks = counting.count_mask_blocks(
        corpus,
        mask,
        block_size=block_size,
        max_blocks=max_blocks,
        block_unit=block_unit,  # type: ignore[arg-type]
    )
    ipf_res = ipf.ipf(table.counts, prior=prior)
    is_pal_both = bool(mask.is_palindromic and corpus.strand_mode == "both")
    fisher = stats.build_null_space_fisher(
        ipf_res.expected,
        is_palindromic_both_strand=is_pal_both,
    )
    t1_res = stats.test_mask_t1(table, ipf_res, fisher=fisher)
    return table, blocks, ipf_res, fisher, t1_res


# ---------------------------------------------------------------------------
# 1. block_jackknife_variance
# ---------------------------------------------------------------------------
class TestBlockJackknifeVariance:
    @pytest.mark.parametrize(
        ("strand_mode", "positions"),
        [
            ("single", (0, 1)),
            ("single", (0, 1, 2)),
            ("single", (0, 1, 3)),
            ("both", (0, 1)),      # palindromic even r
            ("both", (0, 1, 2)),   # palindromic odd r
            ("both", (0, 1, 3)),   # asymmetric both-strand
        ],
    )
    def test_iid_design_effect_near_unity(
        self, strand_mode: str, positions: tuple[int, ...]
    ) -> None:
        corpus = synth.generate_iid(200, 1000, seed=101, strand_mode=strand_mode)  # type: ignore[arg-type]
        mask = Mask(positions)
        table, blocks, ipf_res, fisher, _ = _fit_mask_baseline(
            corpus, mask, max_blocks=200, block_unit="sequence"
        )
        res = calibration.block_jackknife_variance(table, blocks, ipf_res, fisher)

        n_cells = 4 ** mask.order
        assert res.var_emp.shape == (n_cells,)
        assert res.var_nom.shape == (n_cells,)
        assert res.design_effect.shape == (n_cells,)
        assert res.z_calibrated.shape == (n_cells,)
        assert res.p_calibrated.shape == (n_cells,)
        assert res.n_blocks == 200
        assert res.effective_blocks == pytest.approx(200.0, rel=1e-6)

        mean_deff = float(np.mean(res.design_effect))
        assert 0.80 <= mean_deff <= 1.25, f"Unexpected i.i.d. design effect {mean_deff}"
        assert np.all(np.isfinite(res.z_calibrated))
        assert np.all((res.p_calibrated >= 0.0) & (res.p_calibrated <= 1.0))

        # Palindromic both-strand symmetry check: var_emp[rc(a)] == var_emp[a].
        if mask.is_palindromic and strand_mode == "both":
            rc_perm = masks.build_rc_word_perm(mask.order)
            np.testing.assert_allclose(res.var_emp, res.var_emp[rc_perm], rtol=1e-12, atol=1e-12)

    def test_unequal_block_lengths_exact_weighting(self) -> None:
        rng = np.random.default_rng(202)
        # Highly unequal sequence lengths spanning 10x range.
        lengths = np.array([200] * 40 + [600] * 30 + [2000] * 20 + [4000] * 10, dtype=np.int64)
        total = int(lengths.sum())
        bases = rng.integers(0, 4, size=total, dtype=np.uint8)
        offsets = np.zeros(len(lengths) + 1, dtype=np.int64)
        np.cumsum(lengths, out=offsets[1:])
        corpus = Corpus(
            concat_bases=bases,
            offsets=offsets,
            seq_ids=tuple(f"u_{i}" for i in range(len(lengths))),
            strand_mode="single",
        )
        mask = Mask((0, 1))
        table, blocks, ipf_res, fisher, _ = _fit_mask_baseline(
            corpus, mask, max_blocks=100, block_unit="sequence"
        )
        res = calibration.block_jackknife_variance(table, blocks, ipf_res, fisher)

        w = blocks.block_windows.astype(np.float64)
        w /= w.sum()
        expected_eff_b = 1.0 / float(np.dot(w, w))
        assert res.effective_blocks == pytest.approx(expected_eff_b, rel=1e-12)
        assert res.effective_blocks < res.n_blocks
        assert 0.75 <= float(np.mean(res.design_effect)) <= 1.30

    def test_uint32_block_counts_no_underflow(self) -> None:
        corpus = synth.generate_iid(60, 1000, seed=303, strand_mode="single")
        mask = Mask((0, 1, 2))
        table, blocks_i32, ipf_res, fisher, _ = _fit_mask_baseline(
            corpus, mask, max_blocks=60, block_unit="sequence"
        )
        blocks_u32 = BlockCountTables(
            mask=blocks_i32.mask,
            block_counts=blocks_i32.block_counts.astype(np.uint32),
            block_windows=blocks_i32.block_windows,
            block_unit=blocks_i32.block_unit,
            n_loci=blocks_i32.n_loci,
            strand_mode=blocks_i32.strand_mode,
        )
        res_i32 = calibration.block_jackknife_variance(table, blocks_i32, ipf_res, fisher)
        res_u32 = calibration.block_jackknife_variance(table, blocks_u32, ipf_res, fisher)
        np.testing.assert_allclose(res_u32.var_emp, res_i32.var_emp, rtol=1e-14, atol=1e-14)
        np.testing.assert_allclose(res_u32.z_calibrated, res_i32.z_calibrated, rtol=1e-14, atol=1e-14)

    def test_inflates_variance_on_self_overlapping_words_and_repeats(self) -> None:
        # Part A: Sticky Markov-1 homopolymer overlap (P(b|b)=0.7) inflates variance of
        # self-overlapping homopolymer AA well above nominal and above non-overlapping AC.
        t_sticky = np.full((4, 4), 0.1, dtype=np.float64)
        np.fill_diagonal(t_sticky, 0.7)
        corpus_sticky, _, _ = synth.generate_markov(
            120, 2000, order=1, transition_probs=t_sticky, seed=404, strand_mode="single"
        )
        mask2 = Mask((0, 1))
        table2, blocks2, ipf2, fisher2, _ = _fit_mask_baseline(
            corpus_sticky, mask2, max_blocks=120, block_unit="sequence"
        )
        bv2 = calibration.block_jackknife_variance(table2, blocks2, ipf2, fisher2)
        code_aa = masks.str_to_word_code("AA")
        code_ac = masks.str_to_word_code("AC")
        assert bv2.design_effect[code_aa] > 2.0
        assert bv2.design_effect[code_aa] > bv2.design_effect[code_ac]

        # Part B: Chunked genomic tandem repeats of AAAAAA and ACACAC strongly inflate
        # block variance on the self-overlapping repeat words vs nominal variance.
        corpus_aaa = synth.generate_with_repeats(
            1, 200_000, repeat_unit="AAAAAA", repeat_fraction=0.15, mode="tandem", seed=405, strand_mode="single"
        )
        mask4 = Mask((0, 1, 2, 3))
        table4, blocks4, ipf4, fisher4, _ = _fit_mask_baseline(
            corpus_aaa, mask4, block_size=2000, max_blocks=200, block_unit="chunk"
        )
        bv4 = calibration.block_jackknife_variance(table4, blocks4, ipf4, fisher4)
        code_aaaa = masks.str_to_word_code("AAAA")
        code_acgt = masks.str_to_word_code("ACGT")
        assert bv4.design_effect[code_aaaa] > 1.35
        assert bv4.design_effect[code_aaaa] > bv4.design_effect[code_acgt]

        corpus_rep = synth.generate_with_repeats(
            1, 200_000, repeat_unit="ACACAC", repeat_fraction=0.15, mode="tandem", seed=406, strand_mode="single"
        )
        mask3 = Mask((0, 1, 2))
        table3, blocks3, ipf3, fisher3, _ = _fit_mask_baseline(
            corpus_rep, mask3, block_size=2000, max_blocks=200, block_unit="chunk"
        )
        bv3 = calibration.block_jackknife_variance(table3, blocks3, ipf3, fisher3)
        code_aca = masks.str_to_word_code("ACA")
        code_cac = masks.str_to_word_code("CAC")
        assert bv3.design_effect[code_aca] > 4.0
        assert bv3.design_effect[code_cac] > 4.0

        # Calibrated |z| must be strictly smaller than nominal |z| on inflated repeat words.
        t2b_rep = stats.score_words_t2b(table3, ipf3, fisher3)
        assert abs(bv3.z_calibrated[code_aca]) < abs(t2b_rep.z_score[code_aca])

    def test_validation_and_inactive_cell_guards(self) -> None:
        corpus = synth.generate_iid(1, 500, seed=505, strand_mode="single")
        mask = Mask((0, 1))
        table, blocks1, ipf_res, fisher, _ = _fit_mask_baseline(
            corpus, mask, max_blocks=10, block_unit="sequence"
        )
        with pytest.raises(ValueError, match="at least 2 blocks"):
            calibration.block_jackknife_variance(table, blocks1, ipf_res, fisher)

        # Two blocks, one completely empty -> 1 - sum(w^2) == 0 -> ValueError.
        bc_empty = np.zeros((2, 4, 4), dtype=np.int32)
        bc_empty[0] = table.counts.astype(np.int32)
        bt_deg = BlockCountTables(
            mask=mask,
            block_counts=bc_empty,
            block_windows=np.array([table.n_windows, 0], dtype=np.int64),
            block_unit="sequence",
            n_loci=table.n_loci,
            strand_mode="single",
        )
        with pytest.raises(ValueError, match="1 - sum"):
            calibration.block_jackknife_variance(table, bt_deg, ipf_res, fisher)

        # Partial active support (1 blanked cell) produces clean 0 var_emp / 1.0 deff on inactive cell.
        corpus2 = synth.generate_iid(40, 500, seed=506, strand_mode="single")
        tbl2 = counting.count_mask(corpus2, mask)
        bt2 = counting.count_mask_blocks(corpus2, mask, block_unit="sequence", max_blocks=40)
        blank = np.ones((4, 4), dtype=bool)
        blank[0, 0] = False
        ipf_b = ipf.ipf(tbl2.counts, mask=blank)
        fisher_b = stats.build_null_space_fisher(
            ipf_b.expected, active_mask=blank, is_palindromic_both_strand=False
        )
        bv = calibration.block_jackknife_variance(tbl2, bt2, ipf_b, fisher_b)
        assert bv.var_emp[0] == 0.0
        assert bv.var_nom[0] == 0.0
        assert bv.design_effect[0] == 1.0
        assert np.isnan(bv.z_calibrated[0])
        assert np.isnan(bv.p_calibrated[0])
        assert np.all(bv.var_emp[1:] > 0.0)


# ---------------------------------------------------------------------------
# 2. loo_ipf_e3_variance (S2 Pierce 1982 deflation diagnostic)
# ---------------------------------------------------------------------------
class TestLooIpfE3Variance:
    @pytest.mark.parametrize(("m_order", "positions"), [(1, (0, 2)), (2, (0, 1, 3))])
    def test_captures_pierce_deflation_on_markov_sequence(
        self, m_order: int, positions: tuple[int, ...]
    ) -> None:
        corpus, _, _ = synth.generate_markov(
            80, 2000, order=m_order, dirichlet_alpha=0.5, seed=601 + m_order, strand_mode="single"
        )
        mask = Mask(positions)
        table = counting.count_mask(corpus, mask)
        blocks = counting.count_mask_blocks(corpus, mask, block_unit="sequence", max_blocks=80)
        kmer_blocks = counting.count_contiguous_kmer_blocks(
            corpus, m_order + 1, block_unit="sequence", max_blocks=80
        )

        out = calibration.loo_ipf_e3_variance(table, blocks, kmer_blocks)
        assert out["all_converged"] is True
        assert out["markov_order"] == m_order
        assert out["n_blocks"] == 80
        assert out["var_fixed"].shape == (4 ** mask.order,)
        assert out["var_loo"].shape == (4 ** mask.order,)
        assert out["ratio_loo_to_fixed"].shape == (4 ** mask.order,)

        # Pierce (1982): re-estimating q^{(-b)} captures positive Cov(n_S, q_hat),
        # yielding strictly deflated residual variance and expected G^2 vs fixed q_hat.
        assert out["mean_ratio_loo_to_fixed"] < 0.90
        assert out["mean_g2_loo"] < out["mean_g2_fixed"]
        assert out["g2_ratio_loo_to_fixed"] < 0.90

        # uint32 kmer_blocks produces identical results.
        out_u32 = calibration.loo_ipf_e3_variance(table, blocks, kmer_blocks.astype(np.uint32))
        np.testing.assert_allclose(out_u32["var_loo"], out["var_loo"], rtol=1e-13, atol=1e-13)

    def test_contiguous_r2_m0_has_unit_ratio(self) -> None:
        corpus = synth.generate_iid(40, 1000, seed=610, strand_mode="both")
        mask = Mask((0, 1))
        table = counting.count_mask(corpus, mask)
        blocks = counting.count_mask_blocks(corpus, mask, block_unit="sequence", max_blocks=40)
        kmer_blocks = counting.count_contiguous_kmer_blocks(
            corpus, 1, block_unit="sequence", max_blocks=40
        )
        out = calibration.loo_ipf_e3_variance(table, blocks, kmer_blocks)
        assert out["markov_order"] == 0
        np.testing.assert_allclose(out["var_loo"], out["var_fixed"], rtol=1e-14, atol=1e-14)
        assert out["mean_ratio_loo_to_fixed"] == pytest.approx(1.0, abs=1e-12)

        # Linearised block_jackknife_variance closely tracks exact LOO-IPF var_fixed.
        ipf_res = ipf.ipf(table.counts)
        fisher = stats.build_null_space_fisher(ipf_res.expected, is_palindromic_both_strand=True)
        bv = calibration.block_jackknife_variance(table, blocks, ipf_res, fisher)
        np.testing.assert_allclose(bv.var_emp, out["var_fixed"], rtol=0.05, atol=1e-6)


# ---------------------------------------------------------------------------
# 3. rao_scott_scale_t1 (Wishart-safe 1st & 2nd order + palindromic)
# ---------------------------------------------------------------------------
class TestRaoScottScaleT1:
    def test_wishart_safe_b50_d243_order1_and_auto_unbiased(self) -> None:
        # Critical-4 + Phase 4A [CRITICAL-3]: at B=50, d=243 (nu=49 >= 10),
        # order=1 enforces exact df_eff == 243, while order='auto' uses the unbiased
        # Wishart U-statistic (avoiding naive plug-in collapse to ~40.6!).
        corpus = synth.generate_iid(50, 4000, seed=701, strand_mode="single")
        mask = Mask((0, 1, 2, 3, 4))
        table, blocks, _, fisher, t1_res = _fit_mask_baseline(
            corpus, mask, max_blocks=50, block_unit="sequence"
        )
        assert t1_res.df == 243
        rs1 = calibration.rao_scott_scale_t1(t1_res, table, blocks, fisher, order=1)
        assert rs1.df == 243
        assert rs1.df_eff == pytest.approx(243.0, abs=1e-12)
        rs = calibration.rao_scott_scale_t1(t1_res, table, blocks, fisher, order="auto")
        assert rs.df == 243
        assert rs.df_eff is not None and rs.df_eff >= 150.0
        assert rs.rs_scale is not None
        assert 0.80 <= rs.rs_scale <= 1.25
        assert 0.0 <= rs.p_value <= 1.0

    def test_second_order_satterthwaite_b300_d9_iid(self) -> None:
        # At B=300, d=9 (nu=299 >= 2*9), auto mode selects 2nd-order U-statistic.
        corpus = synth.generate_iid(300, 1000, seed=702, strand_mode="single")
        mask = Mask((0, 1))
        table, blocks, _, fisher, t1_res = _fit_mask_baseline(
            corpus, mask, max_blocks=300, block_unit="sequence"
        )
        assert t1_res.df == 9
        rs = calibration.rao_scott_scale_t1(t1_res, table, blocks, fisher, order="auto")
        assert rs.rs_scale is not None and rs.df_eff is not None
        assert 0.80 <= rs.rs_scale <= 1.20
        assert 7.5 <= rs.df_eff <= 9.0 + 1e-12

    @pytest.mark.parametrize(("positions", "expected_df"), [((0, 1), 6), ((0, 1, 2), 12)])
    def test_palindromic_both_strand_scale_near_unity(
        self, positions: tuple[int, ...], expected_df: int
    ) -> None:
        # Palindromic both-strand r=2 (d_+(2)=6) and r=3 (d_+(3)=12):
        # M must be divided by 2 so rs_scale ~ 1.0 (NOT ~ 2.0!).
        corpus = synth.generate_iid(240, 1000, seed=703, strand_mode="both")
        mask = Mask(positions)
        table, blocks, _, fisher, t1_res = _fit_mask_baseline(
            corpus, mask, max_blocks=240, block_unit="sequence"
        )
        assert t1_res.df == expected_df
        rs = calibration.rao_scott_scale_t1(t1_res, table, blocks, fisher, order="auto")
        assert rs.rs_scale is not None and rs.df_eff is not None
        assert 0.80 <= rs.rs_scale <= 1.20
        assert 0.80 * expected_df <= rs.df_eff <= expected_df + 1e-12

    def test_duplicated_counts_scale_exactly_by_duplication_factor(self) -> None:
        # Multiplying every block's counts by k=3 scales empirical variance by k^2
        # relative to nominal k, so exact Rao-Scott scale multiplies by k=3!
        corpus = synth.generate_iid(120, 1000, seed=704, strand_mode="both")
        mask = Mask((0, 1))
        table, blocks, _, fisher, t1_res = _fit_mask_baseline(
            corpus, mask, max_blocks=120, block_unit="sequence"
        )
        rs1 = calibration.rao_scott_scale_t1(t1_res, table, blocks, fisher, order=1)

        k = 3
        table_k = counting.MaskCountTable(
            mask=table.mask,
            counts=table.counts * k,
            n_windows=table.n_windows * k,
            n_loci=table.n_loci * k,
            strand_mode=table.strand_mode,
        )
        blocks_k = BlockCountTables(
            mask=blocks.mask,
            block_counts=blocks.block_counts * k,
            block_windows=blocks.block_windows * k,
            block_unit=blocks.block_unit,
            n_loci=blocks.n_loci * k,
            strand_mode=blocks.strand_mode,
        )
        ipf_k = ipf.ipf(table_k.counts)
        fisher_k = stats.build_null_space_fisher(
            ipf_k.expected, is_palindromic_both_strand=True
        )
        t1_k = stats.test_mask_t1(table_k, ipf_k, fisher=fisher_k)
        rs_k = calibration.rao_scott_scale_t1(t1_k, table_k, blocks_k, fisher_k, order=1)
        assert rs1.rs_scale is not None and rs_k.rs_scale is not None
        assert rs_k.rs_scale == pytest.approx(k * rs1.rs_scale, rel=1e-10)
        assert rs_k.p_value == pytest.approx(rs1.p_value, rel=1e-10, abs=1e-12)


# ---------------------------------------------------------------------------
# 4. stratified_cmh_scan (GC mixture & chunking)
# ---------------------------------------------------------------------------
class TestStratifiedCmhScan:
    def test_restores_calibration_on_gc_mixture_existing_and_auto_bins(self) -> None:
        corpus = synth.generate_gc_mixture(
            400, 400, gc_probs=(0.25, 0.75), weights=(0.5, 0.5), seed=801, strand_mode="single"
        )
        mask = Mask((0, 1))

        # Unstratified E2 suffers severe Simpson's paradox false positives.
        raw_tbl = counting.count_mask(corpus, mask)
        raw_ipf = ipf.ipf(raw_tbl.counts)
        raw_fisher = stats.build_null_space_fisher(
            raw_ipf.expected, is_palindromic_both_strand=False
        )
        raw_scan = stats.score_words_t2b(raw_tbl, raw_ipf, raw_fisher)
        assert float(np.max(np.abs(raw_scan.z_score))) > 15.0

        # Using corpus.strata restores calibration.
        cmh_known = calibration.stratified_cmh_scan(
            corpus, mask, use_existing_strata=True, prior_mode="E2"
        )
        assert isinstance(cmh_known, WordScanTable)
        assert len(cmh_known) == 16
        assert float(np.max(np.abs(cmh_known.z_score))) < 4.0
        assert float(np.mean(cmh_known.z_score ** 2)) < 3.0

        # Auto GC binning (ignoring corpus.strata) also restores calibration,
        # including on imbalanced (0.3, 0.7) mixture weights.
        cmh_auto = calibration.stratified_cmh_scan(
            corpus, mask, n_strata=4, use_existing_strata=False, prior_mode="E2"
        )
        assert len(cmh_auto) == 16
        assert float(np.max(np.abs(cmh_auto.z_score))) < 4.0
        assert float(np.mean(cmh_auto.z_score ** 2)) < 3.0

        corpus_imb = synth.generate_gc_mixture(
            400, 400, gc_probs=(0.25, 0.75), weights=(0.3, 0.7), seed=809, strand_mode="single"
        )
        cmh_imb = calibration.stratified_cmh_scan(
            corpus_imb, mask, n_strata=4, use_existing_strata=False, prior_mode="E2"
        )
        assert float(np.max(np.abs(cmh_imb.z_score))) < 4.0
        assert float(np.mean(cmh_imb.z_score ** 2)) < 3.0

    def test_single_long_contig_chunking_restores_calibration(self) -> None:
        # Concatenate a 60 kb GC=0.25 region and a 60 kb GC=0.75 region into ONE contig.
        c_low = synth.generate_iid(1, 60_000, base_probs=(0.375, 0.125, 0.125, 0.375), seed=802, strand_mode="both")
        c_hi = synth.generate_iid(1, 60_000, base_probs=(0.125, 0.375, 0.375, 0.125), seed=803, strand_mode="both")
        concat = np.ascontiguousarray(np.concatenate([c_low.concat_bases, c_hi.concat_bases]), dtype=np.uint8)
        one_contig = Corpus(
            concat_bases=concat,
            offsets=np.array([0, len(concat)], dtype=np.int64),
            seq_ids=("chr1",),
            strand_mode="both",
        )
        mask = Mask((0, 1))
        raw_tbl = counting.count_mask(one_contig, mask)
        raw_ipf = ipf.ipf(raw_tbl.counts)
        raw_fisher = stats.build_null_space_fisher(raw_ipf.expected, is_palindromic_both_strand=True)
        raw_scan = stats.score_words_t2b(raw_tbl, raw_ipf, raw_fisher)
        assert float(np.max(np.abs(raw_scan.z_score))) > 20.0

        cmh_chunked = calibration.stratified_cmh_scan(
            one_contig, mask, n_strata=4, use_existing_strata=False
        )
        assert len(cmh_chunked) == 10  # palindromic r=2 canonical orbits
        assert float(np.max(np.abs(cmh_chunked.z_score))) < 4.0

    def test_cmh_e3_prior_mode_and_empty_stratum_handling(self) -> None:
        corpus, _, _ = synth.generate_markov(60, 1000, order=1, dirichlet_alpha=0.5, seed=804, strand_mode="single")
        mask = Mask((0, 2))
        cmh_e3 = calibration.stratified_cmh_scan(
            corpus, mask, n_strata=3, use_existing_strata=False, prior_mode="E3"
        )
        assert len(cmh_e3) == 16
        assert all(k == "CMH_E3" for k in cmh_e3.test_kind)
        assert float(np.max(np.abs(cmh_e3.z_score))) < 4.5

        # Threshold larger than corpus -> all strata skipped cleanly (non-identifiable -> NaN).
        cmh_skip = calibration.stratified_cmh_scan(
            corpus, mask, n_strata=2, min_stratum_windows=10_000_000
        )
        assert np.all(np.isnan(cmh_skip.z_score))
        assert np.all(np.isnan(cmh_skip.p_value))
        assert np.all(cmh_skip.test_kind == "non_identifiable")


# ---------------------------------------------------------------------------
# 5. e4_gap_stratified_scan
# ---------------------------------------------------------------------------
class TestE4GapStratifiedScan:
    def test_suppresses_markov2_gap_shadows_on_0_1_3(self) -> None:
        corpus, _, _ = synth.generate_markov(
            100, 2000, order=2, dirichlet_alpha=0.35, seed=901, strand_mode="single"
        )
        mask = Mask((0, 1, 3))

        # E2 uniform prior suffers strong Markov-2 gap shadows on {0, 1, 3}.
        raw_tbl = counting.count_mask(corpus, mask)
        raw_ipf = ipf.ipf(raw_tbl.counts)
        raw_fisher = stats.build_null_space_fisher(
            raw_ipf.expected, is_palindromic_both_strand=False
        )
        e2_scan = stats.score_words_t2b(raw_tbl, raw_ipf, raw_fisher)
        assert float(np.max(np.abs(e2_scan.z_score))) > 8.0

        # E4 stratifying on gap position 2 eliminates the Markov-2 gap shadow.
        e4_scan = calibration.e4_gap_stratified_scan(corpus, mask)
        assert len(e4_scan) == 64
        assert all(k == "E4_CMH" for k in e4_scan.test_kind)
        assert float(np.max(np.abs(e4_scan.z_score))) < 4.5
        assert float(np.mean(e4_scan.z_score ** 2)) < 2.2

    @pytest.mark.parametrize("strand_mode", ["single", "both"])
    def test_gaps_zero_matches_e2_exactly(self, strand_mode: str) -> None:
        corpus = synth.generate_iid(50, 1000, seed=902, strand_mode=strand_mode)  # type: ignore[arg-type]
        mask = Mask((0, 1, 2))
        e4_scan = calibration.e4_gap_stratified_scan(corpus, mask)

        tbl = counting.count_mask(corpus, mask)
        ipf_res = ipf.ipf(tbl.counts)
        fisher = stats.build_null_space_fisher(
            ipf_res.expected, is_palindromic_both_strand=(strand_mode == "both")
        )
        e2_scan = stats.score_words_t2b(tbl, ipf_res, fisher)

        np.testing.assert_allclose(e4_scan.z_score, e2_scan.z_score, rtol=1e-11, atol=1e-11)
        np.testing.assert_allclose(e4_scan.p_value, e2_scan.p_value, rtol=1e-11, atol=1e-11)

    def test_palindromic_both_strand_e4_calibration(self) -> None:
        # Monte Carlo check across 30 replicates on {0, 2} (odd gap=1, paired gap strata)
        # and {0, 3} (even gap=2, mixed self-conjugate & paired gap strata).
        for pos in ((0, 2), (0, 3)):
            z2_vals = []
            for s in range(30):
                c = synth.generate_iid(20, 500, seed=920 + s, strand_mode="both")
                sc = calibration.e4_gap_stratified_scan(c, Mask(pos))
                assert len(sc) == 10  # palindromic r=2 canonical orbits
                z2_vals.append(sc.z_score ** 2)
            mean_z2 = float(np.mean(z2_vals))
            assert 0.75 <= mean_z2 <= 1.25, f"Miscalibrated palindromic E4 on {pos}: {mean_z2}"

    def test_raises_value_error_above_e4_max_span(self) -> None:
        corpus = synth.generate_iid(4, 200, seed=903, strand_mode="single")
        with pytest.raises(ValueError, match="exceeds e4_max_span"):
            calibration.e4_gap_stratified_scan(corpus, Mask((0, 8)), e4_max_span=8)
        with pytest.raises(ValueError, match="exceeds e4_max_span"):
            calibration.e4_gap_stratified_scan(corpus, Mask((0, 3, 6)), e4_max_span=6)


# ---------------------------------------------------------------------------
# 6. minimum_effect_test
# ---------------------------------------------------------------------------
class TestMinimumEffectTest:
    def test_standard_values_and_threshold_clamping(self) -> None:
        delta = np.array([-0.8, -0.2, 0.0, 0.15, 0.5, 1.2], dtype=np.float64)
        se = np.array([0.1, 0.1, 0.1, 0.05, 0.1, 0.2], dtype=np.float64)
        z, p = calibration.minimum_effect_test(delta, se, delta0=0.25)

        expected_z = np.array([-5.5, 0.0, 0.0, 0.0, 2.5, 4.75], dtype=np.float64)
        np.testing.assert_allclose(z, expected_z, rtol=1e-14, atol=1e-14)
        expected_p = 2.0 * sp_stats.norm.sf(np.abs(expected_z))
        np.testing.assert_allclose(p, expected_p, rtol=1e-12, atol=1e-14)
        assert p[1] == 1.0 and p[2] == 1.0 and p[3] == 1.0

        # delta0 == 0 reduces to delta / se.
        z0, _ = calibration.minimum_effect_test(delta, se, delta0=0.0)
        np.testing.assert_allclose(z0, delta / se, rtol=1e-14, atol=1e-14)

    def test_boundary_inf_nan_and_zero_se_safety(self) -> None:
        delta = np.array([0.8, np.inf, -np.inf, np.inf, np.nan, 0.5, 0.5, 0.5], dtype=np.float64)
        se = np.array([0.2, np.inf, 0.1, 0.1, 0.1, 0.0, -0.1, np.inf], dtype=np.float64)
        bdry = np.array([True, True, True, False, False, False, False, False], dtype=bool)

        z, p = calibration.minimum_effect_test(delta, se, delta0=0.2, delta_is_boundary=bdry)
        assert not np.any(np.isnan(z))
        assert not np.any(np.isnan(p))
        assert np.all((p >= 0.0) & (p <= 1.0))

        # Entry 0: regularised boundary cell (finite delta & se) computes valid finite z=3.0.
        assert z[0] == pytest.approx(3.0, rel=1e-14)
        assert p[0] < 0.01
        # Entry 1 (inf/inf boundary) and Entry 2 (-inf boundary) -> conservative z=0, p=1.
        assert z[1] == 0.0 and p[1] == 1.0
        assert z[2] == 0.0 and p[2] == 1.0
        # Entry 3 (+inf non-boundary, finite se) -> +inf, p=0.
        assert math.isinf(z[3]) and z[3] > 0.0 and p[3] == 0.0
        # Entries 4..7 (NaN, se<=0, se=inf) -> conservative z=0, p=1.
        np.testing.assert_array_equal(z[4:], np.zeros(4))
        np.testing.assert_array_equal(p[4:], np.ones(4))

        with pytest.raises(ValueError, match="delta0"):
            calibration.minimum_effect_test(delta, se, delta0=-0.1)


# ---------------------------------------------------------------------------
# 7. parametric_bootstrap_max_t
# ---------------------------------------------------------------------------
class TestParametricBootstrapMaxT:
    def test_determinism_and_null_distribution_single_strand(self) -> None:
        m0 = np.full((4, 4, 4), 200.0, dtype=np.float64)
        acc1 = calibration.parametric_bootstrap_max_t(m0, n_boot=120, seed=1234)
        acc2 = calibration.parametric_bootstrap_max_t(m0, n_boot=120, seed=1234)
        acc3 = calibration.parametric_bootstrap_max_t(m0, n_boot=120, seed=5678)

        assert isinstance(acc1, MaxTAccumulator)
        assert acc1.n_perm == 120
        assert acc1.n_updates == 1
        np.testing.assert_array_equal(acc1.max_stats, acc2.max_stats)
        assert not np.array_equal(acc1.max_stats, acc3.max_stats)

        assert np.all(np.isfinite(acc1.max_stats))
        assert np.all(acc1.max_stats >= 0.0)
        med = float(np.median(acc1.max_stats))
        # Max of 64 correlated N(0, 1) z-scores has median roughly ~2.3..3.3.
        assert 1.8 <= med <= 3.8

        # Phipson-Smyth empirical p-values distinguish extreme vs null stats.
        p_vals = acc1.empirical_p(np.array([0.5, 8.0]))
        assert p_vals[0] > 0.5
        assert p_vals[1] == pytest.approx(1.0 / 121.0, rel=1e-12)

    def test_palindromic_both_strand_bootstrap_preserves_calibration(self) -> None:
        # On a palindromic both-strand (4, 4) table (10 canonical orbits, df=6),
        # symmetrised Poisson bootstrap yields calibrated max |z| distribution.
        m0 = np.full((4, 4), 400.0, dtype=np.float64)
        acc = calibration.parametric_bootstrap_max_t(
            m0, n_boot=150, is_palindromic_both_strand=True, seed=4321
        )
        assert acc.n_perm == 150
        assert np.all(np.isfinite(acc.max_stats))
        med = float(np.median(acc.max_stats))
        # Max of 10 correlated N(0,1) scores (df=6) has median roughly ~1.4..2.4.
        assert 1.1 <= med <= 2.7
