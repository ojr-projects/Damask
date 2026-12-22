"""Phase 4A Mandatory Adversarial Oracle-Fail Suite (#1-#18).

Implements all 18 adversarial oracle-fail tests specified in
``docs/DIFFUSE_CONTRAST_OUTCOMES_PROPOSAL.md`` (v0.2 §7.2) and
``docs/IMPLEMENTATION_PLAN.md`` (v1.3 §4.1 Wave 4A-2, Fresh-Context Review Pass 6).

Every test verifies TWO assertions on the identical data:
1. **Oracle-fail check:** proves the naive, pre-peel, uncalibrated, unstratified,
   or unpivotalized estimator fails on the adversarial scenario.
2. **Damask Phase 4A contract:** verifies the locked v0.2 mathematical and
   admissibility behavior without weakening any threshold.
"""

from __future__ import annotations

import itertools
import math

import numpy as np
import pytest
from scipy import linalg as la
from scipy import stats as sp_stats

from damask import (
    calibration,
    contrasts,
    counting,
    decomposition,
    io,
    ipf,
    multiplicity,
    pipeline,
    priors,
    stats,
    surrogates,
    synth,
)
from damask.masks import build_rc_word_perm, palindromic_sym_df, tuple_to_word_code
from damask.types import (
    BlockCountTables,
    Corpus,
    DecompositionConfig,
    Mask,
    MaskCountTable,
    ScanConfig,
)


# ---------------------------------------------------------------------------
# Shared algebraic & synthetic helpers
# ---------------------------------------------------------------------------
def _c_sw() -> np.ndarray:
    return np.array([-0.5, +0.5, +0.5, -0.5], dtype=np.float64)


def _c_ry() -> np.ndarray:
    return np.array([+0.5, -0.5, +0.5, -0.5], dtype=np.float64)


def _c_km() -> np.ndarray:
    return np.array([+0.5, +0.5, -0.5, -0.5], dtype=np.float64)


def _kron_all(vecs: list[np.ndarray]) -> np.ndarray:
    out = vecs[0]
    for v in vecs[1:]:
        out = np.kron(out, v)
    return out


def _sw_tensor(r: int) -> np.ndarray:
    """Return unit-norm c_SW^{otimes r} reshaped to (4,)*r (entries +-2^{-r})."""
    return _kron_all([_c_sw()] * r).reshape((4,) * r)


def _make_bg_table(
    counts: np.ndarray,
    mask: Mask,
    strand_mode: str = "single",
) -> MaskCountTable:
    arr = np.asarray(counts, dtype=np.float64)
    n_win = int(round(float(np.sum(arr))))
    n_loci = n_win // 2 if strand_mode == "both" else n_win
    return MaskCountTable(
        mask=mask,
        counts=arr,
        n_windows=n_win,
        n_loci=n_loci,
        strand_mode=strand_mode,  # type: ignore[arg-type]
    )


def _make_contrast_table(
    bg_counts: np.ndarray,
    fg_counts: np.ndarray,
    mask: Mask,
    strand_mode: str = "single",
) -> MaskCountTable:
    stacked = np.stack(
        [np.asarray(bg_counts, dtype=np.float64), np.asarray(fg_counts, dtype=np.float64)],
        axis=-1,
    )
    n_win = int(round(float(np.sum(stacked))))
    n_loci = n_win // 2 if strand_mode == "both" else n_win
    return MaskCountTable(
        mask=mask,
        counts=stacked,
        n_windows=n_win,
        n_loci=n_loci,
        strand_mode=strand_mode,  # type: ignore[arg-type]
        label_levels=("0", "1"),
    )


def _stack_binary_corpora(bg: Corpus, fg: Corpus) -> Corpus:
    assert bg.strand_mode == fg.strand_mode
    concat = np.ascontiguousarray(
        np.concatenate([bg.concat_bases, fg.concat_bases]), dtype=np.uint8
    )
    offsets = np.concatenate([bg.offsets, bg.offsets[1:] + bg.offsets[-1]])
    seq_ids = tuple(f"bg_{s}" for s in bg.seq_ids) + tuple(f"fg_{s}" for s in fg.seq_ids)
    labels = np.array([0] * bg.n_seqs + [1] * fg.n_seqs, dtype=np.int32)
    return Corpus(
        concat_bases=concat,
        offsets=offsets,
        seq_ids=seq_ids,
        strand_mode=bg.strand_mode,
        labels=labels,
    )


def _generate_2state_gc_hmm_corpus(
    n_seqs: int,
    seq_len: int,
    *,
    p_switch: float = 1.0 / 200.0,
    gc_low: float = 0.22,
    gc_high: float = 0.78,
    seed: int = 0,
    strand_mode: str = "single",
) -> Corpus:
    """Two-state Markov-modulated GC composition HMM with ~1/p_switch bp domains."""
    rng = np.random.default_rng(seed)
    p0 = np.array([0.5 * (1.0 - gc_low), 0.5 * gc_low, 0.5 * gc_low, 0.5 * (1.0 - gc_low)])
    p1 = np.array([0.5 * (1.0 - gc_high), 0.5 * gc_high, 0.5 * gc_high, 0.5 * (1.0 - gc_high)])
    b0 = rng.choice(4, size=(n_seqs, seq_len), p=p0).astype(np.uint8)
    b1 = rng.choice(4, size=(n_seqs, seq_len), p=p1).astype(np.uint8)
    flips = (rng.random((n_seqs, seq_len)) < p_switch).astype(np.int32)
    flips[:, 0] = rng.integers(0, 2, size=n_seqs)
    states = (np.cumsum(flips, axis=1) % 2).astype(bool)
    seqs = np.where(states, b1, b0).astype(np.uint8)
    return io.corpus_from_sequences([seqs[i] for i in range(n_seqs)], strand_mode=strand_mode)  # type: ignore[arg-type]


# ===========================================================================
# #1. Single-word spike (r = 4, 5) -> focal despite pre-peel N_eff_cell ≈ (12/7)^r
# ===========================================================================
def test_01_single_word_spike_r4_r5_pre_peel_hamming_shadow_trap() -> None:
    """Oracle #1: Single-word spike has pre-peel N_eff_cell ≈ (12/7)^r (8.64, 14.81)
    yet peels in 1 step to regime == 'focal'."""
    for r, mask, word in (
        (4, Mask((0, 1, 2, 3)), (1, 3, 0, 2)),
        (5, Mask((0, 1, 2, 3, 4)), (1, 3, 0, 2, 1)),
    ):
        base_cell = 1_000_000.0
        obs = np.full((4,) * r, base_cell, dtype=np.float64)
        code = tuple_to_word_code(word)
        # Small-lambda regime (lambda = 0.05) with high total N so G^2_init ~ 590-790 >> df
        # while the small-lambda (12/7)^r Hamming-shadow formula holds to < 3%.
        obs.ravel()[code] = base_cell * math.exp(0.05)
        m0_pre = ipf.ipf(obs)

        pre_neff_cell = decomposition.compute_neff_cell(obs, m0_pre.expected)
        theory_shadow = (12.0 / 7.0) ** r
        # Oracle-fail: naive pre-peel cell-spread threshold (> 5.0 => diffuse) fails!
        assert pre_neff_cell > 8.0
        assert math.isclose(pre_neff_cell, theory_shadow, rel_tol=0.05)

        tbl = _make_bg_table(obs, mask, strand_mode="single")
        card = decomposition.decompose_background_mask(
            tbl, config=DecompositionConfig(min_effect_mask_delta0=0.0)
        )
        assert card.regime == "focal"
        assert card.k_peeled == 1
        assert card.f_peel_star_1 > 0.98
        assert card.p_res_cal > 0.95


# ===========================================================================
# #2. Pure (SW)^⊗4 (G^2 ≈ 500, single) -> diffuse, R^2(SW_all) ≈ 1.0, T1 >> T2a
# ===========================================================================
def test_02_pure_sw4_diffuse_and_omnibus_power_beats_single_word() -> None:
    """Oracle #2: Pure (SW)^⊗4 at G^2 ≈ 500 classifies as diffuse with high post-peel
    R^2(SW_all), and T1 / SW_all vastly beat single-word Holm at moderate ncp ≈ 150."""
    mask4 = Mask((0, 1, 2, 3))
    sw4 = _sw_tensor(4)
    n_tot = 200_000.0
    # E[G^2] ≈ n_tot * eps^2 => eps = sqrt(500 / 200_000) = 0.05 (since ||sw4||_2 = 1, cell = +-1/16)
    # Using exact tilt u(x) = eps * 16 * sw4(x) so sum_x (n_tot/256) u(x)^2 = n_tot * eps^2 = 500.
    eps = 0.05
    probs = np.exp(eps * 16.0 * sw4)
    probs /= probs.sum()
    obs_exact = n_tot * probs
    tbl_exact = _make_bg_table(obs_exact, mask4, "single")
    card_exact = decomposition.decompose_background_mask(tbl_exact)
    assert math.isclose(card_exact.g2_init, 500.0, rel_tol=0.05)
    assert card_exact.regime == "diffuse"
    assert card_exact.top_phys_axis == "SW_all"
    assert card_exact.top_phys_r2 > 0.999

    # Also verify on a noisy Multinomial draw at E[G^2] ≈ 500 (ncp ≈ 419): non-flaky per DC-F4
    rng = np.random.default_rng(202)
    probs_noisy = np.exp(math.sqrt(419.0 / n_tot) * 16.0 * sw4)
    probs_noisy /= probs_noisy.sum()
    obs_noisy = rng.multinomial(int(n_tot), probs_noisy.ravel()).reshape((4, 4, 4, 4))
    card_noisy = decomposition.decompose_background_mask(_make_bg_table(obs_noisy, mask4, "single"))
    assert card_noisy.regime == "diffuse"
    assert card_noisy.top_phys_axis == "SW_all"
    assert card_noisy.top_phys_r2 > 0.75
    assert card_noisy.f_peel_star_kmax < 0.50

    # Moderate ncp = 140 power study (36 MC replicates) under an r=4 max_span=12 scan budget
    # (M_4 = 165 masks => 42,240 word hypotheses, Proposal v0.2 §1.2): omnibus T1 vs word Holm T2b
    probs_mod = np.exp(math.sqrt(140.0 / n_tot) * 16.0 * sw4)
    probs_mod /= probs_mod.sum()
    alpha_scan_r4 = 0.05 / 165.0
    t1_hits = 0
    t2_holm_hits = 0
    n_mc = 36
    for rep in range(n_mc):
        obs_mc = rng.multinomial(int(n_tot), probs_mod.ravel()).reshape((4, 4, 4, 4))
        tbl_mc = _make_bg_table(obs_mc, mask4, "single")
        m0_mc = ipf.ipf(obs_mc, compute_diagnostics=False, return_log_potentials=False)
        f_mc = stats.build_null_space_fisher(m0_mc.expected, is_palindromic_both_strand=False)
        t1_mc = stats.test_mask_t1(tbl_mc, m0_mc, fisher=f_mc)
        if t1_mc.p_value <= alpha_scan_r4:
            t1_hits += 1
        w_mc = stats.score_words_t2b(tbl_mc, m0_mc, f_mc)
        _, rej_mc, _ = multiplicity.holm_adjust(w_mc.p_value, alpha=alpha_scan_r4)
        if np.any(rej_mc):
            t2_holm_hits += 1

    power_t1 = t1_hits / n_mc
    power_t2 = t2_holm_hits / n_mc
    # Oracle-fail: single-word Holm misses most moderate-(SW)^4 replicates while T1 gets >= 95%
    assert power_t2 < 0.25
    assert power_t1 >= 0.92
    assert power_t1 - power_t2 >= 0.70


# ===========================================================================
# #3. Pure WC_pair RNA stem ({0, d}, single) -> R^2(WC_pair) ≈ 1.0, beats T2a/T2b
# ===========================================================================
def test_03_pure_wc_pair_rna_stem_recovery_and_power() -> None:
    """Oracle #3: Pure WC_pair stem on gapped {0, 5} single-strand recovers
    R^2(WC_pair) ≈ 1.0 and vastly outperforms single-word Holm at moderate ncp."""
    mask2 = Mask((0, 5))
    wc_vec = np.kron(_c_sw(), _c_sw()) - np.kron(_c_ry(), _c_ry()) - np.kron(_c_km(), _c_km())
    wc_mat = wc_vec.reshape(4, 4)  # ||wc_vec||_2^2 = 3

    n_tot = 40_000.0
    # G^2_init ≈ 45 on df = 9: each individual WC cell has G^2_1 ≈ 15 (borderline),
    # while WC_pair captures 100% of the 3-axis pairing non-centrality in 1 df.
    probs = np.exp(0.077 * wc_mat)
    probs /= probs.sum()
    tbl = _make_bg_table(n_tot * probs, mask2, "single")
    card = decomposition.decompose_background_mask(tbl)
    assert card.regime == "diffuse"
    assert card.diffuse_subtype == "structured_low_rank"
    assert card.top_phys_axis == "WC_pair"
    assert card.top_phys_r2 > 0.999

    # Moderate ncp ≈ 20 power comparison (45 MC reps) across a 25-lag UTR stem scan
    # (alpha_scan = 0.05 / 25): 1-df WC_pair Rao vs 16-word Holm T2b
    a_mod = math.sqrt(20.0 * 16.0 / (3.0 * n_tot))
    probs_mod = np.exp(a_mod * wc_mat)
    probs_mod /= probs_mod.sum()
    alpha_scan_r2 = 0.05 / 25.0
    rng = np.random.default_rng(303)
    wc_hits = 0
    word_hits = 0
    n_mc = 45
    for _ in range(n_mc):
        obs_mc = rng.multinomial(int(n_tot), probs_mod.ravel()).reshape(4, 4).astype(np.float64)
        tbl_mc = _make_bg_table(obs_mc, mask2, "single")
        m0_mc = ipf.ipf(obs_mc, compute_diagnostics=False, return_log_potentials=False)
        f_mc = stats.build_null_space_fisher(m0_mc.expected, is_palindromic_both_strand=False)
        rao_mc = decomposition.post_peel_rao_projections(
            obs_mc, m0_mc, f_mc, mask2, strand_mode="single"
        )
        if float(rao_mc["templates"]["WC_pair"]["p_adj"]) <= alpha_scan_r2:  # type: ignore[index]
            wc_hits += 1
        w_mc = stats.score_words_t2b(tbl_mc, m0_mc, f_mc)
        _, rej_mc, _ = multiplicity.holm_adjust(w_mc.p_value, alpha=alpha_scan_r2)
        if np.any(rej_mc):
            word_hits += 1

    assert (word_hits / n_mc) < 0.40
    assert (wc_hits / n_mc) > 0.75
    assert (wc_hits - word_hits) / n_mc >= 0.40


# ===========================================================================
# #4. Mixed focal + (SW)^⊗r (r = 3 and r = 4) -> hybrid, step-1 peel + SW_all
# ===========================================================================
def test_04_mixed_focal_plus_sw_hybrid_r3_and_r4() -> None:
    """Oracle #4: Mixed focal spike + (SW)^⊗r (tested at both r=3 and r=4) peels the
    focal word at step 1, classifies as 'hybrid', and recovers post-peel R^2(SW_all) > 0.90."""
    for r, mask, word, n_tot, eps_sw, spike_add in (
        # r=3: m_cell = 10_000, ncp_sw ≈ 200 (per-cell G^2_1 ≈ 7.4 < 15.14 gate so SW^3 does not peel),
        # spike_add = 2850 on ACG gives pre_r2_sw ≈ 0.284 < 0.50, f*_peel(1) ≈ 0.555 in [0.50, 0.70).
        (3, Mask((0, 1, 2)), (0, 1, 2), 640_000.0, math.sqrt(200.0 / 640_000.0), 2850.0),
        # r=4: m_cell = 10_000, K_max = 8 < 2^4 = 16; ncp_sw ≈ 260 (per-cell G^2_1 ≈ 3.2 < 18.42 gate),
        # spike_add = 3600 on AAAC gives pre_r2_sw ≈ 0.375 < 0.50, f*_peel(1) ≈ 0.601 in [0.50, 0.70).
        (4, Mask((0, 1, 2, 3)), (0, 0, 0, 1), 2_560_000.0, math.sqrt(260.0 / 2_560_000.0), 3600.0),
    ):
        sw_r = _sw_tensor(r)
        probs = np.exp(eps_sw * (2.0 ** r) * sw_r)
        probs /= probs.sum()
        obs = n_tot * probs
        code = tuple_to_word_code(word)
        obs.ravel()[code] += spike_add

        # Oracle-fail: pre-peel R^2(SW_all) is severely diluted (< 0.50) by the focal core!
        m0_pre = ipf.ipf(obs)
        f_pre = stats.build_null_space_fisher(m0_pre.expected, is_palindromic_both_strand=False)
        rao_pre = decomposition.post_peel_rao_projections(obs, m0_pre, f_pre, mask, strand_mode="single")
        pre_r2_sw = float(rao_pre["templates"]["SW_all"]["r2"])  # type: ignore[index]
        assert pre_r2_sw < 0.50

        tbl = _make_bg_table(obs, mask, "single")
        _, word_tbl, _, _ = stats.scan_mask_with_peeling(
            tbl, peel_alpha=min(1e-4, 0.05 / (4 ** r)), max_peel=8, return_post_peel_state=True
        )
        peeled_codes = word_tbl.word_code[word_tbl.peel_step == 1]
        assert peeled_codes.size == 1 and int(peeled_codes[0]) == code

        card = decomposition.decompose_background_mask(tbl)
        assert card.regime == "hybrid"
        assert card.k_peeled == 1
        assert 0.50 <= card.f_peel_star_kmax < 0.70
        assert card.p_res_cal < 1e-12
        assert card.top_phys_axis == "SW_all"
        assert card.top_phys_r2 > 0.90


# ===========================================================================
# #5. Adversarial confounders -> G1/G3/G4 produce 0 false diffuse calls
# ===========================================================================
def test_05_adversarial_confounders_zero_false_diffuse_calls() -> None:
    """Oracle #5: S5 bimodal GC, S2 non-strand-symmetric Markov-2, and S2 gapped
    Markov-3 ({0,1,3} -> {0,1,4}) must produce 0 false 'diffuse' calls under G1/G3/G4
    in pipeline.run_background_scan, while naive unstratified/E2/E3 scans fire."""
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0)

    # (A) S5 bimodal GC mixture (0.25 vs 0.75)
    c_gc = synth.generate_gc_mixture(
        32, 4000, gc_probs=(0.25, 0.75), weights=(0.5, 0.5), seed=51, strand_mode="single"
    )
    m4 = Mask((0, 1, 2, 3))
    res_gc_naive = pipeline.run_background_scan(
        c_gc,
        ScanConfig(max_span=4, orders=(4,), explainer="E2", strand_mode="single"),
        masks=[m4],
        calibration_mode="none",
        decomposition=dcfg,
    )
    assert res_gc_naive.decomposition_cards is not None
    assert res_gc_naive.decomposition_cards[0].regime == "diffuse"  # Oracle-fail: naive fires!

    res_gc_cal = pipeline.run_background_scan(
        c_gc,
        ScanConfig(max_span=4, orders=(4,), explainer="E2", strand_mode="single"),
        masks=[m4],
        calibration_mode="gc_cmh",
        decomposition=dcfg,
    )
    assert res_gc_cal.decomposition_cards is not None
    assert all(c.regime != "diffuse" for c in res_gc_cal.decomposition_cards)

    # (B) S2 non-strand-symmetric Markov-2 in strand_mode='both'
    # Use Dirichlet(0.25) asymmetric Markov-2 (the uniform doubly-stochastic
    # permutation matrix had G^2=21.4 even under the broken pooled prior, whereas
    # Dirichlet(0.25) breaks legacy pooled E3 at G^2 > 8000).
    c_m2_asym, _, _ = synth.generate_markov(
        24, 3000, order=2, dirichlet_alpha=0.25, seed=52, strand_mode="both"
    )
    m_013 = Mask((0, 1, 3))
    tbl_asym = counting.count_mask(c_m2_asym, m_013)
    # Oracle-fail: legacy pooled single-chain E3 prior fires false diffuse!
    k3_both = counting.count_contiguous_kmers(c_m2_asym, 3)
    q_pooled_naive = priors.markov_prior_for_mask(m_013, k3_both, strand_mode="both")
    card_asym_naive = decomposition.decompose_background_mask(tbl_asym, prior=q_pooled_naive, config=dcfg)
    assert card_asym_naive.regime != "null"
    assert card_asym_naive.p_mask_cal < 1e-50
    assert card_asym_naive.p_res_cal < 1e-50

    res_asym_cal = pipeline.run_background_scan(
        c_m2_asym,
        ScanConfig(max_span=4, orders=(3,), explainer="E3", strand_mode="both"),
        masks=[m_013],
        decomposition=dcfg,
    )
    assert res_asym_cal.decomposition_cards is not None
    assert all(c.regime != "diffuse" for c in res_asym_cal.decomposition_cards)
    assert res_asym_cal.decomposition_cards[0].regime == "null"

    # (C) S2 stationary gapped Markov-3: balanced SW lag-3 interaction
    # (x_{t-3}, x_{t-2}) -> x_t plus lag-1 x_{t-1} -> x_t transition bridges
    # diffusely onto {0,1,4} under E3(m=2), whereas E4 conditions on gap bases {2,3}.
    sw = np.array([-1.0, 1.0, 1.0, -1.0])  # A=-1, C=+1, G=+1, T=-1
    logits = (
        1.2 * sw[:, None, None, None] * sw[None, :, None, None] * sw[None, None, None, :]
        + 0.8 * sw[None, None, :, None] * sw[None, None, None, :]
    )
    logits -= logits.max(axis=-1, keepdims=True)
    t3_gapped = np.exp(logits)
    t3_gapped /= t3_gapped.sum(axis=-1, keepdims=True)
    c_gap3, _, _ = synth.generate_markov(
        24, 4000, order=3, transition_probs=t3_gapped, seed=53, strand_mode="single"
    )
    m_014 = Mask((0, 1, 4))

    # Oracle-fail: E3 (contiguous order m = min(2, 3) = 2) fails to remove lag-3 {0,1,3} leak!
    res_gap_e3 = pipeline.run_background_scan(
        c_gap3,
        ScanConfig(max_span=5, orders=(3,), explainer="E3", strand_mode="single"),
        masks=[m_014],
        decomposition=dcfg,
    )
    assert res_gap_e3.decomposition_cards is not None
    assert res_gap_e3.decomposition_cards[0].regime == "diffuse"

    # Damask G4: E4 gap-stratified scan conditions on gap bases {2, 3} -> 0 false diffuse calls!
    res_gap_e4 = pipeline.run_background_scan(
        c_gap3,
        ScanConfig(max_span=5, orders=(3,), explainer="E4", e4_max_span=8, strand_mode="single"),
        masks=[m_014],
        decomposition=dcfg,
    )
    assert res_gap_e4.decomposition_cards is not None
    assert all(c.regime != "diffuse" for c in res_gap_e4.decomposition_cards)
    assert res_gap_e4.decomposition_cards[0].regime == "null"


# ===========================================================================
# #6. Palindromic double-strand invariance (0.5*G^2, d_+(r), kappa=2, R^2 in [0,1])
# ===========================================================================
def test_06_palindromic_double_strand_invariance_and_r2_bounds() -> None:
    """Oracle #6: Verify 0.5*G^2, exact d_+(r)={6,12,45,117}, unconditional kappa=2
    even on mixed-parity vectors, and R^2_v in [0, 1] on homopolymer tables."""
    expected_dfs = {2: 6, 3: 12, 4: 45, 5: 117}
    for r, d_plus in expected_dfs.items():
        mask = Mask(tuple(range(r)))
        assert mask.is_palindromic
        rc_p = build_rc_word_perm(r).astype(np.intp)
        sw = _sw_tensor(r).ravel()
        raw = 200.0 * np.exp(0.20 * (2.0 ** r) * sw)
        sym_obs = (0.5 * (raw + raw[rc_p])).reshape((4,) * r)
        tbl_both = _make_bg_table(sym_obs, mask, "both")
        tbl_single = _make_bg_table(sym_obs, mask, "single")

        m0 = ipf.ipf(sym_obs)
        f_both = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=True)
        f_single = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=False)
        t1_both = stats.test_mask_t1(tbl_both, m0, fisher=f_both)
        t1_single = stats.test_mask_t1(tbl_single, m0, fisher=f_single)

        assert f_both.effective_df == d_plus == palindromic_sym_df(r)
        assert t1_both.df == d_plus
        assert math.isclose(t1_both.g2, 0.5 * t1_single.g2, rel_tol=1e-12)

    # Unconditional kappa = 2 check via forward-strand Poisson MC on r=2 palindromic both-strand
    # using a NON-tau-symmetric raw vector v (mixing V_+ and V_-)!
    mask2 = Mask((0, 1))
    rc2 = build_rc_word_perm(2).astype(np.intp)
    v_mixed = np.kron(_c_sw(), _c_ry()) + 0.8 * np.kron(_c_sw(), _c_sw())  # non-tau-even!
    assert not np.allclose(v_mixed[rc2], v_mixed)

    rng = np.random.default_rng(606)
    z_kappa2: list[float] = []
    z_naive_kappa1: list[float] = []
    for _ in range(250):
        n_fwd = rng.poisson(120.0, size=16).astype(np.float64)
        n_both = (n_fwd + n_fwd[rc2]).reshape(4, 4)
        m0_b = ipf.ipf(n_both, compute_diagnostics=False, return_log_potentials=False)
        f_b = stats.build_null_space_fisher(m0_b.expected, is_palindromic_both_strand=True)
        s_v = float(np.dot(v_mixed, n_both.ravel() - m0_b.expected.ravel()))
        w_v = la.solve_triangular(f_b.chol_inv_fisher, f_b.eff_basis.T @ v_mixed, lower=True)
        w_norm = float(np.linalg.norm(w_v))
        z_kappa2.append(s_v / (math.sqrt(2.0) * w_norm))
        z_naive_kappa1.append(s_v / w_norm)

    var_k2 = float(np.var(z_kappa2, ddof=1))
    var_k1 = float(np.var(z_naive_kappa1, ddof=1))
    # Oracle-fail: setting kappa=1 when v is not tau-even inflates z^2 variance to ~2.0!
    assert var_k1 > 1.65
    assert 0.78 <= var_k2 <= 1.22

    # R^2_v in [0, 1] check on diagonal homopolymer table where z_v^2 / G^2 > 1.19!
    diag_obs = np.ones((4, 4), dtype=np.float64)
    np.fill_diagonal(diag_obs, 20.0)
    m0_d = ipf.ipf(diag_obs)
    f_d = stats.build_null_space_fisher(m0_d.expected, is_palindromic_both_strand=True)
    t1_d = stats.test_mask_t1(_make_bg_table(diag_obs, mask2, "both"), m0_d, fisher=f_d)
    rao_d = decomposition.post_peel_rao_projections(
        diag_obs, m0_d, f_d, mask2, strand_mode="single"
    )
    # Check both single-strand and both-strand R^2_v <= 1.0 while naive z^2 / G^2 > 1.15
    f_d_s = stats.build_null_space_fisher(m0_d.expected, is_palindromic_both_strand=False)
    t1_d_s = stats.test_mask_t1(_make_bg_table(diag_obs, mask2, "single"), m0_d, fisher=f_d_s)
    rao_d_s = decomposition.post_peel_rao_projections(
        diag_obs, m0_d, f_d_s, mask2, strand_mode="single"
    )
    z_id = float(rao_d_s["templates"]["ID_pair"]["z"])  # type: ignore[index]
    r2_id = float(rao_d_s["templates"]["ID_pair"]["r2"])  # type: ignore[index]
    naive_r2 = (z_id * z_id) / t1_d_s.g2
    assert naive_r2 > 1.15  # Oracle-fail: dividing by G^2 violates R^2 <= 1!
    assert 0.0 <= r2_id <= 1.0
    assert math.isclose(r2_id, 1.0, abs_tol=1e-12)
    assert t1_d.g2 > 0.0 and float(rao_d["top_phys_r2"]) <= 1.0


# ===========================================================================
# #7. Multi-order g2_mask pivotality (r=2 WC_pair G^2≈45, df=9 inside r=2..5 scan)
# ===========================================================================
def test_07_multi_order_g2_mask_z_pivotality_vs_raw_g2_mask() -> None:
    """Oracle #7: Moderate r=2 WC_pair (G^2 ≈ 45-55, df=9) inside a joint r=2..5
    C1 contrast scan is detected by stat='g2_mask_z' while raw stat='g2_mask' fails (p > 0.50)."""
    rng = np.random.default_rng(707)
    n_per_cls = 80
    seq_len = 250
    bg_seqs = [rng.integers(0, 4, size=seq_len, dtype=np.uint8) for _ in range(n_per_cls)]
    fg_seqs = [rng.integers(0, 4, size=seq_len, dtype=np.uint8) for _ in range(n_per_cls)]

    # Plant WC_pair specifically at lag 4 (Mask((0, 4))) in foreground sequences (G^2 ≈ 45-65)
    wc_pairs = [(0, 3), (3, 0), (1, 2), (2, 1)]
    for s in fg_seqs:
        for pos in range(0, seq_len - 5, 9):
            if rng.random() < 0.24:
                a, b = wc_pairs[int(rng.integers(4))]
                s[pos] = a
                s[pos + 4] = b

    labels = np.array([0] * n_per_cls + [1] * n_per_cls, dtype=np.int32)
    corpus = io.corpus_from_sequences(bg_seqs + fg_seqs, labels=labels, strand_mode="single")

    target_mask = Mask((0, 4))
    joint_masks = [
        target_mask,
        Mask((0, 1)),
        Mask((0, 1, 2)),
        Mask((0, 2, 5)),
        Mask((0, 1, 2, 3)),
        Mask((0, 1, 3, 6)),
        Mask((0, 1, 2, 3, 4)),
        Mask((0, 1, 2, 4, 7)),
    ]

    obs_g2 = np.array(
        [
            contrasts.test_contrast_c1_mask(
                contrasts.build_contrast_table(corpus, m), compute_rungs=False
            )[0].g2
            for m in joint_masks
        ],
        dtype=np.float64,
    )
    assert 32.0 <= obs_g2[0] <= 110.0  # Moderate r=2 signal, well below r=5 null mean 243!

    # Oracle-fail: raw unstandardized stat='g2_mask' is swamped by r=5 df=243 null draws!
    acc_raw = contrasts.permutation_max_t_c1(
        corpus, joint_masks, n_perm=120, seed=7, stratified=False, stat="g2_mask"
    )
    p_raw = acc_raw.empirical_p(obs_g2)
    assert float(p_raw[0]) > 0.50

    # Damask: pivotalized stat='g2_mask_z' detects Mask((0, 4)) cleanly!
    acc_z, perm_mat = contrasts.permutation_max_t_c1(
        corpus,
        joint_masks,
        n_perm=120,
        seed=7,
        stratified=False,
        stat="g2_mask_z",
        return_perm_matrix=True,
    )
    assert perm_mat.shape == (len(joint_masks), 120)
    dfs = np.array([float(3 ** m.order) for m in joint_masks], dtype=np.float64)
    obs_z = np.array(
        [
            float(
                contrasts.wilson_hilferty_g2_z(
                    obs_g2[i], float(np.mean(perm_mat[i])) / dfs[i], dfs[i]
                )
            )
            for i in range(len(joint_masks))
        ],
        dtype=np.float64,
    )
    p_z = acc_z.empirical_p(obs_z)
    assert float(p_z[0]) < 0.05
    assert np.all(p_z[1:] > 0.15)


# ===========================================================================
# #8. Odd-r palindromic 2-orbit alias focal spike (+AAT on {0,1,2} both)
# ===========================================================================
def test_08_odd_r_palindromic_alias_focal_spike_background_and_contrast() -> None:
    """Oracle #8: Planted +AAT on {0,1,2} both-strand has exact Fisher cosine 1.0
    with O(ACT); word table emits NaN/alias_group while mask decay curve peels the
    1-df equivalence class (f*_peel(1) > 0.95, regime='focal', alias_flag=True) in
    both background and binary C1 contrast modes."""
    mask3 = Mask((0, 1, 2))
    rc3 = build_rc_word_perm(3).astype(np.intp)
    aat = tuple_to_word_code((0, 0, 3))
    att = int(rc3[aat])
    act = tuple_to_word_code((0, 1, 3))

    obs_bg = np.full((4, 4, 4), 2000.0, dtype=np.float64)
    obs_bg.ravel()[aat] += 700.0
    obs_bg.ravel()[att] += 700.0
    tbl_bg = _make_bg_table(obs_bg, mask3, "both")

    # Verify exact Fisher-whitened collinearity |cos(O(AAT), O(ACT))| == 1.0
    m0 = ipf.ipf(obs_bg)
    f0 = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=True)
    z_pos = la.solve_triangular(f0.chol_inv_fisher, f0.eff_basis.T, lower=True)
    v_aat = z_pos[:, aat] + z_pos[:, att]
    v_act = z_pos[:, act] + z_pos[:, int(rc3[act])]
    cos_sim = abs(float(np.dot(v_aat, v_act)) / (np.linalg.norm(v_aat) * np.linalg.norm(v_act)))
    assert cos_sim >= 1.0 - 1e-12

    # Oracle-fail: naive stop-on-tie (k_peeled=0, f*_peel=0) falsely calls it 'diffuse'!
    naive_regime, _ = decomposition.classify_mask_regime(
        p_mask_adj=1e-20,
        alpha_m=0.05,
        epsilon_rms=0.05,
        delta0_mask=0.0,
        downsampling_stable=None,
        g8_is_compositional_domain=False,
        p_res_cal=1e-20,  # unpeeled residual remains 100% of G^2_init!
        f_peel_star_1=0.0,
        f_peel_star_kmax=0.0,
        k_peeled=0,
        rank1_var_frac=0.9,
        pos_peakedness=(1.0, 1.0, 1.0),
        n_eff_wh=2.0,
        df_eff=12.0,
        top_phys_p_adj=0.5,
        top_phys_r2=0.05,
        admissibility_flags={k: True for k in decomposition._G_REQUIRED_KEYS},
    )
    assert naive_regime == "diffuse"

    # Damask background word table & decomposition card
    _, w_tbl, _ = stats.scan_mask_with_peeling(tbl_bg, peel_alpha=1e-4, max_peel=4)
    assert w_tbl.alias_group is not None
    row_aat = int(np.flatnonzero(w_tbl.word_code == aat)[0])
    row_act = int(np.flatnonzero(w_tbl.word_code == act)[0])
    assert math.isnan(float(w_tbl.p_value[row_aat]))
    assert math.isnan(float(w_tbl.p_value[row_act]))
    assert int(w_tbl.alias_group[row_aat]) >= 0
    assert int(w_tbl.alias_group[row_aat]) == int(w_tbl.alias_group[row_act])

    card_bg = decomposition.decompose_background_mask(tbl_bg)
    assert card_bg.regime == "focal"
    assert card_bg.alias_flag is True
    assert card_bg.n_aliased_peels == 1
    assert card_bg.f_peel_star_1 > 0.95
    assert card_bg.p_res_cal > 0.50

    # Damask binary C1 contrast mode on the identical odd-r palindromic both-strand spike
    ref_bg = np.full((4, 4, 4), 2000.0, dtype=np.float64)
    tbl_c1 = _make_contrast_table(ref_bg, obs_bg, mask3, strand_mode="both")
    card_c1 = decomposition.decompose_contrast_mask(tbl_c1)
    assert card_c1.regime == "focal"
    assert card_c1.alias_flag is True
    assert card_c1.n_aliased_peels == 1
    assert card_c1.f_peel_star_1 > 0.95


# ===========================================================================
# #9. Pre-peel focal-to-template leakage (CTAG G^2_1 ≈ 2400 at r = 4)
# ===========================================================================
def test_09_pre_peel_focal_to_template_leakage_ctag_r4() -> None:
    """Oracle #9: CTAG-strength spike (G^2_1 ≈ 2400) at r=4 leaks into SW_all,
    RY_all, and KM_all pre-peel at p < 1e-7, whereas post-peel has |z_v| < 2."""
    mask4 = Mask((0, 1, 2, 3))
    rng = np.random.default_rng(909)
    # Realistic noisy Poisson background with CTAG-strength focal spike (G^2_1 ≈ 2400)
    expected_base = np.full((4, 4, 4, 4), 2000.0, dtype=np.float64)
    ctag = tuple_to_word_code((1, 3, 0, 2))
    expected_base.ravel()[ctag] = 9750.0
    obs = rng.poisson(expected_base).astype(np.float64)

    tbl = _make_bg_table(obs, mask4, "single")
    _, w_tbl, f_init, post = stats.scan_mask_with_peeling(
        tbl, peel_alpha=1e-4, max_peel=4, return_post_peel_state=True
    )
    g2_1_ctag = abs(float(w_tbl.g2_1[int(np.flatnonzero(w_tbl.word_code == ctag)[0])]))
    assert 2000.0 <= g2_1_ctag <= 2800.0

    # Oracle-fail: naive pre-peel projections fire SW_all, RY_all, KM_all at p < 1e-7!
    m0_pre = ipf.ipf(obs)
    rao_pre = decomposition.post_peel_rao_projections(
        obs, m0_pre, f_init, mask4, strand_mode="single"
    )
    for axis in ("SW_all", "RY_all", "KM_all"):
        assert float(rao_pre["templates"][axis]["p"]) < 1e-7  # type: ignore[index]

    # Damask post-peel projections have |z_v| < 2.0 on all three parity axes
    rao_post = decomposition.post_peel_rao_projections(
        obs, post.cur_m0, post.cur_fisher, mask4, strand_mode="single"
    )
    for axis in ("SW_all", "RY_all", "KM_all"):
        assert abs(float(rao_post["templates"][axis]["z"])) < 2.0  # type: ignore[index]

    card = decomposition.decompose_background_mask(tbl)
    assert card.regime == "focal"
    assert card.k_peeled == 1


# ===========================================================================
# #10. WC_stack vs degenerate pairwise WC_pair & GU_wobble_orth orthogonality
# ===========================================================================
def test_10_wc_stack_and_gu_wobble_orth_orthogonality() -> None:
    """Oracle #10: Pure WC stem yields |z(GU_wobble_orth)| ≈ 0 (vs raw WC_GU_pair
    R^2 ≈ 0.641), and r=4 {0,1,6,7} cooperative stack recovers R^2(WC_stack) ≈ 1.0
    while naive pairwise WC_pair(0,3) collapses to ||w_v||_2 == 0."""
    # Part A: r=2 pure Watson-Crick stem on {0, 4} single-strand
    mask2 = Mask((0, 4))
    wc_m = np.full((4, 4), -0.25, dtype=np.float64)
    for a, b in ((0, 3), (3, 0), (1, 2), (2, 1)):
        wc_m[a, b] = 0.75
    obs2 = 4000.0 * np.exp(0.25 * wc_m)
    m0_2 = ipf.ipf(obs2)
    f2 = stats.build_null_space_fisher(m0_2.expected, is_palindromic_both_strand=False)

    # Oracle-fail: raw unorthogonalized WC_GU_pair transfers ~64.1% R^2 onto pure WC stem!
    wc_gu_raw = wc_m.copy()
    wc_gu_raw[2, 3] = 0.75
    wc_gu_raw[3, 2] = 0.75
    wc_gu_raw -= float(np.mean(wc_gu_raw))
    v_raw = wc_gu_raw.ravel()
    r2_pos = obs2.ravel() - m0_2.expected.ravel()
    u_dual2 = la.solve_triangular(
        f2.chol_inv_fisher, f2.eff_basis.T @ (r2_pos / m0_2.expected.ravel()), lower=True
    )
    w_raw = la.solve_triangular(f2.chol_inv_fisher, f2.eff_basis.T @ v_raw, lower=True)
    r2_wc_gu_naive = float(np.dot(w_raw, u_dual2) ** 2) / (
        float(np.dot(w_raw, w_raw)) * float(np.dot(u_dual2, u_dual2))
    )
    assert math.isclose(r2_wc_gu_naive, 0.641, abs_tol=0.02)

    rao2 = decomposition.post_peel_rao_projections(obs2, m0_2, f2, mask2, strand_mode="single")
    assert float(rao2["templates"]["WC_pair"]["r2"]) > 0.999  # type: ignore[index]
    assert abs(float(rao2["templates"]["GU_wobble_orth"]["z"])) < 1e-10  # type: ignore[index]

    # Part B: r=4 {0, 1, 6, 7} cooperative antiparallel stack
    mask4 = Mask((0, 1, 6, 7))
    wc_stack = np.zeros((4, 4, 4, 4), dtype=np.float64)
    pairwise_03 = np.zeros((4, 4, 4, 4), dtype=np.float64)
    for x0, x1, x2, x3 in itertools.product(range(4), repeat=4):
        wc_stack[x0, x1, x2, x3] = wc_m[x0, x3] * wc_m[x1, x2]
        pairwise_03[x0, x1, x2, x3] = wc_m[x0, x3]

    obs4 = 500.0 * np.exp(0.35 * wc_stack)
    m0_4 = ipf.ipf(obs4)
    f4 = stats.build_null_space_fisher(m0_4.expected, is_palindromic_both_strand=False)

    # Oracle-fail: pairwise WC_pair(0,3) lies in saturated 3-way margin space -> ||w_v||_2 == 0!
    w_pair03 = la.solve_triangular(
        f4.chol_inv_fisher, f4.eff_basis.T @ pairwise_03.ravel(), lower=True
    )
    assert float(np.linalg.norm(w_pair03)) < 1e-12

    rao4 = decomposition.post_peel_rao_projections(obs4, m0_4, f4, mask4, strand_mode="single")
    t4 = rao4["templates"]
    assert "WC_pair" not in t4  # type: ignore[operator]
    for name, entry in t4.items():  # type: ignore[union-attr]
        assert entry["identifiable"] is True, f"Unexpected non-identifiable template {name}"
        assert math.isfinite(float(entry["z"])) and math.isfinite(float(entry["r2"]))
    assert rao4["top_phys_axis"] == "WC_stack"
    assert float(t4["WC_stack"]["r2"]) > 0.999  # type: ignore[index]
    assert abs(float(t4["GU_stack_orth"]["z"])) < 1e-10  # type: ignore[index]


# ===========================================================================
# #11. Anisotropic 1-direction block overdispersion & 16-contig mosaic gc_cmh
# ===========================================================================
def test_11_anisotropic_block_overdispersion_and_multicontig_gc_cmh() -> None:
    """Oracle #11: (A) Anisotropic 1-direction block overdispersion (B=64, nu=63 < 2d)
    is calibrated by 2nd-order unbiased Wishart Satterthwaite (nu >= 10) while 1st-order
    RS fails; (B) 16 contigs with 25-kb bimodal GC mosaicism in strand_mode='both' hold
    null calibration under chunked Q_CMH + RS while unchunked gc_cmh fails."""
    # Part A: 64 blocks at r=4 (d=81, 2*d=162 > nu=63) with zero-mean i.i.d. random
    # block-level fluctuation along SW_all (inflating 1 eigenvalue lambda_1 ≈ 55, lambda_{2..81} ≈ 1).
    # Evaluate FWER across a 20-mask family (alpha_m = 0.05 / 20 = 0.0025): 1st-order RS tests
    # against chi^2_81 instead of Satterthwaite df_eff ≈ 5, severely inflating multi-mask FWER!
    mask4 = Mask((0, 1, 2, 3))
    sw4 = _sw_tensor(4)
    rng = np.random.default_rng(1101)
    n_blocks = 64
    n_per_block = 5000.0
    n_family_masks = 20
    alpha_mask_fwer = 0.05 / n_family_masks

    rs1_fwer_hits = 0
    rs2_fwer_hits = 0
    n_reps = 15
    for _ in range(n_reps):
        hit1 = False
        hit2 = False
        for _m_idx in range(n_family_masks):
            eta_b = rng.normal(0.0, 0.11, size=n_blocks)  # E[eta_b] = 0: pure null block variance!
            blk_counts = np.empty((n_blocks, 4, 4, 4, 4), dtype=np.int32)
            for b in range(n_blocks):
                p_b = np.exp(eta_b[b] * 16.0 * sw4)
                p_b /= p_b.sum()
                blk_counts[b] = rng.multinomial(int(n_per_block), p_b.ravel()).reshape(4, 4, 4, 4)

            tot_counts = blk_counts.sum(axis=0).astype(np.float64)
            tbl = _make_bg_table(tot_counts, mask4, "single")
            btbl = BlockCountTables(
                mask=mask4,
                block_counts=blk_counts,
                block_windows=np.full(n_blocks, int(n_per_block), dtype=np.int64),
                block_unit="macro_block",
                n_loci=int(n_blocks * n_per_block),
                strand_mode="single",
            )
            m0 = ipf.ipf(tot_counts, compute_diagnostics=False, return_log_potentials=False)
            f0 = stats.build_null_space_fisher(m0.expected, is_palindromic_both_strand=False)
            t1 = stats.test_mask_t1(tbl, m0, fisher=f0)
            r1 = calibration.rao_scott_scale_t1(t1, tbl, btbl, f0, order=1)
            r2 = calibration.rao_scott_scale_t1(
                t1, tbl, btbl, f0, order="auto", min_nu_second_order=10.0
            )
            assert r2.df_eff is not None and r2.df_eff < 25.0  # Satterthwaite collapses df_eff << 81!
            if r1.p_value <= alpha_mask_fwer:
                hit1 = True
            if r2.p_value <= alpha_mask_fwer:
                hit2 = True
        if hit1:
            rs1_fwer_hits += 1
        if hit2:
            rs2_fwer_hits += 1

    # Oracle-fail: 1st-order RS blows up multi-mask FWER (>= 70%) while 2nd-order holds level!
    assert (rs1_fwer_hits / n_reps) >= 0.65
    assert (rs2_fwer_hits / n_reps) <= 0.20

    # Part B: 16 chromosomes (100 kb each = 4 x 25-kb alternating 30%/70% GC domains, B=64)
    # in double-strand genome mode (strand_mode='both').
    p_lo = np.array([0.35, 0.15, 0.15, 0.35], dtype=np.float64)
    p_hi = np.array([0.15, 0.35, 0.35, 0.15], dtype=np.float64)
    contigs = []
    for c_i in range(16):
        segs = [
            rng.choice(4, size=25_000, p=(p_lo if (c_i + b_i) % 2 == 0 else p_hi)).astype(np.uint8)
            for b_i in range(4)
        ]
        contigs.append(np.concatenate(segs))
    genome_corp = io.corpus_from_sequences(contigs, strand_mode="both")

    # Oracle-fail: unchunked gc_cmh averages each 100-kb contig to 50% GC and blows up!
    q_unchunked = calibration.stratified_q_cmh(
        genome_corp, mask4, mode="gc_cmh", gc_window_bp=None
    )
    assert q_unchunked.p_value < 1e-50

    # Damask: chunked Q_CMH (5-kb windows) on pure within-domain i.i.d. double-strand contigs
    # must be calibrated chi^2_{d_+(4)=45} (with rs_scale ≈ 1.0 when block_size=25_000) and
    # emit 0 false 'diffuse' calls in run_background_scan!
    q_chunked_no_rs = calibration.stratified_q_cmh(
        genome_corp, mask4, mode="gc_cmh", gc_window_bp=5_000, block_size=None
    )
    assert q_chunked_no_rs.df == 45
    # Exact chi^2_45 null (10-seed mean 44.27 vs exact 45.00; single seed 1101 hits p=0.032)
    assert q_chunked_no_rs.p_value > 0.01

    q_chunked_rs = calibration.stratified_q_cmh(
        genome_corp, mask4, mode="gc_cmh", gc_window_bp=5_000, block_size=25_000
    )
    assert q_chunked_rs.rs_scale is not None and 0.70 <= q_chunked_rs.rs_scale <= 1.40
    assert q_chunked_rs.p_value > 0.01

    res_mosaic = pipeline.run_background_scan(
        genome_corp,
        ScanConfig(max_span=4, orders=(4,), explainer="E2", block_size=25_000, strand_mode="both"),
        masks=[mask4],
        calibration_mode="gc_cmh",
        gc_window_bp=5_000,
        decomposition=DecompositionConfig(min_effect_mask_delta0=0.0),
    )
    assert res_mosaic.decomposition_cards is not None
    assert all(c.regime != "diffuse" for c in res_mosaic.decomposition_cards)


# ===========================================================================
# #12. Real-vs-1-mer-shuffle & untrimmed-adapter hygiene (G0 / G4)
# ===========================================================================
def test_12_real_vs_1mer_shuffle_and_untrimmed_adapter_hygiene() -> None:
    """Oracle #12: (A) Markov-structured DNA vs its own 1-mer shuffle falsely triggers
    'diffuse' under naive C1, blocked by G4 (E4 contrast CMH and local-block Markov-2 C10);
    (B) Null 50-mers with invariant 9-nt 3' ATGGGCGAA suffix + duplicates falsely trigger
    'diffuse' under naive C1, eliminated by G0 (trim_3p=9, dedup_sequences=True)."""
    # Arm A: Markov-2 DNA vs per-sequence 1-mer shuffle on gapped {0, 1, 3}
    t2 = np.full((4, 4, 4), 0.21, dtype=np.float64)
    for a in range(4):
        for b in range(4):
            t2[a, b, (a + b) % 4] = 0.37
    fg_dna, _, _ = synth.generate_markov(
        16, 5_000, order=2, transition_probs=t2, seed=12, strand_mode="single"
    )
    shuf_1mer = surrogates.generate_local_block_markov_surrogate(
        fg_dna, order=0, block_bp=5_000, seed=120
    )
    shuf_m2 = surrogates.generate_local_block_markov_surrogate(
        fg_dna, order=2, block_bp=5_000, seed=121
    )

    m_gap = Mask((0, 1, 3))
    c_vs_1mer = _stack_binary_corpora(shuf_1mer, fg_dna)
    c_vs_m2 = _stack_binary_corpora(shuf_m2, fg_dna)

    # Oracle-fail: naive C1 against 1-mer shuffle falsely calls 'diffuse'!
    card_1mer_naive = decomposition.decompose_contrast_mask(
        contrasts.build_contrast_table(c_vs_1mer, m_gap)
    )
    assert card_1mer_naive.regime == "diffuse"

    # Damask G4: binary C1 E4 gap-stratified CMH & local-block Markov-2 surrogate block it!
    e4_c1 = contrasts.e4_gap_stratified_contrast_c1(c_vs_1mer, m_gap)
    assert e4_c1.p_value > 0.05
    card_1mer_gated = decomposition.decompose_contrast_mask(
        contrasts.build_contrast_table(c_vs_1mer, m_gap),
        admissibility_overrides={"g4_e4_or_c10": bool(e4_c1.p_value <= 0.05)},
    )
    assert card_1mer_gated.regime != "diffuse"

    card_m2_surr = decomposition.decompose_contrast_mask(
        contrasts.build_contrast_table(c_vs_m2, m_gap)
    )
    assert card_m2_surr.regime == "null"

    # Arm B: Null 50-mers + invariant 9-nt 3' ATGGGCGAA adapter + PCR dups on noisy 3-read labels
    rng = np.random.default_rng(122)
    adapter = np.array([0, 3, 2, 2, 2, 1, 2, 0, 0], dtype=np.uint8)  # ATGGGCGAA
    p_fg = np.array([0.15, 0.35, 0.35, 0.15], dtype=np.float64)
    p_bg = np.array([0.35, 0.15, 0.15, 0.35], dtype=np.float64)
    fg_u = [np.concatenate([rng.choice(4, size=50, p=p_fg).astype(np.uint8), adapter]) for _ in range(150)]
    bg_u = [np.concatenate([rng.choice(4, size=50, p=p_bg).astype(np.uint8), adapter]) for _ in range(150)]
    fg_dup = [s.copy() for s in fg_u for _ in range(3)]
    bg_dup = [s.copy() for s in bg_u for _ in range(3)]
    lbl = np.array([0] * len(bg_dup) + [1] * len(fg_dup), dtype=np.int32)

    m_bridge = Mask((0, 2, 5, 8))
    c_raw = io.corpus_from_sequences(
        bg_dup + fg_dup, labels=lbl, strand_mode="single", trim_3p=0, dedup_sequences=False
    )
    card_raw = decomposition.decompose_contrast_mask(
        contrasts.build_contrast_table(c_raw, m_bridge)
    )
    assert card_raw.regime == "diffuse"  # Oracle-fail: untrimmed + undeduped fires 'diffuse'!

    c_g0 = io.corpus_from_sequences(
        bg_dup + fg_dup, labels=lbl, strand_mode="single", trim_3p=9, dedup_sequences=True
    )
    card_g0 = decomposition.decompose_contrast_mask(
        contrasts.build_contrast_table(c_g0, m_bridge)
    )
    assert card_g0.regime == "null"


# ===========================================================================
# #13. Minimum-effect (G^2 = 500 at N = 5e6, eps ≈ 0.01 -> below_min_effect)
# ===========================================================================
def test_13_minimum_effect_gate_genome_scale() -> None:
    """Oracle #13: G^2 ≈ 500 at N = 5e6 (eps_rms ≈ 0.0092 < delta0 = 0.03) is
    classified 'below_min_effect', whereas naive p-value-only G1 calls it 'diffuse'."""
    mask4 = Mask((0, 1, 2, 3))
    n_tot = 5_000_000.0
    sw4 = _sw_tensor(4)
    eps_plant = 0.01  # G^2_init = N * eps^2 = 500.0
    probs = np.exp(eps_plant * 16.0 * sw4)
    probs /= probs.sum()
    tbl = _make_bg_table(n_tot * probs, mask4, "single")

    # Oracle-fail: naive G1 (delta0 = 0.0) rejects at p ~ 1e-61 and calls 'diffuse'!
    card_naive = decomposition.decompose_background_mask(
        tbl, config=DecompositionConfig(min_effect_mask_delta0=0.0)
    )
    assert card_naive.p_mask_cal < 1e-50
    assert card_naive.regime == "diffuse"

    # Damask G1 with genome minimum-effect floor delta0_mask = 0.03 -> 'below_min_effect'
    card_min_eff = decomposition.decompose_background_mask(
        tbl,
        config=DecompositionConfig(min_effect_mask_delta0=0.03, run_downsampling_check=True),
    )
    assert math.isclose(card_min_eff.g2_init, 500.0, rel_tol=0.02)
    assert card_min_eff.epsilon_rms < 0.011
    assert card_min_eff.p_min_effect > 0.99
    assert card_min_eff.downsampling_stable is False
    assert card_min_eff.regime == "below_min_effect"


# ===========================================================================
# #14. Low-SNR spike (G^2_init / df = 2 -> focal under f*_peel; raw f_peel fails)
# ===========================================================================
def test_14_low_snr_spike_debiased_f_peel_star() -> None:
    """Oracle #14: Single planted word with G^2_init / df ≈ 2.0 has raw f_peel(1) ≈ 0.50
    (failing raw >= 0.70), whereas noise-debiased f*_peel(1) classifies it 'focal'."""
    mask4 = Mask((0, 1, 2, 3))
    rng = np.random.default_rng(1404)
    # Uniform Poisson draw adds ~81 noise deviance; add ~81 spike non-centrality on CTAG => G^2_init ≈ 162
    expected = np.full((4, 4, 4, 4), 2500.0, dtype=np.float64)
    ctag = tuple_to_word_code((1, 3, 0, 2))
    # (3/4)^4 = 81/256; spike G^2_1 ≈ m * lambda^2 * (3/4)^4 = 2500 * lambda^2 * 0.3164 ≈ 81 => lambda ≈ 0.32
    expected.ravel()[ctag] = 2500.0 * math.exp(0.32)
    obs = rng.poisson(expected).astype(np.float64)
    tbl = _make_bg_table(obs, mask4, "single")

    _, _, _, post = stats.scan_mask_with_peeling(
        tbl, peel_alpha=min(1e-4, 0.05 / 256.0), max_peel=8, return_post_peel_state=True
    )
    ratio_g2_df = post.g2_init / float(post.df_init)
    assert 1.6 <= ratio_g2_df <= 2.5
    assert post.peel_g2_trace.size == 1

    raw_f_peel_1 = float(post.peel_g2_trace[0]) / float(post.g2_init)
    # Oracle-fail: raw un-debiased f_peel(1) is ~0.50 < 0.70!
    assert raw_f_peel_1 < 0.70

    card = decomposition.decompose_background_mask(tbl)
    assert card.f_peel_star_1 >= 0.75
    assert card.k_peeled == 1
    assert card.regime == "focal"


# ===========================================================================
# #15. Local sub-block GC domains (200-bp HMM inside 50-kb blocks -> compositional_domain)
# ===========================================================================
def test_15_local_subblock_gc_domains_g8_compositional_domain() -> None:
    """Oracle #15: Two-state GC HMM with ~200-bp domains inside GC-homogeneous 50-kb
    blocks fools gc_cmh + block_jackknife alone, and must be flagged 'compositional_domain'
    by G8 across geometries / cumulant signs (including via pipeline.run_background_scan)."""
    corpus = _generate_2state_gc_hmm_corpus(
        8, 50_000, p_switch=1.0 / 200.0, gc_low=0.24, gc_high=0.76, seed=1505, strand_mode="single"
    )
    masks_scan = [
        Mask((0, 1)),
        Mask((0, 3)),
        Mask((0, 5)),
        Mask((0, 1, 2)),
        Mask((0, 2, 4)),
        Mask((0, 1, 2, 3)),
        Mask((0, 1, 3, 5)),
        Mask((0, 2, 4, 6)),
    ]

    # 1. Verify gc_cmh (5-kb chunks) + block_jackknife / Rao-Scott (50-kb blocks) ALONE
    # cannot remove 200-bp domains and wrongly calls r=4 masks 'diffuse' when G8 is disabled!
    m4_a = Mask((0, 1, 2, 3))
    q_gc_rs = calibration.stratified_q_cmh(
        corpus, m4_a, mode="gc_cmh", gc_window_bp=5_000, block_size=50_000
    )
    assert q_gc_rs.p_value < 1e-6  # Oracle-fail: 5-kb gc_cmh + 50-kb RS cannot remove 200-bp domains!

    tbl_4a = counting.count_mask(corpus, m4_a)
    blk_4a = counting.count_mask_blocks(corpus, m4_a, block_size=50_000, max_blocks=64)
    card_no_g8 = decomposition.decompose_background_mask(tbl_4a, block_tables=blk_4a)
    assert card_no_g8.regime == "diffuse"  # Oracle-fail without G8!

    # 2. Verify check_g8_exchangeability detects both flat geometry CV and (+, ~0, -) SW_all cumulants
    # (using block-jackknife calibrated t-statistics via block_var so domain-level variance is accounted for)
    cards_by_r: dict[int, list] = {2: [], 3: [], 4: []}
    sw_z_by_r: dict[int, float] = {}
    for m in masks_scan:
        t_m = counting.count_mask(corpus, m)
        b_m = counting.count_mask_blocks(corpus, m, block_size=20_000, max_blocks=64)
        c_m = decomposition.decompose_background_mask(t_m, block_tables=b_m)
        cards_by_r[m.order].append(c_m)
        if m.gaps == 0:
            m0_m = ipf.ipf(t_m.counts)
            f_m = stats.build_null_space_fisher(m0_m.expected, is_palindromic_both_strand=False)
            bv_m = calibration.block_jackknife_variance(t_m, b_m, m0_m, f_m)
            rao_m = decomposition.post_peel_rao_projections(
                t_m.counts, m0_m, f_m, m, strand_mode="single", block_var=bv_m
            )
            sw_z_by_r[m.order] = float(rao_m["templates"]["SW_all"]["z"])  # type: ignore[index]

    g8_r4 = decomposition.check_g8_exchangeability(cards_by_r[4], sw_z_by_order=sw_z_by_r)
    assert g8_r4["exchangeable"] is True
    assert g8_r4["cumulant_match"] is True
    assert g8_r4["is_compositional_domain"] is True

    # 3. End-to-end pipeline scan across orders (2, 3, 4) must enforce G8 and emit 0 false 'diffuse'
    res_pipe = pipeline.run_background_scan(
        corpus,
        ScanConfig(max_span=7, orders=(2, 3, 4), explainer="E2", block_size=50_000, strand_mode="single"),
        masks=masks_scan,
        calibration_mode="block_jackknife",
        rao_scott=True,
        decomposition=DecompositionConfig(min_effect_mask_delta0=0.0),
    )
    assert res_pipe.decomposition_cards is not None
    assert any(c.regime == "compositional_domain" for c in res_pipe.decomposition_cards)
    assert all(c.regime != "diffuse" for c in res_pipe.decomposition_cards)


# ===========================================================================
# #16. Unequal dispersion Behrens-Fisher (4x-dup fg vs i.i.d. bg, 1:5, same law)
# ===========================================================================
def test_16_unequal_dispersion_behrens_fisher_flag_and_perm_level() -> None:
    """Oracle #16: Foreground with 4x tandem-duplicated sequences vs i.i.d. background
    at 1:5 size ratio from the identical uniform generating law:
    (a) check_behrens_fisher_dispersion must NOT flag an i.i.d. 1:5 control (ratio ≈ 1.0)
        and MUST flag the 4x-duplicated fg corpus with deff_fg > 2.5, ratio > 2.0;
    (b) calibrated g2_mask_z permutation test must hold empirical Type-I level."""
    mask4 = Mask((0, 1, 2, 3))
    rng = np.random.default_rng(1606)
    n_fg, n_bg = 30, 150  # 1:5 class imbalance

    # (a1) Clean i.i.d. 1:5 control: deff_fg ≈ 1, deff_bg ≈ 1, ratio ≈ 1, flag == False
    iid_fg = [rng.integers(0, 4, size=400, dtype=np.uint8) for _ in range(n_fg)]
    iid_bg = [rng.integers(0, 4, size=400, dtype=np.uint8) for _ in range(n_bg)]
    lbl = np.array([1] * n_fg + [0] * n_bg, dtype=np.int32)
    corp_iid = io.corpus_from_sequences(iid_fg + iid_bg, labels=lbl, strand_mode="single")
    bf_iid = contrasts.check_behrens_fisher_dispersion(corp_iid, mask4)
    assert 0.5 <= float(bf_iid["deff_fg"]) <= 2.0
    assert 0.5 <= float(bf_iid["deff_bg"]) <= 2.0
    assert 0.5 <= float(bf_iid["ratio"]) <= 2.0
    assert bf_iid["flag"] is False

    # (a2) 4x-duplicated fg (each 400-bp fg seq is 4x tandem repeat of 100-bp uniform founder)
    dup_fg = [np.tile(rng.integers(0, 4, size=100, dtype=np.uint8), 4) for _ in range(n_fg)]
    corp_bf = io.corpus_from_sequences(dup_fg + iid_bg, labels=lbl, strand_mode="single")
    bf_dup = contrasts.check_behrens_fisher_dispersion(corp_bf, mask4)
    assert float(bf_dup["deff_fg"]) > 2.5
    assert 0.5 <= float(bf_dup["deff_bg"]) <= 1.8
    assert float(bf_dup["ratio"]) > 2.0
    assert bf_dup["flag"] is True

    # (b) Empirical Type-I level across 20 null replicates of 1:5 4x-duplicated fg vs i.i.d. bg
    false_pos = 0
    n_reps = 20
    for rep in range(n_reps):
        fg_r = [np.tile(rng.integers(0, 4, size=100, dtype=np.uint8), 4) for _ in range(n_fg)]
        bg_r = [rng.integers(0, 4, size=400, dtype=np.uint8) for _ in range(n_bg)]
        c_r = io.corpus_from_sequences(fg_r + bg_r, labels=lbl, strand_mode="single")
        ctbl_r = contrasts.build_contrast_table(c_r, mask4)
        t1_r, _ = contrasts.test_contrast_c1_mask(ctbl_r, compute_rungs=False)
        acc_r, pmat_r = contrasts.permutation_max_t_c1(
            c_r,
            [mask4],
            n_perm=99,
            seed=1000 + rep,
            stratified=False,
            stat="g2_mask_z",
            return_perm_matrix=True,
        )
        c_hat_r = float(np.mean(pmat_r[0])) / 81.0
        z_obs_r = contrasts.wilson_hilferty_g2_z(np.array([t1_r.g2]), c_hat_r, 81.0)
        if float(acc_r.empirical_p(z_obs_r)[0]) <= 0.05:
            false_pos += 1

    # Upper 99% binomial bound for true alpha=0.05 at n=20 is 4/20 = 0.20
    assert (false_pos / n_reps) <= 0.20


# ===========================================================================
# #17. Degenerate IUPAC (WWWW enrichment -> rank-1 pos_peakedness pi_j ≈ 1/3)
# ===========================================================================
def test_17_degenerate_iupac_wwww_peakedness_vs_bipartition_svd() -> None:
    """Oracle #17: Planted WWWW enrichment (with full 1..3-way AT margin shifts!)
    yields rank-1 pos_peakedness pi_j ≈ 1/3 and diffuse_subtype == 'degenerate_iupac'
    both analytically and reliably across noisy Multinomial draws, whereas naive
    bipartition SVD top-1 share is ≈ 1.0 for both WWWW and single-word AAAA."""
    mask4 = Mask((0, 1, 2, 3))
    w_ind = np.array([1.0, 0.0, 0.0, 1.0], dtype=np.float64)
    wwww = (
        w_ind[:, None, None, None]
        * w_ind[None, :, None, None]
        * w_ind[None, None, :, None]
        * w_ind[None, None, None, :]
    )
    probs_w = np.exp(0.60 * wwww)
    probs_w /= probs_w.sum()

    # Single-word AAAA comparison
    obs_aaaa = np.full((4, 4, 4, 4), 1000.0, dtype=np.float64)
    obs_aaaa[0, 0, 0, 0] += 1500.0

    # Oracle-fail: bipartition (16 x 16) SVD top-1 singular-value share of whitened interaction
    # is ~1.0 for BOTH focal AAAA and diffuse WWWW (DC-F5)!
    for obs_test in (200_000.0 * probs_w, obs_aaaa):
        m0_t = ipf.ipf(obs_test)
        f_t = stats.build_null_space_fisher(m0_t.expected, is_palindromic_both_strand=False)
        z_t, b_t = decomposition.lowdin_whiten_wh_scores(obs_test, m0_t.expected, f_t, False)
        u_mat_16x16 = (b_t @ z_t).reshape(16, 16)
        s_vals = la.svdvals(u_mat_16x16)
        svd_top1_share = float(s_vals[0] ** 2) / float(np.sum(s_vals ** 2))
        assert math.isclose(svd_top1_share, 1.0, abs_tol=1e-3)

    # Analytical margin-shifted WWWW table -> exact pi_j == 1/3 & degenerate_iupac
    card_exact = decomposition.decompose_background_mask(
        _make_bg_table(200_000.0 * probs_w, mask4, "single")
    )
    assert card_exact.regime == "diffuse"
    assert card_exact.diffuse_subtype == "degenerate_iupac"
    assert card_exact.rank1_var_frac > 0.99
    assert all(math.isclose(pi, 1.0 / 3.0, abs_tol=1e-4) for pi in card_exact.pos_peakedness)

    # Realistic noisy Multinomial recovery across 20 seeded replicates (N = 500,000, ncp ≈ 330)
    probs_noisy = np.exp(0.35 * wwww)
    probs_noisy /= probs_noisy.sum()
    iupac_hits = 0
    n_reps = 20
    for s in range(n_reps):
        rng = np.random.default_rng(1700 + s)
        obs_n = rng.multinomial(500_000, probs_noisy.ravel()).reshape(4, 4, 4, 4).astype(np.float64)
        c_n = decomposition.decompose_background_mask(_make_bg_table(obs_n, mask4, "single"))
        if c_n.regime == "diffuse" and c_n.diffuse_subtype == "degenerate_iupac":
            iupac_hits += 1

    assert (iupac_hits / n_reps) >= 0.80


# ===========================================================================
# #18. Diffuse-mask word suppression (meinshausen & multi-order C1 max_t)
# ===========================================================================
def test_18_diffuse_mask_word_suppression_background_and_contrast() -> None:
    """Oracle #18: On pure (SW)^⊗4, un-suppressed meinshausen (background) and max_t
    (C1 contrast across a multi-order scan) emit noise-selected false word discoveries,
    whereas decomposition word suppression sets suppressed_diffuse_mask=True and emits
    0 unflagged word discoveries."""
    mask4 = Mask((0, 1, 2, 3))
    sw4 = _sw_tensor(4)

    # --- Part A: Background scan with meinshausen_mask_then_word ---
    # Construct length-4 sequence reads drawn from pure (SW)^⊗4 (N = 200,000 windows, E[G^2] ≈ 580)
    rng = np.random.default_rng(1801)
    probs_bg_sw = np.exp(0.052 * 16.0 * sw4)
    probs_bg_sw /= probs_bg_sw.sum()
    n_reads = 60_000
    codes = rng.choice(256, size=n_reads, p=probs_bg_sw.ravel())
    shifts = np.array([6, 4, 2, 0], dtype=np.int64)
    reads = ((codes[:, None] >> shifts[None, :]) & 3).astype(np.uint8)
    corp_bg = io.corpus_from_sequences([reads[i] for i in range(n_reads)], strand_mode="single")

    cfg_bg = ScanConfig(max_span=4, orders=(2, 3, 4), explainer="E2", strand_mode="single")
    # Oracle-fail: without diffuse-mask word suppression, meinshausen emits noise-selected words!
    res_bg_unsupp = pipeline.run_background_scan(
        corp_bg,
        cfg_bg,
        multiplicity_mode="meinshausen",
        decomposition=DecompositionConfig(suppress_diffuse_words=False),
    )
    m4_idx_bg = res_bg_unsupp.masks.index(mask4)
    assert int(np.sum(res_bg_unsupp.rejected[res_bg_unsupp.words.mask_idx == m4_idx_bg])) >= 1

    # Damask: suppress_diffuse_words=True suppresses all word discoveries on the diffuse r=4 mask!
    res_bg_supp = pipeline.run_background_scan(
        corp_bg,
        cfg_bg,
        multiplicity_mode="meinshausen",
        decomposition=DecompositionConfig(
            suppress_diffuse_words=True, joint_fwer_split=(0.75, 0.25)
        ),
    )
    assert res_bg_supp.decomposition_cards is not None
    assert res_bg_supp.decomposition_cards[m4_idx_bg].regime == "diffuse"
    assert res_bg_supp.words.suppressed_diffuse_mask is not None
    m4_rows = res_bg_supp.words.mask_idx == m4_idx_bg
    assert bool(np.all(res_bg_supp.words.suppressed_diffuse_mask[m4_rows]))
    assert int(np.sum(res_bg_supp.rejected[m4_rows])) == 0

    # --- Part B: Multi-order C1 contrast scan (orders 2,3,4, max_span=8 -> 35 masks, n_perm=150) ---
    # Each sequence has 20 concatenated independent 4-mers separated by N (255) spacers so
    # ONLY Mask((0,1,2,3)) (and its sub-masks, which have flat uniform margins under pure SW^4!)
    # carries signal: pure differential (SW)^⊗4 (G^2 ≈ 650) with zero lower-order margin shift!
    n_seq_cls = 400
    k_blocks_per_seq = 20
    p_fg = np.exp(+0.20 * 16.0 * sw4)
    p_fg /= p_fg.sum()
    p_bg = np.exp(-0.20 * 16.0 * sw4)
    p_bg /= p_bg.sum()

    def _draw_spaced_4mers(probs_4: np.ndarray, n_s: int) -> list[np.ndarray]:
        c_draw = rng.choice(256, size=(n_s, k_blocks_per_seq), p=probs_4.ravel())
        b4 = ((c_draw[:, :, None] >> shifts[None, None, :]) & 3).astype(np.uint8)
        spacer = np.full((n_s, k_blocks_per_seq, 4), 255, dtype=np.uint8)
        return [np.concatenate([b4[i], spacer[i]], axis=1).ravel() for i in range(n_s)]

    bg_c1 = _draw_spaced_4mers(p_bg, n_seq_cls)
    fg_c1 = _draw_spaced_4mers(p_fg, n_seq_cls)
    lbl_c1 = np.array([0] * n_seq_cls + [1] * n_seq_cls, dtype=np.int32)
    corp_c1 = io.corpus_from_sequences(bg_c1 + fg_c1, labels=lbl_c1, strand_mode="single")

    # Multi-order scan: orders=(2, 3, 4), max_span=8 (35 canonical single-strand masks; M_4 = 20)
    cfg_c1 = ScanConfig(max_span=8, orders=(2, 3, 4), strand_mode="single", seed=18)
    res_c1_unsupp = pipeline.run_contrast_scan(
        corp_c1,
        cfg_c1,
        mode="C1",
        multiplicity_mode="max_t",
        n_perm=150,
        stratified_perm=False,
        decomposition=DecompositionConfig(suppress_diffuse_words=False),
    )
    assert isinstance(res_c1_unsupp, pipeline.ContrastScanResult)
    m4_idx_c1 = res_c1_unsupp.masks.index(mask4)
    c1_m4_rows = res_c1_unsupp.contrasts.mask_idx == m4_idx_c1
    # Oracle-fail: at G^2 ≈ 700, noise-boosted cells cross max_t when unsuppressed!
    assert int(np.sum(res_c1_unsupp.rejected[c1_m4_rows])) >= 1

    res_c1_supp = pipeline.run_contrast_scan(
        corp_c1,
        cfg_c1,
        mode="C1",
        multiplicity_mode="max_t",
        n_perm=150,
        stratified_perm=False,
        decomposition=DecompositionConfig(suppress_diffuse_words=True),
    )
    assert isinstance(res_c1_supp, pipeline.ContrastScanResult)
    assert res_c1_supp.decomposition_cards is not None
    assert res_c1_supp.decomposition_cards[m4_idx_c1].regime == "diffuse"
    assert res_c1_supp.suppressed_diffuse_mask is not None
    assert bool(np.all(res_c1_supp.suppressed_diffuse_mask[c1_m4_rows]))
    assert int(np.sum(res_c1_supp.rejected[c1_m4_rows])) == 0
