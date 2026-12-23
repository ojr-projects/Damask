"""Unit and regression tests for damask.decomposition (Opus 5.6 M4: P4-X1, B1, B13-B18)."""

from __future__ import annotations

import itertools
import json
import math
import warnings

import numpy as np
import pytest
from scipy import linalg as la
from scipy import stats as sp_stats

from damask import io, ipf, pipeline, stats, synth
from damask.decomposition import (
    aggregate_geometry_families,
    amari_order_decomposition,
    apply_decomposition_fwer,
    apply_scan_g8_exchangeability,
    assign_geometry_family,
    build_tau_adapted_wh_basis,
    classify_mask_regime,
    compute_f_peel_star,
    decompose_background_mask,
    decompose_contrast_mask,
    lowdin_whiten_wh_scores,
    mask_rms_effect_size,
    post_peel_rao_projections,
    test_mask_min_effect as min_effect_test,
)
from damask.masks import build_rc_word_perm, palindromic_sym_df, str_to_word_code, tuple_to_word_code
from damask.types import DecompositionConfig, Mask, MaskCountTable, ScanConfig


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
    sw = _kron_all([_c_sw()] * r).reshape((4,) * r)
    probs = np.exp(eps * (2.0 ** r) * sw)
    probs /= probs.sum()
    return n_total * probs


def _make_bg_table(counts: np.ndarray, mask: Mask, strand_mode: str = "single") -> MaskCountTable:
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
# 1. P4-B14: Corrected epsilon_rms under overdispersion c and palindromic halving
# ---------------------------------------------------------------------------
def test_p4_b14_epsilon_rms_invariance_overdispersion_and_palindromic() -> None:
    # True eps = 0.10, df = 81, N_phys = 100_000 -> E[G^2] = c * df + N_phys * eps^2
    eps_true = 0.10
    df = 81.0
    n_phys = 100_000.0
    for c in (1.0, 2.0, 4.0, 8.0):
        g2 = c * df + n_phys * (eps_true ** 2)
        eps_hat, p_min = min_effect_test(g2, df_eff=df, n_phys=n_phys, delta0_mask=0.10, cal_scale=c)
        assert math.isclose(eps_hat, eps_true, rel_tol=1e-12), f"eps failed at c={c}: {eps_hat}"
        # At true eps == delta0, ncx2 p_min_effect is ~0.5 (not tiny)
        assert 0.35 <= p_min <= 0.65

    # Palindromic both-strand uses n_phys = n_loci = n_windows / 2 (large N so G^2 >> df).
    mask4 = Mask((0, 1, 2, 3))
    obs_s = _make_sw_table(4, 1_000_000.0, eps=0.05)
    obs_b = 2.0 * obs_s  # double-counted strands
    tbl_s = _make_bg_table(obs_s, mask4, "single")
    tbl_b = _make_bg_table(obs_b, mask4, "both")
    card_s = decompose_background_mask(tbl_s, admissibility_overrides={"calibrated": True})
    card_b = decompose_background_mask(tbl_b, admissibility_overrides={"calibrated": True})
    assert math.isclose(card_s.epsilon_rms, card_b.epsilon_rms, rel_tol=0.02)
    assert card_b.epsilon_rms > 0.045

    # Oracle checks on zero/edge inputs
    assert mask_rms_effect_size(50.0, df_eff=81.0, n_phys=1000.0, cal_scale=1.0) == 0.0
    assert mask_rms_effect_size(200.0, df_eff=81.0, n_phys=1000.0, cal_scale=3.0) == 0.0
    with pytest.raises(ValueError):
        mask_rms_effect_size(100.0, df_eff=10.0, n_phys=100.0, cal_scale=0.0)
    with pytest.raises(ValueError):
        min_effect_test(100.0, df_eff=10.0, n_phys=100.0, delta0_mask=-0.01)


def test_compute_f_peel_star_debiased() -> None:
    f1, fk = compute_f_peel_star([80.0], g2_init=162.0, df_eff=81.0, cal_scale=1.0)
    assert math.isclose(f1, 79.0 / 81.0, rel_tol=1e-12)
    assert math.isclose(fk, f1, rel_tol=1e-12)
    assert compute_f_peel_star([], g2_init=200.0, df_eff=81.0, cal_scale=1.0) == (0.0, 0.0)
    f1_c, fk_c = compute_f_peel_star([100.0, 50.0], g2_init=400.0, df_eff=80.0, cal_scale=2.0)
    assert math.isclose(f1_c, 98.0 / 240.0, rel_tol=1e-12)
    assert math.isclose(fk_c, (98.0 + 48.0) / 240.0, rel_tol=1e-12)


# ---------------------------------------------------------------------------
# 2. Closed-form tau-adapted WH basis, Löwdin whitening & Rao projections
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("r,expected_pal_df", [(2, 6), (3, 12), (4, 45), (5, 117)])
def test_build_tau_adapted_wh_basis_exact(r: int, expected_pal_df: int) -> None:
    rc_perm = build_rc_word_perm(r).astype(np.intp)
    b_single = build_tau_adapted_wh_basis(r, is_palindromic_both_strand=False)
    assert b_single.shape == (4 ** r, 3 ** r)
    np.testing.assert_allclose(b_single.T @ b_single, np.eye(3 ** r), atol=1e-12)

    b_pal = build_tau_adapted_wh_basis(r, is_palindromic_both_strand=True)
    assert b_pal.shape == (4 ** r, expected_pal_df)
    assert expected_pal_df == palindromic_sym_df(r)
    np.testing.assert_allclose(b_pal.T @ b_pal, np.eye(expected_pal_df), atol=1e-12)
    np.testing.assert_allclose(b_pal[rc_perm, :], b_pal, atol=1e-12)


@pytest.mark.parametrize("is_pal", [False, True])
def test_lowdin_whiten_wh_scores_background_and_contrast(is_pal: bool) -> None:
    r = 3
    sw = _kron_all([_c_sw()] * r).reshape((4,) * r)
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
    assert math.isclose(float(np.dot(z_sym, z_sym)), float(np.dot(u_dual, u_dual)) / kappa, rel_tol=1e-10)
    assert b_wh.shape == (4 ** r, z_sym.size)


def test_post_peel_rao_projections_templates_and_oracle10() -> None:
    mask2 = Mask((0, 3))
    wc = np.kron(_c_sw(), _c_sw()) - np.kron(_c_ry(), _c_ry()) - np.kron(_c_km(), _c_km())
    obs2 = 2000.0 * np.exp(0.15 * wc).reshape(4, 4)
    m0_2 = ipf.ipf(obs2)
    f_2 = stats.build_null_space_fisher(m0_2.expected, is_palindromic_both_strand=False)
    rao2 = post_peel_rao_projections(obs2, m0_2, f_2, mask2, strand_mode="single")
    t2 = rao2["templates"]
    assert rao2["top_phys_axis"] == "WC_pair"
    assert float(t2["WC_pair"]["debiased_share"]) > 0.99  # type: ignore[index]
    assert abs(float(t2["GU_wobble_orth"]["z"])) < 1e-10  # type: ignore[index]

    # Odd-r palindromic both-strand auto-masks RY_all & KM_all
    mask3 = Mask((0, 1, 2))
    obs3 = np.full((4, 4, 4), 100.0)
    m0_3 = ipf.ipf(obs3)
    f_3 = stats.build_null_space_fisher(m0_3.expected, is_palindromic_both_strand=True)
    rao3 = post_peel_rao_projections(obs3, m0_3, f_3, mask3, strand_mode="both")
    t3 = rao3["templates"]
    assert t3["RY_all"]["identifiable"] is False  # type: ignore[index]
    assert t3["KM_all"]["identifiable"] is False  # type: ignore[index]
    assert t3["SW_all"]["identifiable"] is True  # type: ignore[index]
    assert int(rao3["n_active_templates"]) == 1


def test_amari_order_decomposition_pythagorean() -> None:
    rng = np.random.default_rng(7)
    counts_bg = rng.uniform(50.0, 200.0, size=(4, 4, 4))
    kl_bg = amari_order_decomposition(counts_bg)
    p = counts_bg / counts_bg.sum()
    u = np.full_like(p, 1.0 / p.size)
    assert math.isclose(sum(kl_bg), float(np.sum(p * np.log(p / u))), rel_tol=1e-7, abs_tol=1e-10)

    fg = _make_sw_table(3, 5000.0, eps=+0.15)
    bg = _make_sw_table(3, 5000.0, eps=-0.15)
    counts_c = np.stack([bg, fg], axis=-1)
    kl_c = amari_order_decomposition(counts_c, is_contrast=True)
    assert kl_c[0] < 1e-10 and kl_c[1] < 1e-10 and kl_c[2] > 1e-3


# ---------------------------------------------------------------------------
# 3. Four-label tree (P4-X1), fail-closed gates (P4-B15/B16), SW-majority G8 (P4-B13)
# ---------------------------------------------------------------------------
def test_classify_mask_regime_four_label_tree_and_fail_closed() -> None:
    ok_flags = {"calibrated": True, "compositional_domain": False}
    kw = dict(
        p_mask_adj=1e-6,
        alpha_m=0.05,
        p_min_effect=1e-4,
        delta0_mask=0.03,
        g8_is_compositional_domain=False,
        p_res_cal=1e-6,
        f_peel_star_1=0.15,
        k_peeled=1,
        admissibility_flags=ok_flags,
        subtype_candidate="degenerate_iupac",
    )
    assert classify_mask_regime(**{**kw, "p_mask_adj": float("nan")}) == ("untested", "none")
    assert classify_mask_regime(**{**kw, "p_mask_adj": 0.2}) == ("null", "none")
    # Fail-closed uncalibrated: None or False both return 'uncalibrated' (P4-B16).
    assert classify_mask_regime(**{**kw, "admissibility_flags": {"calibrated": None}}) == ("uncalibrated", "none")
    assert classify_mask_regime(**{**kw, "admissibility_flags": {"calibrated": False}}) == ("uncalibrated", "none")
    # P4-B15: gated on p_min_effect > alpha_m (NOT point estimate)
    assert classify_mask_regime(**{**kw, "p_min_effect": 0.50}) == ("below_min_effect", "none")
    # Compositional domain
    assert classify_mask_regime(**{**kw, "g8_is_compositional_domain": True}) == ("compositional_domain", "none")
    # Simplified two-active-label scheme (DMK-D6): concentrated vs diffuse
    assert classify_mask_regime(**{**kw, "p_res_cal": 0.5, "k_peeled": 1}) == ("concentrated", "none")
    assert classify_mask_regime(**{**kw, "p_res_cal": 0.5, "k_peeled": 2}) == ("concentrated", "none")
    assert classify_mask_regime(**{**kw, "f_peel_star_1": 0.49}) == ("diffuse", "degenerate_iupac")
    assert classify_mask_regime(**{**kw, "f_peel_star_1": 0.50}) == ("concentrated", "none")


def test_p4_b13_g8_sw_majority_rule_vs_motif() -> None:
    # A single planted 6-mer creates flat eps across masks, NOT SW_all-majority with common sign.
    def _card(mask: Mask, sw_share: float, sw_sign: float, p_adj: float = 1e-6) -> MaskDecompositionCard:
        tbl = _make_bg_table(np.full((4,) * mask.order, 100.0), mask, "single")
        c = decompose_background_mask(tbl, admissibility_overrides={"calibrated": True})
        return type(c)(
            **{
                **c.__dict__,
                "p_mask_adj": p_adj,
                "sw_all_share": sw_share,
                "sw_all_sign": sw_sign,
            }
        )

    m_list = [Mask((0, 1, 2)), Mask((0, 1, 3)), Mask((0, 2, 3)), Mask((0, 1, 4))]
    # Motif: low SW share across all 4 masks -> NOT flagged compositional_domain
    motif_cards = [_card(m, sw_share=0.10, sw_sign=1.0) for m in m_list]
    g8_motif = apply_scan_g8_exchangeability(motif_cards, alpha=0.05)
    assert not any(c.admissibility_flags.get("compositional_domain") is True for c in g8_motif)

    # Opposite signs -> NOT flagged compositional_domain
    mixed_sign = [_card(m, sw_share=0.80, sw_sign=1.0 if i < 2 else -1.0) for i, m in enumerate(m_list)]
    g8_mix = apply_scan_g8_exchangeability(mixed_sign, alpha=0.05)
    assert not any(c.admissibility_flags.get("compositional_domain") is True for c in g8_mix)

    # Fewer than 3 rejected masks -> NOT flagged
    two_only = [_card(m_list[0], 0.90, 1.0), _card(m_list[1], 0.90, 1.0), _card(m_list[2], 0.90, 1.0, p_adj=0.8)]
    g8_two = apply_scan_g8_exchangeability(two_only, alpha=0.05)
    assert not any(c.admissibility_flags.get("compositional_domain") is True for c in g8_two)

    # GC-domain: 4 rejected masks, 3/4 SW_all share >= 0.50 with common sign +1 -> FLAGGED!
    gc_cards = [_card(m, sw_share=0.85 if i < 3 else 0.2, sw_sign=1.0) for i, m in enumerate(m_list)]
    g8_gc = apply_scan_g8_exchangeability(gc_cards, alpha=0.05)
    assert all(c.admissibility_flags.get("compositional_domain") is True for c in g8_gc)


def test_p4_b1_gc_cmh_and_e4_post_peel_residual_reaches_focal() -> None:
    # Single strong planted CTAG under gc_cmh and E4 MUST reach 'focal' (was 'unresolved' pre-M4!).
    base = synth.generate_iid(20, 4000, seed=4201, strand_mode="single")
    m4 = Mask((0, 1, 2, 3))
    planted = synth.plant_word(base, m4, str_to_word_code("CTAG"), log_fold_lambda=1.2, seed=4202)
    cfg = ScanConfig(max_span=4, orders=(4,), explainer="E2", strand_mode="single", block_size=4000)
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, peel_alpha_decomp=1e-4)

    res_gc = pipeline.run_background_scan(
        planted, cfg, masks=[m4], calibration_mode="gc_cmh", decomposition=dcfg
    )
    assert res_gc.decomposition_cards is not None
    card_gc = res_gc.decomposition_cards[0]
    assert card_gc.regime == "concentrated", f"Expected concentrated under gc_cmh, got {card_gc.regime} (p_res={card_gc.p_res_cal})"
    assert card_gc.admissibility_flags["calibrated"] is True
    assert card_gc.f_peel_star_1 > 0.85

    m_gap = Mask((0, 1, 3))
    planted_g = synth.plant_word(base, m_gap, str_to_word_code("ACG"), log_fold_lambda=1.2, seed=4203)
    cfg_e4 = ScanConfig(max_span=4, orders=(3,), explainer="E4", strand_mode="single", e4_max_span=4)
    res_e4 = pipeline.run_background_scan(
        planted_g, cfg_e4, masks=[m_gap], calibration_mode="gc_cmh", decomposition=dcfg
    )
    assert res_e4.decomposition_cards is not None
    card_e4 = res_e4.decomposition_cards[0]
    assert card_e4.regime == "concentrated", f"Expected concentrated under E4, got {card_e4.regime} (p_res={card_e4.p_res_cal})"


def test_p4_b16_b17_contrast_fail_closed_and_flag_only_diffuse() -> None:
    # Uncalibrated contrast (holm) -> 'uncalibrated' (fail-closed P4-B16).
    c_s9 = synth.generate_equal_freq_contrast(
        40, 300, Mask((0, 1, 2)), str_to_word_code("ACG"), interaction_delta=0.9, seed=4301
    )
    cfg = ScanConfig(max_span=3, orders=(3,), strand_mode="single", seed=4302)
    dcfg = DecompositionConfig(min_effect_mask_delta0=0.0, suppress_diffuse_words=True)

    res_uncal = pipeline.run_contrast_scan(
        c_s9, cfg, masks=[Mask((0, 1, 2))], multiplicity_mode="holm", decomposition=dcfg
    )
    assert res_uncal.decomposition_cards is not None
    assert res_uncal.decomposition_cards[0].admissibility_flags["calibrated"] is False
    assert res_uncal.decomposition_cards[0].regime == "uncalibrated"

    # Diffuse SW^4 contrast under max_t: flag-only (P4-B17) MUST NEVER mutate rejected!
    rng = np.random.default_rng(4303)
    c_sw = _c_sw()
    sw_sign = np.einsum("i,j,k,l->ijkl", c_sw, c_sw, c_sw, c_sw) > 0
    # Construct two corpora with strong opposite SW^4 polarity on (0,1,2,3)
    seqs = []
    labels = []
    for lbl in (0, 1):
        for _ in range(30):
            s = rng.integers(0, 4, size=600, dtype=np.uint8)
            for pos in range(0, 596, 4):
                if rng.random() < 0.35:
                    # Force polarity matching lbl
                    while bool(sw_sign[s[pos], s[pos + 1], s[pos + 2], s[pos + 3]]) != bool(lbl):
                        s[pos + 3] = int(rng.integers(0, 4))
            seqs.append(s)
            labels.append(lbl)
    corpus_sw = io.corpus_from_sequences(seqs, strand_mode="single", labels=np.array(labels, dtype=np.int32))
    m4 = Mask((0, 1, 2, 3))
    cfg4 = ScanConfig(max_span=4, orders=(4,), strand_mode="single", seed=4304)
    res_plain = pipeline.scan_contrast(corpus_sw, cfg4, masks=[m4], n_perm=99, stratified=False)
    res_flag = pipeline.scan_contrast(
        corpus_sw, cfg4, masks=[m4], n_perm=99, stratified=False, decomposition=dcfg
    )
    assert res_flag.decomposition_cards is not None
    assert res_flag.decomposition_cards[0].admissibility_flags["calibrated"] is True
    assert res_flag.decomposition_cards[0].admissibility_flags["behrens_fisher_flag"] is False
    assert res_flag.decomposition_cards[0].regime == "diffuse"
    assert res_flag.suppressed_diffuse_mask is not None and bool(np.all(res_flag.suppressed_diffuse_mask))
    # Flag-only guarantee: rejected is 100% identical to plain scan!
    np.testing.assert_array_equal(res_flag.rejected, res_plain.rejected)
    assert int(res_flag.rejected.sum()) > 0


def test_assign_geometry_family_and_card_roundtrip() -> None:
    assert assign_geometry_family(Mask((0, 1, 2))) == "contiguous"
    assert assign_geometry_family(Mask((0, 2))) == "pair_lag_d"
    assert assign_geometry_family(Mask((0, 3))) == "3bp_frame"
    assert assign_geometry_family(Mask((0, 1, 6, 7))) == "antiparallel_stack"
    assert assign_geometry_family(Mask((0, 2, 6, 8))) == "variable_spacer_dyad"
    assert assign_geometry_family(Mask((0, 1, 4))) == "gapped_general"

    mask4 = Mask((0, 1, 2, 3))
    obs_sw = _make_sw_table(4, 150_000.0, eps=0.04)
    card_sw = decompose_background_mask(
        _make_bg_table(obs_sw, mask4, "single"),
        admissibility_overrides={"calibrated": True},
    )
    assert card_sw.regime == "diffuse"
    assert card_sw.diffuse_subtype == "degenerate_iupac"
    assert card_sw.top_phys_axis == "SW_all"
    assert card_sw.sw_all_share > 0.90
    json.dumps(card_sw.to_dict())

    obs_sp = np.full((4, 4, 4, 4), 1000.0)
    obs_sp.ravel()[tuple_to_word_code((1, 3, 0, 2))] += 1200.0
    card_sp = decompose_background_mask(
        _make_bg_table(obs_sp, mask4, "single"),
        admissibility_overrides={"calibrated": True},
    )
    assert card_sp.regime == "concentrated"
    cards_fwer = apply_decomposition_fwer([card_sw, card_sp], alpha=0.05)
    fams = aggregate_geometry_families(cards_fwer)
    assert len(fams) == 1 and fams[0].n_diffuse == 1 and fams[0].n_rejected == 2
