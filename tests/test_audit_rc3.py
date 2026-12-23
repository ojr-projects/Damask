"""Regression tests for v0.1.0-rc3 remediation of RC2_REVERIFICATION_OPUS56.md."""

from __future__ import annotations

import json
import math
import warnings
from pathlib import Path

import numpy as np
import pytest

from damask import cli, contrasts, decomposition, io, masks, pipeline, synth
from damask.types import Mask, ScanConfig


def _write_fa(path: Path, seqs: list[np.ndarray], prefix: str = "s") -> None:
    alpha = np.array(["A", "C", "G", "T"], dtype="<U1")
    with open(path, "wt", encoding="utf-8") as fh:
        for i, arr in enumerate(seqs):
            fh.write(f">{prefix}{i}\n{''.join(alpha[arr].tolist())}\n")


def test_dmk_s6_small_n_fail_closed_and_tie_tolerance() -> None:
    """DMK-S6 (3.4): n_units <= 5 fails closed (NaN + warning) at alpha=0.05."""
    m3 = Mask((0, 1, 2))
    for n_u, length in ((2, 20_000), (3, 3_000), (4, 5_000), (5, 2_000)):
        rng = np.random.default_rng(6000 + n_u)
        c = io.corpus_from_sequences(
            [rng.integers(0, 4, size=length, dtype=np.uint8) for _ in range(n_u)],
            strand_mode="single",
        )
        with pytest.warns(UserWarning, match="DMK-S6"):
            r7 = contrasts.within_sequence_strand_c7(c, [m3], n_boot=199, seed=1, alpha=0.05)
        with pytest.warns(UserWarning, match="DMK-S6"):
            r6 = contrasts.within_sequence_bins_c6(c, [m3], n_bins=4, n_boot=199, seed=1, alpha=0.05)
        for res in (r7, r6):
            assert np.all(np.isnan(res.word_p_adj[0]))
            assert math.isnan(float(res.mask_p_adj[0]))
            assert math.isnan(float(res.mask_p_marginal[0]))
            assert np.any(np.isfinite(res.word_obs_t[0]))


def test_dmk_s3_uneven_contigs_effective_block_count() -> None:
    """DMK-S3 (3.2): 45 kb + 7 x 300 nt must auto-scale using B_eff and keep power."""
    m4 = Mask((0, 1, 2, 3))
    acgt = masks.str_to_word_code("ACGT")
    detected = 0
    for rep in range(10):
        rng = np.random.default_rng(3200 + rep)
        lens = [45_000] + [300] * 7
        seqs = [rng.integers(0, 4, size=L, dtype=np.uint8) for L in lens]
        c = io.corpus_from_sequences(seqs, strand_mode="both")
        c = synth.plant_word(c, m4, acgt, log_fold_lambda=1.1, seed=3300 + rep)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            res = pipeline.scan_background(
                c,
                ScanConfig(max_span=4, orders=(4,), explainer="E2", strand_mode="both"),
                masks=[m4],
            )
        assert res.calibration_applied != "insufficient_blocks"
        if np.any(res.rejected):
            detected += 1
    assert detected >= 9, f"Expected >= 9/10 on uneven 45kb+7x300, got {detected}/10"


def test_dmk_s5_c5_purine_shift_null_r3() -> None:
    """DMK-S5 (3.3): C5 exact hypergeometric base-shuffle centering controls purine-shift null."""
    m3 = Mask((0, 1, 2))
    mask_fp = 0
    word_fp = 0
    n_rep = 30
    for rep in range(n_rep):
        rng = np.random.default_rng(5300 + rep)
        y = rng.uniform(-1.0, 1.0, size=200)
        pur = np.clip(0.5 + 0.20 * y, 0.1, 0.9)
        seqs = [
            rng.choice(4, size=200, p=[0.5 * p, 0.5 * (1 - p), 0.5 * p, 0.5 * (1 - p)]).astype(np.uint8)
            for p in pur
        ]
        c = io.corpus_from_sequences(seqs, covariates=y, strand_mode="single")
        res = contrasts.permutation_trend_c5(c, [m3], covariates=y, n_perm=99, seed=rep)
        if np.isfinite(res.mask_p_adj[0]) and float(res.mask_p_adj[0]) <= 0.05:
            mask_fp += 1
        if np.any(np.nan_to_num(res.word_p_adj[0], nan=1.0) <= 0.05):
            word_fp += 1
    assert mask_fp <= 5, f"C5 purine-shift mask FP too high: {mask_fp}/{n_rep}"
    assert word_fp <= 5, f"C5 purine-shift word FP too high: {word_fp}/{n_rep}"


def test_dmk_s17_and_s1_group_stats_separate_and_strong_motif_naming() -> None:
    """DMK-S17 / DMK-S1: group stats stay separate; weak-motif naming waived; keep strong/single checks."""
    base_lut = {"A": 0, "C": 1, "G": 2, "T": 3}

    # Verify alias_group_z/p and alias_group_rejected remain separate from own z/p/rejected.
    m3 = Mask((0, 1, 2))
    seen_grp = 0
    for rep in range(20):
        rng = np.random.default_rng(7200 + rep)
        seqs = []
        for _ in range(100):
            b = rng.integers(0, 4, size=2_000, dtype=np.uint8)
            for ws in ("TAG", "TCG"):
                for _ in range(rng.poisson(4)):
                    p = int(rng.integers(0, 2_000 - 3))
                    b[p : p + 3] = [base_lut[ch] for ch in ws]
            seqs.append(b)
        c = io.corpus_from_sequences(seqs, strand_mode="single")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            res = pipeline.scan_background(
                c,
                ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single", peel_alpha=1e-4),
                masks=[m3],
            )
        w = res.words
        assert w.alias_group_z is not None and w.alias_group_p is not None
        assert w.alias_group_rejected is not None
        assert np.array_equal(res.rejected, np.isfinite(res.p_adj) & (res.p_adj <= 0.05))
        grp_rows = np.flatnonzero((w.test_kind == "T2b_alias_group") & (w.alias_group >= 0))
        if grp_rows.size > 0:
            seen_grp += 1
            assert np.all(np.isfinite(w.alias_group_z[grp_rows]))
            assert np.all(np.isfinite(w.alias_group_p[grp_rows]))
    assert seen_grp >= 5, f"Expected balanced 2-vs-2 groups detected, got {seen_grp}/20"

    # Strong 2-word pairs at 8/seq: 0 wrong-only expected (0/400 in both reference rows).
    for label, order, words, strand, seed0 in (
        ("TAG+TCG (8)", 3, ("TAG", "TCG"), "single", 7600),
        ("CACG+CATG (8)", 4, ("CACG", "CATG"), "both", 7700),
    ):
        m = Mask(tuple(range(order)))
        planted = {masks.str_to_word_code(w) for w in words}
        if strand == "both":
            rc = masks.build_rc_word_perm(order)
            planted |= {int(rc[c]) for c in list(planted)}
        wo = 0
        for rep in range(10):
            rng = np.random.default_rng(seed0 + rep)
            seqs = []
            for _ in range(100):
                b = rng.integers(0, 4, size=2_000, dtype=np.uint8)
                for ws in words:
                    for _ in range(rng.poisson(8)):
                        p = int(rng.integers(0, 2_000 - order))
                        b[p : p + order] = [base_lut[ch] for ch in ws]
                seqs.append(b)
            c = io.corpus_from_sequences(seqs, strand_mode=strand)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                res = pipeline.scan_background(
                    c,
                    ScanConfig(max_span=order, orders=(order,), explainer="E2", strand_mode=strand, peel_alpha=1e-4),
                    masks=[m],
                )
            rcodes = {int(res.words.word_code[i]) for i in np.flatnonzero(res.rejected)}
            if rcodes and not (rcodes & planted):
                wo += 1
        assert wo == 0, f"{label} wrong-only={wo}/10"

    # Single-word motifs at 4/seq (reference table: TAG 8/400 = 2.0%, CACG 6/400 = 1.5%;
    # with n=40 reps, P(Bin(40, 0.02) >= 5) = 0.001, so <= 4/40 is a justified bound).
    for label, order, word, strand, seed0 in (
        ("TAG alone (4)", 3, "TAG", "single", 7800),
        ("CACG alone (4)", 4, "CACG", "both", 7900),
    ):
        m = Mask(tuple(range(order)))
        planted = {masks.str_to_word_code(word)}
        if strand == "both":
            rc = masks.build_rc_word_perm(order)
            planted |= {int(rc[c]) for c in list(planted)}
        ew = [base_lut[ch] for ch in word]
        wo = 0
        for rep in range(40):
            rng = np.random.default_rng(seed0 + rep)
            seqs = []
            for _ in range(100):
                b = rng.integers(0, 4, size=2_000, dtype=np.uint8)
                for _ in range(rng.poisson(4)):
                    p = int(rng.integers(0, 2_000 - order))
                    b[p : p + order] = ew
                seqs.append(b)
            c = io.corpus_from_sequences(seqs, strand_mode=strand)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                res = pipeline.scan_background(
                    c,
                    ScanConfig(max_span=order, orders=(order,), explainer="E2", strand_mode=strand, peel_alpha=1e-4),
                    masks=[m],
                )
            rcodes = {int(res.words.word_code[i]) for i in np.flatnonzero(res.rejected)}
            if rcodes and not (rcodes & planted):
                wo += 1
        assert wo <= 4, f"{label} wrong-only={wo}/40"


def test_dmk_s19_cli_renames_rung3_p_nominal_and_dmk_d14_uncal_label(tmp_path: Path) -> None:
    """DMK-S19: contrasts.json uses rung3_p_nominal; DMK-D14: NaN residual + f1<0.5 -> uncalibrated."""
    rng = np.random.default_rng(1900)
    bg = [rng.integers(0, 4, size=300, dtype=np.uint8) for _ in range(15)]
    fg = [rng.integers(0, 4, size=300, dtype=np.uint8) for _ in range(15)]
    bg_fa, fg_fa = tmp_path / "bg.fa", tmp_path / "fg.fa"
    _write_fa(bg_fa, bg, "b")
    _write_fa(fg_fa, fg, "f")
    out_dir = tmp_path / "out_ct"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        rc = cli.main([
            "contrast", "--fg", str(fg_fa), "--bg", str(bg_fa),
            "--orders", "3", "--max-span", "3", "--strand", "single",
            "--n-perm", "19", "--format", "json", "--out-dir", str(out_dir),
        ])
    assert rc == 0
    recs = json.loads((out_dir / "contrasts.json").read_text(encoding="utf-8"))
    assert len(recs) > 0
    assert "rung3_p_nominal" in recs[0]
    assert "rung3_p" not in recs[0]

    assert decomposition.classify_mask_regime(
        p_mask_adj=0.001,
        alpha_m=0.05,
        p_min_effect=0.0,
        delta0_mask=0.0,
        g8_is_compositional_domain=False,
        p_res_cal=float("nan"),
        f_peel_star_1=0.25,
        k_peeled=2,
        admissibility_flags={"calibrated": True},
    ) == ("uncalibrated", "none")


def test_pass13_non_cmh_block_jackknife_tandem_null_calibrated() -> None:
    """Pass 13 [CRITICAL] + Pass 14 [IMPORTANT-1]: block_jackknife calibrates alias groups and T2a rows."""
    m3 = Mask((0, 1, 2))
    for period, repeats in ((100, 20), (10, 200)):
        n_fp = 0
        for rep in range(20):
            rng = np.random.default_rng(13000 + period * 100 + rep)
            seqs = [np.tile(rng.integers(0, 4, size=period, dtype=np.uint8), repeats) for _ in range(20)]
            c = io.corpus_from_sequences(seqs, strand_mode="single")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                res = pipeline.run_background_scan(
                    c,
                    ScanConfig(max_span=3, orders=(3,), explainer="E2", strand_mode="single"),
                    masks=[m3],
                    calibration_mode="block_jackknife",
                )
            if np.any(res.rejected):
                n_fp += 1
        assert n_fp <= 4, f"Non-CMH block_jackknife {period}bp tandem null inflated: {n_fp}/20"
