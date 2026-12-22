"""Unit, power, edge-case, and oracle-fail tests for C3 (pairwise), C4, C5/C9, C6, and C7."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from damask import contrasts, io, pipeline, synth
from damask.masks import str_to_word_code
from damask.types import Corpus, Mask, ScanConfig


def _c4_matched_pair_corpus(rng: np.random.Generator, n_pairs: int, seq_len: int, plant: bool) -> Corpus:
    seqs: list[np.ndarray] = []
    strata: list[int] = []
    labels: list[int] = []
    for i in range(n_pairs):
        g = float(rng.beta(2.0, 2.0) * 0.6 + 0.2)
        p = np.array([(1.0 - g) / 2.0, g / 2.0, g / 2.0, (1.0 - g) / 2.0], dtype=np.float64)
        for lv in (0, 1):
            y = rng.choice(4, size=seq_len, p=p).astype(np.uint8)
            if plant and lv == 1:
                pos = rng.choice(max(1, (seq_len - 3) // 3), size=5, replace=False) * 3
                y[pos[:, None] + np.arange(3)] = np.array([0, 2, 1], dtype=np.uint8)
            seqs.append(y)
            strata.append(i)
            labels.append(lv)
    return io.corpus_from_sequences(
        seqs,
        strand_mode="single",
        labels=np.array(labels, dtype=np.int32),
        strata=np.array(strata, dtype=np.int32),
    )


def test_p4r2_k3_pairwise_bonferroni_tandem_null_and_power() -> None:
    """P4R-2: K=3 single-class 4x tandem repeat null stays calibrated & detects planted word."""
    m3 = Mask((0, 1, 2))
    agc = str_to_word_code("AGC")
    hw = 0
    for s in range(12):
        r = np.random.default_rng(1100 + s)
        x = [np.tile(r.integers(0, 4, 100, dtype=np.uint8), 4) for _ in range(20)]
        x += [r.integers(0, 4, 400, dtype=np.uint8) for _ in range(120)]
        lab = np.array([2] * 20 + [1] * 60 + [0] * 60, dtype=np.int32)
        c = io.corpus_from_sequences(x, strand_mode="single", labels=lab)
        q = contrasts.permutation_max_t_c1(c, [m3], n_perm=99, seed=s, stratified=False)
        assert q.n_levels == 3
        hw += int(float(np.nanmin(q.word_p_adj[0])) <= 0.05)
    assert hw <= 3, f"K=3 pairwise tandem null inflated: {hw}/12"

    # Planted AGC in class 1 only -> detected strongly.
    r = np.random.default_rng(1150)
    x = [np.tile(r.integers(0, 4, 100, dtype=np.uint8), 4) for _ in range(20)]
    x += [r.integers(0, 4, 400, dtype=np.uint8) for _ in range(120)]
    for i in range(20, 80):
        pos = r.choice(130, size=6, replace=False) * 3
        x[i][pos[:, None] + np.arange(3)] = np.array([0, 2, 1], dtype=np.uint8)
    lab = np.array([2] * 20 + [1] * 60 + [0] * 60, dtype=np.int32)
    c_pow = io.corpus_from_sequences(x, strand_mode="single", labels=lab)
    q_pow = contrasts.permutation_max_t_c1(c_pow, [m3], n_perm=99, seed=42, stratified=False)
    assert float(q_pow.word_p_adj[0][agc]) <= 0.05


def test_c4_matched_pairs_via_strata_null_and_power() -> None:
    """C4: pair ID in corpus.strata + scan_contrast holds level and detects planted motif."""
    m3 = Mask((0, 1, 2))
    hw = 0
    for s in range(12):
        rng = np.random.default_rng(1200 + s)
        c_null = _c4_matched_pair_corpus(rng, n_pairs=60, seq_len=400, plant=False)
        res = pipeline.scan_contrast(
            c_null, ScanConfig(strand_mode="single", seed=s), masks=[m3], n_perm=99
        )
        hw += int(np.any(res.rejected))
    assert hw <= 3, f"C4 matched-pair null inflated: {hw}/12"

    rng = np.random.default_rng(1250)
    c_pow = _c4_matched_pair_corpus(rng, n_pairs=60, seq_len=400, plant=True)
    res_pow = pipeline.scan_contrast(
        c_pow, ScanConfig(strand_mode="single", seed=1), masks=[m3], n_perm=99
    )
    assert bool(res_pow.rejected[str_to_word_code("AGC")])


def test_c5_c9_trend_null_power_and_validation() -> None:
    """C5/C9: trend score holds level under round-4 4x tandem repeats & detects planted dose."""
    m3 = Mask((0, 1, 2))
    agc = str_to_word_code("AGC")
    hw = hm = 0
    for s in range(12):
        r = np.random.default_rng(1300 + s)
        seqs = [r.integers(0, 4, 400, dtype=np.uint8) for _ in range(90)]
        seqs += [np.tile(r.integers(0, 4, 100, dtype=np.uint8), 4) for _ in range(30)]
        y = np.array([0] * 30 + [1] * 30 + [3] * 30 + [4] * 30, dtype=np.float64)
        c = io.corpus_from_sequences(seqs, strand_mode="single")
        tr = pipeline.scan_trend(
            c, ScanConfig(strand_mode="single", seed=s), masks=[m3], covariates=y, n_perm=99, stratified=False
        )
        hw += int(float(np.nanmin(tr.word_p_adj[0])) <= 0.05)
        hm += int(float(tr.mask_p_adj[0]) <= 0.05)
    assert hw <= 3 and hm <= 3, f"C5/C9 tandem null inflated: word={hw}/12 mask={hm}/12"

    # Dose-response power (C9 ordered rounds 0, 1, 3, 4).
    r = np.random.default_rng(1350)
    seqs = []
    y_l = []
    for rd in (0, 1, 3, 4):
        for _ in range(30):
            s_arr = r.integers(0, 4, 400, dtype=np.uint8)
            if rd > 0:
                pos = r.choice(130, size=rd * 2, replace=False) * 3
                s_arr[pos[:, None] + np.arange(3)] = np.array([0, 2, 1], dtype=np.uint8)
            seqs.append(s_arr)
            y_l.append(float(rd))
    c_pow = io.corpus_from_sequences(seqs, strand_mode="single", covariates=np.array(y_l))
    tr_pow = pipeline.scan_trend(c_pow, ScanConfig(strand_mode="single", seed=7), masks=[m3], n_perm=99, stratified=False)
    assert float(tr_pow.word_p_adj[0][agc]) <= 0.05
    assert float(tr_pow.mask_p_adj[0]) <= 0.05

    with pytest.raises(ValueError, match="covariates"):
        contrasts.permutation_trend_c5(
            io.corpus_from_sequences(seqs[:4], strand_mode="single"), [m3], n_perm=10
        )

    # Pass 8 [IMPORTANT-3]: direct permutation_trend_c5 must not fail open to unstratified.
    with pytest.raises(ValueError, match="auto_gc_strata"):
        contrasts.permutation_trend_c5(
            io.corpus_from_sequences(seqs[:8], strand_mode="single", covariates=np.arange(8, dtype=np.float64)),
            [m3],
            n_perm=10,
            stratified=True,
            auto_gc_strata=False,
        )


def test_c7_strand_null_power_and_self_conjugate_nan() -> None:
    """C7: strand test handles G-skew + 4x tandem null, detects asymmetry, masks palindromes."""
    m3 = Mask((0, 1, 2))
    m4 = Mask((0, 1, 2, 3))
    p_gskew = np.array([0.25, 0.15, 0.35, 0.25], dtype=np.float64)
    hw = hm = 0
    for s in range(12):
        r = np.random.default_rng(1400 + s)
        seqs = [np.tile(r.choice(4, 100, p=p_gskew).astype(np.uint8), 4) for _ in range(40)]
        c = io.corpus_from_sequences(seqs, strand_mode="single")
        res = pipeline.scan_within_sequence(
            c, ScanConfig(strand_mode="single", seed=s), masks=[m3], mode="C7_strand", n_boot=99
        )
        hw += int(float(np.nanmin(res.word_p_adj[0])) <= 0.05)
        hm += int(float(res.mask_p_adj[0]) <= 0.05)
    assert hw <= 3 and hm <= 3, f"C7 G-skew+tandem null inflated: word={hw}/12 mask={hm}/12"

    # Self-conjugate palindrome on r=4 palindromic mask must be NaN.
    base = synth.generate_iid(40, 400, seed=1450, strand_mode="single")
    res_pal = contrasts.within_sequence_strand_c7(base, [m4], n_boot=49, seed=1, min_expected_cell=0.0)
    acgt = str_to_word_code("ACGT")
    row_acgt = int(np.flatnonzero(res_pal.word_codes[0] == acgt)[0])
    assert np.isnan(res_pal.word_p_adj[0][row_acgt])

    # Planted strand-asymmetric ACG (not GCT) -> strong detection.
    planted = synth.plant_word(base, m3, str_to_word_code("ACG"), log_fold_lambda=1.4, seed=1451)
    res_pow = pipeline.scan_within_sequence(
        planted, ScanConfig(strand_mode="single", seed=2), masks=[m3], mode="C7_strand", n_boot=99
    )
    assert float(res_pow.mask_p_adj[0]) <= 0.05
    assert float(np.nanmin(res_pow.word_p_adj[0])) <= 0.05

    with pytest.raises(ValueError, match="single"):
        contrasts.within_sequence_strand_c7(
            io.corpus_from_sequences([base.seq_view(0), base.seq_view(1)], strand_mode="both"),
            [m3],
            n_boot=10,
        )


def test_c6_position_bins_gc_gradient_null_and_power() -> None:
    """C6: position bins hold level under steep GC gradient + 4x tandem & detect localized motif."""
    m3 = Mask((0, 1, 2))
    gcs = [0.30, 0.43, 0.57, 0.70]
    hw = hm = 0
    for s in range(12):
        r = np.random.default_rng(1500 + s)
        seqs = []
        for _ in range(40):
            parts = [np.tile(r.choice(4, 40, p=[(1 - g) / 2, g / 2, g / 2, (1 - g) / 2]).astype(np.uint8), 4) for g in gcs]
            seqs.append(np.concatenate(parts))
        c = io.corpus_from_sequences(seqs, strand_mode="single")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            res = pipeline.scan_within_sequence(
                c, ScanConfig(strand_mode="single", seed=s), masks=[m3], mode="C6_bins", n_bins=4, n_boot=99
            )
        hw += int(float(np.nanmin(res.word_p_adj[0])) <= 0.05)
        hm += int(float(res.mask_p_adj[0]) <= 0.05)
    assert hw <= 3 and hm <= 3, f"C6 GC-gradient+tandem null inflated: word={hw}/12 mask={hm}/12"

    # Localized ACG motif concentrated in the 3' bin (bin 3) -> strong trend detection.
    r = np.random.default_rng(1550)
    seqs_p = []
    for _ in range(40):
        s_arr = r.integers(0, 4, 600, dtype=np.uint8)
        pos = r.integers(450, 595, size=6)
        for p_i in pos:
            s_arr[p_i : p_i + 3] = np.array([0, 1, 2], dtype=np.uint8)
        seqs_p.append(s_arr)
    c_pow = io.corpus_from_sequences(seqs_p, strand_mode="single")
    res_pow = pipeline.scan_within_sequence(
        c_pow, ScanConfig(strand_mode="single", seed=5), masks=[m3], mode="C6_bins", n_bins=4, n_boot=99
    )
    assert float(res_pow.word_p_adj[0][str_to_word_code("ACG")]) <= 0.05
    assert float(res_pow.mask_p_adj[0]) <= 0.05

    # Pass 8 [IMPORTANT-2]: C6 requires oriented single-strand sequences.
    with pytest.raises(ValueError, match="single"):
        contrasts.within_sequence_bins_c6(
            io.corpus_from_sequences(seqs_p[:4], strand_mode="both"), [m3], n_bins=4, n_boot=10
        )
