"""Tests for damask.surrogates (Phase 4A Wave 4A-1 controls)."""

from __future__ import annotations

import numpy as np
import pytest

from damask.io import corpus_from_sequences
from damask.surrogates import (
    CODON_TO_AA,
    STANDARD_GENETIC_CODE,
    codon_junction_dinuc_counts,
    generate_dinucleotide_shuffle,
    generate_importance_resampled_spike_in,
    generate_local_block_markov_surrogate,
    generate_synonymous_codon_shuffle,
    lsgkm_two_sample_test,
    split_corpus_halves,
)
from damask.types import BASE_INVALID, Corpus, Mask


def _gc_frac(seq: np.ndarray) -> float:
    valid = seq[seq < 4]
    if len(valid) == 0:
        return float("nan")
    return float(np.mean((valid == 1) | (valid == 2)))


def _dinuc_counts(seq: np.ndarray) -> np.ndarray:
    if len(seq) < 2:
        return np.zeros((4, 4), dtype=np.int64)
    a = seq[:-1]
    b = seq[1:]
    valid = (a < 4) & (b < 4)
    codes = (a[valid].astype(np.int64) << 2) | b[valid].astype(np.int64)
    return np.bincount(codes, minlength=16).reshape(4, 4)


def _translate_valid_codons(seq: np.ndarray) -> list[str]:
    n_codons = len(seq) // 3
    out: list[str] = []
    for i in range(n_codons):
        tri = seq[3 * i : 3 * i + 3]
        if (tri < 4).all():
            code = int(tri[0]) * 16 + int(tri[1]) * 4 + int(tri[2])
            out.append(STANDARD_GENETIC_CODE[code])
        else:
            out.append("X")
    return out


def _codon_counts(seq: np.ndarray) -> np.ndarray:
    n_codons = len(seq) // 3
    counts = np.zeros(64, dtype=np.int64)
    for i in range(n_codons):
        tri = seq[3 * i : 3 * i + 3]
        if (tri < 4).all():
            code = int(tri[0]) * 16 + int(tri[1]) * 4 + int(tri[2])
            counts[code] += 1
    return counts


# ---------------------------------------------------------------------------
# 1. Local-block Markov surrogate
# ---------------------------------------------------------------------------
def test_local_block_markov_preserves_bimodal_gc_and_ns() -> None:
    rng = np.random.default_rng(101)
    block_bp = 5_000
    # Alternating AT-rich (25% GC) and GC-rich (75% GC) 5-kb blocks.
    p_at = np.array([0.375, 0.125, 0.125, 0.375])
    p_gc = np.array([0.125, 0.375, 0.375, 0.125])
    b0 = rng.choice(4, size=block_bp, p=p_at).astype(np.uint8)
    b1 = rng.choice(4, size=block_bp, p=p_gc).astype(np.uint8)
    b2 = rng.choice(4, size=block_bp, p=p_at).astype(np.uint8)
    b3 = rng.choice(4, size=block_bp, p=p_gc).astype(np.uint8)
    seq = np.concatenate([b0, b1, b2, b3])
    # Plant ambiguous positions inside blocks.
    n_pos = np.array([10, 2500, 5000, 5001, 12345, 19999])
    seq[n_pos] = BASE_INVALID
    corpus = corpus_from_sequences([seq], seq_ids=["chr1"], labels=[1], strata=[3])

    local_surr = generate_local_block_markov_surrogate(corpus, order=2, block_bp=block_bp, seed=7)
    global_surr = generate_local_block_markov_surrogate(corpus, order=2, block_bp=100_000, seed=7)

    assert local_surr.seq_ids == corpus.seq_ids
    assert local_surr.strand_mode == corpus.strand_mode
    np.testing.assert_array_equal(local_surr.offsets, corpus.offsets)
    np.testing.assert_array_equal(local_surr.labels, corpus.labels)
    np.testing.assert_array_equal(local_surr.strata, corpus.strata)

    # N positions preserved identically.
    s_loc = local_surr.seq_view(0)
    assert np.all(s_loc[n_pos] == BASE_INVALID)
    assert int(np.count_nonzero(s_loc == BASE_INVALID)) == len(n_pos)

    # Bimodal GC preserved locally, washed out globally.
    orig_gcs = [_gc_frac(seq[i * block_bp : (i + 1) * block_bp]) for i in range(4)]
    loc_gcs = [_gc_frac(s_loc[i * block_bp : (i + 1) * block_bp]) for i in range(4)]
    glob_seq = global_surr.seq_view(0)
    glob_gcs = [_gc_frac(glob_seq[i * block_bp : (i + 1) * block_bp]) for i in range(4)]

    assert np.max(np.abs(np.array(loc_gcs) - np.array(orig_gcs))) < 0.05
    assert (loc_gcs[1] - loc_gcs[0]) > 0.40
    assert (glob_gcs[1] - glob_gcs[0]) < 0.10


def test_local_block_markov_orders_and_edge_cases() -> None:
    rng = np.random.default_rng(202)
    # Strand-skewed block: A-rich on + strand in first half, T-rich in second half.
    half1 = rng.choice(4, size=3_000, p=[0.6, 0.1, 0.2, 0.1]).astype(np.uint8)
    half2 = rng.choice(4, size=3_000, p=[0.1, 0.2, 0.1, 0.6]).astype(np.uint8)
    seq = np.concatenate([half1, half2])
    corpus = corpus_from_sequences([seq, np.full(50, BASE_INVALID, dtype=np.uint8), np.array([0, 2], dtype=np.uint8)])

    for order in (0, 1, 9):
        s1 = generate_local_block_markov_surrogate(corpus, order=order, block_bp=3_000, seed=42)
        s2 = generate_local_block_markov_surrogate(corpus, order=order, block_bp=3_000, seed=42)
        np.testing.assert_array_equal(s1.concat_bases, s2.concat_bases)
        # Strand skew preserved in both blocks.
        v0 = s1.seq_view(0)
        assert float(np.mean(v0[:3_000] == 0)) > 0.45
        assert float(np.mean(v0[3_000:] == 3)) > 0.45
        # All-N sequence untouched.
        assert np.all(s1.seq_view(1) == BASE_INVALID)

    # Empty corpus.
    empty = Corpus(
        concat_bases=np.empty(0, dtype=np.uint8),
        offsets=np.array([0], dtype=np.int64),
        seq_ids=(),
    )
    empty_out = generate_local_block_markov_surrogate(empty, order=1, block_bp=100)
    assert empty_out.n_seqs == 0
    assert empty_out.total_bases == 0


# ---------------------------------------------------------------------------
# 2. Exact Altschul-Erickson dinucleotide shuffle
# ---------------------------------------------------------------------------
def test_dinucleotide_shuffle_exact_counts_and_endpoints() -> None:
    rng = np.random.default_rng(303)
    seq1 = rng.integers(0, 4, size=2_000, dtype=np.uint8)
    # Sequence with N splits and short segments.
    seq2 = rng.integers(0, 4, size=500, dtype=np.uint8)
    seq2[100:105] = BASE_INVALID
    seq2[106] = BASE_INVALID  # length-1 segment at index 105
    seq2[300] = BASE_INVALID
    # Extreme homopolymer run with single exit edge (tests rejection-free Wilson step).
    seq3 = np.concatenate([np.zeros(1_000, dtype=np.uint8), np.array([1, 2, 1, 0, 3], dtype=np.uint8)])
    # Short sequences.
    seq4 = np.array([2, 3], dtype=np.uint8)
    seq5 = np.array([1], dtype=np.uint8)

    corpus = corpus_from_sequences([seq1, seq2, seq3, seq4, seq5], labels=[0, 1, 0, 1, 0])
    shuf = generate_dinucleotide_shuffle(corpus, seed=11)
    shuf_same = generate_dinucleotide_shuffle(corpus, seed=11)
    np.testing.assert_array_equal(shuf.concat_bases, shuf_same.concat_bases)
    np.testing.assert_array_equal(shuf.labels, corpus.labels)

    for i in range(corpus.n_seqs):
        orig = corpus.seq_view(i)
        out = shuf.seq_view(i)
        assert len(out) == len(orig)
        np.testing.assert_array_equal(out == BASE_INVALID, orig == BASE_INVALID)
        np.testing.assert_array_equal(_dinuc_counts(out), _dinuc_counts(orig))
        # Check every maximal valid segment preserves exact first and last bases.
        valid = orig < 4
        start = None
        for idx in range(len(orig) + 1):
            is_v = idx < len(orig) and bool(valid[idx])
            if is_v and start is None:
                start = idx
            elif not is_v and start is not None:
                end = idx
                assert out[start] == orig[start]
                assert out[end - 1] == orig[end - 1]
                start = None

    # Actually scrambled on the long sequence (not identity).
    assert not np.array_equal(shuf.seq_view(0), corpus.seq_view(0))
    # Short sequences unchanged.
    np.testing.assert_array_equal(shuf.seq_view(3), seq4)
    np.testing.assert_array_equal(shuf.seq_view(4), seq5)


# ---------------------------------------------------------------------------
# 3. Synonymous codon shuffle
# ---------------------------------------------------------------------------
def test_synonymous_codon_shuffle_preserves_aa_codons_and_junctions() -> None:
    assert len(STANDARD_GENETIC_CODE) == 64
    assert len(CODON_TO_AA) == 64

    rng = np.random.default_rng(404)
    # Build a 400-codon CDS with strong junction-dinucleotide bias (GC-rich at 3rd->1st)
    # plus an ambiguous codon and a 2-bp trailing overhang.
    n_codons = 400
    cds_codons: list[int] = []
    # Alternate codons ending in C/G and starting in C/G where possible.
    pool = [c for c in range(64) if STANDARD_GENETIC_CODE[c] != "*"]
    biased_pool = [c for c in pool if (c & 0b11) in (1, 2) and ((c >> 4) & 0b11) in (1, 2)]
    for i in range(n_codons):
        if i % 3 == 0:
            cds_codons.append(int(rng.choice(biased_pool)))
        else:
            cds_codons.append(int(rng.choice(pool)))
    bases: list[int] = []
    for c in cds_codons:
        bases.extend([(c >> 4) & 0b11, (c >> 2) & 0b11, c & 0b11])
    seq = np.array(bases + [1, 3], dtype=np.uint8)  # trailing len % 3 == 2 overhang
    # Inject one ambiguous codon at codon index 50.
    seq[150] = BASE_INVALID
    seq[151] = 0
    seq[152] = 2

    corpus = corpus_from_sequences([seq], seq_ids=["cds1"], strand_mode="single")
    plain = generate_synonymous_codon_shuffle(corpus, preserve_junction_dinuc=False, seed=19)
    mcmc = generate_synonymous_codon_shuffle(
        corpus, preserve_junction_dinuc=True, n_mcmc_steps=4000, seed=19
    )

    orig_junc = codon_junction_dinuc_counts(seq)
    for out_corpus in (plain, mcmc):
        out = out_corpus.seq_view(0)
        assert len(out) == len(seq)
        # Trailing overhang & ambiguous codon untouched.
        np.testing.assert_array_equal(out[-2:], seq[-2:])
        np.testing.assert_array_equal(out[150:153], seq[150:153])
        # Exact amino-acid sequence preserved.
        assert _translate_valid_codons(out) == _translate_valid_codons(seq)
        # Exact per-sequence codon counts preserved.
        np.testing.assert_array_equal(_codon_counts(out), _codon_counts(seq))
        # Actually shuffled.
        assert not np.array_equal(out, seq)

    l1_plain = int(np.sum(np.abs(codon_junction_dinuc_counts(plain.seq_view(0)) - orig_junc)))
    l1_mcmc = int(np.sum(np.abs(codon_junction_dinuc_counts(mcmc.seq_view(0)) - orig_junc)))
    assert l1_plain > 10
    assert l1_mcmc <= 2
    assert l1_mcmc < l1_plain

    # Verify exact L1 == 0 is reached reliably on typical CDSs.
    l1_seeds = [
        int(
            np.sum(
                np.abs(
                    codon_junction_dinuc_counts(
                        generate_synonymous_codon_shuffle(
                            corpus, preserve_junction_dinuc=True, n_mcmc_steps=2000, seed=s
                        ).seq_view(0)
                    )
                    - orig_junc
                )
            )
        )
        for s in range(5)
    ]
    assert max(l1_seeds) <= 2
    assert min(l1_seeds) == 0


# ---------------------------------------------------------------------------
# 4. Importance-resampled spike-in
# ---------------------------------------------------------------------------
def test_importance_resampled_spike_in_monotonic_mean_score() -> None:
    rng = np.random.default_rng(505)
    n_seqs = 200
    seq_len = 80
    seqs = [rng.integers(0, 4, size=seq_len, dtype=np.uint8) for _ in range(n_seqs)]
    # Plant an N in one sequence to exercise N-in-gap filtering.
    seqs[0][10] = BASE_INVALID
    bg = corpus_from_sequences(seqs, strand_mode="single")
    mask = Mask((0, 2, 4))

    # Score windows containing (A=0, C=1, G=2) = 1, else 0.
    def score_fn(win_bases: np.ndarray) -> np.ndarray:
        assert win_bases.ndim == 2 and win_bases.shape[1] == mask.order
        assert win_bases.dtype == np.uint8
        return ((win_bases[:, 0] == 0) & (win_bases[:, 1] == 1) & (win_bases[:, 2] == 2)).astype(
            np.float64
        )

    def corpus_mean_score(c: Corpus) -> float:
        vals: list[float] = []
        for i in range(c.n_seqs):
            s = c.seq_view(i)
            n_starts = len(s) - mask.span + 1
            b0 = s[0:n_starts]
            b1 = s[2 : 2 + n_starts]
            b2 = s[4 : 4 + n_starts]
            valid = (b0 < 4) & (b1 < 4) & (b2 < 4)
            if valid.any():
                vals.append(float(np.mean((b0[valid] == 0) & (b1[valid] == 1) & (b2[valid] == 2))))
        return float(np.mean(vals))

    eps_list = [0.0, 20.0, 80.0, 200.0]
    means = []
    for eps in eps_list:
        rs = generate_importance_resampled_spike_in(bg, mask, score_fn, eps, seed=7)
        assert rs.n_seqs == bg.n_seqs
        assert rs.labels is None
        assert rs.strand_mode == bg.strand_mode
        means.append(corpus_mean_score(rs))

    assert means[0] < means[1] < means[2] <= means[3]
    assert means[-1] > means[0] * 1.5

    # Large epsilon stays numerically finite (no NaN / overflow).
    rs_big = generate_importance_resampled_spike_in(
        bg, mask, score_fn, 1e6, n_seqs=25, score_agg="sum", seed=3
    )
    assert rs_big.n_seqs == 25


# ---------------------------------------------------------------------------
# 5. Split-sample halves (DC-A7)
# ---------------------------------------------------------------------------
def test_split_corpus_halves_disjoint_and_balanced() -> None:
    rng = np.random.default_rng(606)
    seqs = [rng.integers(0, 4, size=10_000, dtype=np.uint8) for _ in range(20)]
    labels = np.array([0] * 10 + [1] * 10, dtype=np.int32)
    strata = np.arange(20, dtype=np.int32) % 4
    corpus = corpus_from_sequences(
        seqs, seq_ids=[f"s{i}" for i in range(20)], labels=labels, strata=strata
    )

    # By sequence.
    a_seq, b_seq = split_corpus_halves(corpus, by="sequence", seed=5)
    assert set(a_seq.seq_ids).isdisjoint(set(b_seq.seq_ids))
    assert set(a_seq.seq_ids) | set(b_seq.seq_ids) == set(corpus.seq_ids)
    assert a_seq.total_bases + b_seq.total_bases == corpus.total_bases
    assert a_seq.labels is not None and b_seq.labels is not None
    assert int(np.sum(a_seq.labels == 0)) == 5
    assert int(np.sum(a_seq.labels == 1)) == 5
    assert int(np.sum(b_seq.labels == 0)) == 5
    assert int(np.sum(b_seq.labels == 1)) == 5

    # By block.
    a_blk, b_blk = split_corpus_halves(corpus, by="block", block_bp=2_500, seed=5)
    assert set(a_blk.seq_ids).isdisjoint(set(b_blk.seq_ids))
    assert a_blk.total_bases + b_blk.total_bases == corpus.total_bases
    assert a_blk.labels is not None and b_blk.labels is not None
    assert int(np.sum(a_blk.labels == 0)) == 20
    assert int(np.sum(a_blk.labels == 1)) == 20
    assert int(np.sum(b_blk.labels == 0)) == 20
    assert int(np.sum(b_blk.labels == 1)) == 20


# ---------------------------------------------------------------------------
# 6. External lsgkm two-sample test (DC-F9)
# ---------------------------------------------------------------------------
def test_lsgkm_missing_binary_returns_unavailable() -> None:
    seqs = ["ACGTACGTACGTACGT"] * 10
    labels = [0] * 5 + [1] * 5
    corpus = corpus_from_sequences(seqs, labels=labels)
    res = lsgkm_two_sample_test(corpus, n_folds=2, n_perm=5, gkm_bin_dir="/nonexistent/gkm/bin")
    assert res["available"] is False
    assert res["backend"] == "lsgkm"


def test_lsgkm_live_planted_contrast_and_null() -> None:
    rng = np.random.default_rng(707)
    n_per_class = 30
    seq_len = 150
    motif = np.array([0, 1, 2, 3, 0, 1, 2, 3], dtype=np.uint8)  # ACGTACGT

    pos_seqs: list[np.ndarray] = []
    neg_seqs: list[np.ndarray] = []
    for _ in range(n_per_class):
        p = rng.integers(0, 4, size=seq_len, dtype=np.uint8)
        # Plant 3 copies of the motif per positive sequence.
        for start in (15, 65, 115):
            p[start : start + len(motif)] = motif
        pos_seqs.append(p)
        neg_seqs.append(rng.integers(0, 4, size=seq_len, dtype=np.uint8))

    labels = np.array([0] * n_per_class + [1] * n_per_class, dtype=np.int32)
    planted = corpus_from_sequences(neg_seqs + pos_seqs, labels=labels, strand_mode="both")

    res_sig = lsgkm_two_sample_test(planted, n_folds=5, n_perm=100, l=8, k=5, seed=0)
    if not res_sig["available"]:
        pytest.skip("lsgkm binaries not installed in this environment")
    assert res_sig["available"] is True
    assert float(res_sig["auc"]) > 0.75
    assert float(res_sig["p_value"]) < 0.05
    assert res_sig["perm_mode"] == "scores"

    # Clean null contrast.
    null_seqs = [rng.integers(0, 4, size=seq_len, dtype=np.uint8) for _ in range(2 * n_per_class)]
    null_corpus = corpus_from_sequences(null_seqs, labels=labels, strand_mode="both")
    res_null = lsgkm_two_sample_test(null_corpus, n_folds=5, n_perm=100, l=8, k=5, seed=1)
    assert res_null["available"] is True
    assert 0.20 <= float(res_null["auc"]) <= 0.80

    # Retrain permutation mode smoke check (small n_perm).
    res_retrain = lsgkm_two_sample_test(
        planted, n_folds=3, n_perm=2, l=8, k=5, seed=2, perm_mode="retrain"
    )
    assert res_retrain["available"] is True
    assert res_retrain["perm_mode"] == "retrain"
    assert float(res_retrain["auc"]) > 0.75
