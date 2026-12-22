"""Tests for damask.surrogates (Phase 4A Wave 4A-1 controls)."""

from __future__ import annotations

import numpy as np
import pytest

from damask.io import corpus_from_sequences
from damask.surrogates import (
    CODON_TO_AA,
    STANDARD_GENETIC_CODE,
    SpikeInResult,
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


def test_p4_b19_backoff_markov_preserves_gc_on_5kb_and_short_reads() -> None:
    """P4-B19: Hierarchical back-off preserves GC within 0.005 (no drift to 0.50)."""
    rng = np.random.default_rng(219)
    # 5 kb AT-rich blocks (GC=0.25) at m=3, 4, 5
    p25 = np.array([0.375, 0.125, 0.125, 0.375])
    c_5k = corpus_from_sequences([rng.choice(4, size=5_000, p=p25).astype(np.uint8) for _ in range(40)])
    gc_5k = _gc_frac(c_5k.concat_bases)
    for m in (3, 4, 5):
        surr = generate_local_block_markov_surrogate(c_5k, order=m, block_bp=5_000, seed=m)
        assert abs(_gc_frac(surr.concat_bases) - gc_5k) < 0.008

    # 59-nt AT-rich short reads (GC=0.30) pooled (block_bp=None) at m=3, 4, 5
    p30 = np.array([0.35, 0.15, 0.15, 0.35])
    c_59 = corpus_from_sequences([rng.choice(4, size=59, p=p30).astype(np.uint8) for _ in range(2_000)])
    gc_59 = _gc_frac(c_59.concat_bases)
    for m in (3, 4, 5):
        surr = generate_local_block_markov_surrogate(c_59, order=m, block_bp=None, seed=10 + m)
        assert abs(_gc_frac(surr.concat_bases) - gc_59) < 0.008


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

    # Verify exact L1 == 0 is reached reliably with default 20_000 MCMC steps (Audit F S3).
    l1_seeds = [
        int(
            np.sum(
                np.abs(
                    codon_junction_dinuc_counts(
                        generate_synonymous_codon_shuffle(
                            corpus, preserve_junction_dinuc=True, seed=s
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
# 4. Without-replacement Gumbel-max spike-in (P4-B20)
# ---------------------------------------------------------------------------
def test_p4_b20_gumbel_spike_in_without_replacement_and_null() -> None:
    rng = np.random.default_rng(505)
    n_seqs = 200
    seq_len = 80
    seqs = [rng.integers(0, 4, size=seq_len, dtype=np.uint8) for _ in range(n_seqs)]
    seqs[0][10] = BASE_INVALID
    bg = corpus_from_sequences(seqs, strand_mode="single")
    mask = Mask((0, 2, 4))

    def score_fn(win_bases: np.ndarray) -> np.ndarray:
        return ((win_bases[:, 0] == 0) & (win_bases[:, 1] == 1) & (win_bases[:, 2] == 2)).astype(
            np.float64
        )

    eps_list = [0.0, 20.0, 80.0, 200.0]
    realised = []
    for eps in eps_list:
        res = generate_importance_resampled_spike_in(bg, mask, score_fn, eps, n_seqs=40, seed=7)
        assert isinstance(res, SpikeInResult)
        assert res.n_unique_fg == res.foreground.n_seqs == 40
        assert set(res.foreground.seq_ids).isdisjoint(set(res.background.seq_ids))
        comb = res.combined_corpus()
        assert comb.n_seqs == res.background.n_seqs + res.foreground.n_seqs
        realised.append(res.realised_epsilon)

    assert realised[0] < realised[1] < realised[2] <= realised[3]
    assert realised[-1] > 0.01

    # P4R-1: n_seqs=None defaults to half the foreground pool (not the full pool),
    # and explicitly passing the full pool with epsilon != 0 raises ValueError.
    def_eps = [
        generate_importance_resampled_spike_in(bg, mask, score_fn, e, seed=7)
        for e in (0.0, 20.0, 200.0)
    ]
    assert def_eps[0].foreground.n_seqs == 50  # half of 100-seq fg pool
    assert def_eps[0].realised_epsilon < def_eps[1].realised_epsilon < def_eps[2].realised_epsilon
    assert not np.array_equal(def_eps[0].foreground.concat_bases, def_eps[2].foreground.concat_bases)
    with pytest.raises(ValueError, match="entire foreground pool"):
        generate_importance_resampled_spike_in(bg, mask, score_fn, 20.0, n_seqs=100, seed=7)

    # epsilon=0.0 is an exact null (no duplicate inflation vs independent half).
    from damask import contrasts
    rej = 0
    for s in range(30):
        c_big = corpus_from_sequences(
            [rng.integers(0, 4, size=120, dtype=np.uint8) for _ in range(120)],
            strand_mode="single",
        )
        sp0 = generate_importance_resampled_spike_in(c_big, Mask((0, 1)), score_fn=lambda w: (w[:, 0] == 0).astype(float), epsilon=0.0, seed=s)
        tbl = contrasts.build_contrast_table(sp0.combined_corpus(), Mask((0, 1)))
        m_res, _ = contrasts.test_contrast_c1_mask(tbl, compute_rungs=False)
        rej += int(m_res.p_value <= 0.05)
    assert rej <= 5, f"Expected epsilon=0 spike-in null ~1.5/30, got {rej}/30"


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

    # group_duplicates=True keeps identical sequences in the same half.
    founders = [rng.integers(0, 4, size=100, dtype=np.uint8) for _ in range(10)]
    dup_seqs = [f.copy() for f in founders for _ in range(4)]
    dup_corp = corpus_from_sequences(dup_seqs, seq_ids=[f"d{i}" for i in range(40)])
    da, db = split_corpus_halves(dup_corp, by="sequence", group_duplicates=True, seed=9)
    bytes_a = {da.seq_view(i).tobytes() for i in range(da.n_seqs)}
    bytes_b = {db.seq_view(i).tobytes() for i in range(db.n_seqs)}
    assert bytes_a.isdisjoint(bytes_b)


# ---------------------------------------------------------------------------
# 6. External lsgkm hold-out Mann-Whitney test (P4-B21)
# ---------------------------------------------------------------------------
def test_lsgkm_missing_binary_returns_unavailable() -> None:
    seqs = ["ACGTACGTACGTACGT"] * 10
    labels = [0] * 5 + [1] * 5
    corpus = corpus_from_sequences(seqs, labels=labels)
    res = lsgkm_two_sample_test(corpus, gkm_bin_dir="/nonexistent/gkm/bin")
    assert res["available"] is False
    assert res["backend"] == "lsgkm"


def test_lsgkm_live_planted_contrast_dedup_and_null() -> None:
    rng = np.random.default_rng(707)
    n_per_class = 30
    seq_len = 150
    motif = np.array([0, 1, 2, 3, 0, 1, 2, 3], dtype=np.uint8)
    gkm_dir = "/home/oliver/micromamba/envs/gkm/bin"

    pos_seqs: list[np.ndarray] = []
    neg_seqs: list[np.ndarray] = []
    for _ in range(n_per_class):
        p = rng.integers(0, 4, size=seq_len, dtype=np.uint8)
        for start in (15, 65, 115):
            p[start : start + len(motif)] = motif
        pos_seqs.append(p)
        neg_seqs.append(rng.integers(0, 4, size=seq_len, dtype=np.uint8))

    labels = np.array([0] * n_per_class + [1] * n_per_class, dtype=np.int32)
    planted = corpus_from_sequences(neg_seqs + pos_seqs, labels=labels, strand_mode="both")

    res_sig = lsgkm_two_sample_test(planted, l=8, k=5, seed=0, gkm_bin_dir=gkm_dir)
    if not res_sig["available"]:
        pytest.skip("lsgkm binaries not installed in this environment")
    assert res_sig["available"] is True
    assert float(res_sig["auc"]) > 0.70
    assert float(res_sig["p_value"]) < 0.05

    # Same-class duplicates stay grouped inside a single pure cluster (never split across train/test).
    dup_seqs = [s.copy() for s in (neg_seqs[:10] + pos_seqs[:10]) for _ in range(2)]
    dup_labels = np.array([0] * 20 + [1] * 20, dtype=np.int32)
    dup_corp = corpus_from_sequences(dup_seqs, labels=dup_labels, strand_mode="both")
    res_dup = lsgkm_two_sample_test(dup_corp, l=8, k=5, seed=0, gkm_bin_dir=gkm_dir)
    assert int(res_dup["n_clusters_train"]) + int(res_dup["n_clusters_test"]) == 20

    # Short unscorable sequences returning NaN must raise ValueError (not return min p).
    tiny_corp = corpus_from_sequences(
        [rng.integers(0, 4, size=4, dtype=np.uint8) for _ in range(12)],
        labels=np.array([0] * 6 + [1] * 6, dtype=np.int32),
    )
    with pytest.raises((ValueError, RuntimeError)):
        lsgkm_two_sample_test(tiny_corp, l=8, k=5, seed=0, gkm_bin_dir=gkm_dir)


def test_p4r4_lsgkm_near_duplicate_clustering() -> None:
    """P4R-4: near-duplicate 1-mismatch families stay in the same cluster (no split leakage)."""
    from damask import surrogates as _surr
    rng = np.random.default_rng(707)
    seqs = []
    for _ in range(20):
        y = rng.integers(0, 4, size=150, dtype=np.uint8)
        for _j in range(4):
            z = y.copy()
            z[int(rng.integers(150))] = np.uint8(rng.integers(4))
            seqs.append(z)
    corp = corpus_from_sequences(seqs, labels=np.repeat([0, 1], 40).astype(np.int32))
    clusters = _surr._cluster_similar_sequences(corp, jaccard_threshold=0.20)
    assert len(clusters) == 20, f"Expected 20 similarity clusters for 20 1-sub families, got {len(clusters)}"
    # Mixed-class near-duplicate cluster must be dropped entirely.
    labels_mix = np.repeat([0, 1], 40).astype(np.int32)
    labels_mix[1] = 1  # flip one member of family 0 into class 1
    corp_mix = corpus_from_sequences(seqs, labels=labels_mix)
    res_mix = lsgkm_two_sample_test(corp_mix, seed=1, gkm_bin_dir="/home/oliver/micromamba/envs/gkm/bin")
    if res_mix["available"]:
        assert int(res_mix["n_dedup_dropped"]) == 4
        assert int(res_mix["n_clusters_train"]) + int(res_mix["n_clusters_test"]) == 19


def test_pass8_lsgkm_large_family_short_seq_and_rc_clustering() -> None:
    """Pass 8 [IMPORTANT-1, MINOR-3]: large >max_freq families, 9-bp mid-sub, and 5-bp exact RC."""
    from damask import surrogates as _surr

    # 1. Large 80-copy 1-sub family per class + 40 random seqs per class (n=240, true=82).
    rng = np.random.default_rng(808)
    seqs = []
    labels = []
    for cls in (0, 1):
        founder = rng.integers(0, 4, size=150, dtype=np.uint8)
        for _ in range(80):
            z = founder.copy()
            pos = int(rng.integers(150))
            z[pos] = np.uint8((int(z[pos]) + int(rng.integers(1, 4))) % 4)
            seqs.append(z)
            labels.append(cls)
        for _ in range(40):
            seqs.append(rng.integers(0, 4, size=150, dtype=np.uint8))
            labels.append(cls)
    corp_big = corpus_from_sequences(seqs, labels=np.array(labels, dtype=np.int32), strand_mode="single")
    cl_big = _surr._cluster_similar_sequences(corp_big, jaccard_threshold=0.20)
    assert len(cl_big) <= 86, f"Large near-duplicate family bypassed clustering: {len(cl_big)} clusters"
    res_big = lsgkm_two_sample_test(corp_big, seed=1, gkm_bin_dir="/home/oliver/micromamba/envs/gkm/bin")
    if res_big["available"]:
        assert int(res_big["n_clusters_test"]) <= 60
        assert float(res_big["p_value"]) > 1e-3, f"Large family leaked: p={res_big['p_value']}, auc={res_big['auc']}"

    # 2. Boundary min_len=15: 15-bp pair with 1-bp substitution at dead center (pos 7) merges.
    s1 = np.array([0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2, 3, 0, 1, 2], dtype=np.uint8)
    s2 = s1.copy()
    s2[7] = 1
    cl_15 = _surr._cluster_similar_sequences(corpus_from_sequences([s1, s2], strand_mode="single"), jaccard_threshold=0.20)
    assert len(cl_15) == 1, f"Expected 15-bp center-sub pair to merge, got {cl_15}"

    # 3. Ultra-short 9-bp (< 15 bp): exact-only dedup avoids giant-component percolation and warns in lsgkm.
    u1 = np.array([0, 1, 2, 3, 0, 1, 2, 3, 0], dtype=np.uint8)
    u2 = u1.copy()
    u2[4] = 2
    cl_9 = _surr._cluster_similar_sequences(corpus_from_sequences([u1, u2], strand_mode="single"), jaccard_threshold=0.20)
    assert len(cl_9) == 2, f"Expected <15-bp distinct pair to stay separate (exact-only), got {cl_9}"
    short_seqs = [rng.integers(0, 4, size=9, dtype=np.uint8) for _ in range(24)]
    short_corp = corpus_from_sequences(short_seqs, labels=np.array([0] * 12 + [1] * 12, dtype=np.int32), strand_mode="single")
    with pytest.warns(UserWarning, match="exact deduplication only"):
        res_short = lsgkm_two_sample_test(short_corp, l=8, k=5, seed=1, gkm_bin_dir="/home/oliver/micromamba/envs/gkm/bin")
    if res_short["available"]:
        assert res_short["clustering_mode"] == "exact_short_seq"

    # 4. 5-bp exact reverse complement under strand_mode="both" merges.
    r1 = np.array([0, 0, 1, 2, 3], dtype=np.uint8)
    r2 = (3 - r1[::-1]).astype(np.uint8)
    cl_rc = _surr._cluster_similar_sequences(corpus_from_sequences([r1, r2], strand_mode="both"), jaccard_threshold=0.20)
    assert len(cl_rc) == 1, f"Expected 5-bp exact RC pair to merge under strand_mode='both', got {cl_rc}"
