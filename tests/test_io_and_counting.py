"""Tests for sequence I/O, CSR corpus packing, and sparse/contiguous k-mer counting."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pytest

from damask import counting, io as dio
from damask.counting import (
    count_contiguous_kmer_blocks,
    count_contiguous_kmers,
    count_mask,
    count_mask_blocks,
    count_masks,
    extract_sparse_seq_windows,
)
from damask.io import corpus_from_sequences, encode_sequence, load_corpus
from damask.masks import build_rc_word_perm, enumerate_masks, str_to_word_code
from damask.types import BASE_INVALID, Corpus, Mask


def _revcomp_str(seq: str) -> str:
    trans = str.maketrans("ACGTUacgtu", "TGCAAtgcaa")
    return seq.translate(trans)[::-1]


def _revcomp_encoded(arr: np.ndarray) -> np.ndarray:
    rev = arr[::-1].copy()
    valid = rev < 4
    rev[valid] = 3 - rev[valid]
    return rev


def _revcomp_corpus_single(corpus: Corpus) -> Corpus:
    seqs = [_revcomp_encoded(corpus.seq_view(i)) for i in range(corpus.n_seqs)]
    return corpus_from_sequences(seqs, seq_ids=corpus.seq_ids, strand_mode="single")


def _has_core(sym: str) -> bool:
    return counting._core is not None and hasattr(counting._core, sym)


# ---------------------------------------------------------------------------
# io.py tests
# ---------------------------------------------------------------------------
def test_encode_sequence_dna_rna_softmask_and_invalid() -> None:
    enc_up = encode_sequence("ACGTUacgtuNRX-!é", lowercase_policy="upper")
    expected_up = np.array(
        [0, 1, 2, 3, 3, 0, 1, 2, 3, 3, 255, 255, 255, 255, 255, 255],
        dtype=np.uint8,
    )
    assert enc_up.dtype == np.uint8
    assert enc_up.flags.c_contiguous
    assert np.array_equal(enc_up, expected_up)

    enc_mask = encode_sequence("ACGTUacgtuN", lowercase_policy="mask")
    expected_mask = np.array(
        [0, 1, 2, 3, 3, 255, 255, 255, 255, 255, 255],
        dtype=np.uint8,
    )
    assert np.array_equal(enc_mask, expected_mask)

    empty = encode_sequence("")
    assert empty.dtype == np.uint8 and len(empty) == 0

    with pytest.raises(ValueError):
        encode_sequence("ACGT", lowercase_policy="invalid")  # type: ignore[arg-type]


def test_corpus_from_sequences_trim_dedup_and_metadata() -> None:
    seqs = [
        "NNACGTAA",   # trimmed(2, 2) -> ACGT
        "GGACGTCC",   # trimmed(2, 2) -> ACGT (dup of #0)
        "TTacguAA",   # trimmed(2, 2) -> ACGT (dup of #0 under upper, unique under mask)
        "AACCCCGG",   # trimmed(2, 2) -> CCCC
        "short",      # trimmed(2, 2) -> o (len 1 -> invalid)
        "AA",         # trimmed(2, 2) -> empty
    ]
    labels = [1, 0, 1, 0, 1, 0]
    covs = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
    strata = [10, 20, 30, 40, 50, 60]

    c_up = corpus_from_sequences(
        seqs,
        seq_ids=[f"r{i}" for i in range(len(seqs))],
        strand_mode="both",
        lowercase_policy="upper",
        dedup_sequences=True,
        trim_5p=2,
        trim_3p=2,
        labels=labels,
        covariates=covs,
        strata=strata,
    )
    # Kept indices: 0 (ACGT), 3 (CCCC), 4 ([255]), 5 (empty)
    assert c_up.seq_ids == ("r0", "r3", "r4", "r5")
    assert list(c_up.lengths) == [4, 4, 1, 0]
    assert np.array_equal(c_up.seq_view(0), np.array([0, 1, 2, 3], dtype=np.uint8))
    assert np.array_equal(c_up.seq_view(1), np.array([1, 1, 1, 1], dtype=np.uint8))
    assert np.array_equal(c_up.seq_view(2), np.array([BASE_INVALID], dtype=np.uint8))
    assert len(c_up.seq_view(3)) == 0
    assert np.array_equal(c_up.labels, np.array([1, 0, 1, 0]))
    assert np.allclose(c_up.covariates, np.array([0.1, 0.4, 0.5, 0.6]))
    assert np.array_equal(c_up.strata, np.array([10, 40, 50, 60]))

    # Under lowercase_policy="mask", r2 becomes [255,255,255,255] -> distinct from r0
    c_mask = corpus_from_sequences(
        seqs,
        lowercase_policy="mask",
        dedup_sequences=True,
        trim_5p=2,
        trim_3p=2,
    )
    assert c_mask.n_seqs == 5
    assert np.all(c_mask.seq_view(1) == BASE_INVALID)

    # Empty corpus
    c_empty = corpus_from_sequences([])
    assert c_empty.n_seqs == 0 and c_empty.total_bases == 0
    assert np.array_equal(c_empty.offsets, np.array([0], dtype=np.int64))

    # Validation errors
    with pytest.raises(ValueError):
        corpus_from_sequences(["ACGT"], trim_5p=-1)
    with pytest.raises(ValueError):
        corpus_from_sequences(["ACGT"], seq_ids=["a", "b"])
    with pytest.raises(ValueError):
        corpus_from_sequences(["ACGT"], labels=[0, 1])


def test_load_corpus_fasta_fastq_gz_crlf_rna_softmask(tmp_path: Path) -> None:
    # Multi-line FASTA with CRLF, lowercase soft-masking, RNA U, and blank lines
    fa_path = tmp_path / "test.fa"
    fa_bytes = b">chr1 description here\r\nACGT\r\nacgu\r\n\r\n>chr2\r\nNNTTAA\r\n"
    fa_path.write_bytes(fa_bytes)

    fa_gz = tmp_path / "test.fasta.gz"
    with gzip.open(fa_gz, "wb") as gz:
        gz.write(fa_bytes)

    c_fa = load_corpus(fa_path, lowercase_policy="upper", strand_mode="single")
    c_fa_gz = load_corpus(fa_gz, lowercase_policy="upper", strand_mode="single")
    assert c_fa.seq_ids == ("chr1", "chr2")
    assert np.array_equal(c_fa.concat_bases, c_fa_gz.concat_bases)
    assert np.array_equal(c_fa.offsets, c_fa_gz.offsets)
    assert np.array_equal(c_fa.seq_view(0), np.array([0, 1, 2, 3, 0, 1, 2, 3], dtype=np.uint8))
    assert np.array_equal(c_fa.seq_view(1), np.array([255, 255, 3, 3, 0, 0], dtype=np.uint8))

    c_fa_masked = load_corpus(fa_path, lowercase_policy="mask")
    assert np.array_equal(
        c_fa_masked.seq_view(0),
        np.array([0, 1, 2, 3, 255, 255, 255, 255], dtype=np.uint8),
    )

    # FASTQ.gz with CRLF, RNA U, duplicate read, and adapters
    fq_gz = tmp_path / "reads.fastq.gz"
    fq_bytes = (
        b"@read1 lane=1\r\nAAUGCAUGTT\r\n+\r\nIIIIIIIIII\r\n"
        b"@read2 lane=1\r\nAAUGCAUGTT\r\n+read2\r\nIIIIIIIIII\r\n"
        b"@read3 lane=1\r\nAACCCCGGTT\r\n+\r\nIIIIIIIIII\r\n"
    )
    with gzip.open(fq_gz, "wb") as gz:
        gz.write(fq_bytes)

    c_fq = load_corpus(
        fq_gz,
        dedup_sequences=True,
        trim_5p=2,
        trim_3p=2,
        labels=[1, 1, 0],
    )
    assert c_fq.seq_ids == ("read1", "read3")
    assert np.array_equal(c_fq.labels, np.array([1, 0]))
    assert np.array_equal(c_fq.seq_view(0), encode_sequence("TGCATG"))
    assert np.array_equal(c_fq.seq_view(1), encode_sequence("CCCCGG"))

    # Multiple paths combined
    txt_path = tmp_path / "plain.txt"
    txt_path.write_text("ACGT\r\nTGCA\r\n", encoding="ascii")
    c_multi = load_corpus([fa_path, txt_path])
    assert c_multi.n_seqs == 4

    # Malformed FASTQ raises ValueError
    bad_fq = tmp_path / "bad.fq"
    bad_fq.write_text("@r1\nACGT\n+\nIII\n", encoding="ascii")
    with pytest.raises(ValueError):
        load_corpus(bad_fq)


# ---------------------------------------------------------------------------
# counting.py: N-in-gap, double-strand, span<=32, blocking, contiguous, CSR
# ---------------------------------------------------------------------------
@pytest.mark.parametrize("use_cpp", [False, True])
def test_n_in_gap_vs_n_in_mask_no_bit_corruption(use_cpp: bool) -> None:
    # Mask (0, 2, 4): positions 1 and 3 are gaps.
    # Place N (255 = 0xFF) in gaps to verify (b & 3) does NOT corrupt neighboring slots!
    mask = Mask((0, 2, 4))
    corpus = corpus_from_sequences(["ANCNG", "ACNTG", "ANCGN"], strand_mode="single")
    tbl = count_mask(corpus, mask, use_cpp=use_cpp)

    # Seq 0 "ANCNG": valid at t=0 -> (A, C, G) = (0, 1, 2)
    # Seq 1 "ACNTG": invalid at t=0 (offset 2 is N)
    # Seq 2 "ANCGN": invalid at t=0 (offset 4 is N)
    assert tbl.n_windows == 1
    assert tbl.n_loci == 1
    assert int(tbl.counts.sum()) == 1
    assert tbl.counts[0, 1, 2] == 1


@pytest.mark.parametrize("use_cpp", [False, True])
@pytest.mark.parametrize(
    "positions",
    [
        (0, 1),              # palindromic r=2
        (0, 2),              # palindromic gapped r=2
        (0, 1, 2),           # palindromic r=3 (odd!)
        (0, 2, 4),           # palindromic gapped r=3 (odd!)
        (0, 1, 3, 4),        # palindromic gapped r=4
        (0, 1, 3),           # asymmetric r=3
        (0, 1, 4),           # asymmetric r=3
        (0, 2, 5, 6),        # asymmetric r=4
        (0, 1, 3, 7, 10),    # asymmetric r=5
    ],
)
def test_double_strand_equivalence_palindromic_and_asymmetric(
    positions: tuple[int, ...],
    use_cpp: bool,
) -> None:
    rng = np.random.default_rng(42)
    alphabet = np.array(list("ACGT"))
    # Clean sequences (no Ns)
    clean_seqs = ["".join(rng.choice(alphabet, size=n)) for n in (120, 45, 7, 300)]
    c_both = corpus_from_sequences(clean_seqs, strand_mode="both")
    c_fwd = corpus_from_sequences(clean_seqs, strand_mode="single")
    c_rc = corpus_from_sequences([_revcomp_str(s) for s in clean_seqs], strand_mode="single")

    mask = Mask(positions)
    t_both = count_mask(c_both, mask, use_cpp=use_cpp)
    t_fwd = count_mask(c_fwd, mask, use_cpp=use_cpp)
    t_rc = count_mask(c_rc, mask, use_cpp=use_cpp)

    assert np.array_equal(t_both.counts, t_fwd.counts + t_rc.counts)
    assert t_both.n_windows == int(t_both.counts.sum())
    assert t_both.n_windows == 2 * t_both.n_loci
    assert t_both.n_loci == t_fwd.n_loci

    if mask.is_palindromic:
        rc_perm = build_rc_word_perm(mask.order)
        flat = t_both.counts.ravel()
        assert np.array_equal(flat, flat[rc_perm])

    # Now with frequent Ns (including Ns in gaps and mask offsets!)
    alphabet_n = np.array(list("ACGTN"))
    probs_n = [0.22, 0.22, 0.22, 0.22, 0.12]
    n_seqs = ["".join(rng.choice(alphabet_n, size=n, p=probs_n)) for n in (200, 60, 15, 5)]
    cn_both = corpus_from_sequences(n_seqs, strand_mode="both")
    cn_fwd = corpus_from_sequences(n_seqs, strand_mode="single")
    cn_rc = _revcomp_corpus_single(cn_fwd)

    tn_both = count_mask(cn_both, mask, use_cpp=use_cpp)
    tn_fwd = count_mask(cn_fwd, mask, use_cpp=use_cpp)
    tn_rc = count_mask(cn_rc, mask, use_cpp=use_cpp)

    assert np.array_equal(tn_both.counts, tn_fwd.counts + tn_rc.counts)
    assert tn_both.n_windows == int(tn_both.counts.sum())
    if mask.is_palindromic:
        assert tn_both.n_windows == 2 * tn_both.n_loci
    else:
        assert tn_both.n_loci <= tn_both.n_windows <= 2 * tn_both.n_loci
        assert tn_both.n_loci >= max(tn_fwd.n_loci, tn_rc.n_loci)


@pytest.mark.parametrize("use_cpp", [False, True])
def test_span_up_to_32_no_uint16_truncation(use_cpp: bool) -> None:
    # Span = 32: bitmask_1bit has bit 31 set (0x80000001), which would truncate in uint16!
    mask32 = Mask((0, 16, 31))
    assert mask32.span == 32
    assert mask32.bitmask_1bit > 0xFFFF

    # Sequence 0: valid at t=0, with Ns in gaps at offsets 15 and 17
    s0 = list("A" * 32)
    s0[0] = "A"
    s0[15] = "N"
    s0[16] = "C"
    s0[17] = "N"
    s0[31] = "G"
    # Sequence 1: N at offset 0 (bit 31 of n_bits!) -> INVALID at t=0
    s1 = list("A" * 32)
    s1[0] = "N"
    s1[16] = "C"
    s1[31] = "G"
    # Sequence 2: N at offset 16 (bit 15 of n_bits) -> INVALID at t=0
    s2 = list("A" * 32)
    s2[0] = "A"
    s2[16] = "N"
    s2[31] = "G"

    c_single = corpus_from_sequences(["".join(s0), "".join(s1), "".join(s2)], strand_mode="single")
    t_s = count_mask(c_single, mask32, use_cpp=use_cpp)
    assert t_s.n_windows == 1
    assert t_s.n_loci == 1
    assert t_s.counts[0, 1, 2] == 1

    # Also verify double-strand parity for span=32 asymmetric mask
    rng = np.random.default_rng(32)
    m_asym32 = Mask((0, 5, 20, 31))
    seqs = ["".join(rng.choice(list("ACGTN"), size=120, p=[0.23, 0.23, 0.23, 0.23, 0.08])) for _ in range(4)]
    cb = corpus_from_sequences(seqs, strand_mode="both")
    cf = corpus_from_sequences(seqs, strand_mode="single")
    cr = _revcomp_corpus_single(cf)
    tb = count_mask(cb, m_asym32, use_cpp=use_cpp)
    tf = count_mask(cf, m_asym32, use_cpp=use_cpp)
    tr = count_mask(cr, m_asym32, use_cpp=use_cpp)
    assert np.array_equal(tb.counts, tf.counts + tr.counts)
    assert tb.n_windows == int(tb.counts.sum())


@pytest.mark.parametrize("use_cpp", [False, True])
@pytest.mark.parametrize("strand_mode", ["single", "both"])
def test_macro_blocking_invariants_chunk_and_sequence(
    strand_mode: str,
    use_cpp: bool,
) -> None:
    rng = np.random.default_rng(101)
    seqs = [
        "".join(rng.choice(list("ACGTN"), size=sz, p=[0.23, 0.23, 0.23, 0.23, 0.08]))
        for sz in [3, 50, 230, 125, 19]
    ]
    corpus = corpus_from_sequences(seqs, strand_mode=strand_mode)  # type: ignore[arg-type]

    for mask in (Mask((0, 1, 2)), Mask((0, 1, 3)), Mask((0, 2, 4, 6))):
        full = count_mask(corpus, mask, use_cpp=use_cpp)

        # 1. Chunk mode within max_blocks
        bt_chunk = count_mask_blocks(
            corpus, mask, block_size=40, max_blocks=256, block_unit="chunk", use_cpp=use_cpp
        )
        assert bt_chunk.block_unit == "chunk"
        assert bt_chunk.strand_mode == strand_mode
        assert bt_chunk.n_loci == full.n_loci
        assert np.array_equal(bt_chunk.total_counts(), full.counts)
        assert np.array_equal(
            bt_chunk.block_windows,
            bt_chunk.block_counts.reshape(bt_chunk.n_blocks, -1).sum(axis=1, dtype=np.int64),
        )
        assert int(bt_chunk.block_windows.sum()) == full.n_windows

        # 2. Chunk mode capped at max_blocks -> macro_block
        bt_chunk_cap = count_mask_blocks(
            corpus, mask, block_size=20, max_blocks=4, block_unit="chunk", use_cpp=use_cpp
        )
        assert bt_chunk_cap.block_unit == "macro_block"
        assert bt_chunk_cap.n_blocks == 4
        assert bt_chunk_cap.n_loci == full.n_loci
        assert np.array_equal(bt_chunk_cap.total_counts(), full.counts)
        assert np.array_equal(
            bt_chunk_cap.block_windows,
            bt_chunk_cap.block_counts.reshape(bt_chunk_cap.n_blocks, -1).sum(axis=1, dtype=np.int64),
        )

        # 3. Sequence mode within max_blocks
        bt_seq = count_mask_blocks(
            corpus, mask, max_blocks=256, block_unit="sequence", use_cpp=use_cpp
        )
        assert bt_seq.block_unit == "sequence"
        assert bt_seq.n_blocks == corpus.n_seqs
        assert bt_seq.block_windows[0] == 0  # seq 0 has len 3 (if span > 3) or >=0
        assert bt_seq.n_loci == full.n_loci
        assert np.array_equal(bt_seq.total_counts(), full.counts)

        # 4. Sequence mode exceeding max_blocks -> balanced macro_block
        many_seqs = [
            "".join(rng.choice(list("ACGT"), size=30)) for _ in range(45)
        ]
        c_many = corpus_from_sequences(many_seqs, strand_mode=strand_mode)  # type: ignore[arg-type]
        full_many = count_mask(c_many, mask, use_cpp=use_cpp)
        bt_macro = count_mask_blocks(
            c_many, mask, max_blocks=8, block_unit="sequence", use_cpp=use_cpp
        )
        assert bt_macro.block_unit == "macro_block"
        assert bt_macro.n_blocks == 8
        assert bt_macro.n_loci == full_many.n_loci
        assert np.array_equal(bt_macro.total_counts(), full_many.counts)
        assert np.all(bt_macro.block_windows > 0)

    # Empty corpus edge case
    c_empty = corpus_from_sequences([], strand_mode=strand_mode)  # type: ignore[arg-type]
    bt_empty = count_mask_blocks(c_empty, Mask((0, 1)), use_cpp=use_cpp)
    assert bt_empty.n_blocks == 0 and bt_empty.n_loci == 0
    assert bt_empty.block_counts.shape == (0, 4, 4)
    assert bt_empty.block_windows.shape == (0,)


@pytest.mark.parametrize("use_cpp", [False, True])
def test_contiguous_kmers_and_blocks(use_cpp: bool) -> None:
    rng = np.random.default_rng(77)
    seqs = [
        "".join(rng.choice(list("ACGTN"), size=sz, p=[0.24, 0.24, 0.24, 0.24, 0.04]))
        for sz in [1, 15, 180, 95]
    ]
    c_both = corpus_from_sequences(seqs, strand_mode="both")

    for k in (1, 2, 3, 4):
        for sm in (None, "single", "both"):
            eff_sm = "both" if sm is None else sm
            arr = count_contiguous_kmers(c_both, k, strand_mode=sm, use_cpp=use_cpp)
            assert arr.dtype == np.int64
            assert arr.shape == (4,) * k

            if k >= 2:
                c_ref = corpus_from_sequences(seqs, strand_mode=eff_sm)  # type: ignore[arg-type]
                ref = count_mask(c_ref, Mask(tuple(range(k))), use_cpp=False)
                assert np.array_equal(arr, ref.counts)
            else:
                valid_bases = c_both.concat_bases[c_both.concat_bases < 4]
                fwd1 = np.bincount(valid_bases, minlength=4)
                expected1 = fwd1 + fwd1[::-1] if eff_sm == "both" else fwd1
                assert np.array_equal(arr, expected1)

            blk = count_contiguous_kmer_blocks(
                c_both, k, block_size=35, max_blocks=5, strand_mode=sm, use_cpp=use_cpp
            )
            assert blk.dtype == np.int32
            assert blk.shape[1:] == (4,) * k
            assert blk.shape[0] <= 5
            assert np.array_equal(blk.sum(axis=0, dtype=np.int64), arr)


@pytest.mark.parametrize("use_cpp", [False, True])
@pytest.mark.parametrize("strand_mode", ["single", "both"])
def test_extract_sparse_seq_windows_csr_invariants(
    strand_mode: str,
    use_cpp: bool,
) -> None:
    rng = np.random.default_rng(55)
    seqs = [
        "".join(rng.choice(list("ACGTN"), size=sz, p=[0.22, 0.22, 0.22, 0.22, 0.12]))
        for sz in [0, 3, 25, 60, 12]
    ]
    corpus = corpus_from_sequences(seqs, strand_mode=strand_mode)  # type: ignore[arg-type]

    for mask in (Mask((0, 1)), Mask((0, 2, 4)), Mask((0, 1, 3, 5))):
        seq_off, codes = extract_sparse_seq_windows(corpus, mask, use_cpp=use_cpp)
        assert seq_off.dtype == np.int64
        assert seq_off.shape == (corpus.n_seqs + 1,)
        assert seq_off[0] == 0
        assert seq_off[-1] == len(codes)
        assert codes.dtype == np.uint16

        full = count_mask(corpus, mask, use_cpp=use_cpp)
        assert len(codes) == full.n_windows
        bc = np.bincount(codes, minlength=4 ** mask.order).reshape((4,) * mask.order)
        assert np.array_equal(bc, full.counts)

        # Verify every individual sequence slice matches count_mask on that sequence alone
        for i in range(corpus.n_seqs):
            sub_c = corpus_from_sequences([corpus.seq_view(i)], strand_mode=strand_mode)  # type: ignore[arg-type]
            sub_t = count_mask(sub_c, mask, use_cpp=False)
            sl = codes[seq_off[i] : seq_off[i + 1]]
            sub_bc = np.bincount(sl, minlength=4 ** mask.order).reshape((4,) * mask.order)
            assert np.array_equal(sub_bc, sub_t.counts)

    # Order 9 -> uint32 word_codes
    m9 = Mask(tuple(range(9)))
    c9 = corpus_from_sequences(["ACGTACGTACGTA"], strand_mode=strand_mode)  # type: ignore[arg-type]
    off9, codes9 = extract_sparse_seq_windows(c9, m9, use_cpp=use_cpp)
    assert codes9.dtype == np.uint32
    assert off9[-1] == len(codes9)
    assert int(codes9[0]) == str_to_word_code("ACGTACGTA")


def test_count_masks_batch_and_empty() -> None:
    rng = np.random.default_rng(19)
    seqs = [
        "".join(rng.choice(list("ACGTN"), size=sz, p=[0.23, 0.23, 0.23, 0.23, 0.08]))
        for sz in [2, 8, 120, 400]
    ]
    corpus = corpus_from_sequences(seqs, strand_mode="both")
    assert count_masks(corpus, []) == []

    masks = enumerate_masks(6, (2, 3, 4))
    batch = count_masks(corpus, masks, use_cpp=True)
    assert len(batch) == len(masks)
    for m, tbl in zip(masks, batch):
        ref = count_mask(corpus, m, use_cpp=False)
        assert np.array_equal(tbl.counts, ref.counts)
        assert tbl.n_windows == ref.n_windows
        assert tbl.n_loci == ref.n_loci


# ---------------------------------------------------------------------------
# Conditional C++ vs NumPy exact 0-error parity tests (active once linked)
# ---------------------------------------------------------------------------
@pytest.mark.skipif(not _has_core("count_mask"), reason="damask._core count kernels not yet linked")
@pytest.mark.parametrize("strand_mode", ["single", "both"])
def test_cpp_vs_numpy_exact_parity_all_kernels(strand_mode: str) -> None:
    rng = np.random.default_rng(2026)
    seqs = [
        "".join(rng.choice(list("ACGTN"), size=sz, p=[0.23, 0.23, 0.23, 0.23, 0.08]))
        for sz in [0, 2, 5, 11, 12, 33, 500, 100_000]
    ]
    corpus = corpus_from_sequences(seqs, strand_mode=strand_mode)  # type: ignore[arg-type]

    test_masks = [
        Mask((0, 1)),
        Mask((0, 2, 4)),
        Mask((0, 1, 3)),
        Mask((0, 2, 5, 7)),
        Mask((0, 1, 4, 8, 11)),
        Mask((0, 15, 31)),
    ]
    for m in test_masks:
        t_cpp = count_mask(corpus, m, use_cpp=True)
        t_py = count_mask(corpus, m, use_cpp=False)
        assert np.array_equal(t_cpp.counts, t_py.counts)
        assert t_cpp.n_windows == t_py.n_windows
        assert t_cpp.n_loci == t_py.n_loci

        b_cpp = count_mask_blocks(corpus, m, block_size=12_000, max_blocks=16, use_cpp=True)
        b_py = count_mask_blocks(corpus, m, block_size=12_000, max_blocks=16, use_cpp=False)
        assert np.array_equal(b_cpp.block_counts, b_py.block_counts)
        assert np.array_equal(b_cpp.block_windows, b_py.block_windows)
        assert b_cpp.n_loci == b_py.n_loci
        assert b_cpp.block_unit == b_py.block_unit

        off_c, w_c = extract_sparse_seq_windows(corpus, m, use_cpp=True)
        off_p, w_p = extract_sparse_seq_windows(corpus, m, use_cpp=False)
        assert np.array_equal(off_c, off_p)
        assert np.array_equal(w_c, w_p)

    # Batch direct vs w-mer tree vs NumPy exact 0-error parity (including Ns and short seqs!)
    tree_masks = enumerate_masks(8, (2, 3, 4))
    res_direct = count_masks(corpus, tree_masks, use_cpp=True, _cpp_method="direct")
    res_tree = count_masks(corpus, tree_masks, use_cpp=True, _cpp_method="tree")
    for m, rd, rt in zip(tree_masks, res_direct, res_tree):
        rp = count_mask(corpus, m, use_cpp=False)
        assert np.array_equal(rd.counts, rp.counts)
        assert np.array_equal(rt.counts, rp.counts)
        assert rd.n_windows == rp.n_windows and rt.n_windows == rp.n_windows
        assert rd.n_loci == rp.n_loci and rt.n_loci == rp.n_loci

    # Contiguous k-mers and blocks
    for k in (1, 2, 3, 5):
        kc = count_contiguous_kmers(corpus, k, use_cpp=True)
        kp = count_contiguous_kmers(corpus, k, use_cpp=False)
        assert np.array_equal(kc, kp)

        kbc = count_contiguous_kmer_blocks(corpus, k, block_size=15_000, max_blocks=12, use_cpp=True)
        kbp = count_contiguous_kmer_blocks(corpus, k, block_size=15_000, max_blocks=12, use_cpp=False)
        assert np.array_equal(kbc, kbp)


def test_contiguous_kmer_blocks_int32_overflow_guard(monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify NumPy fallback rejects int32 overflow identically to C++."""
    corpus = corpus_from_sequences(["AAAA"], strand_mode="single")
    real_bincount = np.bincount

    def _huge_bincount(x: np.ndarray, *args: object, **kwargs: object) -> np.ndarray:
        out = real_bincount(x, *args, **kwargs)
        out[0] = np.iinfo(np.int32).max + 1
        return out

    monkeypatch.setattr(counting.np, "bincount", _huge_bincount)
    with pytest.raises(OverflowError):
        count_contiguous_kmer_blocks(corpus, 1, block_size=10, use_cpp=False)
