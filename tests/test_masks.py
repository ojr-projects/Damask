"""Unit tests for Phase-0 contracts, masks, bitmask alignment, orbits, and C++ core smoke."""

from __future__ import annotations

import math

import numpy as np
import pytest

import damask
from damask.masks import (
    build_canonical_mask_map,
    build_rc_word_perm,
    enumerate_masks,
    family_size,
    format_sparse_word,
    palindromic_sym_df,
    str_to_word_code,
    tuple_to_word_code,
    word_code_to_str,
    word_code_to_tuple,
)
from damask.types import (
    BASE_INVALID,
    BlockCountTables,
    Corpus,
    Mask,
    MaskCountTable,
    MaxTAccumulator,
    ScanConfig,
    WordScanTable,
)


def _pext_ref(val: int, mask: int) -> int:
    """Pure-Python reference for BMI2 _pext_u64."""
    out = 0
    out_bit = 0
    while mask:
        lsb = mask & -mask
        if val & lsb:
            out |= 1 << out_bit
        mask ^= lsb
        out_bit += 1
    return out


def test_mask_counts_and_family_sizes() -> None:
    for w in range(2, 14):
        for r in range(2, min(7, w + 1)):
            masks = enumerate_masks(w, (r,))
            assert len(masks) == math.comb(w - 1, r - 1)
            for m in masks:
                assert m.positions[0] == 0
                assert m.order == r
                assert m.span <= w
                assert m.gaps == m.span - m.order

    # Proposal §6 exact single-strand family sizes
    assert family_size(12, (2, 3, 4, 5), strand_mode="single") == 383_856
    assert family_size(13, (2, 3, 4, 5), strand_mode="single") == 567_616

    # Double-strand family must be strictly smaller than single-strand and >= half
    for w in (6, 12, 13):
        single = family_size(w, (2, 3, 4, 5), strand_mode="single")
        both = family_size(w, (2, 3, 4, 5), strand_mode="both")
        assert single / 2 <= both < single


def test_msb_first_bitmask_matches_c_order() -> None:
    """Verify sliding-window left-shift + bitmask_2bit matches tuple_to_word_code / C-order."""
    rng = np.random.default_rng(7)
    seq = rng.integers(0, 4, size=100, dtype=np.uint8)
    for positions in ((0, 1), (0, 2), (0, 1, 3), (0, 2, 4, 5), (0, 3, 7, 9, 11)):
        mask = Mask(positions)
        m2 = mask.bitmask_2bit
        m1 = mask.bitmask_1bit
        for t in range(len(seq) - mask.span + 1):
            w_bits = 0
            n_bits = 0
            for j in range(mask.span):
                b = int(seq[t + j])
                w_bits = (w_bits << 2) | b
                n_bits = (n_bits << 1) | int(b >= 4)
            extracted = _pext_ref(w_bits, m2)
            expected_tuple = tuple(int(seq[t + p]) for p in mask.positions)
            assert extracted == tuple_to_word_code(expected_tuple)
            assert word_code_to_tuple(extracted, mask.order) == expected_tuple
            assert (n_bits & m1) == 0

            # C-order flat index parity on shape (4,)*r
            arr = np.arange(4 ** mask.order).reshape((4,) * mask.order)
            assert arr[expected_tuple] == extracted


def test_bitmask_1bit_n_in_gap_vs_mask() -> None:
    mask = Mask((0, 2, 4))
    m1 = mask.bitmask_1bit
    # Gap at offset 1 is invalid -> masked window still valid
    seq_gap = np.array([0, BASE_INVALID, 1, BASE_INVALID, 2], dtype=np.uint8)
    n_bits = 0
    for b in seq_gap:
        n_bits = (n_bits << 1) | int(b >= 4)
    assert (n_bits & m1) == 0
    # Mask offset 2 is invalid -> masked window invalid
    seq_hit = np.array([0, 1, BASE_INVALID, 1, 2], dtype=np.uint8)
    n_bits_hit = 0
    for b in seq_hit:
        n_bits_hit = (n_bits_hit << 1) | int(b >= 4)
    assert (n_bits_hit & m1) != 0


def test_palindromic_and_orbit_invariants() -> None:
    # Both odd and even r palindromic masks
    for pos in ((0, 1), (0, 2), (0, 1, 2), (0, 2, 4), (0, 1, 3, 4), (0, 1, 2, 3, 4)):
        assert Mask(pos).is_palindromic
    for pos in ((0, 1, 3), (0, 1, 4), (0, 1, 2, 4)):
        m = Mask(pos)
        assert not m.is_palindromic
        assert m.mirror().mirror() == m

    assert Mask((0, 1, 3)).mirror() == Mask((0, 2, 3))
    assert palindromic_sym_df(2) == 6
    assert palindromic_sym_df(3) == 12
    assert palindromic_sym_df(4) == 45
    assert palindromic_sym_df(5) == 117

    for r in (2, 3, 4, 5):
        perm = build_rc_word_perm(r)
        codes = np.arange(4 ** r, dtype=perm.dtype)
        # Exact involution
        assert np.array_equal(perm[perm], codes)
        cmap = build_canonical_mask_map(12, r, strand_mode="both")
        expected_self = (4 ** (r // 2)) if r % 2 == 0 else 0
        assert int(cmap.is_self_conjugate.sum()) == expected_self
        assert int(cmap.orbit_sizes.sum()) == 4 ** r
        assert cmap.palindromic_sym_df == palindromic_sym_df(r)
        # Every mask maps to a valid canonical mask
        assert int(cmap.mask_to_canonical_idx.min()) == 0
        assert int(cmap.mask_to_canonical_idx.max()) == len(cmap.canonical_masks) - 1
        # Verify canonical mirror check on every mask
        for idx, m in enumerate(cmap.all_masks):
            c_idx = int(cmap.mask_to_canonical_idx[idx])
            cm = cmap.canonical_masks[c_idx]
            if cmap.mask_is_mirrored[idx]:
                assert m.mirror() == cm
            else:
                assert m == cm


def test_word_string_and_sparse_formatting() -> None:
    assert word_code_to_str(str_to_word_code("acgu"), 4) == "ACGT"
    assert format_sparse_word(Mask((0, 3, 5, 6)), str_to_word_code("ACGT")) == "A..C.GT"
    assert Mask((0, 3, 5, 6)).to_pattern() == "X..X.XX"


def test_types_validation_and_containers() -> None:
    # Invalid masks
    with pytest.raises(ValueError):
        Mask((0,))
    with pytest.raises(ValueError):
        Mask((1, 2))
    with pytest.raises(ValueError):
        Mask((0, 2, 2))

    # Invalid ScanConfig
    with pytest.raises(ValueError):
        ScanConfig(orders=(1, 2))
    with pytest.raises(ValueError):
        ScanConfig(max_span=3, orders=(2, 4))
    with pytest.raises(ValueError):
        ScanConfig(e4_max_span=12)

    # CSR Corpus
    bases = np.array([0, 1, 2, 3, 255, 0, 3], dtype=np.uint8)
    offsets = np.array([0, 5, 7], dtype=np.int64)
    corpus = Corpus(concat_bases=bases, offsets=offsets, seq_ids=("s1", "s2"))
    assert corpus.n_seqs == 2
    assert corpus.total_bases == 7
    assert list(corpus.lengths) == [5, 2]
    assert np.array_equal(corpus.seq_view(1), np.array([0, 3], dtype=np.uint8))

    # MaskCountTable & BlockCountTables
    m = Mask((0, 1))
    bc = np.zeros((2, 4, 4), dtype=np.int32)
    bc[0, 0, 1] = 3
    bc[1, 3, 2] = 4
    bt = BlockCountTables(
        mask=m,
        block_counts=bc,
        block_windows=np.array([10, 10], dtype=np.int64),
        block_unit="chunk",
        n_loci=20,
        strand_mode="single",
    )
    mt = MaskCountTable(
        mask=m,
        counts=bt.total_counts(),
        n_windows=20,
        n_loci=20,
        strand_mode="single",
    )
    assert int(mt.counts.sum()) == 7

    # WordScanTable SoA round-trip
    tbl = WordScanTable(
        mask_idx=np.array([0], dtype=np.int32),
        order=np.array([2], dtype=np.uint8),
        word_code=np.array([str_to_word_code("CG")], dtype=np.uint16),
        obs=np.array([10.0]),
        exp=np.array([20.0]),
        delta_hat=np.array([-0.693]),
        delta_is_boundary=np.array([False]),
        se_delta=np.array([np.nan]),
        kirkwood_log_ratio=np.array([-0.69]),
        z_score=np.array([-3.0]),
        g2_1=np.array([np.nan]),
        deviance_bound=np.array([5.1]),
        leverage_1_minus_h=np.array([0.5625]),
        p_value=np.array([0.0027]),
        p_min_tarone=np.array([np.nan]),
        peel_step=np.array([0], dtype=np.int16),
        is_self_conjugate=np.array([True]),
        test_kind=np.array(["T2b"], dtype=object),
    )
    assert len(tbl) == 1
    row = tbl.row(0, m)
    assert row.word == (1, 2)
    assert row.se_delta is None and row.g2_1 is None and row.p_min_tarone is None
    assert "word_code" in tbl.to_dict()

    # MaxTAccumulator Phipson-Smyth p-values
    acc = MaxTAccumulator(n_perm=4)
    acc.update(np.array([1.0, 3.0, 5.0, 7.0]))
    acc.update(np.array([2.0, 2.0, 4.0, 6.0]))
    pvals = acc.empirical_p(np.array([0.5, 3.0, 8.0]))
    assert np.allclose(pvals, np.array([5 / 5, 4 / 5, 1 / 5]))


def test_cpp_core_smoke() -> None:
    assert damask.core_available(), "damask._core extension must be built (run scripts/build.sh)"
    info = damask.core_info()
    assert info["openmp"] is True
    assert info["bmi2"] is True
    assert info["max_threads"] >= 1
    assert info["version"] == "0.1.0"

    from damask import _core

    # Empty
    assert _core.smoke_count_valid(np.empty(0, dtype=np.uint8)) == 0
    # Mixed small
    small = np.array([0, 1, 2, 3, 4, 255, 0], dtype=np.uint8)
    assert _core.smoke_count_valid(small) == 5
    # Large (exercises OpenMP parallel branch >= 65536)
    rng = np.random.default_rng(123)
    large = rng.choice(np.array([0, 1, 2, 3, 255], dtype=np.uint8), size=200_000)
    assert _core.smoke_count_valid(large) == int(np.sum(large < 4))

    # .noconvert() enforces zero-copy contiguous uint8 input
    with pytest.raises(TypeError):
        _core.smoke_count_valid(large[::2])


def test_review_hardening_guards() -> None:
    # MaxTAccumulator: 0-update, NaN update, NaN obs
    acc0 = MaxTAccumulator(n_perm=4)
    with pytest.raises(RuntimeError):
        acc0.empirical_p(np.array([1.0]))
    with pytest.raises(ValueError):
        acc0.update(np.array([1.0, np.nan, 2.0, 3.0]))
    acc0.update(np.array([1.0, 2.0, 3.0, 4.0]))
    p_nan = acc0.empirical_p(np.array([2.5, np.nan, 5.0]))
    assert np.isclose(p_nan[0], 3 / 5)
    assert np.isnan(p_nan[1])
    assert np.isclose(p_nan[2], 1 / 5)

    # ScanConfig: NaN/inf and duplicate/non-int orders rejected
    with pytest.raises(ValueError):
        ScanConfig(prior_pseudocount=float("nan"))
    with pytest.raises(ValueError):
        ScanConfig(ipf_tol=float("inf"))
    with pytest.raises(ValueError):
        ScanConfig(orders=(2, 2))
    with pytest.raises(TypeError):
        ScanConfig(orders=(2.5, 3))  # type: ignore[arg-type]

    # Rolling 64-bit register (stale high bits) + rc_word_perm exact check incl. r=8/9
    m = Mask((0, 3, 7, 11))
    m2 = m.bitmask_2bit
    assert Mask((0, 31)).bitmask_2bit == 0xC000000000000003
    assert Mask((0, 63)).bitmask_1bit == 0x8000000000000001
    with pytest.raises(ValueError):
        _ = Mask((0, 32)).bitmask_2bit
    rng = np.random.default_rng(99)
    seq = rng.integers(0, 4, size=40, dtype=np.uint8)
    w_bits = 0
    for t in range(len(seq)):
        w_bits = ((w_bits << 2) | int(seq[t])) & 0xFFFFFFFFFFFFFFFF
        if t + 1 >= m.span:
            start = t + 1 - m.span
            expected = tuple_to_word_code([int(seq[start + p]) for p in m.positions])
            assert _pext_ref(w_bits, m2) == expected

    # Exact rc_word_perm check against reverse-complement tuple for r=3 and r=8/9 dtypes
    p3 = build_rc_word_perm(3)
    for code in range(4 ** 3):
        w = word_code_to_tuple(code, 3)
        rc_w = tuple(3 - b for b in reversed(w))
        assert int(p3[code]) == tuple_to_word_code(rc_w)
    assert build_rc_word_perm(8).dtype == np.uint16
    assert build_rc_word_perm(9).dtype == np.uint32
