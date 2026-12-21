"""Sparse and contiguous k-mer counting with pure-NumPy reference and C++20 dispatch.

All functions implement the frozen Damask counting invariants (``types.py``):
- MSB-first C-order word codes matching flat indices of shape-``(4,)*r`` arrays.
- Frozen ``N``-in-gap rule for ``E1``–``E3``: window start ``t`` is valid for mask
  ``S`` iff ``x[t + s_j] < 4`` for all ``s_j in S``.
- Exact double-strand semantics (``strand_mode="both"``): counting ``S`` on a
  double-stranded corpus equals counting ``S`` on the forward strand plus
  counting ``S`` on the reverse-complement corpus (equivalently ``rc(S.mirror())``
  at the same genomic interval ``[t, t + span)``).
- Exact block-sum invariance: ``block_counts.sum(axis=0) == counts`` and
  ``block_windows[b] == int(block_counts[b].sum())``.
"""

from __future__ import annotations

from collections.abc import Sequence
from functools import lru_cache
from typing import Literal

import numpy as np

from damask.masks import build_rc_word_perm
from damask.types import (
    ALPHABET_SIZE,
    BlockCountTables,
    BlockUnit,
    Corpus,
    Mask,
    MaskCountTable,
    StrandMode,
)

try:
    from damask import _core as _core  # type: ignore[attr-defined]
except ImportError:  # pragma: no cover - pure-Python fallback
    _core = None


def _has_core_symbol(name: str) -> bool:
    return _core is not None and hasattr(_core, name)


@lru_cache(maxsize=16)
def _get_rc_perm_u32(order: int) -> np.ndarray:
    perm = np.ascontiguousarray(build_rc_word_perm(order), dtype=np.uint32)
    perm.setflags(write=False)
    return perm


def _partition_weights_contiguous(weights: np.ndarray, n_bins: int) -> np.ndarray:
    """Deterministically partition ``len(weights) > n_bins`` items into ``n_bins`` balanced groups."""
    n = len(weights)
    out = np.empty(n, dtype=np.int32)
    rem_w = int(weights.sum())
    cur_w = 0
    b = 0
    for i in range(n):
        w_i = int(weights[i])
        out[i] = b
        cur_w += w_i
        rem_w -= w_i
        rem_items = n - 1 - i
        rem_bins = n_bins - 1 - b
        if rem_bins > 0 and (
            rem_items == rem_bins or cur_w * (rem_bins + 1) >= (cur_w + rem_w)
        ):
            b += 1
            cur_w = 0
    return out


def _build_block_plan(
    corpus: Corpus,
    span: int,
    *,
    block_size: int,
    max_blocks: int,
    block_unit: BlockUnit,
) -> tuple[np.ndarray, np.ndarray, int, int, BlockUnit]:
    """Build deterministic macro-blocking plan shared by NumPy and C++ kernels.

    Returns ``(seq_chunk_offsets int64, chunk_to_block int32, eff_block_size,
    n_blocks, eff_block_unit)``.
    """
    if block_unit not in ("chunk", "sequence", "macro_block"):
        raise ValueError(f"Invalid block_unit: {block_unit!r}")
    if isinstance(block_size, bool) or not isinstance(block_size, (int, np.integer)) or block_size < 1:
        raise ValueError(f"block_size must be an integer >= 1, got {block_size!r}")
    if isinstance(max_blocks, bool) or not isinstance(max_blocks, (int, np.integer)) or max_blocks < 1:
        raise ValueError(f"max_blocks must be an integer >= 1, got {max_blocks!r}")

    n_seqs = corpus.n_seqs
    lengths = corpus.lengths

    if block_unit in ("sequence", "macro_block"):
        seq_chunk_offsets = np.arange(n_seqs + 1, dtype=np.int64)
        if n_seqs == 0:
            return (
                seq_chunk_offsets,
                np.empty(0, dtype=np.int32),
                0,
                0,
                block_unit,
            )
        if n_seqs <= max_blocks:
            chunk_to_block = np.arange(n_seqs, dtype=np.int32)
            return seq_chunk_offsets, chunk_to_block, 0, n_seqs, block_unit

        weights = np.maximum(lengths, 1).astype(np.int64, copy=False)
        chunk_to_block = _partition_weights_contiguous(weights, int(max_blocks))
        return seq_chunk_offsets, chunk_to_block, 0, int(max_blocks), "macro_block"

    # Chunk mode: t // block_size within each contig.
    bsize = int(block_size)
    seq_chunk_offsets = np.empty(n_seqs + 1, dtype=np.int64)
    seq_chunk_offsets[0] = 0
    chunk_weights_list: list[np.ndarray] = []
    for i in range(n_seqs):
        seq_len = int(lengths[i])
        if seq_len < span:
            seq_chunk_offsets[i + 1] = seq_chunk_offsets[i]
            continue
        n_starts = seq_len - span + 1
        n_chunks = (n_starts + bsize - 1) // bsize
        seq_chunk_offsets[i + 1] = seq_chunk_offsets[i] + n_chunks
        w = np.full(n_chunks, bsize, dtype=np.int64)
        rem = n_starts % bsize
        if rem != 0:
            w[-1] = rem
        chunk_weights_list.append(w)

    total_raw = int(seq_chunk_offsets[-1])
    if total_raw == 0:
        return seq_chunk_offsets, np.empty(0, dtype=np.int32), bsize, 0, "chunk"

    if total_raw <= max_blocks:
        chunk_to_block = np.arange(total_raw, dtype=np.int32)
        return seq_chunk_offsets, chunk_to_block, bsize, total_raw, "chunk"

    all_weights = np.concatenate(chunk_weights_list)
    chunk_to_block = _partition_weights_contiguous(all_weights, int(max_blocks))
    return seq_chunk_offsets, chunk_to_block, bsize, int(max_blocks), "macro_block"


def _extract_seq_codes_numpy(
    seq: np.ndarray,
    positions: tuple[int, ...],
    n_starts: int,
) -> tuple[np.ndarray, np.ndarray]:
    valid = np.ones(n_starts, dtype=bool)
    codes = np.zeros(n_starts, dtype=np.int64)
    for p in positions:
        col = seq[p : p + n_starts]
        valid &= col < ALPHABET_SIZE
        codes = (codes << 2) | (col.astype(np.int64) & 0x3)
    return valid, codes


def _count_mask_numpy(corpus: Corpus, mask: Mask) -> MaskCountTable:
    order = mask.order
    span = mask.span
    n_words = ALPHABET_SIZE ** order
    counts_flat = np.zeros(n_words, dtype=np.int64)
    both = corpus.strand_mode == "both"
    is_pal = mask.is_palindromic
    rc_perm = _get_rc_perm_u32(order)
    mir_positions = mask.positions if is_pal else mask.mirror().positions

    n_loci = 0
    for i in range(corpus.n_seqs):
        seq = corpus.seq_view(i)
        if len(seq) < span:
            continue
        n_starts = len(seq) - span + 1
        valid_fwd, code_fwd = _extract_seq_codes_numpy(seq, mask.positions, n_starts)
        if valid_fwd.any():
            counts_flat += np.bincount(code_fwd[valid_fwd], minlength=n_words)

        if not both:
            n_loci += int(np.count_nonzero(valid_fwd))
        elif is_pal:
            if valid_fwd.any():
                counts_flat += np.bincount(rc_perm[code_fwd[valid_fwd]], minlength=n_words)
            n_loci += int(np.count_nonzero(valid_fwd))
        else:
            valid_rev, code_mir = _extract_seq_codes_numpy(seq, mir_positions, n_starts)
            if valid_rev.any():
                counts_flat += np.bincount(rc_perm[code_mir[valid_rev]], minlength=n_words)
            n_loci += int(np.count_nonzero(valid_fwd | valid_rev))

    counts = counts_flat.reshape((ALPHABET_SIZE,) * order)
    return MaskCountTable(
        mask=mask,
        counts=counts,
        n_windows=int(counts_flat.sum()),
        n_loci=n_loci,
        strand_mode=corpus.strand_mode,
    )


def count_mask(
    corpus: Corpus,
    mask: Mask,
    *,
    use_cpp: bool = True,
) -> MaskCountTable:
    """Count sparse k-mer occurrences for a single ``Mask`` on ``corpus``."""
    if use_cpp and _has_core_symbol("count_mask") and mask.span <= 32 and mask.order <= 12:
        order = mask.order
        n_words = ALPHABET_SIZE ** order
        out_flat = np.empty(n_words, dtype=np.int64)
        mir = mask if mask.is_palindromic else mask.mirror()
        rc_perm = _get_rc_perm_u32(order)
        n_windows, n_loci = _core.count_mask(
            corpus.concat_bases,
            corpus.offsets,
            mask.bitmask_2bit,
            mask.bitmask_1bit,
            mir.bitmask_2bit,
            mir.bitmask_1bit,
            order,
            mask.span,
            mask.is_palindromic,
            rc_perm,
            corpus.strand_mode == "both",
            out_flat,
        )
        return MaskCountTable(
            mask=mask,
            counts=out_flat.reshape((ALPHABET_SIZE,) * order),
            n_windows=int(n_windows),
            n_loci=int(n_loci),
            strand_mode=corpus.strand_mode,
        )
    return _count_mask_numpy(corpus, mask)


def count_masks(
    corpus: Corpus,
    masks: Sequence[Mask],
    *,
    use_cpp: bool = True,
    _cpp_method: Literal["auto", "direct", "tree"] = "auto",
) -> list[MaskCountTable]:
    """Count sparse k-mer occurrences for a sequence of masks on ``corpus``.

    When ``use_cpp=True`` and ``damask._core.count_masks_batch`` is available,
    dispatches all masks in a single OpenMP batch (automatically switching to
    the exact contiguous ``w``-mer histogram + hierarchical marginalisation tree
    when ``max_span <= 12`` and advantageous).
    """
    mask_list = list(masks)
    if not mask_list:
        return []

    max_span = max(m.span for m in mask_list)
    max_order = max(m.order for m in mask_list)
    if (
        use_cpp
        and _has_core_symbol("count_masks_batch")
        and max_span <= 32
        and max_order <= 12
    ):
        method_code = {"auto": 0, "direct": 1, "tree": 2}[_cpp_method]
        n_masks = len(mask_list)
        bitmasks_2bit = np.empty(n_masks, dtype=np.uint64)
        bitmasks_1bit = np.empty(n_masks, dtype=np.uint64)
        mir_bitmasks_2bit = np.empty(n_masks, dtype=np.uint64)
        mir_bitmasks_1bit = np.empty(n_masks, dtype=np.uint64)
        orders = np.empty(n_masks, dtype=np.uint32)
        spans = np.empty(n_masks, dtype=np.uint32)
        is_pal = np.empty(n_masks, dtype=bool)
        mask_out_offsets = np.empty(n_masks, dtype=np.int64)

        total_out = 0
        for idx, m in enumerate(mask_list):
            mir = m if m.is_palindromic else m.mirror()
            bitmasks_2bit[idx] = m.bitmask_2bit
            bitmasks_1bit[idx] = m.bitmask_1bit
            mir_bitmasks_2bit[idx] = mir.bitmask_2bit
            mir_bitmasks_1bit[idx] = mir.bitmask_1bit
            orders[idx] = m.order
            spans[idx] = m.span
            is_pal[idx] = m.is_palindromic
            mask_out_offsets[idx] = total_out
            total_out += ALPHABET_SIZE ** m.order

        rc_perm_offsets = np.zeros(max_order + 1, dtype=np.int64)
        rc_parts: list[np.ndarray] = []
        rc_cursor = 0
        used_orders = sorted({m.order for m in mask_list})
        for r in used_orders:
            rc_perm_offsets[r] = rc_cursor
            perm = _get_rc_perm_u32(r)
            rc_parts.append(perm)
            rc_cursor += len(perm)
        rc_perms_concat = np.ascontiguousarray(np.concatenate(rc_parts), dtype=np.uint32)

        out_counts = np.empty(total_out, dtype=np.int64)
        out_n_windows = np.empty(n_masks, dtype=np.int64)
        out_n_loci = np.empty(n_masks, dtype=np.int64)

        _core.count_masks_batch(
            corpus.concat_bases,
            corpus.offsets,
            bitmasks_2bit,
            bitmasks_1bit,
            mir_bitmasks_2bit,
            mir_bitmasks_1bit,
            orders,
            spans,
            is_pal,
            rc_perms_concat,
            rc_perm_offsets,
            mask_out_offsets,
            corpus.strand_mode == "both",
            method_code,
            out_counts,
            out_n_windows,
            out_n_loci,
        )

        results: list[MaskCountTable] = []
        for idx, m in enumerate(mask_list):
            n_words = ALPHABET_SIZE ** m.order
            off = int(mask_out_offsets[idx])
            arr = out_counts[off : off + n_words].copy().reshape((ALPHABET_SIZE,) * m.order)
            results.append(
                MaskCountTable(
                    mask=m,
                    counts=arr,
                    n_windows=int(out_n_windows[idx]),
                    n_loci=int(out_n_loci[idx]),
                    strand_mode=corpus.strand_mode,
                )
            )
        return results

    return [count_mask(corpus, m, use_cpp=use_cpp) for m in mask_list]


def _count_mask_blocks_numpy(
    corpus: Corpus,
    mask: Mask,
    seq_chunk_offsets: np.ndarray,
    chunk_to_block: np.ndarray,
    eff_block_size: int,
    n_blocks: int,
    eff_block_unit: BlockUnit,
) -> BlockCountTables:
    order = mask.order
    span = mask.span
    n_words = ALPHABET_SIZE ** order
    block_counts_64 = np.zeros((n_blocks, n_words), dtype=np.int64)
    block_windows = np.zeros(n_blocks, dtype=np.int64)
    both = corpus.strand_mode == "both"
    is_pal = mask.is_palindromic
    rc_perm = _get_rc_perm_u32(order)
    mir_positions = mask.positions if is_pal else mask.mirror().positions

    n_loci = 0
    for i in range(corpus.n_seqs):
        seq = corpus.seq_view(i)
        if len(seq) < span:
            continue
        n_starts = len(seq) - span + 1
        valid_fwd, code_fwd = _extract_seq_codes_numpy(seq, mask.positions, n_starts)

        if eff_block_size <= 0:
            b = int(chunk_to_block[int(seq_chunk_offsets[i])])
            if valid_fwd.any():
                c_f = np.bincount(code_fwd[valid_fwd], minlength=n_words)
                block_counts_64[b] += c_f
                w_f = int(c_f.sum())
                block_windows[b] += w_f
                if both and is_pal:
                    block_counts_64[b] += c_f[rc_perm]
                    block_windows[b] += w_f
            if not both:
                n_loci += int(np.count_nonzero(valid_fwd))
            elif is_pal:
                n_loci += int(np.count_nonzero(valid_fwd))
            else:
                valid_rev, code_mir = _extract_seq_codes_numpy(seq, mir_positions, n_starts)
                if valid_rev.any():
                    c_r = np.bincount(rc_perm[code_mir[valid_rev]], minlength=n_words)
                    block_counts_64[b] += c_r
                    block_windows[b] += int(c_r.sum())
                n_loci += int(np.count_nonzero(valid_fwd | valid_rev))
        else:
            c0 = int(seq_chunk_offsets[i])
            raw_c = c0 + (np.arange(n_starts, dtype=np.int64) // eff_block_size)
            b_ids = chunk_to_block[raw_c].astype(np.int64, copy=False)
            b_lo = int(b_ids[0])
            b_hi = int(b_ids[-1])
            n_span_b = b_hi - b_lo + 1
            rel_b = b_ids - b_lo

            if valid_fwd.any():
                flat_idx = rel_b[valid_fwd] * n_words + code_fwd[valid_fwd]
                sub = np.bincount(flat_idx, minlength=n_span_b * n_words).reshape(n_span_b, n_words)
                block_counts_64[b_lo : b_hi + 1] += sub
                block_windows[b_lo : b_hi + 1] += sub.sum(axis=1)
                if both and is_pal:
                    sub_rc = sub[:, rc_perm]
                    block_counts_64[b_lo : b_hi + 1] += sub_rc
                    block_windows[b_lo : b_hi + 1] += sub_rc.sum(axis=1)

            if not both:
                n_loci += int(np.count_nonzero(valid_fwd))
            elif is_pal:
                n_loci += int(np.count_nonzero(valid_fwd))
            else:
                valid_rev, code_mir = _extract_seq_codes_numpy(seq, mir_positions, n_starts)
                if valid_rev.any():
                    flat_r = rel_b[valid_rev] * n_words + rc_perm[code_mir[valid_rev]]
                    sub_r = np.bincount(flat_r, minlength=n_span_b * n_words).reshape(
                        n_span_b, n_words
                    )
                    block_counts_64[b_lo : b_hi + 1] += sub_r
                    block_windows[b_lo : b_hi + 1] += sub_r.sum(axis=1)
                n_loci += int(np.count_nonzero(valid_fwd | valid_rev))

    if n_blocks > 0 and int(block_counts_64.max()) > np.iinfo(np.int32).max:
        block_counts_out = block_counts_64.reshape((n_blocks,) + (ALPHABET_SIZE,) * order)
    else:
        block_counts_out = block_counts_64.astype(np.int32).reshape(
            (n_blocks,) + (ALPHABET_SIZE,) * order
        )

    return BlockCountTables(
        mask=mask,
        block_counts=block_counts_out,
        block_windows=block_windows,
        block_unit=eff_block_unit,
        n_loci=n_loci,
        strand_mode=corpus.strand_mode,
    )


def count_mask_blocks(
    corpus: Corpus,
    mask: Mask,
    *,
    block_size: int = 50_000,
    max_blocks: int = 256,
    block_unit: BlockUnit = "chunk",
    use_cpp: bool = True,
) -> BlockCountTables:
    """Count macro-blocked sparse k-mer tables for jackknife and Rao-Scott calibration."""
    seq_chunk_offsets, chunk_to_block, eff_block_size, n_blocks, eff_block_unit = _build_block_plan(
        corpus,
        mask.span,
        block_size=block_size,
        max_blocks=max_blocks,
        block_unit=block_unit,
    )

    if (
        use_cpp
        and _has_core_symbol("count_mask_blocks")
        and mask.span <= 32
        and mask.order <= 12
    ):
        order = mask.order
        n_words = ALPHABET_SIZE ** order
        out_bc = np.empty((n_blocks, n_words), dtype=np.int32)
        out_bw = np.empty(n_blocks, dtype=np.int64)
        mir = mask if mask.is_palindromic else mask.mirror()
        rc_perm = _get_rc_perm_u32(order)
        n_loci = _core.count_mask_blocks(
            corpus.concat_bases,
            corpus.offsets,
            mask.bitmask_2bit,
            mask.bitmask_1bit,
            mir.bitmask_2bit,
            mir.bitmask_1bit,
            order,
            mask.span,
            mask.is_palindromic,
            rc_perm,
            corpus.strand_mode == "both",
            seq_chunk_offsets,
            chunk_to_block,
            eff_block_size,
            n_blocks,
            out_bc,
            out_bw,
        )
        return BlockCountTables(
            mask=mask,
            block_counts=out_bc.reshape((n_blocks,) + (ALPHABET_SIZE,) * order),
            block_windows=out_bw,
            block_unit=eff_block_unit,
            n_loci=int(n_loci),
            strand_mode=corpus.strand_mode,
        )

    return _count_mask_blocks_numpy(
        corpus,
        mask,
        seq_chunk_offsets,
        chunk_to_block,
        eff_block_size,
        n_blocks,
        eff_block_unit,
    )


def _validate_k(k: int) -> int:
    if isinstance(k, bool) or not isinstance(k, (int, np.integer)):
        raise TypeError(f"k must be an integer, got {k!r}")
    ki = int(k)
    if ki < 1 or ki > 14:
        raise ValueError(f"k must lie in [1, 14], got {ki}")
    return ki


def _resolve_strand_mode(corpus: Corpus, strand_mode: StrandMode | None) -> StrandMode:
    eff = corpus.strand_mode if strand_mode is None else strand_mode
    if eff not in ("single", "both"):
        raise ValueError(f"Invalid strand_mode: {eff!r}")
    return eff


def count_contiguous_kmers(
    corpus: Corpus,
    k: int,
    *,
    strand_mode: StrandMode | None = None,
    use_cpp: bool = True,
) -> np.ndarray:
    """Count contiguous ``k``-mers into a shape-``(4,)*k`` ``int64`` tensor."""
    ki = _validate_k(k)
    eff_strand = _resolve_strand_mode(corpus, strand_mode)
    both = eff_strand == "both"
    n_words = ALPHABET_SIZE ** ki
    rc_perm = _get_rc_perm_u32(ki)

    if use_cpp and _has_core_symbol("count_contiguous_kmers"):
        out_flat = np.empty(n_words, dtype=np.int64)
        _core.count_contiguous_kmers(
            corpus.concat_bases,
            corpus.offsets,
            ki,
            rc_perm,
            both,
            out_flat,
        )
        return out_flat.reshape((ALPHABET_SIZE,) * ki)

    counts_flat = np.zeros(n_words, dtype=np.int64)
    positions = tuple(range(ki))
    for i in range(corpus.n_seqs):
        seq = corpus.seq_view(i)
        if len(seq) < ki:
            continue
        n_starts = len(seq) - ki + 1
        valid, codes = _extract_seq_codes_numpy(seq, positions, n_starts)
        if valid.any():
            counts_flat += np.bincount(codes[valid], minlength=n_words)

    if both:
        counts_flat = counts_flat + counts_flat[rc_perm]
    return counts_flat.reshape((ALPHABET_SIZE,) * ki)


def count_contiguous_kmer_blocks(
    corpus: Corpus,
    k: int,
    *,
    block_size: int = 50_000,
    max_blocks: int = 256,
    block_unit: BlockUnit = "chunk",
    strand_mode: StrandMode | None = None,
    use_cpp: bool = True,
) -> np.ndarray:
    """Count macro-blocked contiguous ``k``-mers into a shape-``(B,) + (4,)*k`` ``int32`` tensor."""
    ki = _validate_k(k)
    eff_strand = _resolve_strand_mode(corpus, strand_mode)
    both = eff_strand == "both"
    n_words = ALPHABET_SIZE ** ki
    rc_perm = _get_rc_perm_u32(ki)

    seq_chunk_offsets, chunk_to_block, eff_block_size, n_blocks, _ = _build_block_plan(
        corpus,
        ki,
        block_size=block_size,
        max_blocks=max_blocks,
        block_unit=block_unit,
    )

    if use_cpp and _has_core_symbol("count_contiguous_kmer_blocks"):
        out_bc = np.empty((n_blocks, n_words), dtype=np.int32)
        _core.count_contiguous_kmer_blocks(
            corpus.concat_bases,
            corpus.offsets,
            ki,
            rc_perm,
            both,
            seq_chunk_offsets,
            chunk_to_block,
            eff_block_size,
            n_blocks,
            out_bc,
        )
        return out_bc.reshape((n_blocks,) + (ALPHABET_SIZE,) * ki)

    block_counts_64 = np.zeros((n_blocks, n_words), dtype=np.int64)
    positions = tuple(range(ki))
    for i in range(corpus.n_seqs):
        seq = corpus.seq_view(i)
        if len(seq) < ki:
            continue
        n_starts = len(seq) - ki + 1
        valid, codes = _extract_seq_codes_numpy(seq, positions, n_starts)
        if not valid.any():
            continue
        if eff_block_size <= 0:
            b = int(chunk_to_block[int(seq_chunk_offsets[i])])
            block_counts_64[b] += np.bincount(codes[valid], minlength=n_words)
        else:
            c0 = int(seq_chunk_offsets[i])
            raw_c = c0 + (np.arange(n_starts, dtype=np.int64) // eff_block_size)
            b_ids = chunk_to_block[raw_c].astype(np.int64, copy=False)
            b_lo = int(b_ids[0])
            b_hi = int(b_ids[-1])
            n_span_b = b_hi - b_lo + 1
            flat_idx = (b_ids[valid] - b_lo) * n_words + codes[valid]
            sub = np.bincount(flat_idx, minlength=n_span_b * n_words).reshape(n_span_b, n_words)
            block_counts_64[b_lo : b_hi + 1] += sub

    if both and n_blocks > 0:
        block_counts_64 = block_counts_64 + block_counts_64[:, rc_perm]

    if n_blocks > 0 and int(block_counts_64.max()) > np.iinfo(np.int32).max:
        raise OverflowError("Block count exceeded int32 maximum")

    return block_counts_64.astype(np.int32).reshape((n_blocks,) + (ALPHABET_SIZE,) * ki)


def extract_sparse_seq_windows(
    corpus: Corpus,
    mask: Mask,
    *,
    use_cpp: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Extract per-sequence valid sparse word codes in CSR format.

    Returns ``(seq_offsets, word_codes)`` where:
    - ``seq_offsets`` is ``int64`` of shape ``(corpus.n_seqs + 1,)``,
    - ``word_codes`` is ``uint16`` (when ``mask.order <= 8``) or ``uint32``
      (when ``mask.order > 8``), containing MSB-first C-order word codes.

    Strand semantics match ``corpus.strand_mode``:
    - ``"single"``: emits every valid forward-strand window ``c_fwd(t)`` for
      ``t = 0 .. L_i - span``.
    - ``"both"``: at each genomic start ``t = 0 .. L_i - span``, emits
      ``c_fwd(t)`` (if ``S`` is valid at ``t``) followed by ``rc(c_mir(t))``
      (if ``S.mirror()`` is valid at ``t``).

    Invariant: ``np.bincount(word_codes, minlength=4**mask.order)`` equals
    ``count_mask(corpus, mask).counts.ravel()``, and summing over any sequence
    subset matches ``count_mask`` on that subset.
    """
    order = mask.order
    span = mask.span
    both = corpus.strand_mode == "both"
    rc_perm = _get_rc_perm_u32(order)

    if (
        use_cpp
        and _has_core_symbol("extract_sparse_seq_windows")
        and span <= 32
        and order <= 12
    ):
        mir = mask if mask.is_palindromic else mask.mirror()
        seq_offsets, word_codes = _core.extract_sparse_seq_windows(
            corpus.concat_bases,
            corpus.offsets,
            mask.bitmask_2bit,
            mask.bitmask_1bit,
            mir.bitmask_2bit,
            mir.bitmask_1bit,
            order,
            span,
            mask.is_palindromic,
            rc_perm,
            both,
        )
        return np.asarray(seq_offsets, dtype=np.int64), np.asarray(word_codes)

    out_dtype = np.uint16 if order <= 8 else np.uint32
    is_pal = mask.is_palindromic
    mir_positions = mask.positions if is_pal else mask.mirror().positions

    seq_offsets = np.empty(corpus.n_seqs + 1, dtype=np.int64)
    seq_offsets[0] = 0
    parts: list[np.ndarray] = []

    for i in range(corpus.n_seqs):
        seq = corpus.seq_view(i)
        if len(seq) < span:
            seq_offsets[i + 1] = seq_offsets[i]
            continue
        n_starts = len(seq) - span + 1
        valid_fwd, code_fwd = _extract_seq_codes_numpy(seq, mask.positions, n_starts)

        if not both:
            codes = code_fwd[valid_fwd].astype(out_dtype, copy=False)
        else:
            if is_pal:
                valid_rev = valid_fwd
                rc_codes = rc_perm[code_fwd]
            else:
                valid_rev, code_mir = _extract_seq_codes_numpy(seq, mir_positions, n_starts)
                rc_codes = rc_perm[code_mir]
            pair_valid = np.empty((n_starts, 2), dtype=bool)
            pair_valid[:, 0] = valid_fwd
            pair_valid[:, 1] = valid_rev
            pair_codes = np.empty((n_starts, 2), dtype=out_dtype)
            pair_codes[:, 0] = code_fwd.astype(out_dtype, copy=False)
            pair_codes[:, 1] = rc_codes.astype(out_dtype, copy=False)
            codes = pair_codes[pair_valid]

        parts.append(codes)
        seq_offsets[i + 1] = seq_offsets[i] + len(codes)

    if parts:
        word_codes = np.ascontiguousarray(np.concatenate(parts), dtype=out_dtype)
    else:
        word_codes = np.empty(0, dtype=out_dtype)

    return seq_offsets, word_codes


__all__ = [
    "count_contiguous_kmer_blocks",
    "count_contiguous_kmers",
    "count_mask",
    "count_mask_blocks",
    "count_masks",
    "extract_sparse_seq_windows",
]
