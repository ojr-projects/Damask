#pragma once

// Pure C++20/OpenMP sparse & contiguous k-mer counting kernels for Damask.
// ZERO Python/nanobind dependencies in this header or count_kernels.cpp.
// Nanobind module hook (defined in count_bindings.cpp):
//   void bind_count_kernels(nanobind::module_& m);

#include <cstddef>
#include <cstdint>
#include <vector>

#if defined(__BMI2__)
#include <immintrin.h>
#endif

#include "core.hpp"

namespace damask {

// Portable BMI2 _pext_u64 wrapper (1 cycle on Zen 4 when __BMI2__ is enabled).
inline std::uint64_t pext_u64(std::uint64_t val, std::uint64_t mask) noexcept {
#if defined(__BMI2__)
    return _pext_u64(val, mask);
#else
    std::uint64_t out = 0;
    unsigned shift = 0;
    while (mask != 0) {
        const std::uint64_t lsb = mask & (~mask + 1ULL);
        if ((val & lsb) != 0) {
            out |= (1ULL << shift);
        }
        mask ^= lsb;
        ++shift;
    }
    return out;
#endif
}

struct MaskSpec {
    std::uint64_t bitmask_2bit;
    std::uint64_t bitmask_1bit;
    std::uint64_t mirror_bitmask_2bit;
    std::uint64_t mirror_bitmask_1bit;
    std::uint32_t order;
    std::uint32_t span;
    bool is_palindromic;
};

struct CountMeta {
    std::uint64_t n_windows;
    std::uint64_t n_loci;
};

enum class BatchCountMethod : int {
    kAuto = 0,
    kDirect = 1,
    kWmerTree = 2,
};

// Direct OpenMP scan for one mask (span <= 32, order >= 2).
// Writes 4^order counts into out_counts (zero-initialized inside).
CountMeta count_mask_direct(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    const MaskSpec& spec,
    const std::uint32_t* rc_perm,
    bool both_strands,
    std::int64_t* out_counts);

// Batch counting for M masks (possibly mixed orders/spans).
// Supports direct scan or exact contiguous w-mer histogram + hierarchical
// marginalisation tree (for max_span <= 12) with exact N-in-gap & tail parity.
void count_masks_batch(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    const MaskSpec* specs,
    std::size_t n_masks,
    const std::uint32_t* rc_perms_concat,
    const std::int64_t* rc_perm_offsets,
    std::size_t rc_perm_offsets_len,
    const std::int64_t* mask_out_offsets,
    bool both_strands,
    BatchCountMethod method,
    std::int64_t* out_counts,
    std::int64_t* out_n_windows,
    std::int64_t* out_n_loci);

// Macro-blocked single-mask counting into (n_blocks, 4^order) int32 table.
// Returns total n_loci across the corpus.
std::uint64_t count_mask_blocks(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    const MaskSpec& spec,
    const std::uint32_t* rc_perm,
    bool both_strands,
    const std::int64_t* seq_chunk_offsets,
    const std::int32_t* chunk_to_block,
    std::size_t n_raw_chunks,
    std::int64_t block_size,
    std::int64_t n_blocks,
    std::int32_t* out_block_counts,
    std::int64_t* out_block_windows);

// Contiguous k-mer counting (1 <= k <= 14) into 4^k int64 array.
void count_contiguous_kmers(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    std::uint32_t k,
    const std::uint32_t* rc_perm,
    bool both_strands,
    std::int64_t* out_counts);

// Macro-blocked contiguous k-mer counting (1 <= k <= 14) into (n_blocks, 4^k) int32 array.
void count_contiguous_kmer_blocks(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    std::uint32_t k,
    const std::uint32_t* rc_perm,
    bool both_strands,
    const std::int64_t* seq_chunk_offsets,
    const std::int32_t* chunk_to_block,
    std::size_t n_raw_chunks,
    std::int64_t block_size,
    std::int64_t n_blocks,
    std::int32_t* out_block_counts);

// Two-pass deterministic CSR extraction of valid window word codes per sequence.
// Emits uint16_t when spec.order <= 8, uint32_t otherwise.
void extract_sparse_seq_windows_u16(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    const MaskSpec& spec,
    const std::uint32_t* rc_perm,
    bool both_strands,
    std::vector<std::int64_t>& out_seq_offsets,
    std::vector<std::uint16_t>& out_word_codes);

void extract_sparse_seq_windows_u32(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    const MaskSpec& spec,
    const std::uint32_t* rc_perm,
    bool both_strands,
    std::vector<std::int64_t>& out_seq_offsets,
    std::vector<std::uint32_t>& out_word_codes);

}  // namespace damask
