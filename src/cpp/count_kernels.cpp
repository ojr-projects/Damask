#include "count_kernels.hpp"

#include <algorithm>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace damask {

namespace {

struct SeqSlice {
    std::int64_t seq_off;
    std::int64_t t_start;
    std::int64_t t_end;  // exclusive window start index
};

struct BlockSlice {
    std::int64_t seq_off;
    std::int64_t t_start;
    std::int64_t t_end;
};

struct DirtyInterval {
    std::int64_t seq_off;
    std::int64_t seq_len;
    std::int64_t t_start;
    std::int64_t t_end;  // exclusive upper bound on start index (clamped by L - span + 1)
};

constexpr std::int64_t kSliceTargetStarts = 65536;

// Build balanced virtual slices over all valid window start ranges [0, L - span + 1).
std::vector<SeqSlice> build_seq_slices(
    const std::int64_t* offsets,
    std::size_t n_seqs,
    std::int64_t span) {
    std::vector<SeqSlice> slices;
    slices.reserve(n_seqs);
    for (std::size_t s = 0; s < n_seqs; ++s) {
        const std::int64_t seq_off = offsets[s];
        const std::int64_t seq_len = offsets[s + 1] - seq_off;
        if (seq_len < span) {
            continue;
        }
        const std::int64_t n_starts = seq_len - span + 1;
        for (std::int64_t t = 0; t < n_starts; t += kSliceTargetStarts) {
            const std::int64_t t_end = std::min(t + kSliceTargetStarts, n_starts);
            slices.push_back(SeqSlice{seq_off, t, t_end});
        }
    }
    return slices;
}

// Scan one contiguous range of window starts [t_start, t_end) for a single mask.
// Accumulates into hist (length 4^order) and returns {n_windows, n_loci}.
template <typename CounterT>
inline CountMeta scan_mask_range(
    const std::uint8_t* seq,
    std::int64_t t_start,
    std::int64_t t_end,
    const MaskSpec& spec,
    const std::uint32_t* rc_perm,
    bool both_strands,
    CounterT* hist) noexcept {
    if (t_start >= t_end) {
        return CountMeta{0, 0};
    }

    const std::int64_t span = static_cast<std::int64_t>(spec.span);
    const std::uint64_t m2 = spec.bitmask_2bit;
    const std::uint64_t m1 = spec.bitmask_1bit;

    std::uint64_t w_bits = 0;
    std::uint64_t n_bits = 0;
    // Warm up the first (span - 1) bases starting at t_start.
    for (std::int64_t j = 0; j < span - 1; ++j) {
        const std::uint8_t b = seq[t_start + j];
        w_bits = (w_bits << 2) | static_cast<std::uint64_t>(b & 0x3u);
        n_bits = (n_bits << 1) | static_cast<std::uint64_t>(b >= kAlphabetSize);
    }

    std::uint64_t n_win = 0;
    std::uint64_t n_loc = 0;
    const std::int64_t end_i = t_end + span - 1;

    if (!both_strands) {
        for (std::int64_t i = t_start + span - 1; i < end_i; ++i) {
            const std::uint8_t b = seq[i];
            w_bits = (w_bits << 2) | static_cast<std::uint64_t>(b & 0x3u);
            n_bits = (n_bits << 1) | static_cast<std::uint64_t>(b >= kAlphabetSize);
            if ((n_bits & m1) == 0) {
                const std::uint64_t code = pext_u64(w_bits, m2);
                ++hist[code];
                ++n_win;
                ++n_loc;
            }
        }
    } else if (spec.is_palindromic) {
        for (std::int64_t i = t_start + span - 1; i < end_i; ++i) {
            const std::uint8_t b = seq[i];
            w_bits = (w_bits << 2) | static_cast<std::uint64_t>(b & 0x3u);
            n_bits = (n_bits << 1) | static_cast<std::uint64_t>(b >= kAlphabetSize);
            if ((n_bits & m1) == 0) {
                const std::uint64_t code = pext_u64(w_bits, m2);
                ++hist[code];
                ++hist[rc_perm[code]];
                n_win += 2;
                ++n_loc;
            }
        }
    } else {
        const std::uint64_t mir2 = spec.mirror_bitmask_2bit;
        const std::uint64_t mir1 = spec.mirror_bitmask_1bit;
        for (std::int64_t i = t_start + span - 1; i < end_i; ++i) {
            const std::uint8_t b = seq[i];
            w_bits = (w_bits << 2) | static_cast<std::uint64_t>(b & 0x3u);
            n_bits = (n_bits << 1) | static_cast<std::uint64_t>(b >= kAlphabetSize);
            const bool v_fwd = (n_bits & m1) == 0;
            const bool v_rev = (n_bits & mir1) == 0;
            if (v_fwd) {
                const std::uint64_t code = pext_u64(w_bits, m2);
                ++hist[code];
                ++n_win;
            }
            if (v_rev) {
                const std::uint64_t mir_code = pext_u64(w_bits, mir2);
                ++hist[rc_perm[mir_code]];
                ++n_win;
            }
            if (v_fwd || v_rev) {
                ++n_loc;
            }
        }
    }

    return CountMeta{n_win, n_loc};
}

// Scan contiguous k-mer starts [t_start, t_end) on forward strand only.
template <typename CounterT>
inline void scan_contiguous_range_fwd(
    const std::uint8_t* seq,
    std::int64_t t_start,
    std::int64_t t_end,
    std::uint32_t k,
    CounterT* hist) noexcept {
    if (t_start >= t_end) {
        return;
    }
    const std::int64_t ki = static_cast<std::int64_t>(k);
    const std::uint64_t code_mask = (1ULL << (2U * k)) - 1ULL;

    std::uint64_t code = 0;
    std::int64_t valid_run = 0;
    for (std::int64_t j = 0; j < ki - 1; ++j) {
        const std::uint8_t b = seq[t_start + j];
        if (b < kAlphabetSize) {
            code = ((code << 2) | static_cast<std::uint64_t>(b)) & code_mask;
            ++valid_run;
        } else {
            valid_run = 0;
        }
    }

    const std::int64_t end_i = t_end + ki - 1;
    for (std::int64_t i = t_start + ki - 1; i < end_i; ++i) {
        const std::uint8_t b = seq[i];
        if (b < kAlphabetSize) {
            code = ((code << 2) | static_cast<std::uint64_t>(b)) & code_mask;
            ++valid_run;
            if (valid_run >= ki) {
                ++hist[code];
            }
        } else {
            valid_run = 0;
        }
    }
}

// In-place reverse-complement folding for contiguous k-mers (palindromic mask).
template <typename CounterT>
inline void fold_rc_inplace(CounterT* hist, std::size_t n_words, const std::uint32_t* rc_perm) {
    for (std::size_t c = 0; c < n_words; ++c) {
        const std::size_t rc = rc_perm[c];
        if (c < rc) {
            const std::int64_t sum =
                static_cast<std::int64_t>(hist[c]) + static_cast<std::int64_t>(hist[rc]);
            if constexpr (sizeof(CounterT) == 4) {
                if (sum > std::numeric_limits<std::int32_t>::max()) {
                    throw std::overflow_error("Block count exceeded int32 maximum");
                }
            }
            hist[c] = static_cast<CounterT>(sum);
            hist[rc] = static_cast<CounterT>(sum);
        } else if (c == rc) {
            const std::int64_t dbl = static_cast<std::int64_t>(hist[c]) * 2;
            if constexpr (sizeof(CounterT) == 4) {
                if (dbl > std::numeric_limits<std::int32_t>::max()) {
                    throw std::overflow_error("Block count exceeded int32 maximum");
                }
            }
            hist[c] = static_cast<CounterT>(dbl);
        }
    }
}

// Convert MSB-first 1-bit mask of span `span` into a genomic-position bitset
// where bit p (0 <= p < W) is 1 iff offset p is included in the mask.
inline std::uint32_t bitmask1_to_pos_bitset(std::uint64_t bitmask_1bit, std::uint32_t span) noexcept {
    std::uint32_t pos_bits = 0;
    const std::uint32_t last = span - 1;
    for (std::uint32_t p = 0; p < span; ++p) {
        if (((bitmask_1bit >> (last - p)) & 1ULL) != 0) {
            pos_bits |= (1U << p);
        }
    }
    return pos_bits;
}

struct TreeTarget {
    std::uint32_t pos_bitset;
    std::size_t target_id;
};

void marginalise_tree_rec(
    const std::uint64_t* tensor,
    int n_axes,
    int decision_axis,
    const std::vector<int>& axis_positions,
    const std::vector<TreeTarget>& targets,
    std::vector<std::vector<std::uint64_t>>& target_outputs) {
    if (targets.empty()) {
        return;
    }

    if (decision_axis <= 0) {
        // Position 0 is always kept (all masks are anchored at 0).
        const std::size_t n_elems = 1ULL << (2 * n_axes);
        for (const auto& tgt : targets) {
            target_outputs[tgt.target_id].assign(tensor, tensor + n_elems);
        }
        return;
    }

    const int pos = axis_positions[static_cast<std::size_t>(decision_axis)];
    const std::uint32_t bit = 1U << pos;

    std::vector<TreeTarget> drop_targets;
    std::vector<TreeTarget> keep_targets;
    drop_targets.reserve(targets.size());
    keep_targets.reserve(targets.size());
    for (const auto& tgt : targets) {
        if ((tgt.pos_bitset & bit) != 0) {
            keep_targets.push_back(tgt);
        } else {
            drop_targets.push_back(tgt);
        }
    }

    if (!drop_targets.empty()) {
        const std::size_t outer = 1ULL << (2 * decision_axis);
        const std::size_t stride = 1ULL << (2 * (n_axes - 1 - decision_axis));
        std::vector<std::uint64_t> reduced(outer * stride);

        if (stride == 1) {
#pragma omp parallel for schedule(static) if (outer >= 65536)
            for (std::size_t o = 0; o < outer; ++o) {
                const std::size_t base = o << 2;
                reduced[o] = tensor[base] + tensor[base + 1] + tensor[base + 2] + tensor[base + 3];
            }
        } else {
#pragma omp parallel for schedule(static) if (outer * stride >= 65536)
            for (std::size_t o = 0; o < outer; ++o) {
                const std::uint64_t* src0 = tensor + (o << 2) * stride;
                const std::uint64_t* src1 = src0 + stride;
                const std::uint64_t* src2 = src1 + stride;
                const std::uint64_t* src3 = src2 + stride;
                std::uint64_t* dst = reduced.data() + o * stride;
                for (std::size_t s = 0; s < stride; ++s) {
                    dst[s] = src0[s] + src1[s] + src2[s] + src3[s];
                }
            }
        }

        std::vector<int> next_positions;
        next_positions.reserve(static_cast<std::size_t>(n_axes - 1));
        for (int a = 0; a < n_axes; ++a) {
            if (a != decision_axis) {
                next_positions.push_back(axis_positions[static_cast<std::size_t>(a)]);
            }
        }
        marginalise_tree_rec(
            reduced.data(),
            n_axes - 1,
            decision_axis - 1,
            next_positions,
            drop_targets,
            target_outputs);
    }

    if (!keep_targets.empty()) {
        marginalise_tree_rec(
            tensor,
            n_axes,
            decision_axis - 1,
            axis_positions,
            keep_targets,
            target_outputs);
    }
}

void count_masks_wmer_tree_impl(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    const MaskSpec* specs,
    std::size_t n_masks,
    const std::uint32_t* rc_perms_concat,
    const std::int64_t* rc_perm_offsets,
    const std::int64_t* mask_out_offsets,
    bool both_strands,
    std::uint32_t max_span,
    std::int64_t* out_counts,
    std::int64_t* out_n_windows,
    std::int64_t* out_n_loci) {
    const std::size_t wmer_size = 1ULL << (2U * max_span);
    std::vector<std::uint64_t> wmer_hist(wmer_size, 0);
    std::vector<DirtyInterval> dirty_intervals;
    std::uint64_t clean_wmer_count = 0;

    const std::int64_t W = static_cast<std::int64_t>(max_span);
    const std::uint64_t w_mask = (1ULL << (2U * max_span)) - 1ULL;
    const std::uint64_t n_mask = (1ULL << max_span) - 1ULL;

    for (std::size_t s = 0; s < n_seqs; ++s) {
        const std::int64_t seq_off = offsets[s];
        const std::int64_t seq_len = offsets[s + 1] - seq_off;
        if (seq_len < 2) {
            continue;
        }
        if (seq_len < W) {
            dirty_intervals.push_back(DirtyInterval{seq_off, seq_len, 0, seq_len});
            continue;
        }

        const std::uint8_t* seq = concat_bases + seq_off;
        std::uint64_t w_bits = 0;
        std::uint64_t n_bits = 0;
        bool dirty_open = false;
        std::int64_t dirty_begin = 0;

        for (std::int64_t i = 0; i < seq_len; ++i) {
            const std::uint8_t b = seq[i];
            w_bits = ((w_bits << 2) | static_cast<std::uint64_t>(b & 0x3u)) & w_mask;
            n_bits = ((n_bits << 1) | static_cast<std::uint64_t>(b >= kAlphabetSize)) & n_mask;
            if (i + 1 >= W) {
                const std::int64_t t = i + 1 - W;
                if (n_bits == 0) {
                    ++wmer_hist[w_bits];
                    ++clean_wmer_count;
                    if (dirty_open) {
                        dirty_intervals.push_back(DirtyInterval{seq_off, seq_len, dirty_begin, t});
                        dirty_open = false;
                    }
                } else if (!dirty_open) {
                    dirty_begin = t;
                    dirty_open = true;
                }
            }
        }

        // Tail starts [seq_len - W + 1, seq_len) for shorter-span masks.
        const std::int64_t tail_start = seq_len - W + 1;
        if (dirty_open) {
            dirty_intervals.push_back(DirtyInterval{seq_off, seq_len, dirty_begin, seq_len});
        } else if (tail_start < seq_len) {
            dirty_intervals.push_back(DirtyInterval{seq_off, seq_len, tail_start, seq_len});
        }
    }

    // Deduplicate required position bitsets (forward + mirror when both_strands).
    std::unordered_map<std::uint32_t, std::size_t> bitset_to_id;
    std::vector<TreeTarget> targets;
    std::vector<std::size_t> fwd_target_id(n_masks);
    std::vector<std::size_t> mir_target_id(n_masks, 0);

    auto register_bitset = [&](std::uint32_t bs) -> std::size_t {
        auto it = bitset_to_id.find(bs);
        if (it != bitset_to_id.end()) {
            return it->second;
        }
        const std::size_t id = targets.size();
        bitset_to_id.emplace(bs, id);
        targets.push_back(TreeTarget{bs, id});
        return id;
    };

    for (std::size_t m = 0; m < n_masks; ++m) {
        const std::uint32_t fwd_bs = bitmask1_to_pos_bitset(specs[m].bitmask_1bit, specs[m].span);
        fwd_target_id[m] = register_bitset(fwd_bs);
        if (both_strands) {
            if (specs[m].is_palindromic) {
                mir_target_id[m] = fwd_target_id[m];
            } else {
                const std::uint32_t mir_bs =
                    bitmask1_to_pos_bitset(specs[m].mirror_bitmask_1bit, specs[m].span);
                mir_target_id[m] = register_bitset(mir_bs);
            }
        }
    }

    std::vector<std::vector<std::uint64_t>> target_outputs(targets.size());
    std::vector<int> init_positions(max_span);
    for (std::uint32_t p = 0; p < max_span; ++p) {
        init_positions[p] = static_cast<int>(p);
    }

    marginalise_tree_rec(
        wmer_hist.data(),
        static_cast<int>(max_span),
        static_cast<int>(max_span) - 1,
        init_positions,
        targets,
        target_outputs);

    // Assemble per-mask counts and apply exact dirty-interval corrections in parallel.
#pragma omp parallel for schedule(dynamic, 4) if (n_masks >= 4)
    for (std::size_t m = 0; m < n_masks; ++m) {
        const MaskSpec& spec = specs[m];
        const std::size_t n_words = 1ULL << (2U * spec.order);
        std::int64_t* dst = out_counts + mask_out_offsets[m];
        const auto& fwd_buf = target_outputs[fwd_target_id[m]];
        const std::uint32_t* rc_perm = rc_perms_concat + rc_perm_offsets[spec.order];

        if (!both_strands) {
            for (std::size_t c = 0; c < n_words; ++c) {
                dst[c] = static_cast<std::int64_t>(fwd_buf[c]);
            }
        } else {
            const auto& mir_buf = target_outputs[mir_target_id[m]];
            for (std::size_t c = 0; c < n_words; ++c) {
                dst[c] = static_cast<std::int64_t>(fwd_buf[c]);
            }
            for (std::size_t c = 0; c < n_words; ++c) {
                dst[rc_perm[c]] += static_cast<std::int64_t>(mir_buf[c]);
            }
        }

        std::uint64_t n_win = both_strands ? (2ULL * clean_wmer_count) : clean_wmer_count;
        std::uint64_t n_loc = clean_wmer_count;

        const std::int64_t span = static_cast<std::int64_t>(spec.span);
        for (const auto& di : dirty_intervals) {
            const std::int64_t max_t_end = di.seq_len - span + 1;
            const std::int64_t eff_end = std::min(di.t_end, max_t_end);
            if (di.t_start < eff_end) {
                const CountMeta delta = scan_mask_range(
                    concat_bases + di.seq_off,
                    di.t_start,
                    eff_end,
                    spec,
                    rc_perm,
                    both_strands,
                    dst);
                n_win += delta.n_windows;
                n_loc += delta.n_loci;
            }
        }

        out_n_windows[m] = static_cast<std::int64_t>(n_win);
        out_n_loci[m] = static_cast<std::int64_t>(n_loc);
    }
}

// Build per-block slice buckets so each OpenMP thread owns disjoint output blocks.
std::vector<std::vector<BlockSlice>> build_block_buckets(
    const std::int64_t* offsets,
    std::size_t n_seqs,
    std::int64_t span,
    const std::int64_t* seq_chunk_offsets,
    const std::int32_t* chunk_to_block,
    std::size_t n_raw_chunks,
    std::int64_t block_size,
    std::int64_t n_blocks) {
    std::vector<std::vector<BlockSlice>> buckets(static_cast<std::size_t>(n_blocks));
    for (std::size_t s = 0; s < n_seqs; ++s) {
        const std::int64_t seq_off = offsets[s];
        const std::int64_t seq_len = offsets[s + 1] - seq_off;
        if (seq_len < span) {
            continue;
        }
        const std::int64_t n_starts = seq_len - span + 1;
        const std::int64_t c0 = seq_chunk_offsets[s];
        const std::int64_t c1 = seq_chunk_offsets[s + 1];
        if (block_size <= 0) {
            // Whole-sequence mode: 1 raw chunk per sequence.
            if (c0 < 0 || static_cast<std::size_t>(c0) >= n_raw_chunks) {
                throw std::invalid_argument("seq_chunk_offsets out of bounds");
            }
            const std::int32_t b = chunk_to_block[c0];
            if (b < 0 || b >= n_blocks) {
                throw std::invalid_argument("chunk_to_block index out of bounds");
            }
            buckets[static_cast<std::size_t>(b)].push_back(BlockSlice{seq_off, 0, n_starts});
        } else {
            const std::int64_t n_chunks = c1 - c0;
            for (std::int64_t lc = 0; lc < n_chunks; ++lc) {
                const std::int64_t rc = c0 + lc;
                if (rc < 0 || static_cast<std::size_t>(rc) >= n_raw_chunks) {
                    throw std::invalid_argument("seq_chunk_offsets out of bounds");
                }
                const std::int64_t t_start = lc * block_size;
                if (t_start >= n_starts) {
                    break;
                }
                const std::int64_t t_end = std::min(t_start + block_size, n_starts);
                const std::int32_t b = chunk_to_block[rc];
                if (b < 0 || b >= n_blocks) {
                    throw std::invalid_argument("chunk_to_block index out of bounds");
                }
                buckets[static_cast<std::size_t>(b)].push_back(BlockSlice{seq_off, t_start, t_end});
            }
        }
    }
    return buckets;
}

template <typename CodeT>
void extract_sparse_seq_windows_impl(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    const MaskSpec& spec,
    const std::uint32_t* rc_perm,
    bool both_strands,
    std::vector<std::int64_t>& out_seq_offsets,
    std::vector<CodeT>& out_word_codes) {
    out_seq_offsets.assign(n_seqs + 1, 0);
    if (n_seqs == 0) {
        out_word_codes.clear();
        return;
    }

    const std::int64_t span = static_cast<std::int64_t>(spec.span);
    const std::uint64_t m1 = spec.bitmask_1bit;
    const std::uint64_t mir1 = spec.mirror_bitmask_1bit;

    // Pass 1: exact per-sequence window counts.
    std::vector<std::int64_t> seq_counts(n_seqs, 0);
#pragma omp parallel for schedule(dynamic, 64) if (n_seqs >= 256)
    for (std::size_t s = 0; s < n_seqs; ++s) {
        const std::int64_t seq_off = offsets[s];
        const std::int64_t seq_len = offsets[s + 1] - seq_off;
        if (seq_len < span) {
            continue;
        }
        const std::uint8_t* seq = concat_bases + seq_off;
        std::uint64_t n_bits = 0;
        for (std::int64_t j = 0; j < span - 1; ++j) {
            n_bits = (n_bits << 1) | static_cast<std::uint64_t>(seq[j] >= kAlphabetSize);
        }
        std::int64_t cnt = 0;
        if (!both_strands) {
            for (std::int64_t i = span - 1; i < seq_len; ++i) {
                n_bits = (n_bits << 1) | static_cast<std::uint64_t>(seq[i] >= kAlphabetSize);
                cnt += static_cast<std::int64_t>((n_bits & m1) == 0);
            }
        } else if (spec.is_palindromic) {
            for (std::int64_t i = span - 1; i < seq_len; ++i) {
                n_bits = (n_bits << 1) | static_cast<std::uint64_t>(seq[i] >= kAlphabetSize);
                cnt += 2 * static_cast<std::int64_t>((n_bits & m1) == 0);
            }
        } else {
            for (std::int64_t i = span - 1; i < seq_len; ++i) {
                n_bits = (n_bits << 1) | static_cast<std::uint64_t>(seq[i] >= kAlphabetSize);
                cnt += static_cast<std::int64_t>((n_bits & m1) == 0) +
                       static_cast<std::int64_t>((n_bits & mir1) == 0);
            }
        }
        seq_counts[s] = cnt;
    }

    for (std::size_t s = 0; s < n_seqs; ++s) {
        out_seq_offsets[s + 1] = out_seq_offsets[s] + seq_counts[s];
    }

    const std::size_t total_out = static_cast<std::size_t>(out_seq_offsets[n_seqs]);
    out_word_codes.resize(total_out);
    if (total_out == 0) {
        return;
    }

    // Pass 2: deterministic per-sequence fill in parallel.
    const std::uint64_t m2 = spec.bitmask_2bit;
    const std::uint64_t mir2 = spec.mirror_bitmask_2bit;

#pragma omp parallel for schedule(dynamic, 64) if (n_seqs >= 256)
    for (std::size_t s = 0; s < n_seqs; ++s) {
        if (seq_counts[s] == 0) {
            continue;
        }
        const std::int64_t seq_off = offsets[s];
        const std::int64_t seq_len = offsets[s + 1] - seq_off;
        const std::uint8_t* seq = concat_bases + seq_off;
        CodeT* dst = out_word_codes.data() + out_seq_offsets[s];
        std::size_t pos = 0;

        std::uint64_t w_bits = 0;
        std::uint64_t n_bits = 0;
        for (std::int64_t j = 0; j < span - 1; ++j) {
            const std::uint8_t b = seq[j];
            w_bits = (w_bits << 2) | static_cast<std::uint64_t>(b & 0x3u);
            n_bits = (n_bits << 1) | static_cast<std::uint64_t>(b >= kAlphabetSize);
        }

        if (!both_strands) {
            for (std::int64_t i = span - 1; i < seq_len; ++i) {
                const std::uint8_t b = seq[i];
                w_bits = (w_bits << 2) | static_cast<std::uint64_t>(b & 0x3u);
                n_bits = (n_bits << 1) | static_cast<std::uint64_t>(b >= kAlphabetSize);
                if ((n_bits & m1) == 0) {
                    dst[pos++] = static_cast<CodeT>(pext_u64(w_bits, m2));
                }
            }
        } else if (spec.is_palindromic) {
            for (std::int64_t i = span - 1; i < seq_len; ++i) {
                const std::uint8_t b = seq[i];
                w_bits = (w_bits << 2) | static_cast<std::uint64_t>(b & 0x3u);
                n_bits = (n_bits << 1) | static_cast<std::uint64_t>(b >= kAlphabetSize);
                if ((n_bits & m1) == 0) {
                    const std::uint64_t code = pext_u64(w_bits, m2);
                    dst[pos++] = static_cast<CodeT>(code);
                    dst[pos++] = static_cast<CodeT>(rc_perm[code]);
                }
            }
        } else {
            for (std::int64_t i = span - 1; i < seq_len; ++i) {
                const std::uint8_t b = seq[i];
                w_bits = (w_bits << 2) | static_cast<std::uint64_t>(b & 0x3u);
                n_bits = (n_bits << 1) | static_cast<std::uint64_t>(b >= kAlphabetSize);
                if ((n_bits & m1) == 0) {
                    dst[pos++] = static_cast<CodeT>(pext_u64(w_bits, m2));
                }
                if ((n_bits & mir1) == 0) {
                    dst[pos++] = static_cast<CodeT>(rc_perm[pext_u64(w_bits, mir2)]);
                }
            }
        }
    }
}

}  // namespace

CountMeta count_mask_direct(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    const MaskSpec& spec,
    const std::uint32_t* rc_perm,
    bool both_strands,
    std::int64_t* out_counts) {
    const std::size_t n_words = 1ULL << (2U * spec.order);
    std::memset(out_counts, 0, n_words * sizeof(std::int64_t));

    if (n_seqs == 0) {
        return CountMeta{0, 0};
    }

    const std::vector<SeqSlice> slices =
        build_seq_slices(offsets, n_seqs, static_cast<std::int64_t>(spec.span));
    if (slices.empty()) {
        return CountMeta{0, 0};
    }

    std::uint64_t total_win = 0;
    std::uint64_t total_loc = 0;

    const std::int64_t total_bases = offsets[n_seqs];
    if (slices.size() < 2 || total_bases < 65536) {
        for (const auto& sl : slices) {
            const CountMeta m = scan_mask_range(
                concat_bases + sl.seq_off,
                sl.t_start,
                sl.t_end,
                spec,
                rc_perm,
                both_strands,
                out_counts);
            total_win += m.n_windows;
            total_loc += m.n_loci;
        }
        return CountMeta{total_win, total_loc};
    }

#ifdef _OPENMP
    const int n_threads = std::min(omp_get_max_threads(), static_cast<int>(slices.size()));
#else
    const int n_threads = 1;
#endif

    std::vector<std::vector<std::uint64_t>> thread_hists(
        static_cast<std::size_t>(n_threads), std::vector<std::uint64_t>(n_words, 0));

#pragma omp parallel num_threads(n_threads) reduction(+ : total_win, total_loc)
    {
#ifdef _OPENMP
        const int tid = omp_get_thread_num();
#else
        const int tid = 0;
#endif
        std::uint64_t* local_hist = thread_hists[static_cast<std::size_t>(tid)].data();

#pragma omp for schedule(dynamic, 4)
        for (std::size_t idx = 0; idx < slices.size(); ++idx) {
            const SeqSlice& sl = slices[idx];
            const CountMeta m = scan_mask_range(
                concat_bases + sl.seq_off,
                sl.t_start,
                sl.t_end,
                spec,
                rc_perm,
                both_strands,
                local_hist);
            total_win += m.n_windows;
            total_loc += m.n_loci;
        }
    }

    for (int t = 0; t < n_threads; ++t) {
        const auto& h = thread_hists[static_cast<std::size_t>(t)];
        for (std::size_t c = 0; c < n_words; ++c) {
            out_counts[c] += static_cast<std::int64_t>(h[c]);
        }
    }

    return CountMeta{total_win, total_loc};
}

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
    std::int64_t* out_n_loci) {
    if (n_masks == 0) {
        return;
    }

    std::uint32_t max_span = 0;
    for (std::size_t m = 0; m < n_masks; ++m) {
        if (specs[m].order >= rc_perm_offsets_len) {
            throw std::invalid_argument("Mask order exceeds rc_perm_offsets length");
        }
        max_span = std::max(max_span, specs[m].span);
    }

    const std::int64_t total_bases = (n_seqs > 0) ? offsets[n_seqs] : 0;
    if (n_seqs == 0 || total_bases == 0) {
        for (std::size_t m = 0; m < n_masks; ++m) {
            const std::size_t n_words = 1ULL << (2U * specs[m].order);
            std::memset(out_counts + mask_out_offsets[m], 0, n_words * sizeof(std::int64_t));
            out_n_windows[m] = 0;
            out_n_loci[m] = 0;
        }
        return;
    }

    bool use_tree = false;
    if (method == BatchCountMethod::kWmerTree) {
        if (max_span > 12) {
            throw std::invalid_argument("w-mer marginalisation tree requires max_span <= 12");
        }
        use_tree = true;
    } else if (method == BatchCountMethod::kAuto) {
        if (max_span <= 12 && n_masks >= 16) {
            const std::uint64_t wmer_table = 1ULL << (2U * max_span);
            const std::uint64_t work_direct =
                static_cast<std::uint64_t>(total_bases) * static_cast<std::uint64_t>(n_masks);
            if (work_direct >= 8ULL * wmer_table) {
                use_tree = true;
            }
        }
    }

    if (use_tree) {
        count_masks_wmer_tree_impl(
            concat_bases,
            offsets,
            n_seqs,
            specs,
            n_masks,
            rc_perms_concat,
            rc_perm_offsets,
            mask_out_offsets,
            both_strands,
            max_span,
            out_counts,
            out_n_windows,
            out_n_loci);
        return;
    }

    // Direct batch path: parallelize across masks when many masks, else per mask.
    if (n_masks >= 4) {
#pragma omp parallel for schedule(dynamic, 1)
        for (std::size_t m = 0; m < n_masks; ++m) {
            const MaskSpec& spec = specs[m];
            const std::size_t n_words = 1ULL << (2U * spec.order);
            std::int64_t* dst = out_counts + mask_out_offsets[m];
            std::memset(dst, 0, n_words * sizeof(std::int64_t));
            const std::uint32_t* rc_perm = rc_perms_concat + rc_perm_offsets[spec.order];

            std::uint64_t n_win = 0;
            std::uint64_t n_loc = 0;
            const std::int64_t span = static_cast<std::int64_t>(spec.span);
            for (std::size_t s = 0; s < n_seqs; ++s) {
                const std::int64_t seq_off = offsets[s];
                const std::int64_t seq_len = offsets[s + 1] - seq_off;
                if (seq_len < span) {
                    continue;
                }
                const CountMeta cm = scan_mask_range(
                    concat_bases + seq_off,
                    0,
                    seq_len - span + 1,
                    spec,
                    rc_perm,
                    both_strands,
                    dst);
                n_win += cm.n_windows;
                n_loc += cm.n_loci;
            }
            out_n_windows[m] = static_cast<std::int64_t>(n_win);
            out_n_loci[m] = static_cast<std::int64_t>(n_loc);
        }
    } else {
        for (std::size_t m = 0; m < n_masks; ++m) {
            const MaskSpec& spec = specs[m];
            const std::uint32_t* rc_perm = rc_perms_concat + rc_perm_offsets[spec.order];
            const CountMeta cm = count_mask_direct(
                concat_bases,
                offsets,
                n_seqs,
                spec,
                rc_perm,
                both_strands,
                out_counts + mask_out_offsets[m]);
            out_n_windows[m] = static_cast<std::int64_t>(cm.n_windows);
            out_n_loci[m] = static_cast<std::int64_t>(cm.n_loci);
        }
    }
}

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
    std::int64_t* out_block_windows) {
    const std::size_t n_words = 1ULL << (2U * spec.order);
    if (n_blocks <= 0) {
        return 0;
    }
    std::memset(
        out_block_counts, 0, static_cast<std::size_t>(n_blocks) * n_words * sizeof(std::int32_t));
    std::memset(out_block_windows, 0, static_cast<std::size_t>(n_blocks) * sizeof(std::int64_t));

    if (n_seqs == 0) {
        return 0;
    }

    // Fast parallel path for single-block edge case.
    if (n_blocks == 1) {
        std::vector<std::int64_t> tmp(n_words, 0);
        const CountMeta cm = count_mask_direct(
            concat_bases, offsets, n_seqs, spec, rc_perm, both_strands, tmp.data());
        for (std::size_t c = 0; c < n_words; ++c) {
            if (tmp[c] > std::numeric_limits<std::int32_t>::max()) {
                throw std::overflow_error("Block count exceeded int32 maximum");
            }
            out_block_counts[c] = static_cast<std::int32_t>(tmp[c]);
        }
        out_block_windows[0] = static_cast<std::int64_t>(cm.n_windows);
        return cm.n_loci;
    }

    const auto buckets = build_block_buckets(
        offsets,
        n_seqs,
        static_cast<std::int64_t>(spec.span),
        seq_chunk_offsets,
        chunk_to_block,
        n_raw_chunks,
        block_size,
        n_blocks);

    std::uint64_t total_loci = 0;
    bool overflow = false;

#pragma omp parallel for schedule(dynamic, 1) reduction(+ : total_loci) reduction(|| : overflow) \
    if (n_blocks >= 4)
    for (std::int64_t b = 0; b < n_blocks; ++b) {
        const auto& slices = buckets[static_cast<std::size_t>(b)];
        if (slices.empty()) {
            continue;
        }
        std::vector<std::uint64_t> local_hist(n_words, 0);
        std::uint64_t b_win = 0;
        std::uint64_t b_loc = 0;
        for (const auto& sl : slices) {
            const CountMeta cm = scan_mask_range(
                concat_bases + sl.seq_off,
                sl.t_start,
                sl.t_end,
                spec,
                rc_perm,
                both_strands,
                local_hist.data());
            b_win += cm.n_windows;
            b_loc += cm.n_loci;
        }
        std::int32_t* dst = out_block_counts + static_cast<std::size_t>(b) * n_words;
        for (std::size_t c = 0; c < n_words; ++c) {
            if (local_hist[c] > static_cast<std::uint64_t>(std::numeric_limits<std::int32_t>::max())) {
                overflow = true;
            } else {
                dst[c] = static_cast<std::int32_t>(local_hist[c]);
            }
        }
        out_block_windows[b] = static_cast<std::int64_t>(b_win);
        total_loci += b_loc;
    }

    if (overflow) {
        throw std::overflow_error("Block count exceeded int32 maximum");
    }
    return total_loci;
}

void count_contiguous_kmers(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    std::uint32_t k,
    const std::uint32_t* rc_perm,
    bool both_strands,
    std::int64_t* out_counts) {
    const std::size_t n_words = 1ULL << (2U * k);
    std::memset(out_counts, 0, n_words * sizeof(std::int64_t));

    if (n_seqs == 0) {
        return;
    }

    const std::vector<SeqSlice> slices =
        build_seq_slices(offsets, n_seqs, static_cast<std::int64_t>(k));
    if (slices.empty()) {
        return;
    }

    const std::int64_t total_bases = offsets[n_seqs];
    if (slices.size() < 2 || total_bases < 65536 || k > 10) {
        // Keep RAM bounded for k > 10 by using a single shared histogram.
        for (const auto& sl : slices) {
            scan_contiguous_range_fwd(
                concat_bases + sl.seq_off, sl.t_start, sl.t_end, k, out_counts);
        }
    } else {
#ifdef _OPENMP
        const int n_threads = std::min(omp_get_max_threads(), static_cast<int>(slices.size()));
#else
        const int n_threads = 1;
#endif
        std::vector<std::vector<std::uint64_t>> thread_hists(
            static_cast<std::size_t>(n_threads), std::vector<std::uint64_t>(n_words, 0));

#pragma omp parallel num_threads(n_threads)
        {
#ifdef _OPENMP
            const int tid = omp_get_thread_num();
#else
            const int tid = 0;
#endif
            std::uint64_t* local_hist = thread_hists[static_cast<std::size_t>(tid)].data();

#pragma omp for schedule(dynamic, 4)
            for (std::size_t idx = 0; idx < slices.size(); ++idx) {
                const SeqSlice& sl = slices[idx];
                scan_contiguous_range_fwd(
                    concat_bases + sl.seq_off, sl.t_start, sl.t_end, k, local_hist);
            }
        }

        for (int t = 0; t < n_threads; ++t) {
            const auto& h = thread_hists[static_cast<std::size_t>(t)];
            for (std::size_t c = 0; c < n_words; ++c) {
                out_counts[c] += static_cast<std::int64_t>(h[c]);
            }
        }
    }

    if (both_strands) {
        fold_rc_inplace(out_counts, n_words, rc_perm);
    }
}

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
    std::int32_t* out_block_counts) {
    const std::size_t n_words = 1ULL << (2U * k);
    if (n_blocks <= 0) {
        return;
    }
    std::memset(
        out_block_counts, 0, static_cast<std::size_t>(n_blocks) * n_words * sizeof(std::int32_t));
    if (n_seqs == 0) {
        return;
    }

    if (n_blocks == 1) {
        std::vector<std::int64_t> tmp(n_words, 0);
        count_contiguous_kmers(
            concat_bases, offsets, n_seqs, k, rc_perm, both_strands, tmp.data());
        for (std::size_t c = 0; c < n_words; ++c) {
            if (tmp[c] > std::numeric_limits<std::int32_t>::max()) {
                throw std::overflow_error("Block count exceeded int32 maximum");
            }
            out_block_counts[c] = static_cast<std::int32_t>(tmp[c]);
        }
        return;
    }

    const auto buckets = build_block_buckets(
        offsets,
        n_seqs,
        static_cast<std::int64_t>(k),
        seq_chunk_offsets,
        chunk_to_block,
        n_raw_chunks,
        block_size,
        n_blocks);

    bool overflow = false;

#pragma omp parallel for schedule(dynamic, 1) reduction(|| : overflow) if (n_blocks >= 4)
    for (std::int64_t b = 0; b < n_blocks; ++b) {
        const auto& slices = buckets[static_cast<std::size_t>(b)];
        if (slices.empty()) {
            continue;
        }
        std::vector<std::uint64_t> local_hist(n_words, 0);
        for (const auto& sl : slices) {
            scan_contiguous_range_fwd(
                concat_bases + sl.seq_off, sl.t_start, sl.t_end, k, local_hist.data());
        }
        if (both_strands) {
            fold_rc_inplace(local_hist.data(), n_words, rc_perm);
        }
        std::int32_t* dst = out_block_counts + static_cast<std::size_t>(b) * n_words;
        for (std::size_t c = 0; c < n_words; ++c) {
            if (local_hist[c] > static_cast<std::uint64_t>(std::numeric_limits<std::int32_t>::max())) {
                overflow = true;
            } else {
                dst[c] = static_cast<std::int32_t>(local_hist[c]);
            }
        }
    }

    if (overflow) {
        throw std::overflow_error("Block count exceeded int32 maximum");
    }
}

void extract_sparse_seq_windows_u16(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    const MaskSpec& spec,
    const std::uint32_t* rc_perm,
    bool both_strands,
    std::vector<std::int64_t>& out_seq_offsets,
    std::vector<std::uint16_t>& out_word_codes) {
    extract_sparse_seq_windows_impl(
        concat_bases,
        offsets,
        n_seqs,
        spec,
        rc_perm,
        both_strands,
        out_seq_offsets,
        out_word_codes);
}

void extract_sparse_seq_windows_u32(
    const std::uint8_t* concat_bases,
    const std::int64_t* offsets,
    std::size_t n_seqs,
    const MaskSpec& spec,
    const std::uint32_t* rc_perm,
    bool both_strands,
    std::vector<std::int64_t>& out_seq_offsets,
    std::vector<std::uint32_t>& out_word_codes) {
    extract_sparse_seq_windows_impl(
        concat_bases,
        offsets,
        n_seqs,
        spec,
        rc_perm,
        both_strands,
        out_seq_offsets,
        out_word_codes);
}

}  // namespace damask
