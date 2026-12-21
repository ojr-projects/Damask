#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/pair.h>

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <vector>

#include "count_kernels.hpp"

namespace nb = nanobind;

namespace {

using U8Arr1D = nb::ndarray<const std::uint8_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using BoolArr1D = nb::ndarray<const bool, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using U32Arr1D = nb::ndarray<const std::uint32_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using U64Arr1D = nb::ndarray<const std::uint64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using I32Arr1D = nb::ndarray<const std::int32_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using I64Arr1D = nb::ndarray<const std::int64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;

using MutI64Arr1D = nb::ndarray<std::int64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu>;
using MutI32Arr2D = nb::ndarray<std::int32_t, nb::ndim<2>, nb::c_contig, nb::device::cpu>;

std::size_t validate_csr_corpus(const U8Arr1D& concat_bases, const I64Arr1D& offsets) {
    if (offsets.shape(0) < 1) {
        throw std::invalid_argument("offsets must have length >= 1");
    }
    const std::size_t n_seqs = offsets.shape(0) - 1;
    const std::int64_t* off = offsets.data();
    if (off[0] != 0) {
        throw std::invalid_argument("offsets[0] must be 0");
    }
    if (static_cast<std::size_t>(off[n_seqs]) != concat_bases.shape(0)) {
        throw std::invalid_argument("offsets[-1] must equal len(concat_bases)");
    }
    for (std::size_t i = 0; i < n_seqs; ++i) {
        if (off[i + 1] < off[i]) {
            throw std::invalid_argument("offsets must be non-decreasing");
        }
    }
    return n_seqs;
}

void validate_rc_perm(const std::uint32_t* rc_ptr, std::size_t n_words) {
    for (std::size_t i = 0; i < n_words; ++i) {
        if (static_cast<std::size_t>(rc_ptr[i]) >= n_words) {
            throw std::invalid_argument("rc_perm entry out of range [0, 4**order)");
        }
    }
}

void validate_mask_order_span(std::uint32_t order, std::uint32_t span) {
    if (order < 2 || order > 12) {
        throw std::invalid_argument("mask order must lie in [2, 12]");
    }
    if (span < order || span > 32) {
        throw std::invalid_argument("mask span must lie in [order, 32]");
    }
}

template <typename T>
nb::ndarray<nb::numpy, T, nb::ndim<1>> vec_to_numpy_1d(std::vector<T>&& vec) {
    const std::size_t n = vec.size();
    auto* heap_vec = new std::vector<T>(std::move(vec));
    nb::capsule owner(heap_vec, [](void* p) noexcept {
        delete static_cast<std::vector<T>*>(p);
    });
    return nb::ndarray<nb::numpy, T, nb::ndim<1>>(heap_vec->data(), {n}, owner);
}

}  // namespace

// Wired into src/cpp/bindings.cpp by the coordinator:
void bind_count_kernels(nb::module_& m) {
    m.def(
        "count_mask",
        [](U8Arr1D concat_bases,
           I64Arr1D offsets,
           std::uint64_t bitmask_2bit,
           std::uint64_t bitmask_1bit,
           std::uint64_t mirror_bitmask_2bit,
           std::uint64_t mirror_bitmask_1bit,
           std::uint32_t order,
           std::uint32_t span,
           bool is_palindromic,
           U32Arr1D rc_perm,
           bool both_strands,
           MutI64Arr1D out_counts) {
            const std::size_t n_seqs = validate_csr_corpus(concat_bases, offsets);
            validate_mask_order_span(order, span);
            const std::size_t n_words = 1ULL << (2U * order);
            if (rc_perm.shape(0) != n_words) {
                throw std::invalid_argument("rc_perm length must equal 4**order");
            }
            validate_rc_perm(rc_perm.data(), n_words);
            if (out_counts.shape(0) != n_words) {
                throw std::invalid_argument("out_counts length must equal 4**order");
            }

            const damask::MaskSpec spec{
                bitmask_2bit,
                bitmask_1bit,
                mirror_bitmask_2bit,
                mirror_bitmask_1bit,
                order,
                span,
                is_palindromic,
            };
            const auto* bases_ptr = concat_bases.data();
            const auto* off_ptr = offsets.data();
            const auto* rc_ptr = rc_perm.data();
            auto* out_ptr = out_counts.data();

            damask::CountMeta meta{};
            {
                nb::gil_scoped_release release;
                meta = damask::count_mask_direct(
                    bases_ptr, off_ptr, n_seqs, spec, rc_ptr, both_strands, out_ptr);
            }
            return std::make_pair(meta.n_windows, meta.n_loci);
        },
        nb::arg("concat_bases").noconvert(),
        nb::arg("offsets").noconvert(),
        nb::arg("bitmask_2bit"),
        nb::arg("bitmask_1bit"),
        nb::arg("mirror_bitmask_2bit"),
        nb::arg("mirror_bitmask_1bit"),
        nb::arg("order"),
        nb::arg("span"),
        nb::arg("is_palindromic"),
        nb::arg("rc_perm").noconvert(),
        nb::arg("both_strands"),
        nb::arg("out_counts").noconvert(),
        "Count a single sparse mask into a preallocated int64 buffer.");

    m.def(
        "count_masks_batch",
        [](U8Arr1D concat_bases,
           I64Arr1D offsets,
           U64Arr1D bitmasks_2bit,
           U64Arr1D bitmasks_1bit,
           U64Arr1D mirror_bitmasks_2bit,
           U64Arr1D mirror_bitmasks_1bit,
           U32Arr1D orders,
           U32Arr1D spans,
           BoolArr1D is_palindromic,
           U32Arr1D rc_perms_concat,
           I64Arr1D rc_perm_offsets,
           I64Arr1D mask_out_offsets,
           bool both_strands,
           int method,
           MutI64Arr1D out_counts,
           MutI64Arr1D out_n_windows,
           MutI64Arr1D out_n_loci) {
            const std::size_t n_seqs = validate_csr_corpus(concat_bases, offsets);
            const std::size_t n_masks = orders.shape(0);
            if (bitmasks_2bit.shape(0) != n_masks || bitmasks_1bit.shape(0) != n_masks ||
                mirror_bitmasks_2bit.shape(0) != n_masks ||
                mirror_bitmasks_1bit.shape(0) != n_masks || spans.shape(0) != n_masks ||
                is_palindromic.shape(0) != n_masks || mask_out_offsets.shape(0) != n_masks ||
                out_n_windows.shape(0) != n_masks || out_n_loci.shape(0) != n_masks) {
                throw std::invalid_argument("Mismatched per-mask array lengths in count_masks_batch");
            }
            if (method < 0 || method > 2) {
                throw std::invalid_argument("method must be 0 (auto), 1 (direct), or 2 (tree)");
            }

            std::vector<damask::MaskSpec> specs(n_masks);
            const std::size_t out_len = out_counts.shape(0);
            const std::size_t rc_len = rc_perms_concat.shape(0);
            const std::size_t rc_off_len = rc_perm_offsets.shape(0);
            std::vector<bool> validated_orders(rc_off_len, false);
            for (std::size_t i = 0; i < n_masks; ++i) {
                const std::uint32_t ord = orders.data()[i];
                const std::uint32_t sp = spans.data()[i];
                validate_mask_order_span(ord, sp);
                const std::size_t n_words = 1ULL << (2U * ord);
                const std::int64_t out_off = mask_out_offsets.data()[i];
                if (out_off < 0 || static_cast<std::size_t>(out_off) + n_words > out_len) {
                    throw std::invalid_argument("mask_out_offsets exceeds out_counts buffer");
                }
                if (ord >= rc_off_len) {
                    throw std::invalid_argument("order exceeds rc_perm_offsets length");
                }
                const std::int64_t r_off = rc_perm_offsets.data()[ord];
                if (r_off < 0 || static_cast<std::size_t>(r_off) + n_words > rc_len) {
                    throw std::invalid_argument("rc_perm_offsets exceeds rc_perms_concat buffer");
                }
                if (!validated_orders[ord]) {
                    validate_rc_perm(rc_perms_concat.data() + r_off, n_words);
                    validated_orders[ord] = true;
                }
                specs[i] = damask::MaskSpec{
                    bitmasks_2bit.data()[i],
                    bitmasks_1bit.data()[i],
                    mirror_bitmasks_2bit.data()[i],
                    mirror_bitmasks_1bit.data()[i],
                    ord,
                    sp,
                    is_palindromic.data()[i],
                };
            }

            const auto* bases_ptr = concat_bases.data();
            const auto* off_ptr = offsets.data();
            const auto* rc_ptr = rc_perms_concat.data();
            const auto* rc_off_ptr = rc_perm_offsets.data();
            const auto* m_off_ptr = mask_out_offsets.data();
            auto* out_c_ptr = out_counts.data();
            auto* out_w_ptr = out_n_windows.data();
            auto* out_l_ptr = out_n_loci.data();

            {
                nb::gil_scoped_release release;
                damask::count_masks_batch(
                    bases_ptr,
                    off_ptr,
                    n_seqs,
                    specs.data(),
                    n_masks,
                    rc_ptr,
                    rc_off_ptr,
                    rc_off_len,
                    m_off_ptr,
                    both_strands,
                    static_cast<damask::BatchCountMethod>(method),
                    out_c_ptr,
                    out_w_ptr,
                    out_l_ptr);
            }
        },
        nb::arg("concat_bases").noconvert(),
        nb::arg("offsets").noconvert(),
        nb::arg("bitmasks_2bit").noconvert(),
        nb::arg("bitmasks_1bit").noconvert(),
        nb::arg("mirror_bitmasks_2bit").noconvert(),
        nb::arg("mirror_bitmasks_1bit").noconvert(),
        nb::arg("orders").noconvert(),
        nb::arg("spans").noconvert(),
        nb::arg("is_palindromic").noconvert(),
        nb::arg("rc_perms_concat").noconvert(),
        nb::arg("rc_perm_offsets").noconvert(),
        nb::arg("mask_out_offsets").noconvert(),
        nb::arg("both_strands"),
        nb::arg("method"),
        nb::arg("out_counts").noconvert(),
        nb::arg("out_n_windows").noconvert(),
        nb::arg("out_n_loci").noconvert(),
        "Batch-count multiple sparse masks (auto direct or exact w-mer marginalisation tree).");

    m.def(
        "count_mask_blocks",
        [](U8Arr1D concat_bases,
           I64Arr1D offsets,
           std::uint64_t bitmask_2bit,
           std::uint64_t bitmask_1bit,
           std::uint64_t mirror_bitmask_2bit,
           std::uint64_t mirror_bitmask_1bit,
           std::uint32_t order,
           std::uint32_t span,
           bool is_palindromic,
           U32Arr1D rc_perm,
           bool both_strands,
           I64Arr1D seq_chunk_offsets,
           I32Arr1D chunk_to_block,
           std::int64_t block_size,
           std::int64_t n_blocks,
           MutI32Arr2D out_block_counts,
           MutI64Arr1D out_block_windows) {
            const std::size_t n_seqs = validate_csr_corpus(concat_bases, offsets);
            validate_mask_order_span(order, span);
            const std::size_t n_words = 1ULL << (2U * order);
            if (rc_perm.shape(0) != n_words) {
                throw std::invalid_argument("rc_perm length must equal 4**order");
            }
            validate_rc_perm(rc_perm.data(), n_words);
            if (seq_chunk_offsets.shape(0) != n_seqs + 1) {
                throw std::invalid_argument("seq_chunk_offsets length must equal n_seqs + 1");
            }
            if (n_blocks < 0) {
                throw std::invalid_argument("n_blocks must be >= 0");
            }
            if (static_cast<std::int64_t>(out_block_counts.shape(0)) != n_blocks ||
                out_block_counts.shape(1) != n_words) {
                throw std::invalid_argument("out_block_counts must have shape (n_blocks, 4**order)");
            }
            if (static_cast<std::int64_t>(out_block_windows.shape(0)) != n_blocks) {
                throw std::invalid_argument("out_block_windows must have length n_blocks");
            }

            const damask::MaskSpec spec{
                bitmask_2bit,
                bitmask_1bit,
                mirror_bitmask_2bit,
                mirror_bitmask_1bit,
                order,
                span,
                is_palindromic,
            };
            const auto* bases_ptr = concat_bases.data();
            const auto* off_ptr = offsets.data();
            const auto* rc_ptr = rc_perm.data();
            const auto* sco_ptr = seq_chunk_offsets.data();
            const auto* ctb_ptr = chunk_to_block.data();
            const std::size_t n_raw = chunk_to_block.shape(0);
            auto* out_bc_ptr = out_block_counts.data();
            auto* out_bw_ptr = out_block_windows.data();

            std::uint64_t n_loci = 0;
            {
                nb::gil_scoped_release release;
                n_loci = damask::count_mask_blocks(
                    bases_ptr,
                    off_ptr,
                    n_seqs,
                    spec,
                    rc_ptr,
                    both_strands,
                    sco_ptr,
                    ctb_ptr,
                    n_raw,
                    block_size,
                    n_blocks,
                    out_bc_ptr,
                    out_bw_ptr);
            }
            return n_loci;
        },
        nb::arg("concat_bases").noconvert(),
        nb::arg("offsets").noconvert(),
        nb::arg("bitmask_2bit"),
        nb::arg("bitmask_1bit"),
        nb::arg("mirror_bitmask_2bit"),
        nb::arg("mirror_bitmask_1bit"),
        nb::arg("order"),
        nb::arg("span"),
        nb::arg("is_palindromic"),
        nb::arg("rc_perm").noconvert(),
        nb::arg("both_strands"),
        nb::arg("seq_chunk_offsets").noconvert(),
        nb::arg("chunk_to_block").noconvert(),
        nb::arg("block_size"),
        nb::arg("n_blocks"),
        nb::arg("out_block_counts").noconvert(),
        nb::arg("out_block_windows").noconvert(),
        "Count a single sparse mask into macro-blocked int32 counts and int64 block_windows.");

    m.def(
        "count_contiguous_kmers",
        [](U8Arr1D concat_bases,
           I64Arr1D offsets,
           std::uint32_t k,
           U32Arr1D rc_perm,
           bool both_strands,
           MutI64Arr1D out_counts) {
            const std::size_t n_seqs = validate_csr_corpus(concat_bases, offsets);
            if (k < 1 || k > 14) {
                throw std::invalid_argument("k must lie in [1, 14]");
            }
            const std::size_t n_words = 1ULL << (2U * k);
            if (rc_perm.shape(0) != n_words) {
                throw std::invalid_argument("rc_perm length must equal 4**k");
            }
            validate_rc_perm(rc_perm.data(), n_words);
            if (out_counts.shape(0) != n_words) {
                throw std::invalid_argument("out_counts length must equal 4**k");
            }

            const auto* bases_ptr = concat_bases.data();
            const auto* off_ptr = offsets.data();
            const auto* rc_ptr = rc_perm.data();
            auto* out_ptr = out_counts.data();

            {
                nb::gil_scoped_release release;
                damask::count_contiguous_kmers(
                    bases_ptr, off_ptr, n_seqs, k, rc_ptr, both_strands, out_ptr);
            }
        },
        nb::arg("concat_bases").noconvert(),
        nb::arg("offsets").noconvert(),
        nb::arg("k"),
        nb::arg("rc_perm").noconvert(),
        nb::arg("both_strands"),
        nb::arg("out_counts").noconvert(),
        "Count contiguous k-mers (1 <= k <= 14) into a preallocated int64 buffer.");

    m.def(
        "count_contiguous_kmer_blocks",
        [](U8Arr1D concat_bases,
           I64Arr1D offsets,
           std::uint32_t k,
           U32Arr1D rc_perm,
           bool both_strands,
           I64Arr1D seq_chunk_offsets,
           I32Arr1D chunk_to_block,
           std::int64_t block_size,
           std::int64_t n_blocks,
           MutI32Arr2D out_block_counts) {
            const std::size_t n_seqs = validate_csr_corpus(concat_bases, offsets);
            if (k < 1 || k > 14) {
                throw std::invalid_argument("k must lie in [1, 14]");
            }
            const std::size_t n_words = 1ULL << (2U * k);
            if (rc_perm.shape(0) != n_words) {
                throw std::invalid_argument("rc_perm length must equal 4**k");
            }
            validate_rc_perm(rc_perm.data(), n_words);
            if (seq_chunk_offsets.shape(0) != n_seqs + 1) {
                throw std::invalid_argument("seq_chunk_offsets length must equal n_seqs + 1");
            }
            if (n_blocks < 0) {
                throw std::invalid_argument("n_blocks must be >= 0");
            }
            if (static_cast<std::int64_t>(out_block_counts.shape(0)) != n_blocks ||
                out_block_counts.shape(1) != n_words) {
                throw std::invalid_argument("out_block_counts must have shape (n_blocks, 4**k)");
            }

            const auto* bases_ptr = concat_bases.data();
            const auto* off_ptr = offsets.data();
            const auto* rc_ptr = rc_perm.data();
            const auto* sco_ptr = seq_chunk_offsets.data();
            const auto* ctb_ptr = chunk_to_block.data();
            const std::size_t n_raw = chunk_to_block.shape(0);
            auto* out_bc_ptr = out_block_counts.data();

            {
                nb::gil_scoped_release release;
                damask::count_contiguous_kmer_blocks(
                    bases_ptr,
                    off_ptr,
                    n_seqs,
                    k,
                    rc_ptr,
                    both_strands,
                    sco_ptr,
                    ctb_ptr,
                    n_raw,
                    block_size,
                    n_blocks,
                    out_bc_ptr);
            }
        },
        nb::arg("concat_bases").noconvert(),
        nb::arg("offsets").noconvert(),
        nb::arg("k"),
        nb::arg("rc_perm").noconvert(),
        nb::arg("both_strands"),
        nb::arg("seq_chunk_offsets").noconvert(),
        nb::arg("chunk_to_block").noconvert(),
        nb::arg("block_size"),
        nb::arg("n_blocks"),
        nb::arg("out_block_counts").noconvert(),
        "Count macro-blocked contiguous k-mers into a preallocated (n_blocks, 4**k) int32 buffer.");

    m.def(
        "extract_sparse_seq_windows",
        [](U8Arr1D concat_bases,
           I64Arr1D offsets,
           std::uint64_t bitmask_2bit,
           std::uint64_t bitmask_1bit,
           std::uint64_t mirror_bitmask_2bit,
           std::uint64_t mirror_bitmask_1bit,
           std::uint32_t order,
           std::uint32_t span,
           bool is_palindromic,
           U32Arr1D rc_perm,
           bool both_strands) -> nb::tuple {
            const std::size_t n_seqs = validate_csr_corpus(concat_bases, offsets);
            validate_mask_order_span(order, span);
            const std::size_t n_words = 1ULL << (2U * order);
            if (rc_perm.shape(0) != n_words) {
                throw std::invalid_argument("rc_perm length must equal 4**order");
            }
            validate_rc_perm(rc_perm.data(), n_words);

            const damask::MaskSpec spec{
                bitmask_2bit,
                bitmask_1bit,
                mirror_bitmask_2bit,
                mirror_bitmask_1bit,
                order,
                span,
                is_palindromic,
            };
            const auto* bases_ptr = concat_bases.data();
            const auto* off_ptr = offsets.data();
            const auto* rc_ptr = rc_perm.data();

            std::vector<std::int64_t> seq_offsets;
            if (order <= 8) {
                std::vector<std::uint16_t> word_codes;
                {
                    nb::gil_scoped_release release;
                    damask::extract_sparse_seq_windows_u16(
                        bases_ptr,
                        off_ptr,
                        n_seqs,
                        spec,
                        rc_ptr,
                        both_strands,
                        seq_offsets,
                        word_codes);
                }
                return nb::make_tuple(
                    vec_to_numpy_1d(std::move(seq_offsets)),
                    vec_to_numpy_1d(std::move(word_codes)));
            }
            std::vector<std::uint32_t> word_codes;
            {
                nb::gil_scoped_release release;
                damask::extract_sparse_seq_windows_u32(
                    bases_ptr,
                    off_ptr,
                    n_seqs,
                    spec,
                    rc_ptr,
                    both_strands,
                    seq_offsets,
                    word_codes);
            }
            return nb::make_tuple(
                vec_to_numpy_1d(std::move(seq_offsets)),
                vec_to_numpy_1d(std::move(word_codes)));
        },
        nb::arg("concat_bases").noconvert(),
        nb::arg("offsets").noconvert(),
        nb::arg("bitmask_2bit"),
        nb::arg("bitmask_1bit"),
        nb::arg("mirror_bitmask_2bit"),
        nb::arg("mirror_bitmask_1bit"),
        nb::arg("order"),
        nb::arg("span"),
        nb::arg("is_palindromic"),
        nb::arg("rc_perm").noconvert(),
        nb::arg("both_strands"),
        "Extract deterministic CSR (seq_offsets, word_codes) of valid windows per sequence.");
}
