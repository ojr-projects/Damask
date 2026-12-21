#pragma once

#include <cstddef>
#include <cstdint>

namespace damask {

// Maximum integer argument n cached in the precomputed lgamma(n + 1) table.
// Values above kLgammaLutMax fall back to std::lgamma (and paired Stirling
// differences for cancellation-free large-N log-weight deltas).
constexpr std::int64_t kLgammaLutMax = 100000;

// Supported fibre table dimensions d = table_2r.ndim (2^r for r=2..8, or
// 2^r x 2 binary contrast with d = r + 1 <= 8).
constexpr int kMinFibreDim = 2;
constexpr int kMaxFibreDim = 8;

// Relative tie tolerance for minlike two-sided exact p-values (Carbon [IMPORTANT-6]).
constexpr double kMinlikeTieTol = 1e-12;

// Geometric remainder cutoff for mode-centered and anchored tail sums.
constexpr double kTailRemainderTol = 1e-16;

enum class FibreAlternative : int {
    TwoSided = 0,
    Greater = 1,
    Less = 2,
};

enum class TwoSidedMethod : int {
    MinLike = 0,
    Doubled = 1,
};

struct Fibre1DResult {
    double p_value;
    double p_min_tarone;
    std::int64_t t_min;
    std::int64_t t_max;
    std::int64_t t_mode;
    double log_p_obs;
};

// Collapse a (4,)^order background table (is_contrast == false) or a
// (4,)^order x 2 binary contrast table (is_contrast == true) into a
// (2,)^order or (2,)^order x 2 match/mismatch table against MSB-first word_code.
//
// `counts` must have length 4^order (background) or 2 * 4^order (contrast).
// `out_table` must have length 2^d where d = order + (is_contrast ? 1 : 0).
void collapse_2r_i64(
    const std::int64_t* counts,
    int order,
    bool is_contrast,
    std::int32_t word_code,
    std::int64_t* out_table);

// Exact 1D fibre test on a C-order (2,)^d integer table (d in [2, 8]).
//
// Strict validity note: raw-count 1D fibre + Tarone pruning is strictly exact
// on single-strand tables and asymmetric masks (S != mirror(S)). It is NOT
// strictly exact on raw double-strand palindromic tables where self-conjugate
// words double-count and d_H < r pairs co-occur.
Fibre1DResult exact_fibre_1d_kernel(
    const std::int64_t* table_2r,
    int d,
    FibreAlternative alt,
    TwoSidedMethod ts_method,
    bool mid_p,
    bool compute_tarone_pmin);

// OpenMP-parallel batch collapse + exact 1D fibre evaluation over `n_words`
// MSB-first word codes from a single (4,)^order or (4,)^order x 2 count table.
void exact_fibre_batch_kernel(
    const std::int64_t* counts,
    int order,
    bool is_contrast,
    const std::int32_t* word_codes,
    std::size_t n_words,
    FibreAlternative alt,
    TwoSidedMethod ts_method,
    bool mid_p,
    bool compute_tarone_pmin,
    double* out_p_values,
    double* out_p_min_tarone);

}  // namespace damask
