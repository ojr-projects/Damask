#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace damask {

struct IPFMetrics {
    bool converged = false;
    std::int32_t n_iter = 0;
    double max_margin_err = 0.0;
    double max_rel_change = 0.0;
};

struct MarginSpec {
    std::size_t size = 0;
    std::size_t alpha_offset = 0;
    bool is_single_sum_axis = false;
    // Strided single-axis parameters (used when is_single_sum_axis == true)
    std::size_t outer = 0;
    std::size_t axis_len = 0;
    std::size_t inner = 0;
    // General flat lookup table (used when is_single_sum_axis == false)
    std::vector<std::uint32_t> cell_to_margin;
};

struct IPFPlan {
    std::vector<std::size_t> shape;
    std::size_t n_cells = 0;
    std::size_t total_alpha_size = 0;
    std::size_t max_margin_size = 0;
    std::size_t max_inner = 0;
    double mean_margin_size = 1.0;
    std::vector<MarginSpec> margins;
};

// Build a reusable read-only IPF margin plan for a given table shape and
// list of kept-axis tuples. Validates shape and margin axes.
IPFPlan build_ipf_plan(
    const std::vector<std::size_t>& shape,
    const std::vector<std::vector<std::size_t>>& margins);

// Solve a single IPF problem.
// - counts, q_ref, expected_out, extrap_out have length plan.n_cells.
// - mask has length plan.n_cells (0 = blanked, nonzero = active).
// - alphas_out is either nullptr (not requested) or length plan.total_alpha_size.
IPFMetrics ipf_solve_single(
    const IPFPlan& plan,
    const double* counts,
    const double* q_ref,
    const std::uint8_t* mask,
    double tol,
    std::int32_t max_iter,
    double* expected_out,
    double* extrap_out,
    double* alphas_out);

// Solve a batch of B IPF problems in parallel with OpenMP.
// - counts_batch, expected_out, extrap_out have shape (batch_size, plan.n_cells).
// - q_refs_batch has shape (q_ref_batch_size, plan.n_cells) where
//   q_ref_batch_size is either 1 (broadcast) or batch_size.
// - masks_batch has shape (mask_batch_size, plan.n_cells) where
//   mask_batch_size is either 1 (broadcast) or batch_size.
// - converged_out (uint8) and n_iter_out (int32) have length batch_size.
void ipf_solve_batch(
    const IPFPlan& plan,
    std::size_t batch_size,
    const double* counts_batch,
    const double* q_refs_batch,
    std::size_t q_ref_batch_size,
    const std::uint8_t* masks_batch,
    std::size_t mask_batch_size,
    double tol,
    std::int32_t max_iter,
    double* expected_out,
    double* extrap_out,
    std::uint8_t* converged_out,
    std::int32_t* n_iter_out);

}  // namespace damask
