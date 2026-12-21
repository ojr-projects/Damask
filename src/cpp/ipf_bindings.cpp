#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/vector.h>

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

#include "ipf_kernels.hpp"

namespace nb = nanobind;

void bind_ipf_kernels(nb::module_& m) {
    m.def(
        "ipf_single",
        [](nb::ndarray<const double, nb::ndim<1>, nb::c_contig, nb::device::cpu> counts,
           nb::ndarray<const double, nb::ndim<1>, nb::c_contig, nb::device::cpu> q_ref,
           nb::ndarray<const std::uint8_t, nb::ndim<1>, nb::c_contig, nb::device::cpu> mask,
           const std::vector<std::size_t>& shape,
           const std::vector<std::vector<std::size_t>>& margins,
           double tol,
           std::int32_t max_iter,
           nb::ndarray<double, nb::ndim<1>, nb::c_contig, nb::device::cpu> expected_out,
           nb::ndarray<double, nb::ndim<1>, nb::c_contig, nb::device::cpu> extrap_out,
           nb::ndarray<double, nb::ndim<1>, nb::c_contig, nb::device::cpu> alphas_out) {
            const damask::IPFPlan plan = damask::build_ipf_plan(shape, margins);
            const std::size_t n_cells = plan.n_cells;
            if (counts.shape(0) != n_cells || q_ref.shape(0) != n_cells ||
                mask.shape(0) != n_cells || expected_out.shape(0) != n_cells ||
                extrap_out.shape(0) != n_cells) {
                throw std::invalid_argument(
                    "counts, q_ref, mask, expected_out, and extrap_out must have length prod(shape)");
            }
            double* alphas_ptr = nullptr;
            if (alphas_out.shape(0) != 0) {
                if (alphas_out.shape(0) != plan.total_alpha_size) {
                    throw std::invalid_argument(
                        "alphas_out must have length 0 or sum of margin sizes");
                }
                alphas_ptr = alphas_out.data();
            }

            const double* counts_ptr = counts.data();
            const double* q_ref_ptr = q_ref.data();
            const std::uint8_t* mask_ptr = mask.data();
            double* exp_ptr = expected_out.data();
            double* extrap_ptr = extrap_out.data();

            damask::IPFMetrics met;
            {
                nb::gil_scoped_release release;
                met = damask::ipf_solve_single(
                    plan,
                    counts_ptr,
                    q_ref_ptr,
                    mask_ptr,
                    tol,
                    max_iter,
                    exp_ptr,
                    extrap_ptr,
                    alphas_ptr);
            }
            return nb::make_tuple(
                met.converged, met.n_iter, met.max_margin_err, met.max_rel_change);
        },
        nb::arg("counts").noconvert(),
        nb::arg("q_ref").noconvert(),
        nb::arg("mask").noconvert(),
        nb::arg("shape"),
        nb::arg("margins"),
        nb::arg("tol"),
        nb::arg("max_iter"),
        nb::arg("expected_out").noconvert(),
        nb::arg("extrap_out").noconvert(),
        nb::arg("alphas_out").noconvert(),
        "Run C++20 IPF on a single flattened contingency table with cumulative log-potentials.");

    m.def(
        "ipf_batch",
        [](nb::ndarray<const double, nb::ndim<2>, nb::c_contig, nb::device::cpu> counts_batch,
           nb::ndarray<const double, nb::ndim<2>, nb::c_contig, nb::device::cpu> q_refs_batch,
           nb::ndarray<const std::uint8_t, nb::ndim<2>, nb::c_contig, nb::device::cpu> masks_batch,
           const std::vector<std::size_t>& shape,
           const std::vector<std::vector<std::size_t>>& margins,
           double tol,
           std::int32_t max_iter,
           nb::ndarray<double, nb::ndim<2>, nb::c_contig, nb::device::cpu> expected_out,
           nb::ndarray<double, nb::ndim<2>, nb::c_contig, nb::device::cpu> extrap_out,
           nb::ndarray<std::uint8_t, nb::ndim<1>, nb::c_contig, nb::device::cpu> converged_out,
           nb::ndarray<std::int32_t, nb::ndim<1>, nb::c_contig, nb::device::cpu> n_iter_out) {
            const damask::IPFPlan plan = damask::build_ipf_plan(shape, margins);
            const std::size_t batch_size = counts_batch.shape(0);
            const std::size_t n_cells = plan.n_cells;
            const std::size_t q_b = q_refs_batch.shape(0);
            const std::size_t m_b = masks_batch.shape(0);

            if (counts_batch.shape(1) != n_cells || q_refs_batch.shape(1) != n_cells ||
                masks_batch.shape(1) != n_cells || expected_out.shape(0) != batch_size ||
                expected_out.shape(1) != n_cells || extrap_out.shape(0) != batch_size ||
                extrap_out.shape(1) != n_cells || converged_out.shape(0) != batch_size ||
                n_iter_out.shape(0) != batch_size) {
                throw std::invalid_argument("ipf_batch buffer shape mismatch");
            }
            if (batch_size > 0 && ((q_b != 1 && q_b != batch_size) || (m_b != 1 && m_b != batch_size))) {
                throw std::invalid_argument(
                    "q_refs_batch and masks_batch must have batch dimension 1 or batch_size");
            }

            const double* counts_ptr = counts_batch.data();
            const double* q_refs_ptr = q_refs_batch.data();
            const std::uint8_t* masks_ptr = masks_batch.data();
            double* exp_ptr = expected_out.data();
            double* extrap_ptr = extrap_out.data();
            std::uint8_t* conv_ptr = converged_out.data();
            std::int32_t* n_iter_ptr = n_iter_out.data();

            {
                nb::gil_scoped_release release;
                damask::ipf_solve_batch(
                    plan,
                    batch_size,
                    counts_ptr,
                    q_refs_ptr,
                    q_b,
                    masks_ptr,
                    m_b,
                    tol,
                    max_iter,
                    exp_ptr,
                    extrap_ptr,
                    conv_ptr,
                    n_iter_ptr);
            }
        },
        nb::arg("counts_batch").noconvert(),
        nb::arg("q_refs_batch").noconvert(),
        nb::arg("masks_batch").noconvert(),
        nb::arg("shape"),
        nb::arg("margins"),
        nb::arg("tol"),
        nb::arg("max_iter"),
        nb::arg("expected_out").noconvert(),
        nb::arg("extrap_out").noconvert(),
        nb::arg("converged_out").noconvert(),
        nb::arg("n_iter_out").noconvert(),
        "Run OpenMP-parallel batched C++20 IPF across B tables of identical shape.");
}
