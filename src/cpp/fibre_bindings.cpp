#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>

#include <cstddef>
#include <cstdint>
#include <string>

#include "fibre_kernels.hpp"

namespace nb = nanobind;

namespace {

damask::FibreAlternative parse_alternative(const std::string& alt) {
    if (alt == "two-sided") {
        return damask::FibreAlternative::TwoSided;
    }
    if (alt == "greater") {
        return damask::FibreAlternative::Greater;
    }
    if (alt == "less") {
        return damask::FibreAlternative::Less;
    }
    throw nb::value_error(
        ("Invalid alternative: '" + alt + "'; expected 'two-sided', 'greater', or 'less'").c_str());
}

damask::TwoSidedMethod parse_two_sided_method(const std::string& method) {
    if (method == "minlike") {
        return damask::TwoSidedMethod::MinLike;
    }
    if (method == "doubled") {
        return damask::TwoSidedMethod::Doubled;
    }
    throw nb::value_error(
        ("Invalid two_sided_method: '" + method + "'; expected 'minlike' or 'doubled'").c_str());
}

}  // namespace

void bind_fibre_kernels(nb::module_& m) {
    m.def(
        "collapse_2r",
        [](nb::ndarray<const std::int64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu> counts_flat,
           int order,
           bool is_contrast,
           std::int32_t word_code,
           nb::ndarray<std::int64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu> out_table) {
            const int d = order + (is_contrast ? 1 : 0);
            if (order < 1 || d > damask::kMaxFibreDim) {
                throw nb::value_error("collapse_2r requires order >= 1 and d <= 8");
            }
            const std::size_t expected_in =
                (std::size_t{1} << (2 * order)) * (is_contrast ? 2U : 1U);
            const std::size_t expected_out = std::size_t{1} << d;
            if (counts_flat.shape(0) != expected_in) {
                throw nb::value_error("counts_flat length does not match 4^order (or 2 * 4^order)");
            }
            if (out_table.shape(0) != expected_out) {
                throw nb::value_error("out_table length does not match 2^d");
            }
            damask::collapse_2r_i64(
                counts_flat.data(), order, is_contrast, word_code, out_table.data());
        },
        nb::arg("counts_flat").noconvert(),
        nb::arg("order"),
        nb::arg("is_contrast"),
        nb::arg("word_code"),
        nb::arg("out_table").noconvert(),
        "Collapse a flat C-order (4,)^order or (4,)^order x 2 int64 count table into a 2^d table.");

    m.def(
        "exact_fibre_1d",
        [](nb::ndarray<const std::int64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu> table_flat,
           int d,
           const std::string& alternative,
           const std::string& two_sided_method,
           bool mid_p,
           bool compute_tarone_pmin) {
            if (d < damask::kMinFibreDim || d > damask::kMaxFibreDim) {
                throw nb::value_error("exact_fibre_1d requires d in [2, 8]");
            }
            const std::size_t expected = std::size_t{1} << d;
            if (table_flat.shape(0) != expected) {
                throw nb::value_error("table_flat length does not match 2^d");
            }
            const auto alt = parse_alternative(alternative);
            const auto ts_method = parse_two_sided_method(two_sided_method);
            const std::int64_t* ptr = table_flat.data();

            damask::Fibre1DResult res{};
            {
                nb::gil_scoped_release release;
                res = damask::exact_fibre_1d_kernel(
                    ptr, d, alt, ts_method, mid_p, compute_tarone_pmin);
            }

            nb::dict out;
            out["p_value"] = res.p_value;
            out["p_min_tarone"] = res.p_min_tarone;
            out["t_min"] = res.t_min;
            out["t_max"] = res.t_max;
            out["t_mode"] = res.t_mode;
            out["log_p_obs"] = res.log_p_obs;
            return out;
        },
        nb::arg("table_flat").noconvert(),
        nb::arg("d"),
        nb::arg("alternative") = "two-sided",
        nb::arg("two_sided_method") = "minlike",
        nb::arg("mid_p") = false,
        nb::arg("compute_tarone_pmin") = true,
        "Run exact 1D fibre test on a flat C-order (2,)^d int64 table.");

    m.def(
        "exact_fibre_batch",
        [](nb::ndarray<const std::int64_t, nb::ndim<1>, nb::c_contig, nb::device::cpu> counts_flat,
           int order,
           bool is_contrast,
           nb::ndarray<const std::int32_t, nb::ndim<1>, nb::c_contig, nb::device::cpu> word_codes,
           const std::string& alternative,
           const std::string& two_sided_method,
           bool mid_p,
           bool compute_tarone_pmin,
           nb::ndarray<double, nb::ndim<1>, nb::c_contig, nb::device::cpu> out_p_values,
           nb::ndarray<double, nb::ndim<1>, nb::c_contig, nb::device::cpu> out_p_min_tarone) {
            const int d = order + (is_contrast ? 1 : 0);
            if (order < 1 || d < damask::kMinFibreDim || d > damask::kMaxFibreDim) {
                throw nb::value_error("exact_fibre_batch requires order >= 1 and d in [2, 8]");
            }
            const std::size_t expected_in =
                (std::size_t{1} << (2 * order)) * (is_contrast ? 2U : 1U);
            if (counts_flat.shape(0) != expected_in) {
                throw nb::value_error("counts_flat length does not match 4^order (or 2 * 4^order)");
            }
            const std::size_t n_words = word_codes.shape(0);
            if (out_p_values.shape(0) != n_words || out_p_min_tarone.shape(0) != n_words) {
                throw nb::value_error("output arrays must match word_codes length");
            }
            const auto alt = parse_alternative(alternative);
            const auto ts_method = parse_two_sided_method(two_sided_method);

            const std::int64_t* counts_ptr = counts_flat.data();
            const std::int32_t* codes_ptr = word_codes.data();
            double* p_ptr = out_p_values.data();
            double* pmin_ptr = out_p_min_tarone.data();

            {
                nb::gil_scoped_release release;
                damask::exact_fibre_batch_kernel(
                    counts_ptr,
                    order,
                    is_contrast,
                    codes_ptr,
                    n_words,
                    alt,
                    ts_method,
                    mid_p,
                    compute_tarone_pmin,
                    p_ptr,
                    pmin_ptr);
            }
        },
        nb::arg("counts_flat").noconvert(),
        nb::arg("order"),
        nb::arg("is_contrast"),
        nb::arg("word_codes").noconvert(),
        nb::arg("alternative") = "two-sided",
        nb::arg("two_sided_method") = "minlike",
        nb::arg("mid_p") = false,
        nb::arg("compute_tarone_pmin") = true,
        nb::arg("out_p_values").noconvert(),
        nb::arg("out_p_min_tarone").noconvert(),
        "OpenMP batch collapse_2r + exact 1D fibre evaluation for multiple words.");
}
