#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>

#include "core.hpp"

namespace nb = nanobind;

// Phase 1 workers add their kernel binders here after completion:
// void bind_count_kernels(nb::module_ &m);
// void bind_ipf_kernels(nb::module_ &m);
// void bind_fibre_kernels(nb::module_ &m);

NB_MODULE(_core, m) {
    m.doc() = "Damask C++20/OpenMP accelerated core kernels";

    m.def("core_info", []() {
        const auto info = damask::get_core_info();
        nb::dict d;
        d["openmp"] = info.openmp;
        d["max_threads"] = info.max_threads;
        d["bmi2"] = info.bmi2;
        d["avx2"] = info.avx2;
        d["avx512f"] = info.avx512f;
        d["version"] = info.version;
        return d;
    }, "Return compile-time CPU ISA and OpenMP capabilities for damask._core.");

    // Zero-copy contract: ALWAYS attach .noconvert() on ndarray arguments
    // in Phase 1 bind_*_kernels (especially mutable output buffers!).
    m.def(
        "smoke_count_valid",
        [](nb::ndarray<const std::uint8_t, nb::ndim<1>, nb::c_contig, nb::device::cpu> bases) {
            return damask::smoke_count_valid(bases.data(), bases.shape(0));
        },
        nb::arg("bases").noconvert(),
        "Count valid DNA bases (< 4) in a contiguous uint8 array via OpenMP.");

    // Phase 1 kernel hooks wired here:
    // bind_count_kernels(m);
    // bind_ipf_kernels(m);
    // bind_fibre_kernels(m);
}
