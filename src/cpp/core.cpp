#include "core.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace damask {

CoreInfo get_core_info() {
    CoreInfo info;
#ifdef _OPENMP
    info.openmp = true;
    info.max_threads = omp_get_max_threads();
#else
    info.openmp = false;
    info.max_threads = 1;
#endif

#if defined(__BMI2__)
    info.bmi2 = true;
#else
    info.bmi2 = false;
#endif

#if defined(__AVX2__)
    info.avx2 = true;
#else
    info.avx2 = false;
#endif

#if defined(__AVX512F__)
    info.avx512f = true;
#else
    info.avx512f = false;
#endif

#ifndef DAMASK_VERSION
#define DAMASK_VERSION "0.1.0"
#endif

    info.version = DAMASK_VERSION;
    return info;
}

std::uint64_t smoke_count_valid(const std::uint8_t* bases, std::size_t n) {
    std::uint64_t total = 0;
#pragma omp parallel for reduction(+:total) schedule(static) if(n >= 65536)
    for (std::size_t i = 0; i < n; ++i) {
        total += static_cast<std::uint64_t>(bases[i] < kAlphabetSize);
    }
    return total;
}

}  // namespace damask
