#pragma once

#include <cstddef>
#include <cstdint>
#include <string>

namespace damask {

constexpr std::uint8_t kBaseA = 0;
constexpr std::uint8_t kBaseC = 1;
constexpr std::uint8_t kBaseG = 2;
constexpr std::uint8_t kBaseT = 3;
constexpr std::uint8_t kBaseInvalid = 255;
constexpr int kAlphabetSize = 4;

struct CoreInfo {
    bool openmp;
    int max_threads;
    bool bmi2;
    bool avx2;
    bool avx512f;
    std::string version;
};

CoreInfo get_core_info();

// OpenMP smoke kernel verifying zero-copy NumPy ndarray interop.
std::uint64_t smoke_count_valid(const std::uint8_t* bases, std::size_t n);

}  // namespace damask
