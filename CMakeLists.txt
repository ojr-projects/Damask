cmake_minimum_required(VERSION 3.26)

project(damask LANGUAGES CXX VERSION 0.1.0)

# ---------------------------------------------------------------------------
# Options
# ---------------------------------------------------------------------------
option(DAMASK_NATIVE "Compile with -march=native (enables BMI2/AVX2/AVX-512 on Zen 4)" ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

set(DAMASK_CXX_FLAGS "$<$<CONFIG:Release,RelWithDebInfo>:-O3>")
if(DAMASK_NATIVE)
  list(APPEND DAMASK_CXX_FLAGS -march=native)
endif()
list(APPEND DAMASK_CXX_FLAGS -Wall -Wextra)

find_package(OpenMP REQUIRED COMPONENTS CXX)

# ---------------------------------------------------------------------------
# Core CPU library (no Python dependency)
# Phase 1 workers add their translation units here (count_kernels.cpp,
# ipf_kernels.cpp, fibre_kernels.cpp).
# ---------------------------------------------------------------------------
add_library(damask_core STATIC
  src/cpp/core.cpp
  src/cpp/count_kernels.cpp
  src/cpp/ipf_kernels.cpp
  src/cpp/fibre_kernels.cpp
)
target_include_directories(damask_core PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/src/cpp)
target_compile_options(damask_core PRIVATE "$<$<COMPILE_LANGUAGE:CXX>:${DAMASK_CXX_FLAGS}>")
target_link_libraries(damask_core PUBLIC OpenMP::OpenMP_CXX)
target_compile_definitions(damask_core PRIVATE DAMASK_VERSION="${PROJECT_VERSION}")

# ---------------------------------------------------------------------------
# Python extension damask._core (nanobind)
# ---------------------------------------------------------------------------
find_package(Python 3.10 COMPONENTS Interpreter Development.Module REQUIRED)
execute_process(
  COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
  OUTPUT_STRIP_TRAILING_WHITESPACE
  OUTPUT_VARIABLE nanobind_ROOT
  COMMAND_ERROR_IS_FATAL ANY)
find_package(nanobind CONFIG REQUIRED)

nanobind_add_module(_core NB_STATIC
  src/cpp/bindings.cpp
  src/cpp/count_bindings.cpp
  src/cpp/ipf_bindings.cpp
  src/cpp/fibre_bindings.cpp
)
target_compile_options(_core PRIVATE "$<$<COMPILE_LANGUAGE:CXX>:${DAMASK_CXX_FLAGS}>")
target_link_libraries(_core PRIVATE damask_core)

install(TARGETS _core LIBRARY DESTINATION damask)
