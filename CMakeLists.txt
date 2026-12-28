# Set the minimum CMake version and policies for highest tested version
cmake_minimum_required(VERSION 3.15...3.30)

# Set up the project and ensure there is a working C++ compiler
project(rigel_ext LANGUAGES C CXX)

# Warn if the user invokes CMake directly
if (NOT SKBUILD)
  message(WARNING "\
  This CMake file is meant to be executed using 'scikit-build-core'. \
  Running it directly will almost certainly not produce the desired \
  result. If you are a user trying to install this package, use: \
  ===================================================================== \
   $ pip install . \
  ===================================================================== \
  For development with incremental rebuilds: \
  ===================================================================== \
   $ pip install nanobind scikit-build-core[pyproject] \
   $ pip install --no-build-isolation -ve . \
  =====================================================================")
endif()

# Don't use compiler extensions (e.g. -std=gnu++17 -> -std=c++17)
set(CMAKE_CXX_EXTENSIONS OFF)

# Release build by default
if (NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
  set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()

# --- Find Python and nanobind ------------------------------------------------

# Try to import all Python components potentially needed by nanobind
if (CMAKE_VERSION VERSION_LESS 3.18)
  set(DEV_MODULE Development)
else()
  set(DEV_MODULE Development.Module)
endif()

find_package(Python 3.12
  REQUIRED COMPONENTS Interpreter ${DEV_MODULE}
  OPTIONAL_COMPONENTS Development.SABIModule)

# Import nanobind through CMake's find_package mechanism
execute_process(
  COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
  OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE nanobind_ROOT)
find_package(nanobind CONFIG REQUIRED)

# Native extensions use std::thread; link platform threading support explicitly
# (required on Linux glibc < 2.34 such as manylinux_2_28 / RHEL 8 / Ubuntu 20.04).
set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)

# --- Build options ------------------------------------------------------------

# RIGEL_PORTABLE (default ON): omit -march=native, so a build runs on every machine of its architecture. A native
# build, tuned to the build host's CPU, dies with an illegal instruction on an older one; build one only for the
# machine it runs on, with -DRIGEL_PORTABLE=OFF (e.g. CMAKE_ARGS="-DRIGEL_PORTABLE=OFF" pip install ...).
option(RIGEL_PORTABLE "Build for every machine of the architecture (no -march=native)" ON)
# RIGEL_PROFILE_NATIVE (default OFF): symbols and frame pointers, no LTO, for a sampling profiler. pip strips the
# installed modules too unless told not to: -C cmake.define.RIGEL_PROFILE_NATIVE=ON -C install.strip=false.
option(RIGEL_PROFILE_NATIVE "Build with debug symbols and frame pointers, and without LTO, for a profiler" OFF)

# Rigel builds with GCC (9 or later) and Clang, whose vector types the native code uses. The flags are theirs. A Debug build keeps its own flags: no
# optimisation, assertions on, and no link-time optimisation.
#
# No build fuses a product into a sum. Left to itself a compiler does so wherever the processor can (arm64, and x86 with
# FMA), and which of two products it fuses differs from one copy of a formula to the next: a vector loop and the numbers
# left over beside it, or a function inlined for one thread and for several. Rounded as the source writes them, all copies
# give the same bits, on every processor.
set(RIGEL_OPT_FLAGS "")
set(RIGEL_NO_FP_STATE "")
set(RIGEL_NO_PSABI "")
if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
  list(APPEND RIGEL_OPT_FLAGS -ffp-contract=off "$<$<CONFIG:Release>:-O3;-DNDEBUG>")
  set(RIGEL_NO_FP_STATE "$<$<CONFIG:Release>:-fno-math-errno;-fno-trapping-math>")
  if(NOT RIGEL_PORTABLE)
    list(APPEND RIGEL_OPT_FLAGS -march=native)
  endif()
  if(RIGEL_PROFILE_NATIVE)
    list(APPEND RIGEL_OPT_FLAGS -g -fno-omit-frame-pointer)
  endif()
  set(RIGEL_NO_PSABI -Wno-psabi)
endif()

include(CheckIPOSupported)
check_ipo_supported(RESULT RIGEL_IPO_SUPPORTED)

# One native module, built and installed like every other: optimised, link-time optimised unless profiling, and
# importable as rigel.<name>. The headers in native/ and the vendored cgranges are visible to every module.
function(rigel_extension name)
  # nanobind strips a Release module's symbols unless told not to, which a profiler needs
  set(rigel_symbols "")
  if(RIGEL_PROFILE_NATIVE)
    set(rigel_symbols NOSTRIP)
  endif()
  nanobind_add_module(${name} NOMINSIZE STABLE_ABI ${rigel_symbols} ${ARGN})
  target_include_directories(${name} PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/src/rigel/native
    ${CMAKE_CURRENT_SOURCE_DIR}/src/rigel/cgranges)
  target_compile_options(${name} PRIVATE ${RIGEL_OPT_FLAGS})
  target_link_libraries(${name} PRIVATE Threads::Threads)
  if(RIGEL_IPO_SUPPORTED AND NOT RIGEL_PROFILE_NATIVE)
    set_property(TARGET ${name} PROPERTY INTERPROCEDURAL_OPTIMIZATION_RELEASE TRUE)
  endif()
  install(TARGETS ${name} LIBRARY DESTINATION rigel)
endfunction()

# --- htslib, which the BAM scanner links ----------------------------------------

# Prefer a shared htslib installed under an active conda environment ($PREFIX during conda-build, then $CONDA_PREFIX).
macro(_find_htslib_in_prefix _prefix _label)
  if(NOT HTSLIB_FOUND AND EXISTS "${_prefix}/include/htslib/hts.h")
    foreach(_lib libhts.dylib libhts.so)
      if(EXISTS "${_prefix}/lib/${_lib}")
        set(HTSLIB_FOUND TRUE)
        set(HTSLIB_INCLUDE_DIRS "${_prefix}/include")
        set(HTSLIB_LIBRARY_DIRS "${_prefix}/lib")
        set(HTSLIB_LIBRARIES "${_prefix}/lib/${_lib}")
        message(STATUS "htslib found via ${_label}: ${_prefix}")
        break()
      endif()
    endforeach()
  endif()
endmacro()

# conda-build's host environment ($PREFIX), then the active environment ($CONDA_PREFIX)
if(DEFINED ENV{PREFIX} AND NOT "$ENV{PREFIX}" STREQUAL "")
  _find_htslib_in_prefix("$ENV{PREFIX}" "conda PREFIX")
endif()
if(DEFINED ENV{CONDA_PREFIX} AND NOT "$ENV{CONDA_PREFIX}" STREQUAL "")
  _find_htslib_in_prefix("$ENV{CONDA_PREFIX}" "CONDA_PREFIX")
endif()

# pkg-config supplies the version-matched headers and resolved link paths. Its ordinary flags omit the
# private dependencies of a static libhts, so link only an actual shared htslib from that result.
if(NOT HTSLIB_FOUND)
  find_package(PkgConfig)
  if(PkgConfig_FOUND)
    pkg_check_modules(PC_HTSLIB QUIET htslib)
    foreach(_hts_candidate IN LISTS PC_HTSLIB_LINK_LIBRARIES)
      if(IS_ABSOLUTE "${_hts_candidate}" AND _hts_candidate MATCHES "/libhts(\\.[0-9]+)*\\.dylib$|/libhts\\.so(\\.[0-9]+)*$")
        set(HTSLIB_FOUND TRUE)
        set(HTSLIB_INCLUDE_DIRS ${PC_HTSLIB_INCLUDE_DIRS})
        set(HTSLIB_LIBRARIES "${_hts_candidate}")
        break()
      elseif(_hts_candidate MATCHES "/libhts\\.a$")
        message(FATAL_ERROR "htslib.pc selected static ${_hts_candidate}. Install a shared htslib.")
      endif()
    endforeach()
  endif()
endif()

# Final fallback: standard CMake search across CMAKE_PREFIX_PATH, system directories, and Homebrew/local prefixes.
if(NOT HTSLIB_FOUND)
  find_path(HTSLIB_INCLUDE_DIR
    NAMES htslib/hts.h
    PATHS /opt/homebrew /usr/local
    PATH_SUFFIXES include)
  find_library(HTSLIB_LIBRARY
    NAMES ${CMAKE_SHARED_LIBRARY_PREFIX}hts${CMAKE_SHARED_LIBRARY_SUFFIX}
    PATHS /opt/homebrew /usr/local
    PATH_SUFFIXES lib lib64)
  if(HTSLIB_INCLUDE_DIR AND HTSLIB_LIBRARY)
    if(HTSLIB_LIBRARY MATCHES "\\.a$")
      message(FATAL_ERROR
        "Only static htslib archive found (${HTSLIB_LIBRARY}) without pkg-config. "
        "Linking static libhts.a requires its transitive dependencies (zlib, bzip2, lzma, libdeflate, etc.): "
        "install a shared libhts library and re-run.")
    endif()
    set(HTSLIB_FOUND TRUE)
    set(HTSLIB_INCLUDE_DIRS "${HTSLIB_INCLUDE_DIR}")
    set(HTSLIB_LIBRARY_DIRS "")
    set(HTSLIB_LIBRARIES "${HTSLIB_LIBRARY}")
    message(STATUS "htslib found via find_path/find_library: ${HTSLIB_LIBRARY}")
  endif()
endif()

if(NOT HTSLIB_FOUND)
  message(FATAL_ERROR
    "Shared htslib not found. The BAM scanner needs it: install htslib (e.g. conda install -c conda-forge htslib, "
    "brew install htslib, or apt install libhts-dev) and re-run.")
endif()

# --- The native modules ---------------------------------------------------------

# _bam_impl: the BAM scan, the annotated-BAM pass, and the calibration accumulator the scan fills
rigel_extension(_bam_impl
  src/rigel/native/scan/bam_module.cpp
  src/rigel/native/scan/bam_record.cpp
  src/rigel/native/scan/template_hits.cpp
  src/rigel/native/scan/bam_scanner.cpp
  src/rigel/native/scan/scan_result.cpp
  src/rigel/native/scan/annotation_writer.cpp
  src/rigel/native/calibration/accumulator.cpp
  src/rigel/native/calibration/accumulator_set.cpp
  src/rigel/native/calibration/deferred_fragments.cpp
  src/rigel/native/resolve/fragment_resolver.cpp
  src/rigel/native/testing/bam.cpp
  src/rigel/cgranges/cgranges.c)
target_include_directories(_bam_impl PRIVATE ${HTSLIB_INCLUDE_DIRS})
if(HTSLIB_LIBRARY_DIRS)
  target_link_directories(_bam_impl PRIVATE ${HTSLIB_LIBRARY_DIRS})
endif()
target_link_libraries(_bam_impl PRIVATE ${HTSLIB_LIBRARIES})

# _resolve_impl: a fragment's overlap resolution against the index
rigel_extension(_resolve_impl
  src/rigel/native/resolve/resolve_module.cpp
  src/rigel/native/resolve/fragment_resolver.cpp
  src/rigel/native/testing/resolve.cpp
  src/rigel/cgranges/cgranges.c)

# _scoring_impl: per-fragment likelihoods. Targeted floating-point flags in Release builds (no math errno, no FP
# traps) without -ffast-math, preserving exact -inf sentinels and IEEE division/transcendentals.
rigel_extension(_scoring_impl src/rigel/native/scoring.cpp src/rigel/native/testing/scoring.cpp)
target_compile_options(_scoring_impl PRIVATE ${RIGEL_NO_FP_STATE})

# _em_impl: the locus EM. No fast-math: it would let the compiler reassociate the E-step's Kahan compensated sums away.
# Its lane kernel handles AVX2's 32-byte vectors in a module built for SSE2; every function that does is inlined into the
# kernel compiled for AVX2, so the ABI notice GCC gives for them (-Wpsabi) is silenced.
rigel_extension(_em_impl src/rigel/native/em_solver.cpp src/rigel/native/testing/em.cpp)
target_compile_options(_em_impl PRIVATE ${RIGEL_NO_PSABI})

# _solve_impl: the calibration solve, the sweep's block pipeline in one call per sweep, and the capture reader's model
rigel_extension(_solve_impl src/rigel/native/solve_kernel.cpp src/rigel/native/testing/solve.cpp
                src/rigel/native/cut_shares.cpp src/rigel/native/capture_places.cpp)

# _density_impl: calibration's density fits, object by object
rigel_extension(_density_impl src/rigel/native/density.cpp)

# _frame_impl: the transcripts' observable pieces, which the capture-aware lengths are read on
rigel_extension(_frame_impl src/rigel/native/transcript_pieces.cpp)
