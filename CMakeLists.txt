# hypercom-core: a header-only C++17 library (include/hypercom/), and its test driver.
#
#   cmake -S . -B build
#   cmake --build build --config Release
#   ctest --test-dir build -C Release -V
#
# Options: HYPERCOM_BUILD_TESTS (the test driver and ctest; on when this is the top-level project), HYPERCOM_KNOBS (test-only limits
# lowered, so small grids take the paths of huge ones), HYPERCOM_SANITIZE (ASan + UBSan; GCC and clang), HYPERCOM_BENCH (also build
# bench_batch, which times one saved kernel batch).
# As a library: add_subdirectory(hypercom-core) or FetchContent, then target_link_libraries(<target> PRIVATE hypercom::core).
cmake_minimum_required(VERSION 3.20)

# Release unless a build type is given, for single-config generators (Ninja, Makefiles); set before project(), which would set Debug
# on MSVC and clang-cl
get_property(hypercom_multi_config GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR AND NOT hypercom_multi_config AND NOT CMAKE_BUILD_TYPE
   AND NOT DEFINED ENV{CMAKE_BUILD_TYPE})
  set(CMAKE_BUILD_TYPE Release CACHE STRING "build type" FORCE)
endif()

project(hypercom_core LANGUAGES CXX)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
  set(hypercom_top_level ON)
else()
  set(hypercom_top_level OFF)
endif()
option(HYPERCOM_BUILD_TESTS "build the test driver and register it with ctest" ${hypercom_top_level})
option(HYPERCOM_KNOBS "lower the kernels' test-only limits (test builds only)" OFF)
option(HYPERCOM_SANITIZE "build the driver with AddressSanitizer and UndefinedBehaviorSanitizer (GCC, clang)" OFF)
option(HYPERCOM_BENCH "also build tests/bench_batch.cpp" OFF)

find_package(Threads REQUIRED)

# The library: headers only
add_library(hypercom_core INTERFACE)
add_library(hypercom::core ALIAS hypercom_core)
target_include_directories(hypercom_core INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(hypercom_core INTERFACE cxx_std_17)
target_link_libraries(hypercom_core INTERFACE Threads::Threads)
# No fused multiply-adds (influence.h, chol.h): GCC ignores the standard pragma in C++ and fuses wherever its target has FMA (arm64,
# or x86-64 when the build targets FMA; g++ on GitHub's Ubuntu 26.04 runner fused in a plain Release build)
if(MSVC)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    target_compile_options(hypercom_core INTERFACE /clang:-ffp-contract=off)
  endif()
else()
  target_compile_options(hypercom_core INTERFACE -ffp-contract=off)
endif()

if(NOT HYPERCOM_BUILD_TESTS)
  return()
endif()

# The test driver: the core's kernels checked bit for bit against R HyperCom's outputs (tests/fixtures)
add_executable(driver tests/driver.cpp tests/driver_score.cpp tests/driver_influence.cpp)
target_include_directories(driver PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
target_link_libraries(driver PRIVATE hypercom::core)
set_target_properties(driver PROPERTIES CXX_EXTENSIONS OFF)
if(MSVC)
  target_compile_options(driver PRIVATE /W3 /EHsc)
else()
  target_compile_options(driver PRIVATE -Wall -Wextra -pedantic)
endif()
if(HYPERCOM_KNOBS)
  # the same knobs as tests/build.sh's knobs variant
  target_compile_definitions(driver PRIVATE HYPERCOM_CACHE_BUDGET=262144 HYPERCOM_LOCAL_FROM=0 HYPERCOM_CHUNK_MAX=16384
                             HYPERCOM_BUCKET_MAX=131072 HYPERCOM_GRID_MAX=4294967296 HYPERCOM_SCREEN_WIDE)
endif()
if(HYPERCOM_SANITIZE)
  if(MSVC)
    message(FATAL_ERROR "HYPERCOM_SANITIZE needs GCC or clang")
  endif()
  target_compile_options(driver PRIVATE -fsanitize=address,undefined -fno-sanitize-recover=undefined -fno-omit-frame-pointer -g)
  target_link_options(driver PRIVATE -fsanitize=address,undefined)
endif()

enable_testing()
add_test(NAME driver COMMAND driver ${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures 1,2,3)

if(HYPERCOM_BENCH)
  add_executable(bench_batch tests/bench_batch.cpp tests/driver_score.cpp)
  target_include_directories(bench_batch PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/tests)
  target_link_libraries(bench_batch PRIVATE hypercom::core)
endif()
