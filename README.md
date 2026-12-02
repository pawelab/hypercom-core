# hypercom-core

The C++ kernels of HyperCom, shared by its R package ([pawelab/HyperCom](https://github.com/pawelab/HyperCom)) and its Python
package (`hypercom`, [pawelab/HyperCom-py](https://github.com/pawelab/HyperCom-py)). HyperCom scores cell-cell communication in
single-cell data on a hypergraph of cells and genes; this library holds the parts that take the time: the influence matrix from its
factors, the sender and receiver scores of each cell for each ligand-receptor pair, and the bounds behind their p-values. One source,
so R and Python give the same scores bit for bit on the same computer.

- Header-only C++17, no dependencies (no R, Python, BLAS or LAPACK headers); threads from the standard library.
- Builds with GCC, clang, Apple clang, MSVC and clang-cl on Linux, macOS and Windows, 64-bit only: x86-64 and arm64 with GCC and
  clang; x86-64 only with MSVC (it uses SSE intrinsics and `_umul128`).
- Results do not depend on the number of threads, the compiler, the CPU or the operating system. One exception: GCC fuses
  multiply-adds in the influence matrix wherever its target has FMA (arm64; x86-64 with an FMA `-march`) unless built with
  `-ffp-contract=off`, so its last bits can differ there (see `influence.h`). The CMake target `hypercom::core` passes the flag.

You do not need this repository to use HyperCom: the R and Python packages carry a copy of the headers.

## Layout

| header | what |
|---|---|
| `include/hypercom/score.h` | grid scoring, exact and memory mode (`hc::GridScore`); its stages in `grid_*.h` |
| `include/hypercom/grid_args.h` | the inputs both grid kernels read (`hc::GridArgs`) |
| `include/hypercom/grid_common.h` | what scoring, screening and the influence blocks share: sample blocks, keys, argument checks |
| `include/hypercom/grid_team.h` | scoring: limits, test knobs, a team of threads' buffers |
| `include/hypercom/grid_sort.h` | scoring: ranking the entries of one value range |
| `include/hypercom/grid_input.h` | scoring: the grid entries (exact values or memory-mode keys) |
| `include/hypercom/grid_buckets.h` | scoring: value ranges from a sample of the entries |
| `include/hypercom/grid_place.h` | scoring: counting and placing the entries, ranking them |
| `include/hypercom/grid_sums.h` | scoring: rank sums and scores |
| `include/hypercom/grid_passes.h` | scoring in several passes (less memory) |
| `include/hypercom/screen.h` | bounds of the scores for the p-values (`hc::GridScreen`) |
| `include/hypercom/screen_ids.h` | screening buffers a host keeps across calls (`hc::ScreenIds`) |
| `include/hypercom/influence.h` | the influence matrix from its woodbury factors (no LAPACK), its within-sample blocks, memory mode's tiles |
| `include/hypercom/chol.h` | the inverse of woodbury's hyperedge matrix (Cholesky, no LAPACK): the same bits on every computer and thread count |
| `include/hypercom/f2.h` | memory mode's log-domain integer keys |
| `include/hypercom/keys.h` | key, division and log arithmetic shared by the CPU and the GPU kernels |
| `include/hypercom/threads.h` | worker threads, interrupts, errors |
| `include/hypercom/platform.h`, `platform_impl.h` | what the kernels ask of the operating system: thread priority, physical memory |
| `include/hypercom/compat.h` | GCC, clang and MSVC differences |
| `include/hypercom/gpu/common.cuh`, `grid.cuh`, `rank.cuh`, `sweep.cuh` | GPU kernels (CUDA), Python package only |
| `tests/` | the test driver, its fixtures and build scripts |
| `tools/vendor.py` | copies the headers into a package |

The `*.h` headers are CPU code; `keys.h` is also compiled for the GPU. The `gpu/*.cuh` kernels go to the Python package only, which
compiles them at run time with CuPy (NVRTC), so wheels and the R package build without CUDA.

## Build and test

The tests run every kernel on saved inputs and check every output bit for bit against those of R HyperCom 0.3.2, at several thread
counts, plus the error messages and interrupts. Two cases are in git (`tests/fixtures/synth`, `tests/fixtures/small`).

Linux and macOS (CMake 3.20 or later, a C++17 compiler):

```
cmake -S . -B build
cmake --build build
ctest --test-dir build -V
```

Windows (Visual Studio 2019 or later with "Desktop development with C++"; in a "Developer PowerShell for VS" or any shell):

```
cmake -S . -B build
cmake --build build --config Release
ctest --test-dir build -C Release -V
```

- The driver ends with `OK: <n> checks, 0 failed`; `-V` shows its output (with `--output-on-failure` instead, ctest shows only
  `Passed` unless a check fails).
- CMake must know your Visual Studio: 3.20 or later for 2019, 3.21 for 2022, 4.2 for 2026. The CMake in a "Developer PowerShell for
  VS" is recent enough.
- clang-cl: add `-T ClangCL` to the first line, in a new build folder (`-B build-clangcl`; a folder configured for MSVC cannot
  switch). It needs the Visual Studio components "C++ Clang Compiler for Windows" and "MSBuild support for LLVM (clang-cl) toolset"
  (Visual Studio Installer, Individual components).
- Single-config generators (Ninja, Makefiles) build Release unless you give `-DCMAKE_BUILD_TYPE`.

Options (add to the first line; a new build folder for another compiler):

| option | what |
|---|---|
| `-DHYPERCOM_KNOBS=ON` | lowers the kernels' test-only limits, so the small cases take the paths of huge data |
| `-DHYPERCOM_SANITIZE=ON` | AddressSanitizer and UndefinedBehaviorSanitizer (GCC, clang) |
| `-DHYPERCOM_BENCH=ON` | also builds `bench_batch`, a developer benchmark; you supply its raw input files (see `tests/bench_batch.cpp`) |
| `-DCMAKE_CXX_COMPILER=clang++` | another compiler (Linux, macOS) |

Two bigger cases (`bundled`, `big`; about 100 MB) are not in git. `tests/make_fixtures.R` makes them with R HyperCom and stops
unless it is version 0.3.2 (the version the cases in git were made with). The first line installs the current release; the second
makes the cases with 2 threads:

```
Rscript -e "install.packages('HyperCom', repos=c('https://pawelab.r-universe.dev', 'https://cloud.r-project.org'))"
Rscript tests/make_fixtures.R tests/fixtures 2 bundled,big
```

`tests/build.sh` builds the driver without CMake and runs it: `bash tests/build.sh <variant> [threads]` (threads default `1,2,4`),
from the repository root, in Git Bash on Windows and bash on Linux. The output goes to `build/<variant>/`.

| variant | what |
|---|---|
| `gcc` | Windows: Rtools g++ with the flags R uses (`RTOOLS`, default `/c/rtools44`) |
| `knobs` | `gcc` with the test knobs |
| `halves` | `gcc` with the 128-bit arithmetic on 64-bit halves (MSVC's code path) |
| `msvc` | Windows: `cl /O2` (`VCVARS`, default Visual Studio 2026 Community's `vcvars64.bat`) |
| `cmake-msvc` | Windows: the CMake build with MSVC and Ninja (Visual Studio's), then ctest (`VCVARS`) |
| `linux` | Linux: `g++ -O2` (`CXX`) |
| `asan` | Linux: AddressSanitizer + UndefinedBehaviorSanitizer, the test knobs too (`CXX`, default clang++) |
| `tsan` | Linux: ThreadSanitizer (`CXX`, default clang++) |

Another Rtools or Visual Studio: for example `RTOOLS=/c/rtools45 bash tests/build.sh gcc`, or
`VCVARS='C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat' bash tests/build.sh msvc`.
`bash tests/wsl_check.sh` runs the Linux variants (g++, clang++, sanitizers) and `bash tests/cmake_check.sh` the CMake builds on
Linux, for example under Windows Subsystem for Linux.

## Use

```cpp
#include <vector>
#include "hypercom/score.h"
#include "hypercom/platform_impl.h"  // in one translation unit of the program

// A: cells x ligand genes, B: receptor genes x cells (column-major); sample: a sample id per cell, from 1;
// lig, rec: per grid the column of A and the row of B (0-based; both -1 for the network grid)
std::vector<double> scores(const double *A, size_t n, size_t n_lig, const double *B, size_t n_rec, const int *sample,
                           const std::vector<int> &lig, const std::vector<int> &rec, const double *blocks, size_t n_blocks){
  const hc::GridArgs x = {A, n, n_lig, B, n_rec, n, sample, n, lig.data(), rec.data(), lig.size(), rec.size()};
  const hc::GridScore gs(x, blocks, n_blocks, 1);  // checks the arguments: std::invalid_argument
  std::vector<double> sender(gs.cells() * lig.size()), receiver(gs.cells() * lig.size());
  gs.run(4, sender.data(), receiver.data(), nullptr);  // 4 threads; no interrupt check
  return sender;
}
```

`blocks` holds the influence matrix's within-sample blocks (`hc::influence_blocks` makes them from its factors). The other entry
points: `hc::GridScore` on memory mode's tiles, `hc::GridScreen` (score bounds), and the influence steps of `influence.h`
(`node_incidence`, `woodbury_delta`, `woodbury_c`, `woodbury_z`, `fill_block`, `influence_blocks`, `influence_lambda`).
`tests/driver_score.cpp` and `tests/driver_influence.cpp` call each of them.

- A host passes an interrupt check (`hc::InterruptFn`, a `bool (*)()` the waiting thread asks every 100 ms; `nullptr`: never), and
  turns the core's exceptions into its own errors: `std::invalid_argument` (bad input), `std::runtime_error`, `hc::OutOfMemory`,
  `hc::Interrupted`.
- `score.h`, `screen.h` and `influence.h` keep their internals in `hc::detail` with internal linkage: include each in one
  translation unit of the host (they may share one).

## Use in a CMake project

```cmake
add_subdirectory(hypercom-core)  # or FetchContent_Declare + FetchContent_MakeAvailable
target_link_libraries(my_target PRIVATE hypercom::core)
```

`hypercom::core` brings the include path, C++17 and the thread library. The test driver is built only when hypercom-core is the
top-level project (`-DHYPERCOM_BUILD_TESTS=ON` builds it anyway). There are no install rules; without CMake, copy
`include/hypercom/` and compile with C++17 and threads (`-pthread` with GCC and clang).

## Use in a package

- Copy the headers with `python tools/vendor.py <dir>` (R: `HyperCom/src/core`, Python: `HyperCom-py/csrc/core`). It first deletes
  every `*.h` in `<dir>`, so give it a folder of its own. The headers land flat in `<dir>` (no `hypercom/` folder; they include
  each other by file name), so the package includes them through its own folder (R: `#include "core/score.h"`) where the examples
  here say `"hypercom/score.h"`.
- GPU files (Python only): `python tools/vendor.py --gpu <dir>` (`HyperCom-py/src/hypercom/cuda`) deletes `hypercom/*.h` and
  `hypercom/gpu/*.cuh` in `<dir>`, then copies `keys.h` and `gpu/*.cuh` into `<dir>/hypercom/`; these keep the `hypercom/` folder
  because the kernels include `"hypercom/..."` paths.
- `vendor.py` writes `<dir>/CORE_REF` (the core's commit and the MD5 of each header); `python tools/vendor.py --check <dir>` checks
  a copy against it and against this repository.
- Change a header here first, then vendor it again. Never edit a vendored copy.

## Compilers

On Windows, MSVC's code for the grid kernel is slower than GCC's (R's build) and clang-cl's, so the Python wheels for Windows are
built with clang-cl.

## License

MIT (see `LICENSE`).
