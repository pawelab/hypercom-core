# hypercom-core

The C++ kernels of HyperCom, shared by its R package ([pawelab/HyperCom](https://github.com/pawelab/HyperCom)) and its Python
package (`hypercom`). HyperCom scores cell-cell communication in single-cell data on a hypergraph of cells and genes; this library
holds the parts that take the time: the influence matrix from its factors, the sender and receiver scores of each cell for each
ligand-receptor pair, and the bounds behind their p-values. One source, so R and Python give the same scores bit for bit on the
same computer.

- Header-only C++17, no dependencies (no R, Python, BLAS or LAPACK headers); threads from the standard library.
- Builds with GCC, clang, Apple clang, MSVC and clang-cl on Linux, macOS and Windows, 64-bit.
- Results do not depend on the number of threads, the compiler or the operating system. One exception: GCC on arm64 fuses
  multiply-adds in the influence matrix unless built with `-ffp-contract=off`, so its last bits can differ there (see `influence.h`).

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
ctest --test-dir build --output-on-failure
```

Windows (Visual Studio 2019 or later with its C++ tools; in a "Developer PowerShell for VS" or any shell):

```
cmake -S . -B build
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

For clang-cl, add `-T ClangCL` to the first line. A run prints `OK: <n> checks, 0 failed`. Options (add to the first line):

| option | what |
|---|---|
| `-DHYPERCOM_KNOBS=ON` | lowers the kernels' test-only limits, so the small cases take the paths of huge data |
| `-DHYPERCOM_SANITIZE=ON` | AddressSanitizer and UndefinedBehaviorSanitizer (GCC, clang) |
| `-DHYPERCOM_BENCH=ON` | also builds `bench_batch`, which times one saved kernel batch to compare compilers |
| `-DCMAKE_CXX_COMPILER=clang++` | another compiler (Linux, macOS) |

Two bigger cases (`bundled`, `big`; about 100 MB) are made by R HyperCom 0.3.2 and are not in git:

```
Rscript tests/make_fixtures.R tests/fixtures 2 bundled,big
```

`tests/build.sh` builds the driver without CMake, with the flags R uses on Windows (Rtools) and other variants: `bash tests/build.sh
gcc` (also `knobs`, `halves`, `msvc`; on Linux `linux`, `asan`, `tsan`; run `bash tests/build.sh` for the list).
`bash tests/wsl_check.sh` runs the Linux variants (g++, clang++, sanitizers) and `bash tests/cmake_check.sh` the CMake builds on Linux,
for example under Windows Subsystem for Linux.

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

## Use in a package

- Copy the headers with `python tools/vendor.py <dir>` (R: `HyperCom/src/core`, Python: `HyperCom-py/csrc/core`; GPU files:
  `python tools/vendor.py --gpu HyperCom-py/src/hypercom/cuda`). It writes `CORE_REF` (the core's commit and the MD5 of each
  header); `python tools/vendor.py --check <dir>` checks a copy against it and against this repository.
- Change a header here first, then vendor it again. Never edit a vendored copy.

## Compilers

On Windows, MSVC's code for the grid kernel is slower than GCC's (R's build) and clang-cl's, so the Python wheels for Windows are
built with clang-cl. `bench_batch <dir> <threads> <reps>` times one saved kernel batch (see `tests/bench_batch.cpp` for the files)
to compare compilers.

## License

MIT (see `LICENSE`).
