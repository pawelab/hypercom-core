# hypercom-core

**The C++ engine behind HyperCom: one source for R and Python, so both give the same scores, bit for bit.**

> **Want to analyze data?** You don't need this repository. Install [HyperCom for R](https://github.com/pawelab/HyperCom#install)
> or [hypercom for Python](https://github.com/pawelab/HyperCom-py#install); both carry a copy of these headers.

HyperCom scores cell-cell communication in single-cell data on a hypergraph of cells and genes. This library holds the parts that
take the time:
- the **influence matrix**, built from its factors without LAPACK;
- the **sender and receiver scores** of every cell for each ligand-receptor pair;
- the **score bounds** behind the p-values;
- **GPU kernels** (CUDA), used by the Python package only.

| | |
|---|---|
| **Language** | header-only C++17; no dependencies (no R, Python, BLAS or LAPACK); threads from the standard library |
| **Compilers** | GCC, clang, Apple clang, MSVC, clang-cl; Linux, macOS, Windows; 64-bit x86-64 and arm64 (MSVC: x86-64 only) |
| **Results** | the same bits at any thread count, on any compiler, CPU and operating system ([one exception](#same-bits-everywhere)) |

## Build and test

Needs CMake 3.20 or later and a C++17 compiler (on Windows: Visual Studio 2019 or later, "Desktop development with C++").

```
cmake -S . -B build
cmake --build build --config Release
ctest --test-dir build -C Release -V
```

It ends with `OK: <n> checks, 0 failed`. The test driver runs every kernel on saved inputs and checks every output bit for bit
against R HyperCom 0.3.2's, at several thread counts, plus the error messages and interrupts.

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

- **Inputs:** `blocks` holds the influence matrix's within-sample blocks; `hc::influence_blocks` makes them from its factors.
- **Other entry points:** `hc::GridScore` on memory mode's tiles, `hc::GridScreen` (score bounds), and the influence steps in
  `influence.h` (`node_incidence`, `woodbury_delta`, `woodbury_c`, `woodbury_z`, `fill_block`, `influence_blocks`,
  `influence_lambda`). `tests/driver_score.cpp` and `tests/driver_influence.cpp` call each of them.
- **Errors and interrupts:** a host passes an interrupt check (`hc::InterruptFn`, a `bool (*)()` asked every 100 ms; `nullptr`:
  never) and turns the core's exceptions into its own errors: `std::invalid_argument` (bad input), `std::runtime_error`,
  `hc::OutOfMemory`, `hc::Interrupted`.
- **One translation unit:** `score.h`, `screen.h` and `influence.h` keep their internals in `hc::detail` with internal linkage;
  include each in one translation unit of the host (they may share one).

**In a CMake project:**

```cmake
add_subdirectory(hypercom-core)  # or FetchContent_Declare + FetchContent_MakeAvailable
target_link_libraries(my_target PRIVATE hypercom::core)
```

`hypercom::core` brings the include path, C++17, the thread library and `-ffp-contract=off`. Without CMake, copy
`include/hypercom/` and compile with C++17 and threads; with GCC and clang add `-pthread -ffp-contract=off`. There are no install
rules.

**In a package (how R and Python get the headers):**

- `python tools/vendor.py <dir>` copies the headers into `<dir>` (R: `HyperCom/src/core`, Python: `HyperCom-py/csrc/core`). It
  first deletes every `*.h` there, so give it a folder of its own. The headers land flat (they include each other by file name), so
  the package includes them through its own folder (R: `#include "core/score.h"`).
- `python tools/vendor.py --gpu <dir>` copies `keys.h` and the GPU kernels into `<dir>/hypercom/` (Python:
  `HyperCom-py/src/hypercom/cuda`).
- Both write `<dir>/CORE_REF` (the core's commit and each header's MD5); `python tools/vendor.py --check <dir>` checks a copy.
- Change a header here first, then vendor it again. Never edit a vendored copy.

## Same bits everywhere

Every result is the same at any thread count and on any compiler, CPU and operating system. One exception: GCC fuses multiply-adds
wherever its target has FMA (arm64, or x86-64 with an FMA `-march`), and it ignores the C++ pragma that forbids it, so the influence
matrix can differ in the last bits unless the build passes `-ffp-contract=off`. The CMake target and the Python wheels pass it; R
builds with GCC on such targets can differ in the last bits.

## License

MIT (see `LICENSE`).

<details>
<summary><b>Files</b></summary>

| File | What |
|---|---|
| `include/hypercom/score.h` | grid scoring, exact and memory mode (`hc::GridScore`); its stages in `grid_*.h` |
| `include/hypercom/grid_args.h` | the inputs both grid kernels read (`hc::GridArgs`) |
| `include/hypercom/grid_common.h` | what scoring, screening and the influence blocks share: sample blocks, keys, scores, argument checks |
| `include/hypercom/grid_team.h` | scoring: limits, test knobs, a team of threads' buffers |
| `include/hypercom/grid_sort.h` | scoring: ranking the entries of one value range |
| `include/hypercom/grid_input.h` | scoring: the grid entries (exact values or memory-mode keys) |
| `include/hypercom/grid_buckets.h` | scoring: value ranges from a sample of the entries |
| `include/hypercom/grid_place.h` | scoring: counting and placing the entries, ranking them |
| `include/hypercom/grid_sums.h` | scoring: rank sums |
| `include/hypercom/grid_passes.h` | scoring in several passes (less memory) |
| `include/hypercom/screen.h` | bounds of the scores for the p-values (`hc::GridScreen`) |
| `include/hypercom/screen_ids.h` | screening buffers a host keeps across calls (`hc::ScreenIds`) |
| `include/hypercom/influence.h` | the influence matrix from its woodbury factors, its within-sample blocks, memory mode's tiles |
| `include/hypercom/chol.h` | the inverse of woodbury's hyperedge matrix (Cholesky, no LAPACK) |
| `include/hypercom/f2.h` | memory mode's log-domain integer keys |
| `include/hypercom/keys.h` | key, division and log arithmetic shared by the CPU and GPU kernels |
| `include/hypercom/threads.h` | worker threads, interrupts, errors |
| `include/hypercom/platform.h`, `platform_impl.h` | what the kernels ask of the operating system: thread priority, physical memory |
| `include/hypercom/compat.h` | GCC, clang and MSVC differences |
| `include/hypercom/gpu/*.cuh` | GPU kernels (CUDA): Python only, compiled at run time by CuPy (NVRTC), so no build needs CUDA |
| `tests/` | the test driver, its fixtures and build scripts |
| `tools/vendor.py` | copies the headers into a package |

</details>

<details>
<summary><b>More build and test options</b></summary>

**CMake options** (add to the first line; use a new build folder for another compiler):

| Option | What |
|---|---|
| `-DHYPERCOM_KNOBS=ON` | lowers the kernels' test-only limits, so the small cases take the paths of huge data |
| `-DHYPERCOM_SANITIZE=ON` | AddressSanitizer and UndefinedBehaviorSanitizer (GCC, clang) |
| `-DHYPERCOM_BENCH=ON` | also builds `bench_batch`, a developer benchmark; you supply its raw input files (see `tests/bench_batch.cpp`) |
| `-DCMAKE_CXX_COMPILER=clang++` | another compiler (Linux, macOS) |
| `-T ClangCL` | clang-cl on Windows (Visual Studio components "C++ Clang Compiler for Windows" and "MSBuild support for LLVM (clang-cl) toolset") |

- CMake must know your Visual Studio: 3.20 or later for 2019, 3.21 for 2022, 4.2 for 2026. The CMake in a "Developer PowerShell
  for VS" is recent enough.
- Single-config generators (Ninja, Makefiles) build Release unless you give `-DCMAKE_BUILD_TYPE`.
- `-V` shows the driver's output; with `--output-on-failure` instead, ctest shows only `Passed` unless a check fails.
- On Windows, MSVC's code for the grid kernel is slower than GCC's (R's build) and clang-cl's, so the Python wheels for Windows are
  built with clang-cl.

**Bigger test cases.** Two cases are in git (`tests/fixtures/synth`, `tests/fixtures/small`). Two bigger ones (`bundled`, `big`;
about 100 MB) are made with R HyperCom 0.3.2 (`tests/make_fixtures.R` stops on any other version), here with 2 threads:

```
Rscript -e "install.packages('HyperCom', repos=c('https://pawelab.r-universe.dev', 'https://cloud.r-project.org'))"
Rscript tests/make_fixtures.R tests/fixtures 2 bundled,big
```

**Without CMake:** `bash tests/build.sh <variant> [threads]` (threads default `1,2,4`) builds the driver and runs it, from the
repository root, in Git Bash on Windows or bash on Linux; output in `build/<variant>/`.

| Variant | What |
|---|---|
| `gcc` | Windows: Rtools g++ with the flags R uses (`RTOOLS`, default `/c/rtools44`) |
| `knobs` | `gcc` with the test knobs |
| `halves` | `gcc` with the 128-bit arithmetic on 64-bit halves (MSVC's code path) |
| `msvc` | Windows: `cl /O2` (`VCVARS`, default Visual Studio 2026 Community's `vcvars64.bat`) |
| `cmake-msvc` | Windows: the CMake build with MSVC and Ninja (Visual Studio's), then ctest (`VCVARS`) |
| `linux` | Linux: `g++ -O2` (`CXX`) |
| `asan` | Linux: AddressSanitizer + UndefinedBehaviorSanitizer, the test knobs too (`CXX`, default clang++) |
| `tsan` | Linux: ThreadSanitizer (`CXX`, default clang++) |

For example `RTOOLS=/c/rtools45 bash tests/build.sh gcc`, or
`VCVARS='C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat' bash tests/build.sh msvc`.
`bash tests/wsl_check.sh` runs the Linux variants (g++, clang++, sanitizers) and `bash tests/cmake_check.sh` the CMake builds on
Linux, for example under Windows Subsystem for Linux.

</details>
