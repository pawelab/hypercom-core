# hypercom-core

The C++ kernels shared by the HyperCom R package ([pawelab/HyperCom](https://github.com/pawelab/HyperCom)) and its Python port
(`hypercom`). One source, so R and Python give the same scores bit for bit on the same computer.

| what | header |
|---|---|
| grid scoring, exact and memory mode | `score.h` (stages in `grid_*.h`) |
| screening bounds for p-values | `screen.h`, `screen_ids.h` |
| woodbury influence matrix (no LAPACK), blocks, memory mode's Λ tiles | `influence.h` |
| log-domain integer keys | `f2.h` |
| key, bucket, division and log arithmetic for host and device | `keys.h` |
| GPU kernels (CUDA, Python port only) | `gpu/grid.cuh`, `gpu/rank.cuh` |
| worker threads, interrupts, errors | `threads.h` |
| OS: thread priority, physical memory | `platform.h`, `platform_impl.h` |
| portability (GCC, clang, MSVC) | `compat.h` |

Header-only, C++14, no R or Python headers. The `*.h` headers are CPU code; `keys.h` is also compiled for the device. The
`gpu/*.cuh` kernels go to the Python port only (`tools/vendor.py --gpu`), which compiles them at run time with CuPy NVRTC, so
wheels and the R package build without CUDA.

## Use in a package

- Copy the headers with `python tools/vendor.py <dir>` (R: `HyperCom/src/core`, Python: `HyperCom-py/csrc/core`; GPU files:
  `python tools/vendor.py --gpu HyperCom-py/src/hypercom/cuda`). It writes `CORE_REF` (core commit + MD5 per header); both packages
  test their copy against it.
- Change a header here first, then vendor it again. Never edit a vendored copy.
- `score.h`, `screen.h` and `influence.h` each go in their own translation unit; `platform_impl.h` in one without R's headers.
- The host allocates results, passes column-major arrays and an interrupt check (`hc::InterruptFn`), and turns the core's
  exceptions into its own errors (`std::invalid_argument`, `std::runtime_error`, `hc::OutOfMemory`, `hc::Interrupted`).

## Tests

```
Rscript tests/make_fixtures.R tests/fixtures 2      # R HyperCom 0.3.2's inputs and outputs (synth is in git)
bash tests/build.sh gcc                             # also: knobs, halves, msvc (Windows); linux, asan, tsan (Linux)
bash tests/wsl_check.sh                             # inside WSL: g++ / clang, ASan + UBSan, TSan
```

The driver checks every output against R bit for bit at several thread counts and passes, the error texts and the interrupt.
`knobs` lowers test-only limits so small grids take the paths of huge ones; `halves` checks the 64-bit arithmetic MSVC uses.

## Compilers and speed

On Windows, MSVC's code for the grid kernel is ~7% slower than GCC's (R's build) and clang-cl's (20k cells, 2026-11-29), so the
Python wheels for Windows are built with clang-cl. `tests/bench_batch.cpp` times one saved kernel batch outside R and Python, to
compare compilers: `bench_batch <dir> <threads> <reps>` (dir: `dims.txt` and raw arrays, see the file).
