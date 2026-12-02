#!/usr/bin/env bash
# Build the test driver in one variant and run it on the fixtures (CMakeLists.txt is the portable build; these are the variants with
# R's Windows flags, MSVC through vcvars, and the sanitizers).
#   bash tests/build.sh <variant> [threads]     from the repo root (Windows: in Git Bash); threads default 1,2,4
# Variants:
#   gcc          R's Windows flags (Rtools g++, gnu++17 -O2 -mfpmath=sse -msse2 -mstackrealign)
#   knobs        gcc + test knobs, so small grids take the paths of huge ones (cache budget 256 KB, 64-bit local ranks, chunks of
#                2^14, value ranges of at most 2^17 entries, grids of at most 2^32 entries, 64-bit screening counts)
#   halves       gcc with fixlog52 on 64-bit halves (MSVC's arithmetic) instead of __int128
#   msvc         MSVC, cl /O2 (the Python wheels for Windows are built with clang-cl instead)
#   cmake-msvc   the CMake build with MSVC (Ninja), then ctest
#   linux        g++ on Linux / WSL, -O2
#   asan         Linux, clang or g++ (CXX), -O1 ASan + UBSan, the knobs too
#   tsan         Linux, CXX, -O1 TSan
# Environment: RTOOLS (default /c/rtools44), VCVARS (msvc, cmake-msvc; default Visual Studio 2026 Community's vcvars64.bat), CXX
# (linux, asan, tsan).
# Output: build/<variant>/driver[.exe]; exit status of the driver.
set -euo pipefail
if [ $# -lt 1 ]; then
  sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//'
  exit 2
fi
variant=$1
threads=${2:-1,2,4}
src=(tests/driver.cpp tests/driver_score.cpp tests/driver_influence.cpp)
out=build/$variant
mkdir -p "$out"
rtools=${RTOOLS:-/c/rtools44}
vcvars=${VCVARS:-'C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat'}
knobs="-DHYPERCOM_CACHE_BUDGET=262144 -DHYPERCOM_LOCAL_FROM=0 -DHYPERCOM_CHUNK_MAX=16384 -DHYPERCOM_BUCKET_MAX=131072
       -DHYPERCOM_GRID_MAX=4294967296 -DHYPERCOM_SCREEN_WIDE"
rflags="-std=gnu++17 -O2 -Wall -Wextra -pedantic -mfpmath=sse -msse2 -mstackrealign -pthread -Iinclude -Itests"
# a .bat that sets up MSVC (vcvars) and runs the given lines
msvc_bat(){
  local bat=$1
  shift
  {
    printf '@set VSCMD_SKIP_SENDTELEMETRY=1\r\n@call "%s" >nul\r\n' "$vcvars"
    printf '%s\r\n' "$@"
  } > "$bat"
}
case $variant in
  gcc|knobs|halves)
    export PATH=$rtools/x86_64-w64-mingw32.static.posix/bin:$rtools/usr/bin:$PATH
    extra=""
    [ "$variant" = knobs ] && extra=$knobs
    [ "$variant" = halves ] && extra="-DHYPERCOM_PORTABLE128"
    # shellcheck disable=SC2086
    g++ $rflags $extra "${src[@]}" -o "$out/driver.exe" -static
    ;;
  msvc)
    msvc_bat "$out/build.bat" "cl /nologo /O2 /std:c++17 /EHsc /W3 /Iinclude /Itests ${src[*]//\//\\} /Fe:build\\msvc\\driver.exe /Fo:build\\msvc\\ "
    cmd.exe //c "build\\msvc\\build.bat"
    ;;
  cmake-msvc)
    msvc_bat "$out/build.bat" "cmake -S . -B build\\cmake-msvc\\b -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=cl || exit /b 1" \
      "cmake --build build\\cmake-msvc\\b || exit /b 1" "ctest --test-dir build\\cmake-msvc\\b --output-on-failure"
    cmd.exe //c "build\\cmake-msvc\\build.bat"
    exit $?
    ;;
  linux)
    "${CXX:-g++}" -std=c++17 -O2 -Wall -Wextra -pedantic -pthread -Iinclude -Itests "${src[@]}" -o "$out/driver"
    ;;
  asan)
    # shellcheck disable=SC2086
    "${CXX:-clang++}" -std=c++17 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=undefined \
      -pthread -Iinclude -Itests $knobs "${src[@]}" -o "$out/driver"
    ;;
  tsan)
    "${CXX:-clang++}" -std=c++17 -O1 -g -fsanitize=thread -pthread -Iinclude -Itests "${src[@]}" -o "$out/driver"
    ;;
  *)
    echo "unknown variant $variant (bash tests/build.sh for the list)" >&2
    exit 2
    ;;
esac
exe=$out/driver
[ -f "$exe.exe" ] && exe=$exe.exe
"$exe" tests/fixtures "$threads"
