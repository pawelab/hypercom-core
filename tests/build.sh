#!/usr/bin/env bash
# Build the test driver in one variant and run it on the fixtures.
#   tests/build.sh <variant> [threads]     from the repo root; threads default 1,2,4
# Variants:
#   gcc        R's Windows flags (Rtools g++, gnu++17 -O2 -mfpmath=sse -msse2 -mstackrealign)
#   knobs      gcc + test knobs, so small grids take the paths of huge ones (cache budget 256 KB, 64-bit local ranks, chunks of 2^14,
#              64-bit screening counts)
#   halves     gcc with fixlog52 on 64-bit halves (MSVC's arithmetic) instead of __int128
#   msvc       cl /O2 (Visual Studio 18), as Python wheels on Windows build
#   linux      g++ on Linux / WSL, -O2
#   asan       Linux, clang or g++ (CXX), -O1 ASan + UBSan, the knobs too
#   tsan       Linux, CXX, -O1 TSan
# Output: build/<variant>/driver[.exe]; exit status of the driver.
set -euo pipefail
variant=$1
threads=${2:-1,2,4}
src="tests/driver.cpp tests/driver_score.cpp tests/driver_influence.cpp"
out=build/$variant
mkdir -p "$out"
knobs="-DHYPERCOM_CACHE_BUDGET=262144 -DHYPERCOM_LOCAL_FROM=0 -DHYPERCOM_CHUNK_MAX=16384 -DHYPERCOM_SCREEN_WIDE"
rtools="-std=gnu++17 -O2 -Wall -Wextra -pedantic -mfpmath=sse -msse2 -mstackrealign -pthread -Iinclude -Itests"
case $variant in
  gcc|knobs|halves)
    export PATH=/c/rtools44/x86_64-w64-mingw32.static.posix/bin:/c/rtools44/usr/bin:$PATH
    extra=""
    [ "$variant" = knobs ] && extra=$knobs
    [ "$variant" = halves ] && extra="-DHYPERCOM_PORTABLE128"
    g++ $rtools $extra $src -o "$out/driver.exe" -static
    ;;
  msvc)
    vcvars="C:\\Program Files\\Microsoft Visual Studio\\18\\Community\\VC\\Auxiliary\\Build\\vcvars64.bat"
    printf '@set VSCMD_SKIP_SENDTELEMETRY=1\r\n@call "%s" >nul\r\ncl /nologo /O2 /std:c++17 /EHsc /W3 /Iinclude /Itests %s /Fe:%s /Fo:%s\\ \r\n' "$vcvars" \
      "tests\\driver.cpp tests\\driver_score.cpp tests\\driver_influence.cpp" "build\\msvc\\driver.exe" "build\\msvc" > "$out/build.bat"
    cmd.exe //c "build\\msvc\\build.bat"
    ;;
  linux)
    ${CXX:-g++} -std=c++17 -O2 -Wall -Wextra -pedantic -pthread -Iinclude -Itests $src -o "$out/driver"
    ;;
  asan)
    ${CXX:-clang++} -std=c++17 -O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize-recover=undefined \
      -pthread -Iinclude -Itests $knobs $src -o "$out/driver"
    ;;
  tsan)
    ${CXX:-clang++} -std=c++17 -O1 -g -fsanitize=thread -pthread -Iinclude -Itests $src -o "$out/driver"
    ;;
  *)
    echo "unknown variant $variant" >&2
    exit 2
    ;;
esac
exe=$out/driver
[ -f "$exe.exe" ] && exe=$exe.exe
"$exe" tests/fixtures "$threads"
