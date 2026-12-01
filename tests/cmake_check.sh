#!/usr/bin/env bash
# The CMake build of the driver on Linux with g++ and clang++ (release, then clang++ with the knobs and ASan + UBSan), each in a
# fresh build directory on the Linux file system, then ctest.
#   bash tests/cmake_check.sh          (from the repo root, e.g. on /mnt/d)
# Environment: HC_CHECK_DIR, the parent of the build directories (default $HOME)
set -uo pipefail
root=$(pwd)
work=$(mktemp -d "${HC_CHECK_DIR:-$HOME}/hc-core-cmake.XXXXXX") || exit 1
trap 'rm -rf -- "$work"' EXIT
status=0
build(){
  local name=$1
  shift
  echo "=== cmake $name"
  if cmake -S "$root" -B "$work/$name" -DCMAKE_BUILD_TYPE=Release "$@" > "$work/$name.log" 2>&1 &&
     cmake --build "$work/$name" --parallel 4 >> "$work/$name.log" 2>&1 &&
     ctest --test-dir "$work/$name" --output-on-failure >> "$work/$name.log" 2>&1; then
    grep -E "checks, " "$work/$name/Testing/Temporary/LastTest.log" | tail -1
  else
    tail -20 "$work/$name.log"
    status=1
  fi
}
build gcc -DCMAKE_CXX_COMPILER=g++
build clang -DCMAKE_CXX_COMPILER=clang++
build sanitize -DCMAKE_CXX_COMPILER=clang++ -DHYPERCOM_KNOBS=ON -DHYPERCOM_SANITIZE=ON
echo "=== status $status"
exit $status
