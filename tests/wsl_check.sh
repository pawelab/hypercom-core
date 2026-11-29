#!/usr/bin/env bash
# Linux checks of the core in WSL: copies the repo (with fixtures) to ext4, then the driver with g++ and clang++ (-O2), ASan + UBSan
# with the test knobs (clang++, g++), TSan (clang++). Threads 1,3: odd team sizes.
#   bash tests/wsl_check.sh            (inside WSL, from the repo root on /mnt/d)
set -uo pipefail
work=$HOME/hc-core-check
rm -rf "$work"
mkdir -p "$work"
cp -r include tests "$work"/
cd "$work"
status=0
run(){
  echo "=== $*"
  "$@" 2>&1 | tail -4
  [ "${PIPESTATUS[0]}" -eq 0 ] || status=1
}
run env CXX=g++ bash tests/build.sh linux 1,3
run env CXX=clang++ bash tests/build.sh linux 1,3
run env CXX=clang++ bash tests/build.sh asan 1,3
run env CXX=g++ bash tests/build.sh asan 1,3
run env CXX=clang++ bash tests/build.sh tsan 1,3
echo "=== status $status"
exit $status
