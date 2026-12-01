#!/usr/bin/env bash
# Linux checks of the core (WSL or any Linux): copies the repo (with fixtures) to a fresh directory on the Linux file system, then
# runs the driver with g++ and clang++ (-O2), ASan + UBSan with the test knobs (clang++, g++), TSan (clang++). Threads 1,3: odd team
# sizes. The copy is removed at the end.
#   bash tests/wsl_check.sh            (from the repo root, e.g. on /mnt/d)
# Environment: HC_CHECK_DIR, the parent of the copy (default $HOME)
set -uo pipefail
work=$(mktemp -d "${HC_CHECK_DIR:-$HOME}/hc-core-check.XXXXXX") || exit 1
trap 'rm -rf -- "$work"' EXIT
cp -r include tests "$work"/ || exit 1
cd "$work" || exit 1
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
