#!/bin/sh
# The C core's own driver, ctest/, on each OS (platforms.yaml): the plain
# build with canaries between the workspace's regions everywhere; and on
# Linux and macOS under AddressSanitizer and UBSan, and on Linux built with
# OpenMP, which sums blocks on 2 to 8 threads at once, and under valgrind
# (#119). set -e names the check that failed.
set -eu
os=$1
cc=cc
[ "$os" = windows ] && cc="$(R CMD config CC)"
echo "::group::ctest, plain"
make -C ctest check CC="$cc"
echo "::endgroup::"
if [ "$os" != windows ]; then
  echo "::group::ctest, AddressSanitizer and UBSan"
  make -C ctest asan CC="$cc"
  echo "::endgroup::"
fi
if [ "$os" = ubuntu ]; then
  echo "::group::ctest, OpenMP"
  make -C ctest omp CC=gcc
  echo "::endgroup::"
  echo "::group::ctest, valgrind"
  sudo apt-get install -y -qq valgrind >/dev/null
  make -C ctest valgrind
  echo "::endgroup::"
fi
