#!/usr/bin/env bash
# Native TDD runner for the permissive geometry module (src/geom).
# Each test_*.cpp is a standalone binary (tdd.hpp provides main).
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"
mkdir -p build

# LeakSanitizer is on by default under ASan on Linux (and absent on macOS).
# lsan.supp covers Geogram's process-lifetime Logger singleton, which src/geom
# allocates lazily and never terminates; see the file for the reasoning.
# Everything else stays leak-checked.
export LSAN_OPTIONS="suppressions=$HERE/lsan.supp:print_suppressions=0"

CXX="${CXX:-clang++}"
# TDD_SOURCE_DIR lets a test locate side-car fixture data (kfold_fixture.txt)
# without depending on the working directory.
CXXFLAGS="-std=c++17 -O1 -g -fsanitize=address,undefined -Wall -Wextra -DGEO_STATIC_LIBS -DTDD_SOURCE_DIR=\"$HERE\""

status=0
for src in test_*.cpp; do
  bin="build/${src%.cpp}"
  extra=""
  # Tests that exercise the vendored Geogram PSM link it in.
  if grep -q "Delaunay_psm.h\|regular_triangulation\|alpha_complex" "$src"; then
    if [ ! -f build/Delaunay_psm.o ] || [ ../../third_party/geogram_delaunay/Delaunay_psm.cpp -nt build/Delaunay_psm.o ]; then
      echo "building Delaunay_psm.o"
      $CXX -std=c++17 -O2 -w -DGEO_STATIC_LIBS \
        -c ../../third_party/geogram_delaunay/Delaunay_psm.cpp -o build/Delaunay_psm.o || exit 1
    fi
    extra="build/Delaunay_psm.o"
  fi
  echo "== $src"
  if ! $CXX $CXXFLAGS "$src" $extra -o "$bin"; then
    status=1
    continue
  fi
  "$bin" || status=1
done
exit $status
