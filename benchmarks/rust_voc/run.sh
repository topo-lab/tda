#!/usr/bin/env bash
# Builds rust/tda-core-c as a native static library, the C++ harness against
# it and the vendored Geogram PSM (for the alpha builder that makes the
# inputs), then runs the agreement check and the timings.
#
#   benchmarks/rust_voc/run.sh [cases] [rounds]     # defaults 10000 and 11
#
# The C++ gets the flags of a release build (-O3) plus -ffp-contract=off, as
# test/native/run.sh explains (the wasm build has no FMA). Timings are only
# meaningful on a quiet machine (CONTEXT rule 6: three one-minute load
# averages below 6); the check runs anywhere.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
BUILD="$HERE/build"
mkdir -p "$BUILD"
CXX="${CXX:-clang++}"

cargo build --release --locked --manifest-path "$REPO/rust/Cargo.toml" -p tda-core-c
if [ ! -f "$BUILD/Delaunay_psm.o" ]; then
  $CXX -std=c++17 -O2 -w -ffp-contract=off -DGEO_STATIC_LIBS \
    -c "$REPO/third_party/geogram_delaunay/Delaunay_psm.cpp" -o "$BUILD/Delaunay_psm.o"
fi
$CXX -std=c++17 -O3 -ffp-contract=off -Wall -Wextra -DGEO_STATIC_LIBS \
  "$HERE/differential.cpp" "$BUILD/Delaunay_psm.o" "$REPO/rust/target/release/libtda_core_c.a" -o "$BUILD/differential"

"$BUILD/differential" check "${1:-10000}"
if [ "${2:-11}" != 0 ]; then "$BUILD/differential" time "${2:-11}"; fi
