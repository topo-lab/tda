#!/usr/bin/env bash
# Builds rust/tda-core-c as a native static library and the C++ harness
# against it, then runs the agreement check and the timings.
#
#   benchmarks/rust_ellipsoid/run.sh [clouds] [pairs] [rounds]   # 100000 100000 11
#
# The C++ gets the flags of a release build (-O3) plus -ffp-contract=off, as
# test/native/run.sh explains (the wasm build has no FMA), and the libm
# crate's hypot (see differential.cpp). Timings are only meaningful on a
# quiet machine (CONTEXT rule 6: three one-minute load averages below 6); the
# check runs anywhere. Pass 0 rounds to skip them.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
BUILD="$HERE/build"
mkdir -p "$BUILD"
CXX="${CXX:-clang++}"

cargo build --release --locked --manifest-path "$REPO/rust/Cargo.toml" -p tda-core-c
$CXX -std=c++17 -O3 -ffp-contract=off -Wall -Wextra \
  "$HERE/differential.cpp" "$REPO/rust/target/release/libtda_core_c.a" -o "$BUILD/differential"

"$BUILD/differential" check "${1:-100000}" "${2:-100000}"
if [ "${3:-11}" != 0 ]; then "$BUILD/differential" time "${3:-11}"; fi
