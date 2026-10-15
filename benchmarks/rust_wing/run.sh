#!/usr/bin/env bash
# Builds rust/tda-core-c as a native static library and the C++ harness
# against it (test/native/wing_complex.hpp, the oracle), then runs the
# agreement check and the timings.
#
#   benchmarks/rust_wing/run.sh [cases] [rounds]     # defaults 100000 and 11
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
$CXX -std=c++17 -O3 -ffp-contract=off -Wall -Wextra \
  "$HERE/differential.cpp" "$REPO/rust/target/release/libtda_core_c.a" -o "$BUILD/differential"

"$BUILD/differential" check "${1:-100000}"
if [ "${2:-11}" != 0 ]; then "$BUILD/differential" time "${2:-11}"; fi
