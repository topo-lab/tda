#!/usr/bin/env bash
# Builds the two Emscripten oracles of the coupled alpha port into $1
# (default: build/ next to this script): ops_driver (the binary128
# operations) and complex_driver (the C++ builder). Both use the module's
# compile flags (scripts/build_ph.sh, release) and link the Rust static
# library first, as the module did, so `long double` arithmetic resolves to
# the same soft-float routines (Rust's compiler_builtins for + - * /; musl
# for sqrtl and hypotl). RUST_LIB defaults to the library scripts/build_ph.sh
# leaves in rust/target (any build carries compiler_builtins); without one
# the oracles link compiler-rt's routines, which differ only in the sign of
# some NaN results.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="${1:-$HERE/build}"
mkdir -p "$OUT"
if ! command -v emcc >/dev/null; then
  # shellcheck disable=SC1091
  source "${EMSDK:-$HOME/emsdk}/emsdk_env.sh" >/dev/null 2>&1
fi
FLAGS=(-O3 -msimd128 -frounding-math -fno-strict-aliasing -Wno-unsupported-floating-point-opt
  -sNODERAWFS=1 -sENVIRONMENT=node -sALLOW_MEMORY_GROWTH=1)
RUST_LIB="${RUST_LIB:-$HERE/../../../rust/target/wasm32-unknown-emscripten/release/libtda_core_c.linked.a}"
LIBS=()
if [ -f "$RUST_LIB" ]; then LIBS=("$RUST_LIB"); else echo "no $RUST_LIB: linking compiler-rt's soft float" >&2; fi
emcc "${FLAGS[@]}" "$HERE/ops_driver.c" "${LIBS[@]}" -o "$OUT/ops_driver.cjs"
em++ "${FLAGS[@]}" -std=c++20 -fwasm-exceptions "$HERE/complex_driver.cpp" "${LIBS[@]}" -o "$OUT/complex_driver.cjs"
ls -l "$OUT"
