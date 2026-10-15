#!/usr/bin/env bash
# The 3D regular triangulation (Rust, src/geom/regular_triangulation.hpp)
# against the Geogram path it replaced (test/native/geogram_oracle.hpp):
#
#   benchmarks/triangulation/run.sh fuzz [per]     full-size 3D differential
#                                                  (9 * per inputs; 20000 by default)
#   benchmarks/triangulation/run.sh fuzz2d [per]   2D differential (4 * per inputs)
#   benchmarks/triangulation/run.sh record         Geogram's outputs as fixtures for
#                                                  rust/tda-core/tests/triangulation_geogram.rs
#   benchmarks/triangulation/run.sh time [rounds]  timings, native and wasm
#
# Native: clang++ -O3 -ffp-contract=off (the WASM build has no FMA), the Rust
# core's release profile (lto fat). Wasm: em++ with the module's flags
# (-O3 -msimd128 -fwasm-exceptions -frounding-math), the Rust core for
# wasm32-unknown-emscripten with +simd128 and compiler_builtins' libc/libm
# members removed, as scripts/build_ph.sh does; Node runs it. Timings follow
# the repository's rule: a quiet machine (one-minute load average below 6,
# printed before and after), single thread, alternating rounds, outputs
# compared before timing.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
OUT="$HERE/out"
mkdir -p "$OUT"
PSM="$ROOT/third_party/geogram_delaunay/Delaunay_psm.cpp"
MODE="${1:-fuzz}"
CXX="${CXX:-clang++}"
[ -f "$HOME/.cargo/env" ] && . "$HOME/.cargo/env"

native() {
  cargo build --quiet --manifest-path "$ROOT/rust/Cargo.toml" -p tda-core-c --release --locked
  local libs="$ROOT/rust/target/release/libtda_core_c.a"
  case "$(uname -s)" in Linux) libs="$libs -lpthread -ldl -lm" ;; esac
  [ "$OUT/psm_native.o" -nt "$PSM" ] 2>/dev/null ||
    $CXX -std=c++17 -O3 -ffp-contract=off -w -DGEO_STATIC_LIBS -c "$PSM" -o "$OUT/psm_native.o"
  # shellcheck disable=SC2086
  $CXX -std=c++17 -O3 -ffp-contract=off -DGEO_STATIC_LIBS "$HERE/$1.cpp" "$OUT/psm_native.o" $libs -o "$OUT/$1_native"
}

wasm() {
  [ -n "${EMSDK:-}" ] || source "$HOME/emsdk/emsdk_env.sh" > /dev/null 2>&1
  RUSTFLAGS="-C target-feature=+simd128" cargo build --quiet --manifest-path "$ROOT/rust/Cargo.toml" -p tda-core-c \
    --release --locked --target wasm32-unknown-emscripten
  local lib="$OUT/libtda_core_c.linked.a" llvm members
  cp "$ROOT/rust/target/wasm32-unknown-emscripten/release/libtda_core_c.a" "$lib"
  llvm="$(em-config LLVM_ROOT)"
  members="$("$llvm/llvm-nm" --defined-only --print-file-name "$lib" 2>/dev/null |
    awk -v lib="$lib:" 'index($0, lib) == 1 { rest = substr($0, length(lib) + 1); member = substr(rest, 1, index(rest, ": ") - 1);
      n = split(rest, f, " "); if (member ~ /^compiler_builtins-/ && f[n - 1] ~ /^[TW]$/ && f[n] !~ /^(_R|_ZN|__|anon[.])/) print member }' | sort -u)"
  # shellcheck disable=SC2086
  [ -z "$members" ] || "$llvm/llvm-ar" d "$lib" $members
  em++ -std=c++17 -O3 -msimd128 -fwasm-exceptions -frounding-math -DGEO_STATIC_LIBS -s ALLOW_MEMORY_GROWTH=1 \
    -s ENVIRONMENT=node -s EXIT_RUNTIME=1 "$HERE/$1.cpp" "$PSM" "$lib" -o "$OUT/$1_wasm.cjs"
}

case "$MODE" in
  fuzz)
    native fuzz_geogram
    time "$OUT/fuzz_geogram_native" "${2:-20000}"
    ;;
  record)
    native record_geogram
    mkdir -p "$ROOT/rust/tda-core/tests/fixtures/triangulation"
    "$OUT/record_geogram_native" "$ROOT/rust/tda-core/tests/fixtures/triangulation"
    ;;
  fuzz2d)
    native fuzz_geogram_2d
    time "$OUT/fuzz_geogram_2d_native" "${2:-2000}"
    ;;
  time)
    native compare_geogram
    wasm compare_geogram
    uptime
    echo "== native"
    "$OUT/compare_geogram_native" "${2:-11}"
    uptime
    echo "== wasm (node $(node --version))"
    node "$OUT/compare_geogram_wasm.cjs" "${2:-11}"
    uptime
    ;;
  *) echo "usage: run.sh fuzz [per] | fuzz2d [per] | record | time [rounds]" >&2; exit 2 ;;
esac
