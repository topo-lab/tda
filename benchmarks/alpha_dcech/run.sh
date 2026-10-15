#!/usr/bin/env bash
# The weighted alpha and Delaunay–Čech builders: the C++ they replaced
# (test/native oracles) against the Rust port, natively (bench.cpp), and the
# public API of two module builds end to end (bench_wasm.mjs).
#
#   benchmarks/alpha_dcech/run.sh check                 # outputs compared, no timing
#   benchmarks/alpha_dcech/run.sh record                # the C++ on the fixture corpus (record_cpp.cpp)
#                                                       # -> rust/tda-core/tests/fixtures/alpha_dcech/cpp_oracle.tsv
#   benchmarks/alpha_dcech/run.sh time [rounds]         # check, then timings (quiet machine only)
#   node benchmarks/alpha_dcech/bench_wasm.mjs <old repo> <new repo> [rounds]
#
# Timings are published only on a quiet machine (research CONTEXT rule 6:
# load averages below 6); `time` refuses otherwise unless ALPHA_BENCH_FORCE=1.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
BUILD="$HERE/build"
mkdir -p "$BUILD"
CXX="${CXX:-clang++}"
cargo build --quiet --release --locked --manifest-path "$REPO/rust/Cargo.toml" -p tda-core-c
LIB="${CARGO_TARGET_DIR:-$REPO/rust/target}/release/libtda_core_c.a"
EXTRA=""
case "$(uname -s)" in Linux) EXTRA="-lgcc_s -lutil -lrt -lpthread -lm -ldl -lc" ;; esac
# shellcheck disable=SC2086
$CXX -std=c++17 -O3 -ffp-contract=off -Wall -Wextra "$HERE/bench.cpp" "$LIB" $EXTRA -o "$BUILD/bench"
mode="${1:-check}"
if [ "$mode" = record ]; then
  $CXX -std=c++17 -O2 -ffp-contract=off -Wall -Wextra "$HERE/record_cpp.cpp" "$LIB" $EXTRA -o "$BUILD/record_cpp"
  mkdir -p "$REPO/rust/tda-core/tests/fixtures/alpha_dcech"
  "$BUILD/record_cpp" > "$REPO/rust/tda-core/tests/fixtures/alpha_dcech/cpp_oracle.tsv"
  exit 0
fi
if [ "$mode" = time ] && [ "${ALPHA_BENCH_FORCE:-0}" != 1 ]; then
  read -r l1 l5 l15 < <(uptime | sed -E 's/.*load averages?: *//; s/,//g')
  for l in "$l1" "$l5" "$l15"; do
    if awk -v x="$l" 'BEGIN { exit !(x >= 6) }'; then
      echo "load averages $l1 $l5 $l15: not quiet (rule 6); checking only" >&2
      exec "$BUILD/bench" check
    fi
  done
fi
exec "$BUILD/bench" "$mode" "${2:-11}"
