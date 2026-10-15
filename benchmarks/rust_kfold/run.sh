#!/usr/bin/env bash
# The k-fold cover builder, C++ (before 2026-10-15) against Rust (after).
#
#   benchmarks/rust_kfold/run.sh native [rounds]          # default 11
#   benchmarks/rust_kfold/run.sh wasm <old dist> <new dist> [rounds]
#   benchmarks/rust_kfold/run.sh counters        # macOS: instructions, cycles
#
# native: builds rust/tda-core-c as a native static library and bench.cpp
# against it and the C++ oracle (test/native/kfold_cover.hpp) with a release
# build's flags (-O3) plus -ffp-contract=off (the wasm has no FMA), compares
# the outputs, then times both. wasm: two builds of dist/ side by side
# through the public API (bench_wasm.mjs). Either way the outputs are
# compared before anything is timed, and the run prints the three one-minute
# load averages before and after: timings count only if all are below 6
# (CONTEXT rule 6).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="$(cd "$HERE/../.." && pwd)"
CXX="${CXX:-clang++}"
load() { uptime | sed 's/.*load averages*: //'; }
echo "load before: $(load)"
case "${1:-native}" in
  native)
    mkdir -p "$HERE/build"
    cargo build --quiet --release --locked --manifest-path "$REPO/rust/Cargo.toml" -p tda-core-c
    $CXX -std=c++17 -O3 -ffp-contract=off -Wall -Wextra "$HERE/bench.cpp" \
      "$REPO/rust/target/release/libtda_core_c.a" -o "$HERE/build/bench"
    "$HERE/build/bench" "${2:-11}"
    ;;
  wasm)
    node "$HERE/bench_wasm.mjs" "$2" "$3" "${4:-11}"
    ;;
  counters)
    # Each side of each case run alone, three times; the smallest
    # instructions-retired and cycles-elapsed counts of /usr/bin/time -l
    # (macOS). Counters, not time: they move far less with the machine's
    # load, which is why they are here, but they are not a timing.
    mkdir -p "$HERE/build"
    cargo build --quiet --release --locked --manifest-path "$REPO/rust/Cargo.toml" -p tda-core-c
    $CXX -std=c++17 -O3 -ffp-contract=off -Wall -Wextra "$HERE/bench.cpp" \
      "$REPO/rust/target/release/libtda_core_c.a" -o "$HERE/build/bench"
    BENCH_LIST=1 "$HERE/build/bench" | while read -r name; do
      line="$name"
      for side in cpp rust; do
        best_i=""; best_c=""
        for _ in 1 2 3; do
          out=$(BENCH_ONLY=$side BENCH_CASE="$name" /usr/bin/time -l "$HERE/build/bench" 2>&1)
          i=$(echo "$out" | awk '/instructions retired/ {print $1}')
          c=$(echo "$out" | awk '/cycles elapsed/ {print $1}')
          if [ -z "$best_i" ] || [ "$i" -lt "$best_i" ]; then best_i=$i; fi
          if [ -z "$best_c" ] || [ "$c" -lt "$best_c" ]; then best_c=$c; fi
        done
        line="$line | $side $best_i instr $best_c cycles"
      done
      echo "$line"
    done
    ;;
  *) echo "usage: run.sh native [rounds] | wasm <old dist> <new dist> [rounds] | counters" >&2; exit 2 ;;
esac
echo "load after: $(load)"
