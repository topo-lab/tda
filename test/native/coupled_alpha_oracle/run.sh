#!/usr/bin/env bash
# The differential of the coupled alpha port (rust/tda-core/src/coupled_alpha)
# against the C++ builder it replaced (test/native/coupled_alpha_2d.hpp)
# compiled with Emscripten and run under Node. Not part of CI: it needs
# Emscripten and about 5 minutes on 10 cores.
#
#   test/native/coupled_alpha_oracle/run.sh [work-dir] [per-op] [records-per-shard]
#
# 1. binary128 operations: `per-op` operand pairs (default 2,000,000) for
#    each of add, sub, mul, div, sqrt, hypot, from_f64, to_f64, compare, fabs
#    and isfinite, every result compared bit for bit;
# 2. complexes: 10 shards of `records-per-shard` (default 10,000) seeded point
#    sets of 3 to 13 points (coupled_alpha_differential corpus), every
#    simplex, value bit and refusal compared.
# Exits non-zero on any difference. Needs scripts/build_ph.sh to have run
# (for the Rust static library the oracles link first, as the module did).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../../.." && pwd)"
WORK="${1:-$HERE/build}"
PER_OP="${2:-2000000}"
PER_SHARD="${3:-10000}"
mkdir -p "$WORK"
"$HERE/build.sh" "$WORK"
cargo build --release --manifest-path "$ROOT/rust/Cargo.toml" -p tda-core --example coupled_alpha_differential
BIN="$ROOT/rust/target/release/examples/coupled_alpha_differential"
cd "$WORK"
"$BIN" ops-gen ops.bin "$PER_OP" 20261015
node ops_driver.cjs ops.bin ops.oracle.out
"$BIN" ops-check ops.bin ops.oracle.out > ops.report.md
echo "binary128 operations: all equal (ops.report.md)"
pids=()
for s in $(seq 1 10); do
  ( "$BIN" corpus "c$s.bin" "$PER_SHARD" $((20261000 + s))
    node complex_driver.cjs "c$s.bin" "c$s.oracle.out" 2>/dev/null
    "$BIN" complex "c$s.bin" "c$s.rust.out" 2>/dev/null ) &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done
status=0
for s in $(seq 1 10); do "$BIN" compare "c$s.bin" "c$s.oracle.out" "c$s.rust.out" || status=1; done
exit $status
