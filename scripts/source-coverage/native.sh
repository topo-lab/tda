#!/bin/bash
# Run in a clean gate clone. Keep Rust's original workspace file table and
# collect the external crate, its tests and consumer monomorphizations too.
set -eo pipefail
out=$1
export CARGO_PROFILE_TEST_DEBUG=1
(
 cd rust
 RUST_TEST_THREADS=1 cargo llvm-cov --workspace --locked --json --output-path "$out/rust.json" -- --include-ignored > "$out/workspace.log" 2>&1
)
export LLVM_PROFILE_FILE="$out/%p-%m.profraw"
collect() {
 local tag=$1
 shift
 "$LLVM/llvm-profdata" merge -sparse "$out"/*.profraw -o "$out/$tag.profdata"
 "$LLVM/llvm-cov" export "$@" -instr-profile "$out/$tag.profdata" > "$out/$tag.json"
 rm "$out"/*.profraw
}
binary() {
 find "$1/debug/deps" -type f -name "$2-*" | grep -E "/$2-[0-9a-f]+$"
}
(
 cd rust
 eval "$(cargo llvm-cov show-env --sh)"
 export __CARGO_LLVM_COV_RUSTC_WRAPPER_CRATE_NAMES="$__CARGO_LLVM_COV_RUSTC_WRAPPER_CRATE_NAMES,transport_oracle"
 export LLVM_PROFILE_FILE="$out/%p-%m.profraw"
 cargo test --locked --target-dir "$out/transport" -p tda-wasm --test transport -- --include-ignored > "$out/transport.log" 2>&1
 collect transport "$(binary "$out/transport" transport)"
)
(
 cd test/transport-oracle
 eval "$(cargo llvm-cov show-env --sh)"
 export LLVM_PROFILE_FILE="$out/%p-%m.profraw" CARGO_PROFILE_TEST_OPT_LEVEL=2
 cargo test --locked --target-dir "$out/oracle" --lib -- --include-ignored > "$out/oracle.log" 2>&1
 collect oracle "$(binary "$out/oracle" transport_oracle)"
 cargo test --locked --target-dir "$out/oracle" --test diagram_limits -- --include-ignored > "$out/diagram_limits.log" 2>&1
 collect diagram_limits "$(binary "$out/oracle" diagram_limits)"
)
(
 cd rust
 export RUSTFLAGS="-C instrument-coverage" CARGO_PROFILE_TEST_OPT_LEVEL=0
 cargo test --locked --target-dir "$out/consumer" -p topolab-tda --test vineyard_cells --test grade_inputs --test ball_levels -- --include-ignored > "$out/consumer.log" 2>&1
 collect consumer "$(binary "$out/consumer" vineyard_cells)" -object "$(binary "$out/consumer" grade_inputs)" -object "$(binary "$out/consumer" ball_levels)"
)
(
 cd rust
 eval "$(cargo llvm-cov show-env --sh)"
 export LLVM_PROFILE_FILE="$out/%p-%m.profraw" CARGO_PROFILE_RELEASE_DEBUG=1
 RUST_TEST_THREADS=1 cargo test --release --locked --target-dir "$out/optimized" -p topolab-tda --lib -- --include-ignored > "$out/optimized.log" 2>&1
 exe=$(find "$out/optimized/release/deps" -type f -name 'topolab_tda-*' | grep -E '/topolab_tda-[0-9a-f]+$')
 collect optimized "$exe"
)
