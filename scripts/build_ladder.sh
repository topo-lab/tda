#!/usr/bin/env bash
# Build the commutative-ladder engine: cargo → wasm-bindgen → wasm-opt.
#
#   ladder/ (Cargo workspace: tda-ladder, tda-ladder-wasm)  →  dist/ladder/
#
# Output: dist/ladder/tda_ladder.js, tda_ladder.d.ts, tda_ladder_bg.wasm (+ .d.ts).
# The typed wrapper src/ladder.ts (compiled by `npm run build:ts` to
# dist/ladder.js) loads it. Requires the Rust wasm32-unknown-unknown target,
# wasm-bindgen-cli 0.2.128 (matching the crate's wasm-bindgen pin) and,
# optionally, binaryen's wasm-opt.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OUT_DIR="$ROOT_DIR/dist/ladder"
[ -f "$HOME/.cargo/env" ] && source "$HOME/.cargo/env"

for tool in cargo wasm-bindgen; do
  if ! command -v "$tool" >/dev/null 2>&1; then
    echo "build_ladder.sh: $tool not found" >&2
    exit 1
  fi
done
want="0.2.128"
have="$(wasm-bindgen --version | awk '{print $2}')"
if [ "$have" != "$want" ]; then
  echo "build_ladder.sh: wasm-bindgen-cli $have found, $want required (cargo install wasm-bindgen-cli --version $want)" >&2
  exit 1
fi

cd "$ROOT_DIR/ladder"
cargo build -p tda-ladder-wasm --target wasm32-unknown-unknown --release --locked
WASM="$ROOT_DIR/ladder/target/wasm32-unknown-unknown/release/tda_ladder_wasm.wasm"

rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR"
wasm-bindgen --target web --out-dir "$OUT_DIR" --out-name tda_ladder "$WASM"
if command -v wasm-opt >/dev/null 2>&1; then
  wasm-opt -O3 --enable-bulk-memory --enable-nontrapping-float-to-int --enable-sign-ext \
    --enable-mutable-globals --enable-reference-types --enable-multivalue \
    -o "$OUT_DIR/tda_ladder_bg.wasm" "$OUT_DIR/tda_ladder_bg.wasm"
else
  echo "build_ladder.sh: wasm-opt not found; shipping the unoptimised module" >&2
fi
ls -la "$OUT_DIR"
