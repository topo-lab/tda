#!/usr/bin/env bash
# Build the Rust persistence core (rust/tda-core) to WebAssembly.
#
#   cargo (wasm32-unknown-unknown, release, +simd128 via rust/.cargo/config.toml)
#   -> wasm-bindgen --target web -> wasm-opt -O3
#
# Output: dist/rs/tda_core_wasm.js, tda_core_wasm_bg.wasm (+ .d.ts files).
# Requires: rustup target wasm32-unknown-unknown, wasm-bindgen-cli matching
# the pinned wasm-bindgen crate (0.2.128), and binaryen's wasm-opt.
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
OUT_DIR="$ROOT_DIR/dist/rs"
[ -f "$HOME/.cargo/env" ] && source "$HOME/.cargo/env"

for tool in cargo wasm-bindgen wasm-opt; do
  if ! command -v "$tool" >/dev/null 2>&1; then
    echo "[ERROR] $tool not found in PATH" >&2
    exit 1
  fi
done

BINDGEN_VERSION="$(wasm-bindgen --version | awk '{print $2}')"
if [ "$BINDGEN_VERSION" != "0.2.128" ]; then
  echo "[ERROR] wasm-bindgen-cli $BINDGEN_VERSION found; the crate pins 0.2.128" >&2
  exit 1
fi

cd "$ROOT_DIR/rust"
# --remap-path-prefix keeps the checkout path out of the binary's panic strings.
RUSTFLAGS="-C target-feature=+simd128,+bulk-memory,+nontrapping-fptoint --remap-path-prefix=$ROOT_DIR=tda-wasm --remap-path-prefix=$HOME=~" \
  cargo build -p tda-core-wasm --target wasm32-unknown-unknown --release --locked

rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR"
wasm-bindgen --target web --out-dir "$OUT_DIR" --out-name tda_core_wasm \
  target/wasm32-unknown-unknown/release/tda_core_wasm.wasm
wasm-opt -O3 \
  --enable-simd --enable-bulk-memory --enable-nontrapping-float-to-int \
  --enable-sign-ext --enable-mutable-globals --enable-reference-types --enable-multivalue \
  -o "$OUT_DIR/tda_core_wasm_bg.wasm" "$OUT_DIR/tda_core_wasm_bg.wasm"

ls -l "$OUT_DIR"
