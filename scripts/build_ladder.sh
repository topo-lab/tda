#!/usr/bin/env bash
# Build the commutative-ladder engine: cargo → wasm-bindgen → wasm-opt.
#
#   rust/tda-ladder-wasm (wasm-bindgen over topolab-tda's ladder module)  →  dist/ladder/
#
# Output: dist/ladder/tda_ladder.js, tda_ladder.d.ts, tda_ladder_bg.wasm (+ .d.ts);
# the package exports the binary as @topolab/tda/ladder.wasm.
# The typed wrapper src/ladder.ts (compiled by `npm run build:ts` to
# dist/ladder.js) loads it. Requires the Rust wasm32-unknown-unknown target,
# wasm-bindgen-cli 0.2.129 (matching the crate's wasm-bindgen pin) and,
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
want="0.2.129"
have="$(wasm-bindgen --version | awk '{print $2}')"
if [ "$have" != "$want" ]; then
  echo "build_ladder.sh: wasm-bindgen-cli $have found, $want required (cargo install wasm-bindgen-cli --version $want)" >&2
  exit 1
fi

cd "$ROOT_DIR/rust"
# Same declared maximum as the main module; hosts may refuse expansion earlier.
# Its own target directory: the main module builds the same crates with
# other flags (scripts/build_wasm.sh).
MAX_MEMORY="${WASM_MAX_MEMORY:-4294967296}"
cargo build --config "target.wasm32-unknown-unknown.rustflags = [\"-C\", \"link-arg=--max-memory=$MAX_MEMORY\"]" -p tda-ladder-wasm --target wasm32-unknown-unknown --release --locked --target-dir target/ladder
WASM="$ROOT_DIR/rust/target/ladder/wasm32-unknown-unknown/release/tda_ladder_wasm.wasm"

rm -rf "$OUT_DIR"
mkdir -p "$OUT_DIR"
wasm-bindgen --target web --out-dir "$OUT_DIR" --out-name tda_ladder "$WASM"
# The glue keeps the instance in module variables and has no way to drop it;
# `unload()` of @topolab/tda/ladder needs one, so the glue gets an
# export that forgets the instance and the views of its memory, after which
# the memory can be reclaimed and the next init instantiates the module
# afresh (the same patch as @topolab/ot's scripts/build_wasm.sh). The
# variables are read from __wbg_finalize_init, which sets them; the build
# fails if the glue no longer has that shape.
node -e '
const fs = require("fs"), [js, dts] = process.argv.slice(1);
const src = fs.readFileSync(js, "utf8");
const fin = /function __wbg_finalize_init\(instance, module\) \{\n([\s\S]*?)\n\}/.exec(src);
const caches = fin ? [...fin[1].matchAll(/^\s*(cached\w+Memory0) = null;$/gm)].map((m) => m[1]) : [];
if (!fin || !/^let wasmModule, wasmInstance, wasm;$/m.test(src) || caches.length === 0) {
  console.error("build_ladder.sh: the wasm-bindgen glue no longer keeps its instance as expected; __ladder_unload cannot be added"); process.exit(1);
}
const body = ["wasm = undefined;", "wasmInstance = undefined;", "wasmModule = undefined;", ...caches.map((c) => `${c} = null;`)];
// initSync takes a compiled module made in another realm (an iframe, a vm
// context) as a module: its kind is told by its tag, not instanceof.
const own = "if (!(module instanceof WebAssembly.Module)) {";
if (src.split(own).length !== 2) {
  console.error("build_ladder.sh: the glue no longer checks initSync`s module as expected"); process.exit(1);
}
const patched = src.replace(own, "if (Object.prototype.toString.call(module) !== \"[object WebAssembly.Module]\") {");
fs.writeFileSync(js, patched + "\n/** Forget the instance (`unload()` of @topolab/tda/ladder). */\nexport function __ladder_unload() {\n" + body.map((l) => `    ${l}\n`).join("") + "}\n");
fs.appendFileSync(dts, "\n/** Forget the instance (`unload()` of @topolab/tda/ladder). */\nexport function __ladder_unload(): void;\n");
console.log(`__ladder_unload added (clears ${caches.length} memory views)`);
' "$OUT_DIR/tda_ladder.js" "$OUT_DIR/tda_ladder.d.ts"
node "$ROOT_DIR/scripts/patch_memory_glue.mjs" "$OUT_DIR/tda_ladder.js" "$OUT_DIR/tda_ladder_bg.wasm" "$MAX_MEMORY"
if command -v wasm-opt >/dev/null 2>&1; then
  wasm-opt -O3 --enable-bulk-memory --enable-nontrapping-float-to-int --enable-sign-ext \
    --enable-mutable-globals --enable-reference-types --enable-multivalue \
    -o "$OUT_DIR/tda_ladder_bg.wasm" "$OUT_DIR/tda_ladder_bg.wasm"
else
  echo "build_ladder.sh: wasm-opt not found; shipping the unoptimised module" >&2
fi
ls -la "$OUT_DIR"
