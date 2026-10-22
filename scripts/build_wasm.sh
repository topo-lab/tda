#!/usr/bin/env bash
# Builds the WebAssembly module of @topolab/tda-wasm: the Rust crate
# rust/tda-wasm (wasm-bindgen over tda-core, ot-diagram and musl-math) for
# wasm32-unknown-unknown, into
#
#   dist/tda.wasm          the module (wasm-opt -O3, then every f64x2 lane
#                          read rewritten by scripts/f64_lane_reads.mjs)
#   dist/pkg/tda_wasm.js   its glue (wasm-bindgen --target web, patched below;
#                          loaded by src/load.ts)
#   dist/build_info.json   what it was built with
#
# No C++, no Emscripten. Needs Rust (rust-toolchain.toml) with the
# wasm32-unknown-unknown target, wasm-bindgen-cli at the version the crate
# pins, and binaryen's wasm-opt and wasm-dis at ci.yml's BINARYEN_VERSION.
#
#   rust/tda-wasm --cargo (wasm32-unknown-unknown)--> wasm-bindgen --target web
#     --> glue patches --> wasm-opt --> lane-read rewrite
#     --> dist/pkg/tda_wasm.js + dist/tda.wasm
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
[ -f "$HOME/.cargo/env" ] && source "$HOME/.cargo/env"
want="$(sed -nE 's/^wasm-bindgen = "=([0-9.]+)"$/\1/p' "$ROOT_DIR/rust/tda-wasm/Cargo.toml")"
have="$(wasm-bindgen --version | awk '{print $2}')"
[ -n "$want" ] && [ "$have" = "$want" ] \
  || { echo "build_wasm.sh: wasm-bindgen-cli $have found, $want required" >&2; exit 1; }
# binaryen: the version CI pins (BINARYEN_VERSION in ci.yml).
binaryen="$(sed -nE 's/^[[:space:]]*BINARYEN_VERSION:[[:space:]]*"?([0-9]+)"?.*/\1/p' "$ROOT_DIR/.github/workflows/ci.yml" | head -1)"
wasm-opt --version 2>/dev/null | grep -qE "version $binaryen([^0-9]|\$)" \
  || { echo "build_wasm.sh: wasm-opt is not binaryen $binaryen (ci.yml's BINARYEN_VERSION): $(wasm-opt --version 2>&1)" >&2; exit 1; }

# SIMD (+simd128); the other features are on by default for
# wasm32-unknown-unknown in Rust 1.98 (bulk memory, sign extension,
# non-trapping float-to-int, multivalue, reference types). --max-memory
# explicitly declares the wasm32 target maximum: 4 GiB (65,536 pages).
# Hosts can refuse growth earlier; allocation diagnostics report reached pages.
MAX_MEMORY="${WASM_MAX_MEMORY:-4294967296}"
RUSTFLAGS="-C target-feature=+simd128 -C link-arg=--max-memory=$MAX_MEMORY --remap-path-prefix=$ROOT_DIR=tda-wasm --remap-path-prefix=$HOME=~" \
  cargo build --manifest-path "$ROOT_DIR/rust/Cargo.toml" -p tda-wasm --release \
    --target wasm32-unknown-unknown --locked
WASM="$ROOT_DIR/rust/target/wasm32-unknown-unknown/release/tda_wasm.wasm"

STAGE="$(mktemp -d "${TMPDIR:-/tmp}/tda-wasm-build.XXXXXX")"
trap 'rm -rf "$STAGE"' EXIT
wasm-bindgen --target web --out-dir "$STAGE/pkg" --out-name tda_wasm "$WASM"

node "$ROOT_DIR/scripts/patch_memory_glue.mjs" "$STAGE/pkg/tda_wasm.js" "$STAGE/pkg/tda_wasm_bg.wasm" "$MAX_MEMORY"

# Glue patches, each checked (a changed glue shape stops the build):
# 1. results leave wasm memory through the typed-array copy constructor
#    instead of .slice() (ot-wasm's patch; one copy either way);
# 2. the loaders that read globals (fetch, Response, Request, URL) and the
#    default `new URL('tda_wasm_bg.wasm', import.meta.url)` go: load()
#    always passes a compiled module, and bundlers would chase that URL;
# 3. the glue becomes a factory, __tda_create(): each call holds one
#    instance's state (wasm-bindgen's glue keeps it in module-level
#    variables, one instance per page), so every load() gets a module object
#    of its own, and one dropped by unload() keeps working for whoever still
#    holds it. It returns { exports, imports(),
#    finalize(instance, module) }.
node - "$STAGE/pkg/tda_wasm.js" "$STAGE/pkg/tda_wasm.d.ts" <<'NODE'
const fs = require('fs');
const [js, dts] = process.argv.slice(2);
let src = fs.readFileSync(js, 'utf8');
const fail = (m) => { console.error(`build_wasm.sh: ${m}; update the glue patches`); process.exit(1); };
const re = /getArray(F64|F32|I32|U32|U8)FromWasm0\((ret\[0\], ret\[1\])\)\.slice\(\)/g;
const types = { F64: 'Float64Array', F32: 'Float32Array', I32: 'Int32Array', U32: 'Uint32Array', U8: 'Uint8Array' };
const n = (src.match(re) || []).length;
src = src.replace(re, (_, t, args) => `new ${types[t]}(getArray${t}FromWasm0(${args}))`);
if (/FromWasm0\([^)]*\)\.slice\(\)/.test(src)) fail('a result copy of another shape is left');
// 2. Everything from __wbg_load to the end: __wbg_load, initSync, __wbg_init
// and their export line.
const tail = src.indexOf('\nasync function __wbg_load(module, imports) {');
if (tail < 0 || !/\nexport \{ initSync, __wbg_init as default \};\s*$/.test(src)) fail('glue tail changed');
src = src.slice(0, tail) + '\n';
if (!/^let wasmModule, wasmInstance, wasm;$/m.test(src) || !/^function __wbg_finalize_init\(instance, module\) \{$/m.test(src)
  || !/^function __wbg_get_imports\(\) \{$/m.test(src)) fail('glue shape changed');
if (/\bimport\.meta\b|\bfetch\(|^import /m.test(src)) fail('the glue reads import.meta, fetch or imports a module');
// 3. The factory.
const names = [];
src = src.replace(/^export (class|function) ([A-Za-z_$][\w$]*)/gm, (_, kind, name) => { names.push(name); return `${kind} ${name}`; });
if (/^export\b/m.test(src)) fail('an export of another shape is left');
if (names.length === 0) fail('no exports found');
const header = /^\/\* @ts-self-types="\.\/tda_wasm\.d\.ts" \*\/\n/;
if (!header.test(src)) fail('the glue header changed');
src = src.replace(header, '');
// Not re-indented: a line inside a template literal would change.
const body = src.trimEnd();
const out = `/* @ts-self-types="./tda_wasm.d.ts" */
/**
 * wasm-bindgen's glue (--target web) for rust/tda-wasm, wrapped by
 * scripts/build_wasm.sh in a factory: each __tda_create() holds the
 * state of one instance, so that every load() has a module object of its
 * own. instantiate the module with imports(), then call finalize(instance,
 * module); exports are the bound functions and classes.
 */
export function __tda_create() {
${body}
    return {
        exports: { ${names.join(', ')} },
        imports: __wbg_get_imports,
        finalize: __wbg_finalize_init,
    };
}
`;
fs.writeFileSync(js, out);
fs.writeFileSync(dts, `/* tslint:disable */
/* eslint-disable */
/** One instance's glue: see tda_wasm.js. */
export interface TdaWasmGlue {
  /** The bound functions and classes. */
  // eslint-disable-next-line @typescript-eslint/no-explicit-any
  readonly exports: Record<string, any>;
  /** The imports to instantiate the module with. */
  imports(): WebAssembly.Imports;
  /** Takes the instance; call once, before any export. */
  finalize(instance: WebAssembly.Instance, module: WebAssembly.Module): unknown;
}
export function __tda_create(): TdaWasmGlue;
`);
console.log(`glue: ${n} result copies rewritten, ${names.length} exports in the factory`);
NODE

RAW_SIZE=$(wc -c < "$STAGE/pkg/tda_wasm_bg.wasm" | tr -d ' ')
# --low-memory-unused, as emcc passed it to the Emscripten module: lets
# wasm-opt fold `load(x + C)` into `load offset=C (x)` when C plus the offset
# is below 1024 (OptimizeAddedConstants; its only use in binaryen 132). The
# two differ only when x + C wraps past 2^32, where the folded access traps
# (its address is above the 4 GiB address space) and the original reached an
# address below 1024. Here the stack comes first (Rust's --stack-first: a
# 1 MiB stack at addresses 0 to 2^20, growing down), so addresses below
# 1024 are the last KiB of the stack and no data lives there: a folded
# access does what the original did or traps, and can trap only with the
# stack within 1 KiB of overflowing, where the stack-first layout already
# traps. The module is 9,370 bytes smaller (2026-10-16); its speed
# difference was within the noise of the measurements.
wasm-opt -O3 --low-memory-unused --enable-simd --enable-bulk-memory --enable-nontrapping-float-to-int --enable-sign-ext \
  --enable-mutable-globals --enable-reference-types --enable-multivalue \
  --strip-producers --strip-target-features \
  -o "$STAGE/tda.wasm" "$STAGE/pkg/tda_wasm_bg.wasm"
rm "$STAGE/pkg/tda_wasm_bg.wasm" "$STAGE/pkg/tda_wasm_bg.wasm.d.ts"

# Floating-point lane reads through an integer lane. Rosetta for Linux
# (Docker Desktop's linux/amd64 containers and other Linux VMs on Apple
# silicon) gives a scalar floating-point instruction the register's previous
# value when the register was last written by movhlps or by a VEX vector load,
# which is how V8 compiles f64x2.extract_lane (lane 1; lane 0 of a loaded or
# reloaded v128); 4D Čech radii came out wrong there without an error
# (see scripts/rosetta_check.sh). Each f64x2.extract_lane k
# becomes i64x2.extract_lane k; f64.reinterpret_i64: the same bits on every
# engine, moved through a general-purpose register. After wasm-opt, so that
# no pass can fold it back; binaryen's own reading of the result then has to
# show no floating-point lane read (test/rosetta_lane_reads.test.mjs checks
# dist/tda.wasm the same way, with the rewriter's decoder).
LANE_READS=$(node "$ROOT_DIR/scripts/f64_lane_reads.mjs" count "$STAGE/tda.wasm" \
  | node -e 'const n = JSON.parse(require("fs").readFileSync(0, "utf8")); console.log(n.f64x2[0] + n.f64x2[1])')
node "$ROOT_DIR/scripts/f64_lane_reads.mjs" rewrite "$STAGE/tda.wasm" "$STAGE/tda.wasm"
left=$(wasm-dis --enable-simd "$STAGE/tda.wasm" | grep -cE '\((f64x2|f32x4)\.extract_lane' || true)
[ "$left" = 0 ] || { echo "build_wasm.sh: binaryen still reads $left floating-point lane reads after the rewrite" >&2; exit 1; }

DIST="$ROOT_DIR/dist"
mkdir -p "$DIST"
rm -rf "$DIST/pkg"
cp -R "$STAGE/pkg" "$DIST/pkg"
cp "$STAGE/tda.wasm" "$DIST/tda.wasm"

SIZE=$(wc -c < "$DIST/tda.wasm" | tr -d ' ')
GLUE=$(wc -c < "$DIST/pkg/tda_wasm.js" | tr -d ' ')
# What was built, so benchmark and docs toolchain lines are read rather than
# hand-maintained.
cat > "$DIST/build_info.json" <<JSON
{
  "date": "$(date -u +%Y-%m-%dT%H:%M:%SZ)",
  "engine": "wasm-bindgen",
  "rust": "$(rustc --version)",
  "wasm_bindgen": "$have",
  "wasm_opt": "$(wasm-opt --version)",
  "raw_bytes": $RAW_SIZE,
  "f64x2_lane_reads_rewritten": $LANE_READS,
  "bytes": $SIZE,
  "glue_bytes": $GLUE,
  "sources": "rust/ (tda-core, ot-diagram and musl-math through rust/tda-wasm); no C++; no GUDHI, Boost, Eigen or CGAL header is compiled (one MIT-derived Rust port of GUDHI farthest-point sampling is included; see THIRD_PARTY_LICENSES.md)"
}
JSON
echo "dist/tda.wasm: $SIZE bytes (before wasm-opt $RAW_SIZE); dist/pkg/tda_wasm.js: $GLUE bytes"
