#!/usr/bin/env bash
# Builds the wasm-bindgen shadow of the Emscripten module (rust/tda-wasm;
# not shipped: package.json "files" does not list these directories) into
#
#   dist-bindgen/  the package as it will be after the switch: tda.wasm is the
#                  wasm-bindgen module, load.js its loader
#                  (rust/tda-wasm/js/load.ts), every other file compiled from
#                  src/ unchanged. An Embind name the shadow does not bind
#                  throws "... is not in the wasm-bindgen shadow module".
#   dist-parity/   the shipped Emscripten build (dist/tda.mjs, dist/tda.wasm)
#                  plus the shadow as tda-shadow.wasm; load.js
#                  (rust/tda-wasm/js/parity-load.ts) runs every bound call on
#                  both and records whether the outcomes are identical;
#                  embind-names.json lists the names the Emscripten module
#                  registers, for the gate.
#
# Needs dist/ built first (npm run build:wasm, build:ladder), wasm-bindgen-cli
# at the version of the crate pin, and binaryen's wasm-opt.
#
#   rust/tda-wasm --cargo (wasm32-unknown-unknown)--> wasm-bindgen --target web
#     --> glue patches --> wasm-opt --> pkg/tda_wasm.js + tda.wasm
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
[ -f "$HOME/.cargo/env" ] && source "$HOME/.cargo/env"
[ -f "$ROOT_DIR/dist/tda.mjs" ] && [ -f "$ROOT_DIR/dist/tda.wasm" ] \
  || { echo "build_wasm_bindgen.sh: build dist/ first (npm run build:wasm)" >&2; exit 1; }
want="$(sed -nE 's/^wasm-bindgen = "=([0-9.]+)"$/\1/p' "$ROOT_DIR/rust/tda-wasm/Cargo.toml")"
have="$(wasm-bindgen --version | awk '{print $2}')"
[ -n "$want" ] && [ "$have" = "$want" ] \
  || { echo "build_wasm_bindgen.sh: wasm-bindgen-cli $have found, $want required" >&2; exit 1; }
# binaryen: the version CI pins (BINARYEN_VERSION in ci.yml).
binaryen="$(sed -nE 's/^[[:space:]]*BINARYEN_VERSION:[[:space:]]*"?([0-9]+)"?.*/\1/p' "$ROOT_DIR/.github/workflows/ci.yml" | head -1)"
wasm-opt --version 2>/dev/null | grep -qE "version $binaryen([^0-9]|\$)" \
  || { echo "build_wasm_bindgen.sh: wasm-opt is not binaryen $binaryen (ci.yml's BINARYEN_VERSION): $(wasm-opt --version 2>&1)" >&2; exit 1; }

# The Rust half of the Emscripten build uses +simd128 (build_ph.sh); the
# other features are on by default for wasm32-unknown-unknown in Rust 1.98.
# --max-memory keeps the Emscripten module's 2 GiB maximum (32,768 pages)
# instead of the 4 GiB this target declares by default.
RUSTFLAGS="-C target-feature=+simd128 -C link-arg=--max-memory=2147483648 --remap-path-prefix=$ROOT_DIR=tda-wasm --remap-path-prefix=$HOME=~" \
  cargo build --manifest-path "$ROOT_DIR/rust/Cargo.toml" -p tda-wasm --release \
    --target wasm32-unknown-unknown --locked
WASM="$ROOT_DIR/rust/target/wasm32-unknown-unknown/release/tda_wasm.wasm"

STAGE="$(mktemp -d "${TMPDIR:-/tmp}/tda-bindgen.XXXXXX")"
trap 'rm -rf "$STAGE"' EXIT
wasm-bindgen --target web --out-dir "$STAGE/pkg" --out-name tda_wasm "$WASM"

# Glue patches, each checked (a changed glue shape stops the build):
# 1. results leave wasm memory through the typed-array copy constructor
#    instead of .slice() (ot-wasm's patch; one copy either way);
# 2. the loaders that read globals (fetch, Response, Request, URL) and the
#    default `new URL('tda_wasm_bg.wasm', import.meta.url)` go: load()
#    always passes a compiled module, and bundlers would chase that URL;
# 3. the glue becomes a factory, __tda_create(): each call holds one
#    instance's state (wasm-bindgen's glue keeps it in module-level
#    variables, one instance per page), so every load() gets a module object
#    of its own, as Embind gave, and one dropped by unload() keeps working
#    for whoever still holds it. It returns { exports, imports(),
#    finalize(instance, module) }.
node - "$STAGE/pkg/tda_wasm.js" "$STAGE/pkg/tda_wasm.d.ts" <<'NODE'
const fs = require('fs');
const [js, dts] = process.argv.slice(2);
let src = fs.readFileSync(js, 'utf8');
const fail = (m) => { console.error(`build_wasm_bindgen.sh: ${m}; update the glue patches`); process.exit(1); };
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
 * scripts/build_wasm_bindgen.sh in a factory: each __tda_create() holds the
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
  /** The bound functions and classes, by their Embind names. */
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
wasm-opt -O3 --enable-simd --enable-bulk-memory --enable-nontrapping-float-to-int --enable-sign-ext \
  --enable-mutable-globals --enable-reference-types --enable-multivalue \
  --strip-producers --strip-target-features \
  -o "$STAGE/tda.wasm" "$STAGE/pkg/tda_wasm_bg.wasm"
rm "$STAGE/pkg/tda_wasm_bg.wasm" "$STAGE/pkg/tda_wasm_bg.wasm.d.ts"

# The names the Emscripten module registers with Embind (function, class_,
# register_vector), outside the coverage-only block, as a JSON array: the
# parity gate requires test/bindgen-scope.json to list exactly these.
EMBIND_NAMES=$(node - "$ROOT_DIR/src/persistent_cohomology.cpp" <<'NODE'
const src = require('fs').readFileSync(process.argv[2], 'utf8');
const names = [];
let coverage = false;
for (const line of src.split('\n')) {
  if (/^#ifdef TDA_WASM_COVERAGE/.test(line)) { coverage = true; continue; }
  if (coverage && /^#endif/.test(line)) { coverage = false; continue; }
  const m = !coverage && /^\s*(?:function|class_<[^>]*>|register_vector<[^>]*>)\("([A-Za-z0-9_]+)"/.exec(line);
  if (m) names.push(m[1]);
}
if (names.length === 0) { console.error('build_wasm_bindgen.sh: no Embind names found in src/persistent_cohomology.cpp'); process.exit(1); }
console.log(JSON.stringify(names));
NODE
) || exit 1

# The TypeScript of src/ with another load.ts, compiled into $1. For the
# parity build, src/load.ts itself is kept as emscripten-load.ts, reading
# the Emscripten glue next to it.
compile_ts() {
  local out=$1 loader=$2 ts="$STAGE/ts-$(basename "$1")"
  mkdir -p "$ts/src"
  cp -R "$ROOT_DIR/src/." "$ts/src/"
  rm -rf "$ts/src/persistent_cohomology.cpp" "$ts/src/geom"
  if [ "$loader" = parity ]; then
    grep -q "from '../dist/tda.mjs';" "$ts/src/load.ts" || { echo "build_wasm_bindgen.sh: src/load.ts no longer imports ../dist/tda.mjs" >&2; exit 1; }
    sed -e "s#from '../dist/tda.mjs';#from './tda.mjs';#" "$ts/src/load.ts" > "$ts/src/emscripten-load.ts"
    cp "$ROOT_DIR/rust/tda-wasm/js/parity-load.ts" "$ts/src/load.ts"
  else
    cp "$ROOT_DIR/rust/tda-wasm/js/load.ts" "$ts/src/load.ts"
    # The Emscripten module's Embind names, for the loader to tell a function
    # the shadow does not bind yet from one that does not exist.
    echo "export const EMBIND_NAMES: readonly string[] = $EMBIND_NAMES;" > "$ts/src/embind-names.ts"
  fi
  sed -e "s#\"outDir\": \"./dist\"#\"outDir\": \"$ts/out\"#" "$ROOT_DIR/tsconfig.json" > "$ts/tsconfig.json"
  grep -q "\"outDir\": \"$ts/out\"" "$ts/tsconfig.json" || { echo "build_wasm_bindgen.sh: tsconfig.json outDir not found" >&2; exit 1; }
  ln -s "$ROOT_DIR/node_modules" "$ts/node_modules"
  "$ROOT_DIR/node_modules/.bin/tsc" -p "$ts/tsconfig.json"
  rm -rf "$out"
  mkdir -p "$out"
  cp -R "$ts/out/." "$out/"
  cp -R "$STAGE/pkg" "$out/pkg"
  if [ -d "$ROOT_DIR/dist/ladder" ]; then cp -R "$ROOT_DIR/dist/ladder" "$out/ladder"; fi
}

compile_ts "$ROOT_DIR/dist-bindgen" bindgen
cp "$STAGE/tda.wasm" "$ROOT_DIR/dist-bindgen/tda.wasm"

compile_ts "$ROOT_DIR/dist-parity" parity
cp "$ROOT_DIR/dist/tda.mjs" "$ROOT_DIR/dist/tda.wasm" "$ROOT_DIR/dist/build_info.json" "$ROOT_DIR/dist-parity/"
cp "$STAGE/tda.wasm" "$ROOT_DIR/dist-parity/tda-shadow.wasm"
cp "$ROOT_DIR/test/bindgen-scope.json" "$ROOT_DIR/dist-parity/bindgen-scope.json"
echo "$EMBIND_NAMES" > "$ROOT_DIR/dist-parity/embind-names.json"

SIZE=$(wc -c < "$ROOT_DIR/dist-bindgen/tda.wasm" | tr -d ' ')
GLUE=$(wc -c < "$ROOT_DIR/dist-bindgen/pkg/tda_wasm.js" | tr -d ' ')
cat > "$ROOT_DIR/dist-bindgen/build_info.json" <<JSON
{ "engine": "wasm-bindgen", "rust": "$(rustc --version)", "wasm_bindgen": "$have", "wasm_opt": "$(wasm-opt --version)", "raw_bytes": $RAW_SIZE, "bytes": $SIZE, "glue_bytes": $GLUE }
JSON
echo "dist-bindgen/tda.wasm: $SIZE bytes (before wasm-opt $RAW_SIZE); glue $GLUE bytes; dist-parity/ built"
