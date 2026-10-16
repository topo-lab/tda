#!/usr/bin/env bash
# Tests the wasm-bindgen shadow module (scripts/build_wasm_bindgen.sh builds
# dist-bindgen/ and dist-parity/ first). Two runs, both against unchanged test
# files; test/bindgen-scope.json says which.
#
#   shadow  every test/*.test.mjs and test/bindgen/*.test.mjs on dist-bindgen/
#           alone (the package as it will be after the switch): every test
#           must pass, except the scope's "shadowExceptions" (tests of the
#           Emscripten module itself), which are skipped by name.
#   parity  every test/*.test.mjs and test/bindgen/*.test.mjs (less the
#           scope's "parityExclude") on dist-parity/: each call of a bound
#           function runs on the Emscripten module and on the shadow, and
#           rust/tda-wasm/js/parity_report.mjs fails unless every bound
#           function was called and every outcome was identical.
#
#   scripts/test_wasm_bindgen.sh            # both
#   scripts/test_wasm_bindgen.sh shadow     # one of them
#   scripts/test_wasm_bindgen.sh parity
#   scripts/test_wasm_bindgen.sh parity test/rips.test.mjs ...   # those files only
#   scripts/test_wasm_bindgen.sh shadow test/rips.test.mjs ...   # (the report then
#                                     # also fails for functions they never call)
#
# Each run uses a scratch copy of test/ beside a `dist` link to the build, so
# dist/ is never moved. The files run through scripts/run_test_files.mjs, one
# Node process each, not `node --test` (whose parent misreads its children's
# reports on Node 22; see that script). TDA_PARITY_DIR keeps the parity
# records (default: a temporary directory, printed).
set -uo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
SCOPE="$ROOT_DIR/test/bindgen-scope.json"
MODE=${1:-all}
shift $(( $# > 0 ? 1 : 0 ))
ONLY=("$@")
cd "$ROOT_DIR" || exit 2
for d in dist-bindgen dist-parity; do
  [ -f "$d/load.js" ] || { echo "test_wasm_bindgen.sh: $d/ is missing; run npm run build:bindgen" >&2; exit 2; }
done

WORK="$(mktemp -d "${TMPDIR:-/tmp}/tda-bindgen-test.XXXXXX")" || exit 2
trap 'rm -rf "$WORK"' EXIT

# A directory that looks like the repository with $2 as dist/. Copied: the
# build, test/, the top-level files and what npm pack reads (src, docs,
# third_party): Node resolves a linked module to its real path (some tests
# compare resolved paths) and npm pack skips links. Linked: the rest.
stage() {
  local dir=$1 build=$2 entry name
  mkdir -p "$dir"
  for entry in "$ROOT_DIR"/* "$ROOT_DIR"/.[!.]*; do
    [ -e "$entry" ] || continue
    name=$(basename "$entry")
    case "$name" in
      dist|dist-bindgen|dist-parity) ;;
      test|src|docs|third_party) cp -R "$entry" "$dir/$name" ;;
      *) if [ -f "$entry" ] && [ ! -L "$entry" ]; then cp "$entry" "$dir/$name"; else ln -s "$entry" "$dir/$name"; fi ;;
    esac
  done
  cp -R "$ROOT_DIR/$build" "$dir/dist"
}

scope_list() { node -e "const s = require(process.argv[1]); const v = s[process.argv[2]]; console.log((Array.isArray(v) ? v : Object.keys(v)).join('\n'))" "$SCOPE" "$1"; }

fail=0

if [ "$MODE" = all ] || [ "$MODE" = shadow ]; then
  stage "$WORK/shadow" dist-bindgen
  # The excepted tests are left out by their exact names.
  skips=()
  while IFS=$'\t' read -r f pattern; do
    [ -n "$f" ] && skips+=(--skip-tests "$f" "$pattern")
  done < <(node -e '
    const s = require(process.argv[1]).shadowExceptions;
    const esc = (t) => t.replace(/[.*+?^${}()|[\]\\\/]/g, "\\$&");
    for (const [file, tests] of Object.entries(s)) {
      for (const name of Object.keys(tests)) console.log(`${file}\t^${esc(name)}$`);
    }' "$SCOPE")
  files=(test/*.test.mjs test/bindgen/*.test.mjs)
  [ ${#ONLY[@]} -gt 0 ] && files=("${ONLY[@]}")
  echo "shadow: ${#files[@]} test files on dist-bindgen/, $(( ${#skips[@]} / 3 )) excepted test(s) left out"
  (cd "$WORK/shadow" && node "$ROOT_DIR/scripts/run_test_files.mjs" ${skips[@]+"${skips[@]}"} "${files[@]}") || { echo "shadow: FAILED"; fail=1; }
fi

if [ "$MODE" = all ] || [ "$MODE" = parity ]; then
  stage "$WORK/parity" dist-parity
  excluded=()
  while IFS= read -r f; do [ -n "$f" ] && excluded+=("$f"); done < <(scope_list parityExclude)
  files=()
  for f in test/*.test.mjs test/bindgen/*.test.mjs; do
    skip=0
    for x in ${excluded[@]+"${excluded[@]}"}; do [ "$f" = "$x" ] && skip=1; done
    [ "$skip" = 0 ] && files+=("$f")
  done
  [ ${#ONLY[@]} -gt 0 ] && files=("${ONLY[@]}")
  PARITY_DIR=${TDA_PARITY_DIR:-$WORK/parity-records}
  # Only the records of an earlier run are removed; any other file in the
  # directory stops the run.
  if [ -d "$PARITY_DIR" ] && ls -A "$PARITY_DIR" | grep -qvE '^parity-([0-9]+|summary)\.json$'; then
    echo "test_wasm_bindgen.sh: $PARITY_DIR holds other files; give TDA_PARITY_DIR an empty or new directory" >&2
    exit 2
  fi
  mkdir -p "$PARITY_DIR" && rm -f "$PARITY_DIR"/parity-*.json
  echo "parity: ${#files[@]} test files on dist-parity/ (${#excluded[@]} excluded); records in $PARITY_DIR"
  (cd "$WORK/parity" && TDA_PARITY_DIR="$PARITY_DIR" node "$ROOT_DIR/scripts/run_test_files.mjs" "${files[@]}") || { echo "parity: test FAILURES"; fail=1; }
  node "$ROOT_DIR/rust/tda-wasm/js/parity_report.mjs" "$PARITY_DIR" "$SCOPE" "$ROOT_DIR/dist-parity/embind-names.json" || { echo "parity: FAILED"; fail=1; }
fi

exit "$fail"
