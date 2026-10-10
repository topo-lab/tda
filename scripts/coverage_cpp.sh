#!/usr/bin/env bash
set -euo pipefail

readonly ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
readonly COVERAGE_DIR="$ROOT_DIR/coverage/cpp"
readonly RAW_PROFILE="$COVERAGE_DIR/tda.profraw"
readonly INDEXED_PROFILE="$COVERAGE_DIR/tda.profdata"
readonly REPORT_FILE="$COVERAGE_DIR/report.txt"
readonly ALL_REPORT_FILE="$COVERAGE_DIR/report-all.txt"
readonly ANNOTATED_FILE="$COVERAGE_DIR/annotated.txt"
readonly FIRST_PARTY_IGNORE_REGEX='(^|/)third_party/'

# The SDK installation is read-only in managed/sandboxed environments. Keep
# Emscripten's generated cache inside this writable worktree instead.
export EM_CACHE="${EM_CACHE:-$ROOT_DIR/.build_temp/emscripten_cache}"
mkdir -p "$EM_CACHE"

if ! command -v em++ >/dev/null 2>&1; then
  echo "Emscripten is required. Source emsdk_env.sh before running coverage:cpp." >&2
  exit 1
fi

LLVM_PROFDATA="${LLVM_PROFDATA:-$(xcrun --find llvm-profdata 2>/dev/null || command -v llvm-profdata || true)}"
LLVM_COV="${LLVM_COV:-$(xcrun --find llvm-cov 2>/dev/null || command -v llvm-cov || true)}"
if [ -z "$LLVM_PROFDATA" ] || [ -z "$LLVM_COV" ]; then
  echo "llvm-profdata and llvm-cov are required for C++ coverage." >&2
  exit 1
fi

mkdir -p "$COVERAGE_DIR"
rm -f "$RAW_PROFILE" "$INDEXED_PROFILE" "$REPORT_FILE" \
  "$ALL_REPORT_FILE" "$ANNOTATED_FILE"

restore_release_build() {
  BUILD_MODE=release "$ROOT_DIR/scripts/build_ph.sh" >/dev/null
}
trap restore_release_build EXIT

cd "$ROOT_DIR"
npm run build:ts
# The coverage build writes dist/tda.mjs and dist/tda.wasm (EXPORT_NAME
# createTdaModule), which the driver loads through the package's load().
BUILD_MODE=coverage "$ROOT_DIR/scripts/build_ph.sh"
node test/cpp_coverage_driver.mjs "$RAW_PROFILE"
"$LLVM_PROFDATA" merge -sparse "$RAW_PROFILE" -o "$INDEXED_PROFILE"
"$LLVM_COV" report \
  "$ROOT_DIR/dist/tda.wasm" \
  -instr-profile="$INDEXED_PROFILE" > "$ALL_REPORT_FILE"
"$LLVM_COV" report \
  "$ROOT_DIR/dist/tda.wasm" \
  -instr-profile="$INDEXED_PROFILE" \
  -ignore-filename-regex="$FIRST_PARTY_IGNORE_REGEX" | tee "$REPORT_FILE"
"$LLVM_COV" show \
  "$ROOT_DIR/dist/tda.wasm" \
  -instr-profile="$INDEXED_PROFILE" \
  -ignore-filename-regex="$FIRST_PARTY_IGNORE_REGEX" \
  -path-equivalence="tda-wasm/tda-wasm,$ROOT_DIR" \
  -show-line-counts-or-regions \
  > "$ANNOTATED_FILE"
