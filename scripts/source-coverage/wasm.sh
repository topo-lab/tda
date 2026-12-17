#!/bin/bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
export ROOT_DIR="$PWD" RUN="$1/wasm"
out="$1/profile"
bash "$here/control.sh" "$1"
mkdir -p "$RUN/scripts" "$RUN/dist" "$out"
cp "$1/control/memory.o" "$RUN/"
cp -R dist/. "$RUN/dist/"
export RUSTC_BOOTSTRAP=1 CARGO_PROFILE_RELEASE_LTO=off CARGO_PROFILE_RELEASE_STRIP=none
export CARGO_TARGET_DIR="$RUN/build"
for spec in 'tda-wasm main' 'tda-ladder-wasm ladder'; do
  set -- $spec
  crate=$1; tag=$2
  bin=$(echo "$crate" | tr - _)
  if [[ $tag = main ]]; then export RUSTFLAGS="-C target-feature=+simd128"; else unset RUSTFLAGS; fi
  cargo rustc --manifest-path rust/Cargo.toml --release --locked --target wasm32-unknown-unknown -p "$crate" --lib -- -Zno-profiler-runtime -C instrument-coverage -C link-arg=--max-memory=4294967296 -C link-arg="$RUN/memory.o" -C link-arg="-Map=$RUN/$tag.map"
  cp "$RUN/build/wasm32-unknown-unknown/release/$bin.wasm" "$RUN/$tag.wasm"
  "$LLVM/llvm-objdump" -h "$RUN/$tag.wasm" | grep -E 'covfun|covmap'
  grep -E '^[^()]+ __llvm_prf_' "$RUN/$tag.map" | head
done
# Retain the repository's checked glue patches, max-memory and SIMD lowering.
# Only substitute the already instrumented input objects and separate outputs.
(echo 'set -euo pipefail; MAX_MEMORY=4294967296; WASM="$RUN/main.wasm"'; sed -n '/^STAGE=/,$p' scripts/build_wasm.sh | sed 's|DIST="$ROOT_DIR/dist"|DIST="$RUN/dist"|') > "$RUN/scripts/main.sh"
(echo 'set -euo pipefail; MAX_MEMORY=4294967296; OUT_DIR="$RUN/dist/ladder"; WASM="$RUN/ladder.wasm"'; sed -n '/^rm -rf "$OUT_DIR"/,$p' scripts/build_ladder.sh) > "$RUN/scripts/ladder.sh"
export have="$(wasm-bindgen --version | cut -d" " -f2)"
bash "$RUN/scripts/main.sh"
bash "$RUN/scripts/ladder.sh"
cp -R test examples "$RUN/"
for f in package.json package-lock.json node_modules src rust python docs; do ln -snf "$ROOT_DIR/$f" "$RUN/$f"; done
(cd "$RUN"; shasum -a 256 main.wasm main.map ladder.wasm ladder.map dist/{tda.wasm,ladder/tda_ladder_bg.wasm} > "$out/SHA256SUMS")
cd "$RUN"
export PROFILE_DIR="$RUN" PROFILE_OUT="$RUN/instances"
mkdir "$PROFILE_OUT"
shasum -a 256 -c "$out/SHA256SUMS"
tests=(adapter_boundaries handle_state rivet_functions raw_edges raw_builders prepared ladder ladder_loader two_parameter two_parameter_lines flat_api vineyard representations volume_optimal zigzag rips_representatives distance cubical_vertex coupled_alpha chromatic_alpha coupled_alpha_fixtures rivet_input exact_simplex_pairs wrapper_error_paths finite_extremes load relative_projection_tolerance kfold box wing representation_validation oom_edges rips wasm_copy-errors wasm_fields wasm_reentrant wasm_thin ladder_cleanup)
files=()
for t in "${tests[@]}"; do files+=("test/$t.test.mjs"); done
NODE_OPTIONS="--require=$here/collect.cjs" node "$ROOT_DIR/scripts/run_test_files.mjs" --concurrency 3 "${files[@]}" > "$out/replay.log" 2>&1 || { grep -E 'Error|fail|✖' "$out/replay.log" | tail -20 | cut -c1-145; exit 1; }
tail -1 "$out/replay.log" | grep 'fail 0, cancelled 0, skipped 0, todo 0'
python3 "$here/sum.py" "$out"
for test in prepared-worker.mjs wasm_copy-errors wasm_fields wasm_reentrant wasm_thin; do
  grep -q "$test" "$out/main-instances.json"
done
grep -q ladder-realm.mjs "$out/ladder-instances.json"
