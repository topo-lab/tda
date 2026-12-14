#!/bin/bash
set -eo pipefail
out=$1
export TDA_DIST="$PWD/dist" TDA_REQUIRE_REPOSITORY=1
cd python
for version in 3.10 3.14; do
  py="$out/py$version/bin/python"
  uv venv -p "$version" "$out/py$version"
  numpy=2.5.5
  if [ "$version" = 3.10 ]; then numpy=1.23.5; fi
  uv pip install --python "$py" "numpy==$numpy" coverage==7.13.4 pytest==9.2.0
done
export PYO3_PYTHON="$out/py3.14/bin/python" CARGO_PROFILE_DEV_DEBUG=1 CARGO_PROFILE_DEV_OPT_LEVEL=2
export PYTHONPATH="$out/site" COVERAGE_FILE="$out/.coverage"
mkdir "$PYTHONPATH"
cp -R python/topolab_tda "$PYTHONPATH/"
bin="$PYTHONPATH/topolab_tda/_native.abi3.so"
eval "$(cargo llvm-cov show-env --sh)"
build_extension() {
  cargo rustc --locked --lib "$@" -- -C link-arg=-undefined -C link-arg=dynamic_lookup
}
tests() {
  local py=$1 log=$2
  shift 2
  "$py" -c 'import os,topolab_tda._native as n; assert n.__file__.startswith(os.environ["PYTHONPATH"])'
  "$py" -m "$@" pytest -p no:cacheprovider -ra tests > "$out/$log.log" 2>&1
  tail -2 "$out/$log.log"
}
build_extension
cp target/debug/lib_native.dylib "$bin"
for version in 3.14 3.10; do
  py="$out/py$version/bin/python"
  tests "$py" "py$version" coverage run --parallel-mode --branch --source=topolab_tda -m
  "$py" -OO -m coverage run --parallel-mode --branch --source=topolab_tda tests/test_binding_invariants.py
done
"$PYO3_PYTHON" -m coverage combine "$out"
"$PYO3_PYTHON" -m coverage json -o "$out/python.json"
cargo llvm-cov report --json --output-path "$out/extension.json"
(
 export LLVM_PROFILE_FILE="$out/core-%p-%m.profraw"
 export __CARGO_LLVM_COV_RUSTC_WRAPPER_CRATE_NAMES="$__CARGO_LLVM_COV_RUSTC_WRAPPER_CRATE_NAMES,topolab_tda,topolab_musl_math,topolab_memory_phase"
 build_extension --target-dir "$out/core"
 cp "$out/core/debug/lib_native.dylib" "$bin"
 tests "$PYO3_PYTHON" core
 "$LLVM/llvm-profdata" merge -sparse "$out"/core-*.profraw -o "$out/core.profdata"
 "$LLVM/llvm-cov" export "$bin" -instr-profile "$out/core.profdata" > "$out/core.json"
)
export PYTHONPATH=$("$PYO3_PYTHON" -c 'import sysconfig; print(sysconfig.get_path("purelib"))')
export PYTHONHOME=$("$PYO3_PYTHON" -c 'import sys; print(sys.base_prefix)')
lib=$("$PYO3_PYTHON" -c 'import sysconfig; print(sysconfig.get_config_var("LIBDIR")+"/libpython3.14.dylib")')
test -f "$lib"
export LLVM_PROFILE_FILE="$out/embed-%p-%m.profraw"
export RUSTFLAGS="${RUSTFLAGS:-} -C link-arg=$lib"
cargo test --locked --target-dir "$out/embed" --lib -- --include-ignored > "$out/embedded.log" 2>&1
"$LLVM/llvm-profdata" merge -sparse "$out"/embed-*.profraw -o "$out/embedded.profdata"
exe=$(find "$out/embed/debug/deps" -type f -name '_native-*' | grep -E '_native-[0-9a-f]+$')
"$LLVM/llvm-cov" export "$exe" -instr-profile "$out/embedded.profdata" > "$out/embedded.json"
