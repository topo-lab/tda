#!/bin/bash
# Keep the package under test unchanged. All profiled objects are disposable.
set -euo pipefail
here="$PWD/scripts/source-coverage"
out="$1"
mkdir "$out"
git rev-parse HEAD > "$out/head"
test -z "$(git status --porcelain --untracked-files=no)"
export PYTHONDONTWRITEBYTECODE=1
export LLVM="$(rustc --print target-libdir)/../bin"
export TDA_TEST_ALL=1 TDA_TEST_4GIB=1 TDA_TEST_OOM_EDGES=1
shasum -a 256 dist/{index.js,tda.wasm,ladder/tda_ladder.js,ladder/tda_ladder_bg.wasm} > "$out/release.sha256"
for stage in native bindings javascript wasm; do
  echo "Measuring $stage"
  bash "$here/$stage.sh" "$out"
done
shasum -a 256 -c "$out/release.sha256"
git diff --exit-code HEAD
python3 "$here/report.py" "$out"
