#!/usr/bin/env bash
# Runs the full comparative benchmark suite inside the container and copies
# results (3x JSON + RESULTS_COMPARISON.md) to /out if mounted.
set -euo pipefail

cd "$(dirname "$0")"

echo "### Container: $(nproc) CPUs | $(uname -m) | node $(node --version) | $(python --version)"

echo
echo "### [1/4] topolab TDA (Node) ###"
node benchmark_wasm.mjs

echo
echo "### [2/4] GUDHI native (Python) ###"
python benchmark_native.py

echo
echo "### [3/4] ripser.py ###"
python benchmark_ripser.py

echo
echo "### [4/4] comparison report ###"
python make_comparison_md.py

if [ -d /out ]; then
  cp benchmark_results_wasm.json benchmark_results_native.json \
     benchmark_results_ripser.json RESULTS_COMPARISON.md /out/
  echo "Results copied to /out"
fi
