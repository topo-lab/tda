#!/usr/bin/env bash
# Peak wasm memory of every case on two 0.3 builds, one fresh process per call.
#   benchmarks/engine_routing/run_memory.sh <before-dist> <after-dist> > memory.jsonl
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
BEFORE="$1"
AFTER="$2"
node --input-type=module -e "import { cases } from '$HERE/cases.mjs'; for (const c of cases()) console.log(c.name);" |
while IFS= read -r name; do
  node "$HERE/memory.mjs" "$BEFORE" before "$name"
  node "$HERE/memory.mjs" "$AFTER" after "$name"
done
