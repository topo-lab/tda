#!/usr/bin/env bash
# Packs the release bundle: dist/ with the licences that travel with the
# binaries. This is the packing step of the release-assets job in
# .github/workflows/ci.yml, and scripts/ci-local.sh runs it too.
#
#   bash scripts/pack_release_assets.sh [OUTPUT.tar.gz]   # from the repository root
#
# The bundle holds dist/, LICENSE, THIRD_PARTY_LICENSES.md (which reproduces
# the notices of the code the module derives from) and every
# third_party/.../*LICEN[CS]E* file that THIRD_PARTY_LICENSES.md names. There
# are none of the last kind since Geogram, the last vendored code, was removed
# on 2026-10-15; if the document names such a path again, the file must exist.
# Stops with a message when a file the bundle must carry is missing, or when
# the tar does not list it afterwards.
set -euo pipefail

out=${1:-tda-wasm-dist.tar.gz}
required=(dist/tda.wasm dist/pkg/tda_wasm.js dist/ladder/tda_ladder_bg.wasm LICENSE THIRD_PARTY_LICENSES.md)

for f in "${required[@]}"; do
  [ -f "$f" ] || { echo "pack_release_assets: $f is missing" >&2; exit 1; }
done

# grep exits 1 when the document names no vendored licence file: not an error.
# A full stop that ends a sentence is not part of the path.
vendored=()
while IFS= read -r f; do
  [ -n "$f" ] && vendored+=("$f")
done < <(grep -o 'third_party/[A-Za-z0-9_./-]*LICEN[CS]E[A-Za-z0-9_.-]*' THIRD_PARTY_LICENSES.md | sed 's/[.]*$//' | sort -u || true)
for f in ${vendored[@]+"${vendored[@]}"}; do
  [ -f "$f" ] || { echo "pack_release_assets: THIRD_PARTY_LICENSES.md names $f, which does not exist" >&2; exit 1; }
done

tar czf "$out" dist LICENSE THIRD_PARTY_LICENSES.md ${vendored[@]+"${vendored[@]}"}
listing=$(tar tzf "$out")
for f in "${required[@]}" ${vendored[@]+"${vendored[@]}"}; do
  # A here-string, not a pipe: grep -q exits at its first match, and a writer
  # into the closed pipe would die of SIGPIPE, which pipefail reports.
  grep -qx -- "$f" <<<"$listing" || { echo "pack_release_assets: $f is not in $out" >&2; exit 1; }
done
echo "pack_release_assets: $out: dist, LICENSE, THIRD_PARTY_LICENSES.md and ${#vendored[@]} vendored licence file(s)"
