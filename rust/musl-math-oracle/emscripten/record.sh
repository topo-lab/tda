#!/usr/bin/env bash
# Re-records ../fixtures/ from Emscripten's musl: writes the corpus
# (examples/record.rs), evaluates musl's exp, log, pow and hypot on it in an
# emcc build of musl_eval.c under Node, and writes the fixtures from the
# results. Needs emcc (else ~/emsdk/emsdk_env.sh is sourced), Node and cargo.
#
# The build is -O2, as the shipped module's release build is -O3: both link
# Emscripten's regular libc (exp.c, pow.c, log.c of musl's src/math, Arm's
# optimized-routines). An -Oz/-Os link (SHRINK_LEVEL >= 2) would take
# libc_optz's pow_small.c and log_small.c (the older FreeBSD code) instead.
set -euo pipefail

HERE=$(cd "$(dirname "$0")" && pwd)
RUST=$(cd "$HERE/../.." && pwd)
WORK=$(mktemp -d "${TMPDIR:-/tmp}/musl-oracle.XXXXXX")
trap 'rm -rf "$WORK"' EXIT

if ! command -v emcc >/dev/null 2>&1; then
  # shellcheck disable=SC1091
  source "${EMSDK:-$HOME/emsdk}/emsdk_env.sh" >/dev/null 2>&1
fi
EMCC_VERSION=$(emcc --version | head -1)
MUSL=$(dirname "$(command -v emcc)")/system/lib/libc/musl/src/math

emcc -O2 -ffp-contract=off "$HERE/musl_eval.c" -o "$WORK/musl_eval.js" \
  -sNODERAWFS=1 -sALLOW_MEMORY_GROWTH=1 -sENVIRONMENT=node

cargo run --quiet --release --manifest-path "$RUST/Cargo.toml" -p musl-math-oracle --example record -- corpus "$WORK"
node "$WORK/musl_eval.js" "$WORK"

{
  echo "Results of Emscripten's musl, recorded by emscripten/record.sh on $(date -u +%Y-%m-%d)."
  echo "$EMCC_VERSION"
  echo "emcc -O2 -ffp-contract=off emscripten/musl_eval.c (regular libc, not libc_optz), run under Node $(node --version)."
  echo "SHA-256 of musl's sources in that Emscripten (system/lib/libc/musl/src/math):"
  for f in exp.c exp_data.c pow.c pow_data.c log.c log_data.c hypot.c; do
    echo "  $(shasum -a 256 "$MUSL/$f" | cut -d' ' -f1)  $f"
  done
  echo "A NaN result is recorded as 0x7ff8000000000000 and compared as \"is NaN\"."
} > "$WORK/provenance.txt"

cargo run --quiet --release --manifest-path "$RUST/Cargo.toml" -p musl-math-oracle --example record -- fixtures "$WORK"
