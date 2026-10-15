#!/usr/bin/env bash
# Writes rust/musl-math/src/data.rs from musl's exp_data.c, pow_data.c and
# log_data.c in the Emscripten on PATH (else ~/emsdk): gen_tables.c includes
# them, is built with emcc and prints the Rust source under Node; rustfmt
# formats it.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
RUST=$(cd "$HERE/../.." && pwd)
WORK=$(mktemp -d "${TMPDIR:-/tmp}/musl-tables.XXXXXX")
trap 'rm -rf "$WORK"' EXIT
if ! command -v emcc >/dev/null 2>&1; then
  # shellcheck disable=SC1091
  source "${EMSDK:-$HOME/emsdk}/emsdk_env.sh" >/dev/null 2>&1
fi
MUSL=$(dirname "$(command -v emcc)")/system/lib/libc/musl/src/math
emcc -O0 -I"$MUSL" "$HERE/gen_tables.c" -o "$WORK/gen_tables.js" -sENVIRONMENT=node
node "$WORK/gen_tables.js" > "$RUST/musl-math/src/data.rs"
rustfmt --edition 2021 "$RUST/musl-math/src/data.rs"
