#!/usr/bin/env bash
# Fails when the repository tracks a C or C++ source or header. Main is Rust
# (plus TypeScript and WGSL) since 2026-10-16; the C++ oracles, the native
# test suite, archive/cpp:rust/tda-core-c and the C++ benchmark harnesses are on the
# branch archive/cpp (tag archive/cpp-2026-10-16), and main keeps the
# fixtures recorded from them.
#
#   scripts/check_no_cpp.sh [repository directory]   # default: this one
set -euo pipefail
DIR=${1:-$(cd "$(dirname "$0")/.." && pwd)}
found=$(git -C "$DIR" ls-files | grep -iE '\.(c|cc|cpp|cxx|c\+\+|h|hh|hpp|hxx|h\+\+|ipp|inl|tcc)$' || true)
if [ -n "$found" ]; then
  echo "check_no_cpp: C or C++ files are tracked (main is Rust only; see archive/cpp):" >&2
  echo "$found" >&2
  exit 1
fi
echo "check_no_cpp: no C or C++ files tracked"
