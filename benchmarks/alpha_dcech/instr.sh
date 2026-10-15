#!/usr/bin/env bash
# Instructions retired per build, C++ oracle against the Rust port, on the
# inputs of bench.cpp (macOS: /usr/bin/time -l). Instruction counts do not
# depend on the machine's load, unlike times; each count is the process's
# total minus the same process with the side left out ("none"), divided by
# the number of calls. Build bench first (run.sh check).
#
#   benchmarks/alpha_dcech/instr.sh [calls-scale]
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
B="$HERE/build/bench"
scale="${1:-1}"
count() { /usr/bin/time -l "$B" instr "$@" 2>&1 >/dev/null | awk '/instructions retired/ {print $1}'; }
for i in $(seq 0 11); do
  name=$("$B" instr none "$i" 0 | sed 's/ none 0$//')
  calls=$(( scale * ( i == 0 || i == 9 ? 50 : (i == 1 ? 10 : 2) ) ))
  base=$(count none "$i" "$calls")
  c=$(count cpp "$i" "$calls")
  r=$(count rust "$i" "$calls")
  awk -v n="$name" -v b="$base" -v c="$c" -v r="$r" -v k="$calls" \
    'BEGIN { cc = (c - b) / k; rr = (r - b) / k; printf "{\"input\":\"%s\",\"cpp_instructions\":%.0f,\"rust_instructions\":%.0f,\"rust_over_cpp\":%.3f}\n", n, cc, rr, rr / cc }'
done
