#!/bin/bash
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1/control"
cd "$1/control"
rustc --target wasm32-unknown-unknown --crate-type=lib --emit=obj "$here/runtime.rs" -o memory.o
RUSTC_BOOTSTRAP=1 rustc --target wasm32-unknown-unknown --crate-type=cdylib -Zno-profiler-runtime -C instrument-coverage -C link-arg=memory.o -C link-arg=-Map=control.map "$here/control.rs" -o control.wasm
node <<'JS'
const fs = require('fs');
const {exports:e} = new WebAssembly.Instance(new WebAssembly.Module(fs.readFileSync('control.wasm')));
if (e.square(7) !== 49 || typeof e.uncalled !== 'function') throw Error('control exports');
fs.writeFileSync('control.mem',Buffer.from(e.memory.buffer));
JS
python3 "$here/decode.py" control control.mem > control.txt
"$LLVM/llvm-profdata" merge -sparse control.txt -o control.profdata
"$LLVM/llvm-cov" show control.wasm -instr-profile control.profdata "$here/control.rs" > control.log
grep -Eq '\| +1\|.*fn square' control.log
grep -Eq '\| +0\|.*fn uncalled' control.log
cat control.log
