// Runs the musl oracle on wasm32-unknown-unknown: instantiates the oracle
// crate's cdylib (no imports) and checks musl-math against the committed
// fixtures; also prints how Rust's own f64 methods compare on that target
// (compiler_builtins' libm), for the record. Exit 1 unless musl-math agrees
// on every case.
//
//   npm run test:musl-math   (built with +simd128, as the shadow module is)
//   cargo build --release --target wasm32-unknown-unknown -p musl-math-oracle
//   node rust/musl-math-oracle/run_wasm.mjs [path to musl_math_oracle.wasm]
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
const wasm = process.argv[2] ?? join(here, '..', 'target', 'wasm32-unknown-unknown', 'release', 'musl_math_oracle.wasm');
const { instance } = await WebAssembly.instantiate(readFileSync(wasm), {});
const x = instance.exports;
const names = ['exp', 'log', 'pow', 'hypot'];
let bad = 0;
for (const [imp, label] of [[0, 'musl-math'], [2, 'musl-math, exp in its loop form (Exp)'], [1, 'Rust std (compiler_builtins libm)']]) {
  for (let f = 0; f < names.length; f++) {
    if (imp === 2 && names[f] !== 'exp') continue;
    const r = x.oracle_run(f, imp);
    if (r < 0) {
      console.log(`${names[f]} ${label}: the fixtures do not match the corpus`);
      bad++;
      continue;
    }
    console.log(
      `${names[f]} ${label}: ${x.oracle_edge_failures()} of ${x.oracle_edges()} edge cases differ; ` +
        `${x.oracle_chunk_failures()} of ${x.oracle_chunks()} chunks (${x.oracle_cases()} random cases) differ`,
    );
    if (imp !== 1 && r !== 1) bad++;
  }
}
if (bad) {
  console.log(`musl oracle on wasm32-unknown-unknown: ${bad} function(s) differ from musl`);
  process.exit(1);
}
console.log('musl oracle on wasm32-unknown-unknown: musl-math equals musl on every case');
