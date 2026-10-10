// What materialize() costs a consumer that still wants objects, and what
// flatten() costs to go back: the 200- and 2,000-point Rips complexes of the
// comparison harness (59,660 and 2,185,446 simplices), min / median of 7 runs
// after 2 warmups, gc between runs. Inputs: the data directory written by the
// harness's gen_inputs.py (benchmarks/python_comparison).
//   node --expose-gc materialize_cost.mjs <dist> <python_comparison/data>
// <dist> is a dist/ directory of the 0.3 API (index.js, tda.wasm). The
// recorded run (RESULTS.md) also timed materialize() of the flat pairs; a 0.3
// diagram is already grouped by dimension and materialize() takes no
// diagram, so that row is gone.
import { readFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { performance } from 'node:perf_hooks';

const dist = resolve(process.argv[2]);
const { load: loadModule, materialize, flatten, persistence } = await import(pathToFileURL(join(dist, 'index.js')).href);
const DATA = process.argv[3] ?? new URL('./data/', import.meta.url).pathname;
const MAN = JSON.parse(readFileSync(join(DATA, 'manifest.json'), 'utf8'));
const TYPED = { float64: Float64Array, int32: Int32Array, uint32: Uint32Array };
const load = (name) => {
  const m = MAN.datasets[name];
  const buf = readFileSync(join(DATA, m.file));
  return new TYPED[m.dtype](buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.byteLength));
};
const time = (fn) => {
  for (let i = 0; i < 2; i++) fn();
  const runs = [];
  for (let i = 0; i < 7; i++) {
    globalThis.gc();
    const t = performance.now();
    fn();
    runs.push(performance.now() - t);
  }
  runs.sort((a, b) => a - b);
  return `${runs[0].toFixed(1)} / ${runs[3].toFixed(1)} ms`;
};
await loadModule();
for (const n of [200, 2000]) {
  const complex = {
    vertices: load(`ripscplx_${n}_vertices`),
    offsets: load(`ripscplx_${n}_offsets`),
    filtrations: load(`ripscplx_${n}_filtrations`),
  };
  const objects = materialize(complex);
  const diagram = persistence(complex);
  const pairs = diagram.pairs.reduce((s, p) => s + p.length / 2, 0);
  console.log(`ripscplx_${n}: ${complex.filtrations.length} simplices, ${pairs} pairs`);
  console.log(`  materialize(complex)  ${time(() => materialize(complex))}`);
  console.log(`  flatten(objects)      ${time(() => flatten(objects))}`);
  console.log(`  persistence(complex)  ${time(() => persistence(complex))}`);
}
