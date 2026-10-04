// What materialize() costs a consumer that still wants objects, and what
// flatten() costs to go back: the 200- and 2,000-point Rips complexes of the
// comparison harness (59,660 and 2,185,446 simplices), min / median of 7 runs
// after 2 warmups, gc between runs. Inputs: the data directory written by the
// harness's gen_inputs.py (branch bench/python-comparison).
//   node --expose-gc materialize_cost.mjs <dist> <python_comparison/data>
import { readFileSync } from 'node:fs';
import { join } from 'node:path';
import { performance } from 'node:perf_hooks';

const dist = process.argv[2];
const { GudhiPersistentCohomology, materialize, flatten } = await import(join(dist, 'persistent_cohomology.js'));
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
const g = new GudhiPersistentCohomology();
await g.initialize();
for (const n of [200, 2000]) {
  const complex = {
    vertices: load(`ripscplx_${n}_vertices`),
    offsets: load(`ripscplx_${n}_offsets`),
    filtrations: load(`ripscplx_${n}_filtrations`),
  };
  const objects = materialize(complex);
  const pairs = g.computePersistence(complex);
  console.log(`ripscplx_${n}: ${complex.filtrations.length} simplices, ${pairs.length / 3} pairs`);
  console.log(`  materialize(complex)  ${time(() => materialize(complex))}`);
  console.log(`  flatten(objects)      ${time(() => flatten(objects))}`);
  console.log(`  materialize(pairs)    ${time(() => materialize(pairs))}`);
  console.log(`  computePersistence    ${time(() => g.computePersistence(complex))}`);
}
g.dispose();
