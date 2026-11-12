// The WebAssembly module on a points file written by the example
// two_parameter_bench (POINTS=path: coordinates, then the function value, one
// point a line): functionRipsPresentation, best of the repeats.
//   node wasm.mjs <points file> [repeats] [degree]
import { readFileSync } from 'node:fs';
import { load, functionRipsPresentation } from '../../dist/index.js';

const [file, repeats = '3', degreeArg = '1'] = process.argv.slice(2);
const degree = Number(degreeArg);
const rows = readFileSync(file, 'utf8').trim().split('\n').map((line) => line.trim().split(/\s+/).map(Number));
const d = rows[0].length - 1;
const coords = new Float64Array(rows.length * d);
const values = new Float64Array(rows.length);
rows.forEach((row, i) => {
  coords.set(row.slice(0, d), i * d);
  values[i] = row[d];
});
await load();
functionRipsPresentation({ coords, d }, values, { degree }); // warm-up
let best = Infinity;
let p;
for (let i = 0; i < Number(repeats); i++) {
  const started = performance.now();
  p = functionRipsPresentation({ coords, d }, values, { degree });
  best = Math.min(best, performance.now() - started);
}
console.log(`best_ms=${best.toFixed(3)} generators=${p.generators.length / 2} relations=${p.relations.length / 2}`);
