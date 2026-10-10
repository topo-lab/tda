// persistenceLandscape across the sweep sizes, split into its parts.
//
//   node --expose-gc profile.mjs <dist> [--data <dir>] [--cold S|L] [--cold-ts S|L]
//
// <dist> is a dist/ directory of the 0.3 API (index.js, tda.wasm). Inputs:
// the representation sweep of benchmarks/python_comparison (run its
// gen_inputs.py first; `--data` points at its data directory, by default
// ../python_comparison/data), layers 1 and 2; each diagram's pairs, all
// dimensions together, are the one array of pairs the call takes. Times are
// warm: the median of 5 batches of at least 200 ms each, per call in
// microseconds.
//
// The recorded run (RESULTS.md) also split the a0addb98 wrapper's call
// (`--parts old`: one embind push_back per pair and per grid point, the C++
// loop alone, reading the result vector); those raw functions are gone, so
// this script times the 0.3 call only:
//   call            persistenceLandscape(pairs, { grid, layers: 2 }), the public call
//   checks+extract  the call's checks and the extraction of the finite tents
//   module calls    persistenceLandscapeFlat for levels 1 and 2 alone, copies
//                   in and out included (the raw module of dist/load.js, an
//                   internal hook)
//   TS kernel       the pure-TypeScript kernel of ts_kernel.mjs, level 2, on
//                   the same input (checked bit for bit against the call's
//                   layer 2)
// --cold S|L   a fresh process's first 30 calls, each after a full garbage
//              collection (the S/L protocol times calls 3 to 9 of these);
// --cold-ts S|L the same for the TypeScript kernel of ts_kernel.mjs.
import { readFileSync } from 'node:fs';
import { join, dirname, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { landscapeTS } from './ts_kernel.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const argv = process.argv.slice(2);
const dist = resolve(argv[0]);
const opt = (k) => { const i = argv.indexOf(k); return i >= 0 ? argv[i + 1] : undefined; };
const tda = await import(pathToFileURL(join(dist, 'index.js')).href);
await tda.load();
const { module } = await import(pathToFileURL(join(dist, 'load.js')).href);
const M = module();
const dataDir = opt('--data') ? resolve(opt('--data')) : join(here, '..', 'python_comparison', 'data');
const man = JSON.parse(readFileSync(join(dataDir, 'manifest.json'), 'utf8'));
const load = (n) => { const b = readFileSync(join(dataDir, man.datasets[n].file)); return new Float64Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength)); };
/** `[dimension, birth, death] * m` as `[birth, death, …]` (every dimension) and as objects for the TS kernel. */
const pairsOf = (d) => {
  const flat = new Float64Array((2 * d.length) / 3);
  const objects = [];
  for (let i = 0, j = 0; i < d.length; i += 3, j += 2) {
    flat[j] = d[i + 1];
    flat[j + 1] = d[i + 2];
    objects.push({ birth: d[i + 1], death: d[i + 2] });
  }
  return { flat, objects };
};

function warm(fn, minMs = 200) {
  for (let i = 0; i < 5; i++) fn();
  let reps = 1;
  for (;;) { const t0 = performance.now(); for (let i = 0; i < reps; i++) fn(); if (performance.now() - t0 > minMs) break; reps *= 2; }
  const res = [];
  for (let q = 0; q < 5; q++) { const t0 = performance.now(); for (let i = 0; i < reps; i++) fn(); res.push((performance.now() - t0) / reps); }
  res.sort((a, b) => a - b);
  return res[2] * 1000;
}
const f = (x) => x.toFixed(x < 10 ? 2 : 1).padStart(9);

const cold = opt('--cold') ?? opt('--cold-ts');
if (cold) {
  const tag = cold === 'L' ? 'L' : 'S';
  const ts = argv.includes('--cold-ts');
  const { flat, objects } = pairsOf(load(`dgm_rep_${tag}`));
  const grid = load(`landgrid_${tag}`);
  const gridArray = Array.from(grid);
  const call = ts ? () => landscapeTS(objects, 2, gridArray) : () => tda.persistenceLandscape(flat, { grid, layers: 2 });
  const out = [];
  for (let r = 0; r < 30; r++) { globalThis.gc(); const t0 = performance.now(); call(); out.push(Math.round((performance.now() - t0) * 1000)); }
  console.log(`${ts ? 'TypeScript kernel' : 'persistenceLandscape'}, ${tag} (${objects.length} pairs, ${grid.length} points): ` +
    `first 30 calls of a fresh process, us each, a full gc before each: ${out.join(' ')}`);
  process.exit(0);
}

console.log('pairs  grid |      call | checks+extract | module calls | TS kernel | TS same');
for (const r of man.params.sweep.representations) {
  const { flat, objects } = pairsOf(load(r.diagram));
  const grid = load(r.grid);
  const gridArray = Array.from(grid);
  const call = warm(() => tda.persistenceLandscape(flat, { grid, layers: 2 }));
  // What persistenceLandscape does before the module calls (src/diagram.ts).
  const extract = () => {
    if (flat.length % 2 !== 0) throw new Error('pairs');
    for (let i = 0; i < flat.length; i += 2) {
      const b = flat[i], d = flat[i + 1];
      if (!(b <= d) || b === Infinity || d === -Infinity) throw new Error('pair');
    }
    for (let i = 0; i < grid.length; i++) if (!Number.isFinite(grid[i])) throw new Error('grid');
    const tents = [];
    for (let i = 0; i < flat.length; i += 2) if (flat[i] < flat[i + 1] && flat[i + 1] !== Infinity) tents.push(flat[i], flat[i + 1]);
    return Float64Array.from(tents);
  };
  const bd = extract();
  const kernel = warm(() => { M.persistenceLandscapeFlat(bd, 1, grid); M.persistenceLandscapeFlat(bd, 2, grid); });
  const layer2 = tda.persistenceLandscape(flat, { grid, layers: 2 })[1];
  const ts = warm(() => landscapeTS(objects, 2, gridArray));
  const same = landscapeTS(objects, 2, gridArray).every((v, i) => Object.is(v, layer2[i]));
  console.log(`${String(objects.length).padStart(5)} ${String(grid.length).padStart(5)} | ${f(call)} | ${f(warm(extract)).padStart(14)} | ${f(kernel).padStart(12)} | ${f(ts)} | ${same ? 'yes' : 'NO'}`);
}
