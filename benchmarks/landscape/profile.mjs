// computePersistenceLandscape across the sweep sizes, split into its parts.
//
//   node --expose-gc profile.mjs <dist> [--parts old|new] [--cold S|L]
//
// <dist> is a build's dist/ (a0addb98's for "old", this tree's for "new").
// Inputs: the representation sweep of benchmarks/python_comparison (run its
// gen_inputs.py first), level 2. Times are warm: the median of 5 batches of at
// least 200 ms each, per call in microseconds.
//
// --parts old  the a0addb98 wrapper's steps: checks, one embind push_back per
//              pair and per grid point, the C++ loop alone, reading the
//              result vector element by element;
// --parts new  this tree's steps: checks and extraction into a Float64Array,
//              the module call persistenceLandscapeFlat alone (copies in and
//              out included), the conversion to a plain array; and the
//              pure-TypeScript kernel of ts_kernel.mjs on the same input
//              (checked bit for bit against the module call).
// --cold S|L   a fresh process's first 30 calls, each after a full garbage
//              collection (the S/L protocol times calls 3 to 9 of these);
// --cold-ts S|L the same for the TypeScript kernel of ts_kernel.mjs.
import { readFileSync } from 'node:fs';
import { join, dirname } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { landscapeTS } from './ts_kernel.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const argv = process.argv.slice(2);
const dist = argv[0];
const opt = (k) => { const i = argv.indexOf(k); return i >= 0 ? argv[i + 1] : undefined; };
const mod = await import(pathToFileURL(join(dist, 'persistent_cohomology.js')).href);
const g = new mod.GudhiPersistentCohomology();
await g.initialize();
const M = g.module;
const dataDir = join(here, '..', 'python_comparison', 'data');
const man = JSON.parse(readFileSync(join(dataDir, 'manifest.json'), 'utf8'));
const load = (n) => { const b = readFileSync(join(dataDir, man.datasets[n].file)); return new Float64Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength)); };
const pairsOf = (d) => { const out = []; for (let i = 0; i < d.length; i += 3) out.push({ dimension: d[i], birth: d[i + 1], death: d[i + 2] }); return out; };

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
  const pairs = pairsOf(load(`dgm_rep_${tag}`)), grid = Array.from(load(`landgrid_${tag}`));
  const call = ts ? () => landscapeTS(pairs, 2, grid) : () => g.computePersistenceLandscape(pairs, 2, grid);
  const out = [];
  for (let r = 0; r < 30; r++) { globalThis.gc(); const t0 = performance.now(); call(); out.push(Math.round((performance.now() - t0) * 1000)); }
  console.log(`${ts ? 'TypeScript kernel' : 'computePersistenceLandscape'}, ${tag} (${pairs.length} pairs, ${grid.length} points): ` +
    `first 30 calls of a fresh process, us each, a full gc before each: ${out.join(' ')}`);
  process.exit(0);
}

const which = opt('--parts') ?? (typeof M.persistenceLandscapeFlat === 'function' ? 'new' : 'old');
console.log(which === 'old'
  ? 'pairs  grid |   call | checks | push pairs | push grid | C++ loop | read result'
  : 'pairs  grid |   call | checks+extract | module call | to array | TS kernel path | TS same');
for (const r of man.params.sweep.representations) {
  const d = load(r.diagram), pairs = pairsOf(d), grid = Array.from(load(r.grid));
  const call = warm(() => g.computePersistenceLandscape(pairs, 2, grid));
  const checks = () => {
    for (let i = 0; i < grid.length; i++) if (typeof grid[i] !== 'number' || !Number.isFinite(grid[i])) throw new Error('grid');
    for (let i = 0; i < pairs.length; i++) {
      const p = pairs[i];
      if (!Number.isInteger(p.dimension) || p.dimension < 0 || !Number.isFinite(p.birth) || !(Number.isFinite(p.death) || p.death === Infinity) || p.death < p.birth) throw new Error('pair');
    }
  };
  if (which === 'old') {
    const pushPairs = warm(() => { const v = new M.VectorPersistencePair(); for (const p of pairs) v.push_back({ dimension: p.dimension, birth: p.birth, death: p.death }); v.delete(); });
    const pushGrid = warm(() => { const v = new M.VectorDouble(); for (const x of grid) v.push_back(x); v.delete(); });
    const vp = new M.VectorPersistencePair(); for (const p of pairs) vp.push_back({ dimension: p.dimension, birth: p.birth, death: p.death });
    const vg = new M.VectorDouble(); for (const x of grid) vg.push_back(x);
    const loop = warm(() => M.computePersistenceLandscape(vp, 2, vg).delete());
    const res = M.computePersistenceLandscape(vp, 2, vg);
    const read = warm(() => { const out = []; for (let i = 0; i < res.size(); i++) out.push(res.get(i)); });
    res.delete(); vp.delete(); vg.delete();
    console.log(`${String(pairs.length).padStart(5)} ${String(grid.length).padStart(5)} | ${f(call)} | ${f(warm(checks))} | ${f(pushPairs)} | ${f(pushGrid)} | ${f(loop)} | ${f(read)}`);
  } else {
    const extract = () => {
      checks();
      const bd = new Float64Array(2 * pairs.length);
      let n = 0;
      for (const p of pairs) if (p.birth < p.death && p.death !== Infinity) { bd[2 * n] = p.birth; bd[2 * n + 1] = p.death; n++; }
      return bd.subarray(0, 2 * n);
    };
    const bd = extract();
    const kernel = warm(() => M.persistenceLandscapeFlat(bd, 2, grid));
    const values = M.persistenceLandscapeFlat(bd, 2, grid);
    const toArray = warm(() => Array.from(values));
    const ts = warm(() => landscapeTS(pairs, 2, grid));
    const same = landscapeTS(pairs, 2, grid).every((v, i) => Object.is(v, values[i]));
    console.log(`${String(pairs.length).padStart(5)} ${String(grid.length).padStart(5)} | ${f(call)} | ${f(warm(extract)).padStart(13)} | ${f(kernel).padStart(11)} | ${f(toArray).padStart(8)} | ${f(ts).padStart(14)} | ${same ? 'yes' : 'NO'}`);
  }
}
