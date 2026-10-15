// Old module vs new module through the public API, in one Node process:
// ellipsoids and ellipsoidRipsComplex on the same inputs, outputs compared field by field (every
// number as its bits) before anything is timed, then alternating rounds.
//
//   node benchmarks/rust_ellipsoid/wasm_ab.mjs <old dist> <new dist> [rounds]
//
// <old dist> is a build of the C++ builders (e.g. main 24595652), <new dist>
// one of the Rust port. Timings mean something only on a quiet machine
// (CONTEXT rule 6: three one-minute load averages below 6); the script prints
// the load averages it saw.
import { loadavg } from 'node:os';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { flatten } from '../../test/fixtures/geometric_rust/common.mjs';

const [oldDir, newDir, roundsArg] = process.argv.slice(2);
if (!oldDir || !newDir) throw new Error('usage: wasm_ab.mjs <old dist> <new dist> [rounds]');
const rounds = Number(roundsArg ?? 11);
// Two module instances: import each package by its own file URL.
const load = async (dir) => {
  const pkg = await import(pathToFileURL(resolve(dir, 'index.js')).href);
  await pkg.load();
  return pkg;
};
const before = await load(oldDir);
const after = await load(newDir);

function rng(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}
const uniform = (seed, n, d) => {
  const r = rng(seed);
  return { coords: Float64Array.from({ length: n * d }, () => 2 * r() - 1), d };
};
const inputs = [
  ['ellipsoids, 2D, 2,000 points, k 10, ratio 3', 'ellipsoids', uniform(7, 2000, 2), { neighbors: 10, axes: 3 }],
  ['ellipsoidRipsComplex, 2D, 600 points, k 10, ratio 3, edges', 'ellipsoidRipsComplex', uniform(8, 600, 2),
    { neighbors: 10, axes: 3, maxSimplexDim: 1 }],
  ['ellipsoidRipsComplex, 3D, 400 points, k 12, pca, cutoff 0.3', 'ellipsoidRipsComplex', uniform(9, 400, 3),
    { neighbors: 12, axes: 'pca', maxSimplexDim: 2, maxEdgeLength: 0.3 }],
];

const median = (xs) => [...xs].sort((a, b) => a - b)[xs.length >> 1];
console.log(`load averages at start: ${loadavg().map((x) => x.toFixed(2)).join(' ')}`);
console.log('| input | old median (ms) | new median (ms) | new / old |\n|---|---:|---:|---:|');
for (const [name, fn, cloud, opts] of inputs) {
  const a = flatten(before[fn](cloud, opts));
  const b = flatten(after[fn](cloud, opts));
  if (a.length !== b.length || a.some((line, i) => line !== b[i])) throw new Error(`${name}: outputs differ; not timed`);
  const told = [], tnew = [];
  for (let r = 0; r < rounds; r++) {
    let t0 = performance.now();
    before[fn](cloud, opts);
    told.push(performance.now() - t0);
    t0 = performance.now();
    after[fn](cloud, opts);
    tnew.push(performance.now() - t0);
  }
  const mo = median(told), mn = median(tnew);
  console.log(`| ${name} | ${mo.toFixed(1)} | ${mn.toFixed(1)} | ${(mn / mo).toFixed(2)} |`);
}
console.log(`load averages at end: ${loadavg().map((x) => x.toFixed(2)).join(' ')}`);
