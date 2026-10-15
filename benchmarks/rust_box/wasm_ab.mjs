// Old module vs new module through the public API, in one Node process:
// boxFiltration on the same inputs, outputs compared field by field (every
// number as its bits) before anything is timed, then alternating rounds.
//
//   node benchmarks/rust_box/wasm_ab.mjs <old dist> <new dist> [rounds]
//
// <old dist> is a build of the C++ builder (e.g. main 24595652), <new dist>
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
const grid = (k) => {
  const coords = new Float64Array(2 * k * k);
  for (let i = 0; i < k * k; i++) coords.set([i % k, Math.floor(i / k)], 2 * i);
  return { coords, d: 2 };
};
const inputs = [
  ['uniform 2D, 400 points, 13 steps, growth 0.5', uniform(7, 400, 2), { stepSize: 2 / 12.5, growth: 0.5, maxSimplexDim: 2 }],
  ['uniform 3D, 150 points, 11 steps, growth 0.6', uniform(8, 150, 3), { stepSize: 2 / 10.5, growth: 0.6, maxSimplexDim: 2 }],
  ['grid 20 x 20, 8 steps, growth 0.5', grid(20), { stepSize: 1, growth: 0.5, maxSteps: 8, maxSimplexDim: 2 }],
];

const median = (xs) => [...xs].sort((a, b) => a - b)[xs.length >> 1];
console.log(`load averages at start: ${loadavg().map((x) => x.toFixed(2)).join(' ')}`);
console.log('| input | old median (ms) | new median (ms) | new / old |\n|---|---:|---:|---:|');
for (const [name, cloud, opts] of inputs) {
  const a = flatten(before.boxFiltration(cloud, opts));
  const b = flatten(after.boxFiltration(cloud, opts));
  if (a.length !== b.length || a.some((line, i) => line !== b[i])) throw new Error(`${name}: outputs differ; not timed`);
  const told = [], tnew = [];
  for (let r = 0; r < rounds; r++) {
    let t0 = performance.now();
    before.boxFiltration(cloud, opts);
    told.push(performance.now() - t0);
    t0 = performance.now();
    after.boxFiltration(cloud, opts);
    tnew.push(performance.now() - t0);
  }
  const mo = median(told), mn = median(tnew);
  console.log(`| ${name} | ${mo.toFixed(1)} | ${mn.toFixed(1)} | ${(mn / mo).toFixed(2)} |`);
}
console.log(`load averages at end: ${loadavg().map((x) => x.toFixed(2)).join(' ')}`);
