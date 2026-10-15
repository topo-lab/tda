// Per-call cost of the Emscripten module (dist/) and the wasm-bindgen shadow
// (dist-bindgen/) on small inputs, where the binding is a visible part of the
// call: raw bindings (no TypeScript checks) and a few public functions. One
// Node process, single thread; rounds alternate which module goes first; the
// outputs of the two are compared before any timing (Object.is per element).
// Per round and case: one warm-up batch, then `reps` calls timed together.
// Reported: the median (and minimum) over rounds of the time per call.
//
//   node benchmarks/bindgen_shadow/overhead.mjs [rounds] > overhead.json
import { performance } from 'node:perf_hooks';
import { loadavg } from 'node:os';
import { pathToFileURL } from 'node:url';
import { resolve } from 'node:path';

const ROUNDS = Number(process.argv[2] ?? 11);
const root = resolve(import.meta.dirname, '../..');
const api = {}, raw = {}, bridge = {};
for (const [k, dir] of [['E', 'dist'], ['B', 'dist-bindgen']]) {
  api[k] = await import(pathToFileURL(resolve(root, dir, 'index.js')).href);
  await api[k].load();
  bridge[k] = await import(pathToFileURL(resolve(root, dir, 'load.js')).href);
  raw[k] = bridge[k].module();
}

const tri = Float64Array.of(0, 0, 1, 0, 0, 1);
const ten = { coords: Float64Array.of(0, 0, 1, 0, 0, 1, 1, 1, 2, 0, 2, 1, 0, 2, 1, 2, 2, 2, 3, 3), d: 2 };
const pairs = Float64Array.of(0, 0, 1, 0, 0.5, 2, 1, 1, Infinity);
const one = Float64Array.of(0, 1);
const other = Float64Array.of(0.25, 1.5);
const cases = [
  ['raw version()', 20000, (k) => raw[k].version()],
  ['raw ripsPersistenceFlat, 3 points', 20000, (k) => raw[k].ripsPersistenceFlat(tri, 2, 1, Infinity, 2)],
  ['raw diagramBottleneckFlat, 1 point a side', 20000, (k) => raw[k].diagramBottleneckFlat(one, other)],
  ['raw longPairsFlat, 3 pairs', 20000, (k) => raw[k].longPairsFlat(pairs, 0.1)],
  // Through load.js's call(), which restores the Emscripten stack and decodes the C++ exception.
  ['call(ripsPersistenceFlat), refused (dimension -1)', 5000, (k) => { try { bridge[k].call((m) => m.ripsPersistenceFlat(tri, -1, 1, Infinity, 2)); } catch (e) { return e; } }],
  ['ripsPersistence, 10 points, maxDim 1', 5000, (k) => api[k].ripsPersistence(ten, { maxDim: 1 })],
  ['diagramBottleneck, 1 point a side', 20000, (k) => api[k].diagramBottleneck(one, other)],
];

function same(a, b) {
  if (ArrayBuffer.isView(a)) return ArrayBuffer.isView(b) && a.constructor === b.constructor && a.length === b.length && a.every((x, i) => Object.is(x, b[i]));
  if (a && typeof a === 'object') return b && typeof b === 'object' && Object.keys(a).join() === Object.keys(b).join() && Object.keys(a).every((k) => same(a[k], b[k]));
  return Object.is(a, b);
}
for (const [name, , f] of cases) {
  const e = f('E'), b = f('B');
  const equal = e instanceof Error ? b instanceof Error && e.constructor === b.constructor && e.message === b.message : same(e, b);
  if (!equal) throw new Error(`${name}: outputs differ`);
}

const times = Object.fromEntries(cases.map(([n]) => [n, { E: [], B: [] }]));
const load = [];
for (let r = 0; r < ROUNDS; r++) {
  load.push(loadavg()[0]);
  for (const [name, reps, f] of cases) {
    for (const k of r % 2 === 0 ? ['E', 'B'] : ['B', 'E']) {
      for (let i = 0; i < reps / 10; i++) f(k);
      const t0 = performance.now();
      for (let i = 0; i < reps; i++) f(k);
      times[name][k].push(((performance.now() - t0) / reps) * 1000);
    }
  }
}
load.push(loadavg()[0]);
const med = (a) => [...a].sort((x, y) => x - y)[a.length >> 1];
const summary = cases.map(([name, reps]) => {
  const e = times[name].E, b = times[name].B;
  return { case: name, reps, emscripten_us: { median: med(e), min: Math.min(...e) }, bindgen_us: { median: med(b), min: Math.min(...b) }, ratio_b_over_e: med(b) / med(e) };
});
console.log(JSON.stringify({ node: process.version, rounds: ROUNDS, load, summary }, null, 1));
