// Every public function of @topolab/tda-wasm on two builds of the package in
// one Node process: A (before) and B (after), each a dist/ directory with
// index.js, load.js and tda.wasm (written for the Emscripten module against
// the wasm-bindgen module, 2026-10-16). Same inputs on both; before any
// timing, every case's outputs are compared (the same keys in the same order,
// typed arrays of the same type with every element equal by Object.is,
// numbers by Object.is), and a difference stops the run. Single thread;
// rounds alternate which build goes first; per round and case, warm-up calls
// then `reps` calls timed together. Reported per case: the median and the
// minimum over rounds of the time per call, and B/A of the medians. The
// one-minute load average is sampled before every round.
//
// Two kinds of case for every function: a small input (the binding is a
// visible part of the call) and a real workload (sizes from benchmarks/:
// benchmark_wasm.mjs, rust_*, alpha_dcech, no_gudhi).
//
//   node benchmarks/bindgen_switch/bench.mjs <A dist> <B dist> [rounds] [--only=regex] > out.json
import { performance } from 'node:perf_hooks';
import { loadavg } from 'node:os';
import { pathToFileURL } from 'node:url';
import { resolve } from 'node:path';

const args = process.argv.slice(2).filter((a) => !a.startsWith('--'));
const only = process.argv.find((a) => a.startsWith('--only='))?.slice(7);
if (args.length < 2) {
  console.error('usage: node benchmarks/bindgen_switch/bench.mjs <A dist> <B dist> [rounds] [--only=regex]');
  process.exit(2);
}
const [dirA, dirB] = args;
const ROUNDS = Number(args[2] ?? 7);
const api = {}, experimental = {}, mapperApi = {};
for (const [k, dir] of [['A', dirA], ['B', dirB]]) {
  const url = (f) => pathToFileURL(resolve(dir, f)).href;
  api[k] = await import(url('index.js'));
  experimental[k] = await import(url('experimental.js'));
  mapperApi[k] = await import(url('mapper/index.js'));
  await api[k].load();
}

// ---- inputs (a fixed LCG; no Math.random, no sin/cos in the inputs) ----
function cloud(n, d, seed, lo = -1, hi = 1) {
  const out = new Float64Array(n * d);
  let s = seed >>> 0;
  for (let i = 0; i < out.length; i++) {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    out[i] = lo + ((hi - lo) * s) / 4294967296;
  }
  return out;
}
const pc = (coords, d) => ({ coords, d });
/** n points near the unit circle (radius 1 + noise), by rational parametrisation. */
function ring(n, seed, noise = 0.05) {
  const r = cloud(n, 1, seed, -noise, noise);
  const out = new Float64Array(2 * n);
  for (let i = 0; i < n; i++) {
    const t = -1 + (2 * i) / n;
    const den = 1 + t * t;
    const sign = i % 2 === 0 ? 1 : -1;
    out[2 * i] = ((1 - t * t) / den) * (1 + r[i]);
    out[2 * i + 1] = sign * ((2 * t) / den) * (1 + r[i]);
  }
  return out;
}
function grid(shape, seed) {
  return { values: cloud(shape.reduce((a, b) => a * b, 1), 1, seed, 0, 1), shape };
}
/** A zigzag path: insert vertex i and edge (i-1, i), then remove the edge, n times. */
function zigzagOps(k, n) {
  const ops = [];
  let cell = 0;
  for (let i = 0; i < n; i++) {
    const v = cell++;
    ops.push(k.insertOp(v, [], 0, i));
    if (i > 0) {
      const e = cell++;
      ops.push(k.insertOp(e, [v - (i === 1 ? 1 : 2), v], 1, i + 0.5));
      if (i % 3 === 0) ops.push(k.removeOp(e, i + 0.75));
    }
  }
  return ops;
}
function diagram(n, seed) {
  const b = cloud(n, 1, seed, 0, 1), l = cloud(n, 1, seed + 1, 0, 0.5);
  const out = new Float64Array(2 * n);
  for (let i = 0; i < n; i++) { out[2 * i] = b[i]; out[2 * i + 1] = b[i] + l[i]; }
  return out;
}

const p2_30 = pc(cloud(30, 2, 1), 2), p2_200 = pc(cloud(200, 2, 2), 2), p2_1000 = pc(cloud(1000, 2, 3), 2), p2_2000 = pc(cloud(2000, 2, 4), 2);
const p3_20 = pc(cloud(20, 3, 5), 3), p3_300 = pc(cloud(300, 3, 6), 3), p3_2000 = pc(cloud(2000, 3, 7), 3), p3_10000 = pc(cloud(10000, 3, 8), 3);
const p4_12 = pc(cloud(12, 4, 9), 4), p4_30 = pc(cloud(30, 4, 10), 4);
const ring60 = pc(ring(60, 11), 2), ring400 = pc(ring(400, 12), 2);
const colors20 = Float64Array.from({ length: 20 }, (_, i) => i % 2);
const d10 = diagram(10, 13), e10 = diagram(10, 14), d1000 = diagram(1000, 15), e1000 = diagram(1000, 16);
const grid64 = Float64Array.from({ length: 64 }, (_, i) => i / 63);

/** Cases: [name, reps, (k) => output]. Builders' complexes for the persistence cases are made once, on A. */
const cases = [];
const add = (name, reps, f) => cases.push([name, reps, f]);
const K = (k) => api[k];

add('version()', 20000, (k) => K(k).version());
add('ripsComplex 30 points 2D, maxEdgeLength 0.5', 2000, (k) => K(k).ripsComplex(p2_30, { maxEdgeLength: 0.5, maxSimplexDim: 2 }));
add('ripsComplex 1000 points 2D, maxEdgeLength 0.1', 20, (k) => K(k).ripsComplex(p2_1000, { maxEdgeLength: 0.1, maxSimplexDim: 2 }));
add('ripsPersistence 30 points 2D, maxDim 1', 2000, (k) => K(k).ripsPersistence(p2_30, { maxDim: 1 }));
add('ripsPersistence 1000 points 2D, maxDim 1', 3, (k) => K(k).ripsPersistence(p2_1000, { maxDim: 1 }));
add('ripsPersistence 200 points 2D, representatives', 20, (k) => K(k).ripsPersistence(p2_200, { maxDim: 1, representatives: true }));
add('cechComplex 12 points 4D', 200, (k) => K(k).cechComplex(p4_12, { maxRadius: 1, maxSimplexDim: 3 }));
add('cechComplex 30 points 4D', 20, (k) => K(k).cechComplex(p4_30, { maxRadius: 0.9, maxSimplexDim: 3 }));
add('cechPersistence 30 points 2D', 1000, (k) => K(k).cechPersistence(p2_30, { maxRadius: Infinity, maxSimplexDim: 2 }));
add('cechPersistence 2000 points 2D', 10, (k) => K(k).cechPersistence(p2_2000, { maxRadius: Infinity, maxSimplexDim: 2 }));
add('cechPersistence 2000 points 3D', 3, (k) => K(k).cechPersistence(p3_2000, { maxRadius: Infinity, maxSimplexDim: 3 }));
add('delaunayCechComplex 20 points 3D', 500, (k) => K(k).delaunayCechComplex(p3_20, { maxRadius: Infinity }));
add('delaunayCechComplex 2000 points 3D', 3, (k) => K(k).delaunayCechComplex(p3_2000, { maxRadius: Infinity }));
add('alphaComplex 20 points 3D', 500, (k) => K(k).alphaComplex(p3_20));
add('alphaComplex 10000 points 3D', 3, (k) => K(k).alphaComplex(p3_10000));
add('alphaPersistence 20 points 3D', 500, (k) => K(k).alphaPersistence(p3_20));
add('alphaPersistence 2000 points 3D', 5, (k) => K(k).alphaPersistence(p3_2000));
add('alphaPersistence 10000 points 3D', 3, (k) => K(k).alphaPersistence(p3_10000));
add('coupledAlphaComplex 20 points', 50, (k) => K(k).coupledAlphaComplex(pc(cloud(20, 2, 17), 2), { colors: colors20 }));
add('witnessComplex 200 points, 20 landmarks', 100, (k) => K(k).witnessComplex(p2_200, { landmarks: 20, maxSquaredRelaxation: 0.05 }));
add('witnessComplex 2000 points, 100 landmarks', 5, (k) => K(k).witnessComplex(p2_2000, { landmarks: 100, maxSquaredRelaxation: 0.01 }));
add('kFoldCoverComplex 20 points k 2', 50, (k) => K(k).kFoldCoverComplex(p3_20, { k: 2 }));
add('kFoldCoverComplex 300 points k 2', 3, (k) => K(k).kFoldCoverComplex(p3_300, { k: 2 }));
add('kFoldCoverPersistence 300 points k 3', 3, (k) => K(k).kFoldCoverPersistence(p3_300, { k: 3 }));
add('ellipsoids 60 points 2D', 500, (k) => K(k).ellipsoids(ring60, { neighbors: 5, axes: 2 }));
add('ellipsoids 2000 points 3D', 5, (k) => K(k).ellipsoids(p3_2000, { neighbors: 8, axes: 'pca' }));
add('ellipsoidRipsComplex 60 points 2D', 100, (k) => K(k).ellipsoidRipsComplex(ring60, { neighbors: 5, axes: 2 }));
add('ellipsoidRipsPersistence 400 points 2D', 3, (k) => K(k).ellipsoidRipsPersistence(ring400, { neighbors: 6, axes: 2, maxSimplexDim: 2 }));
add('ellipsoidCechComplex 60 points 2D', 20, (k) => K(k).ellipsoidCechComplex(ring60, { neighbors: 5, axes: 2, maxSimplexDim: 2 }));
add('ellipsoidCechPersistence 200 points 2D', 3, (k) => K(k).ellipsoidCechPersistence(pc(ring(200, 18), 2), { neighbors: 6, axes: 2, maxSimplexDim: 2 }));
add('wings 60 points', 500, (k) => K(k).wings(ring60, { q: 0.5, theta: 1, normals: 4 }));
add('wingComplex 60 points', 100, (k) => K(k).wingComplex(ring60, { q: 0.5, theta: 1, normals: 4 }));
add('wingPersistence 400 points', 3, (k) => K(k).wingPersistence(ring400, { q: 0.5, theta: 1, normals: 6, maxSimplexDim: 2 }));
add('boxFiltration 30 points 2D', 50, (k) => K(k).boxFiltration(p2_30, { stepSize: 0.05, growth: 0.5 }));
add('boxFiltrationPersistence 200 points 2D', 3, (k) => K(k).boxFiltrationPersistence(p2_200, { stepSize: 0.02, growth: 0.5, maxSimplexDim: 2 }));
add('cubicalComplex 16x16', 2000, (k) => K(k).cubicalComplex(grid([16, 16], 19)));
add('cubicalComplex 256x256', 10, (k) => K(k).cubicalComplex(grid([256, 256], 20)));
add('cubicalPersistence 16x16', 2000, (k) => K(k).cubicalPersistence(grid([16, 16], 21)));
add('cubicalPersistence 256x256', 10, (k) => K(k).cubicalPersistence(grid([256, 256], 22)));
add('cubicalPersistence 32^3', 10, (k) => K(k).cubicalPersistence(grid([32, 32, 32], 23)));
add('cubicalPersistence 8^4', 10, (k) => K(k).cubicalPersistence(grid([8, 8, 8, 8], 24)));
const smallComplex = api.A.ripsComplex(p2_30, { maxEdgeLength: 0.5, maxSimplexDim: 2 });
const bigComplex = api.A.ripsComplex(p2_1000, { maxEdgeLength: 0.1, maxSimplexDim: 2 });
add('persistence of a 30-point Rips complex', 1000, (k) => K(k).persistence(smallComplex));
add('persistence of a 1000-point Rips complex', 10, (k) => K(k).persistence(bigComplex));
add('prepareComplex + persistence + dispose, 30-point Rips', 1000, (k) => {
  const h = experimental[k].prepareComplex(smallComplex);
  try { return h.persistence(); } finally { h.dispose(); }
});
add('zigzagPersistence 30 vertices', 1000, (k) => K(k).zigzagPersistence(zigzagOps(K(k), 30)));
add('zigzagPersistence 3000 vertices', 10, (k) => K(k).zigzagPersistence(zigzagOps(K(k), 3000)));
const alphaSmall = api.A.alphaComplex(p3_20), alphaBig = api.A.alphaComplex(p3_300);
add('volumeOptimalCycles alpha 20 points 3D', 100, (k) => K(k).volumeOptimalCycles(alphaSmall, { dim: 2 }));
add('volumeOptimalCycles alpha 300 points 3D', 3, (k) => K(k).volumeOptimalCycles(alphaBig, { dim: 2 }));
const dgmSmall = api.A.ripsPersistence(p2_30, { maxDim: 1 }), dgmBig = api.A.ripsPersistence(p2_1000, { maxDim: 1 });
add('bettiNumbers small diagram', 20000, (k) => K(k).bettiNumbers(dgmSmall, 0.2));
add('bettiCurve 1000-point diagram, 64 points', 1000, (k) => K(k).bettiCurve(dgmBig, grid64));
add('persistenceLandscape 10 pairs', 5000, (k) => K(k).persistenceLandscape(d10, { grid: grid64 }));
add('persistenceLandscape 1000 pairs, 3 layers', 50, (k) => K(k).persistenceLandscape(d1000, { grid: grid64, layers: 3 }));
add('persistenceImage 10 pairs, 20x20', 1000, (k) => K(k).persistenceImage(d10, { resolution: 20 }));
add('persistenceImage 1000 pairs, 100x100', 3, (k) => K(k).persistenceImage(d1000, { resolution: 100 }));
add('diagramBottleneck 10 points a side', 5000, (k) => K(k).diagramBottleneck(d10, e10));
add('diagramBottleneck 1000 points a side', 10, (k) => K(k).diagramBottleneck(d1000, e1000));
add('diagramWasserstein 10 points a side, order 2', 5000, (k) => K(k).diagramWasserstein(d10, e10, { order: 2 }));
add('diagramWasserstein 1000 points a side, order 1.5', 3, (k) => K(k).diagramWasserstein(d1000, e1000, { order: 1.5 }));
const mapperOpts = { filter: { method: 'coordinate', axis: 0 }, cover: { intervals: 10, overlap: 0.3 }, cluster: { method: 'threshold_components', epsilon: 0.1 } };
add('mapper 200 points', 200, (k) => mapperApi[k].mapper(p2_200, mapperOpts));
add('mapper 2000 points', 10, (k) => mapperApi[k].mapper(p2_2000, mapperOpts));
add('a refused call (ripsPersistence, maxDim -1)', 20000, (k) => { try { K(k).ripsPersistence(p2_30, { maxDim: -1 }); } catch (e) { return [e.constructor.name, e.message]; } });
add('a refused call in the engine (persistence, field 4)', 5000, (k) => { try { K(k).persistence(smallComplex, { coeff: 4 }); } catch (e) { return [e.constructor.name, e.message]; } });

const selected = only ? cases.filter(([n]) => new RegExp(only).test(n)) : cases;

function same(a, b) {
  if (ArrayBuffer.isView(a)) return ArrayBuffer.isView(b) && a.constructor === b.constructor && a.length === b.length && a.every((x, i) => Object.is(x, b[i]));
  if (Array.isArray(a)) return Array.isArray(b) && a.length === b.length && a.every((x, i) => same(x, b[i]));
  if (a && typeof a === 'object') return b && typeof b === 'object' && Object.keys(a).join() === Object.keys(b).join() && Object.keys(a).every((k) => same(a[k], b[k]));
  return Object.is(a, b);
}
for (const [name, , f] of selected) {
  const a = f('A'), b = f('B');
  // version() is each build's package version: equal when both are 0.3.0.
  if (!same(a, b)) throw new Error(`${name}: the outputs of A and B differ`);
}

const times = Object.fromEntries(selected.map(([n]) => [n, { A: [], B: [] }]));
const load = [];
for (let r = 0; r < ROUNDS; r++) {
  load.push(loadavg()[0]);
  for (const [name, reps, f] of selected) {
    for (const k of r % 2 === 0 ? ['A', 'B'] : ['B', 'A']) {
      for (let i = 0; i < Math.max(1, Math.ceil(reps / 10)); i++) f(k);
      const t0 = performance.now();
      for (let i = 0; i < reps; i++) f(k);
      times[name][k].push((performance.now() - t0) / reps);
    }
  }
}
load.push(loadavg()[0]);
const med = (a) => { const s = [...a].sort((x, y) => x - y); return s.length % 2 ? s[s.length >> 1] : (s[s.length / 2 - 1] + s[s.length / 2]) / 2; };
const summary = selected.map(([name, reps]) => {
  const a = times[name].A, b = times[name].B;
  return { case: name, reps, A_ms: { median: med(a), min: Math.min(...a) }, B_ms: { median: med(b), min: Math.min(...b) }, ratio_B_over_A: med(b) / med(a) };
});
console.log(JSON.stringify({ node: process.version, A: resolve(dirA), B: resolve(dirB), rounds: ROUNDS, load, outputsCompared: selected.length, summary }, null, 1));
