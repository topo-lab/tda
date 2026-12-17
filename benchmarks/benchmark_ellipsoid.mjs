/**
 * Rips-type ellipsoid complex benchmark (WASM path).
 *
 * Reports per-pair cost of the birth-radius solver, which is the phase both the
 * paper (§3) and its reference implementation call the bottleneck. Comparable
 * baselines, measured on the same machine and recorded in
 * benchmarks/RESULTS_ELLIPSOID.md:
 *
 *   a-zeg/ellipsoids (the paper's reference, Python + scipy)   ~677 us/pair
 *   t-uda/ellphi 0.1.2 (MIT, C++ backend called from Python)   ~17 us/pair
 *
 * Methodology matches benchmark_wasm.mjs: 2 warmup iterations, median of 5.
 * Point clouds are built as { coords: Float64Array, d } outside the timer.
 *
 * Usage: node benchmarks/benchmark_ellipsoid.mjs [--json out.json] [--quick]
 * --quick runs the first case only (a check that the script runs).
 */

import * as tda from '@topolab/tda';
import { writeFileSync } from 'node:fs';

const WARMUP = 2;
const RUNS = 5;

function makeRng(seed) {
  let s = BigInt(seed);
  return () => {
    s ^= s << 13n; s &= 0xffffffffffffffffn;
    s ^= s >> 7n;
    s ^= s << 17n; s &= 0xffffffffffffffffn;
    return Number(BigInt.asIntN(64, s)) / 9223372036854775807;
  };
}

function noisyCircle(n, seed, noise = 0.05) {
  const rng = makeRng(seed);
  const pts = [];
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    pts.push(Math.cos(t) + noise * rng(), Math.sin(t) + noise * rng());
  }
  return pts;
}

function uniform(n, dim, seed) {
  const rng = makeRng(seed);
  const pts = [];
  for (let i = 0; i < n * dim; i++) pts.push(rng() * 2);
  return pts;
}

/** The number of simplices of dimension `k` of a complex. */
function countOfDim(complex, k) {
  let count = 0;
  for (let i = 0; i + 1 < complex.offsets.length; i++) {
    if (complex.offsets[i + 1] - complex.offsets[i] === k + 1) count++;
  }
  return count;
}

function median(values) {
  const sorted = [...values].sort((a, b) => a - b);
  const mid = sorted.length >> 1;
  return sorted.length % 2 ? sorted[mid] : 0.5 * (sorted[mid - 1] + sorted[mid]);
}

function timed(fn) {
  for (let i = 0; i < WARMUP; i++) fn();
  const samples = [];
  for (let i = 0; i < RUNS; i++) {
    const t0 = performance.now();
    fn();
    samples.push(performance.now() - t0);
  }
  return median(samples);
}

const CASES = [
  { name: 'circle 2D n=50 k=10 q=2', points: noisyCircle(50, 0xC1), dim: 2, k: 10, q: 2 },
  { name: 'circle 2D n=100 k=10 q=2', points: noisyCircle(100, 0xC2), dim: 2, k: 10, q: 2 },
  { name: 'circle 2D n=200 k=17 q=2', points: noisyCircle(200, 0xC3), dim: 2, k: 17, q: 2 },
  { name: 'uniform 2D n=200 k=17 q=2', points: uniform(200, 2, 0xB2), dim: 2, k: 17, q: 2 },
  { name: 'uniform 3D n=200 k=17 q=2', points: uniform(200, 3, 0xB3), dim: 3, k: 17, q: 2 },
  { name: 'uniform 3D n=200 k=17 pca', points: uniform(200, 3, 0xB4), dim: 3, k: 17, q: 'pca' },
  { name: 'uniform 3D n=300 k=17 q=2', points: uniform(300, 3, 0xB5), dim: 3, k: 17, q: 2 },
  { name: 'uniform 3D n=300 k=17 q=8', points: uniform(300, 3, 0xB6), dim: 3, k: 17, q: 8 },
  // With no cutoff the proximity graph is complete, so flag expansion dominates
  // the dim-2 column above (it is enumerating every triple). These two show the
  // realistic shape, where maxFiltration keeps the graph sparse and the pair
  // phase gets to skip work through the pruning bound.
  // (`q` is the `axes` option, `k` the `neighbors` option, `cap` `maxFiltration`.)
  { name: 'uniform 3D n=300 k=17 q=2 cap 0.5', points: uniform(300, 3, 0xB5), dim: 3, k: 17, q: 2, cap: 0.5 },
  { name: 'circle 2D n=200 k=17 q=2 cap 0.3', points: noisyCircle(200, 0xC3), dim: 2, k: 17, q: 2, cap: 0.3 },
];

await tda.load();
const cases = process.argv.includes('--quick') ? CASES.slice(0, 1) : CASES;

const results = [];
console.log('| case | points | pairs | fit (ms) | edges (ms) | us/pair | edges kept | dim 2 (ms) | dim-2 simplices |');
console.log('| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |');

for (const c of cases) {
  const n = c.points.length / c.dim;
  const pairs = (n * (n - 1)) / 2;
  const cloud = { coords: Float64Array.from(c.points), d: c.dim };
  const shape = { neighbors: c.k, axes: c.q };
  const cutoff = c.cap === undefined ? {} : { maxFiltration: c.cap };

  // maxSimplexDim 1 stops after the edge stream, so this isolates fitting
  // plus the pair phase from flag expansion.
  const edgesMs = timed(() =>
    tda.ripsTypeEllipsoidComplex(cloud, { ...shape, ...cutoff, maxSimplexDim: 1 })
  );
  const dim2Ms = timed(() =>
    tda.ripsTypeEllipsoidComplex(cloud, { ...shape, ...cutoff, maxSimplexDim: 2 })
  );
  const geometryMs = timed(() => tda.ellipsoids(cloud, shape));
  const pairPhaseMs = edgesMs - geometryMs;
  const usPerPair = (pairPhaseMs * 1000) / pairs;

  const edgeResult = tda.ripsTypeEllipsoidComplex(cloud, { ...shape, ...cutoff, maxSimplexDim: 1 });
  const dim2Result = tda.ripsTypeEllipsoidComplex(cloud, { ...shape, ...cutoff, maxSimplexDim: 2 });
  const edgesKept = countOfDim(edgeResult, 1);
  const dim2Count = dim2Result.filtrations.length;

  results.push({
    name: c.name,
    points: n,
    dim: c.dim,
    neighborhood: c.k,
    axes: c.q,
    max_filtration: c.cap ?? null,
    pairs,
    fit_ms: geometryMs,
    edges_ms: edgesMs,
    pair_phase_ms: pairPhaseMs,
    us_per_pair: usPerPair,
    edges_kept: edgesKept,
    dim2_ms: dim2Ms,
    dim2_simplices: dim2Count,
  });

  console.log(
    `| ${c.name} | ${n} | ${pairs} | ${geometryMs.toFixed(2)} | ` +
    `${edgesMs.toFixed(2)} | ${usPerPair.toFixed(3)} | ${edgesKept} | ` +
    `${dim2Ms.toFixed(2)} | ${dim2Count} |`
  );
}

const jsonFlag = process.argv.indexOf('--json');
if (jsonFlag !== -1 && process.argv[jsonFlag + 1]) {
  writeFileSync(process.argv[jsonFlag + 1], JSON.stringify({
    metadata: {
      date: new Date().toISOString(),
      node: process.version,
      warmup: WARMUP,
      runs: RUNS,
      note: 'us_per_pair is (edges_ms - fit_ms) / pairs; the fitting phase is ' +
            'measured separately via ellipsoids(); max_filtration is the maxFiltration cutoff',
    },
    results,
  }, null, 2));
}

tda.unload();
