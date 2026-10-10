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
 *
 * Usage: node benchmarks/benchmark_ellipsoid.mjs [--json out.json]
 */

import { GudhiPersistentCohomology, flatComplexStats } from '../dist/persistent_cohomology.js';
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
  { name: 'uniform 3D n=300 k=17 q=2 cap 0.5', points: uniform(300, 3, 0xB5), dim: 3, k: 17, q: 2, cap: 0.5 },
  { name: 'circle 2D n=200 k=17 q=2 cap 0.3', points: noisyCircle(200, 0xC3), dim: 2, k: 17, q: 2, cap: 0.3 },
];

const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

const results = [];
console.log('| case | points | pairs | fit (ms) | edges (ms) | us/pair | edges kept | dim 2 (ms) | dim-2 simplices |');
console.log('| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |');

for (const c of CASES) {
  const n = c.points.length / c.dim;
  const pairs = (n * (n - 1)) / 2;

  // maxSimplexDimension 1 stops after the edge stream, so this isolates fitting
  // plus the pair phase from flag expansion.
  const edgesMs = timed(() =>
    gudhi.computeEllipsoidRipsComplex(c.points, c.dim, c.k, c.q, 1, c.cap)
  );
  const dim2Ms = timed(() =>
    gudhi.computeEllipsoidRipsComplex(c.points, c.dim, c.k, c.q, 2, c.cap)
  );
  const geometryMs = timed(() =>
    gudhi.computeEllipsoidGeometry(c.points, c.dim, c.k, c.q)
  );
  const pairPhaseMs = edgesMs - geometryMs;
  const usPerPair = (pairPhaseMs * 1000) / pairs;

  const edgeResult = gudhi.computeEllipsoidRipsComplex(c.points, c.dim, c.k, c.q, 1, c.cap);
  const dim2Result = gudhi.computeEllipsoidRipsComplex(c.points, c.dim, c.k, c.q, 2, c.cap);
  const edgesKept = flatComplexStats(edgeResult).dimensionCounts[1] ?? 0;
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
            'measured separately via computeEllipsoidGeometry',
    },
    results,
  }, null, 2));
}

gudhi.dispose();
