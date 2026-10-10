/**
 * Before / after timing of the functions whose engine the removal of GUDHI
 * changed and that benchmarks/python_comparison cannot time against Python
 * (no counterpart: the ellipsoid, wing and box builders; or no case there:
 * cubical grids that are neither 2D nor 3D, the full Čech complex above
 * dimension 3, the raw exports getPersistentPairs and
 * computePersistentBettiNumbers).
 *
 *   node --expose-gc benchmarks/no_gudhi/ab.mjs <before dist> <after dist> <out.json> [--calibrate]
 *
 * Both builds are loaded into one Node process (two module instances) and
 * every timed run alternates between them (before, after, after, before, ...),
 * so load from elsewhere lands on both. Per case: 2 warmups each, then 9 runs
 * each; medians and minimums. Each call's result is reduced outside the timer
 * to what must not change (a complex as the set of its simplices with their
 * value bits, a diagram as the multiset of its pairs with their value bits, a
 * handle's simplex count) and the two builds are required to agree.
 */
import { pathToFileURL, fileURLToPath } from 'node:url';
import { dirname, isAbsolute, join, relative, resolve } from 'node:path';
import { writeFileSync, readFileSync } from 'node:fs';
import { performance } from 'node:perf_hooks';
import { createHash } from 'node:crypto';
import os from 'node:os';

const args = process.argv.slice(2).filter((a) => !a.startsWith('--'));
const calibrate = process.argv.includes('--calibrate');
const onlyArg = process.argv.find((a) => a.startsWith('--only='));
const only = onlyArg ? new RegExp(onlyArg.slice(7)) : null;
const [beforeDir, afterDir, out] = args.map((a) => resolve(a));
const root = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const load = async (dir) => (await import(pathToFileURL(join(dir, 'persistent_cohomology.js')).href));
const before = await load(beforeDir);
const after = await load(afterDir);
const { setDigest } = await import(pathToFileURL(join(root, 'test', 'fixtures', 'flat_api', 'digest.mjs')).href);
const { multisetDigest } = await import(pathToFileURL(join(root, 'test', 'fixtures', 'engine_routing', 'digest.mjs')).href);

// Deterministic inputs (xorshift).
function rng(seed) {
  let s = BigInt(seed) || 1n;
  return () => {
    s ^= (s << 13n) & 0xffffffffffffffffn;
    s ^= s >> 7n;
    s ^= (s << 17n) & 0xffffffffffffffffn;
    return Number(s & 0xfffffffffffffn) / 2 ** 52;
  };
}
function circle(n, seed, noise = 0.05) {
  const r = rng(seed);
  const pts = [];
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    pts.push(Math.cos(t) + noise * (r() - 0.5), Math.sin(t) + noise * (r() - 0.5));
  }
  return pts;
}
function torus(n, seed) {
  const r = rng(seed);
  const pts = [];
  for (let i = 0; i < n; i++) {
    const u = 2 * Math.PI * r(), v = 2 * Math.PI * r();
    pts.push((1 + 0.4 * Math.cos(v)) * Math.cos(u) + 0.02 * (r() - 0.5), (1 + 0.4 * Math.cos(v)) * Math.sin(u) + 0.02 * (r() - 0.5), 0.4 * Math.sin(v) + 0.02 * (r() - 0.5));
  }
  return pts;
}
function cube(n, dim, seed) {
  const r = rng(seed);
  return Array.from({ length: n * dim }, () => r());
}
function grid(shape, seed) {
  const r = rng(seed);
  const n = shape.reduce((a, b) => a * b, 1);
  return Float64Array.from({ length: n }, () => Math.round(r() * 1000) / 1000);
}

const complexOut = (r) => ({ simplices: r.filtrations.length, set: setDigest(r) });
const pipelineOut = (r) => ({ pairs: r.pairs.length / 3, multiset: multisetDigest(r.pairs) });
const pairsOut = (r) => ({ pairs: r.length / 3, multiset: multisetDigest(r) });
const handleOut = (h) => {
  const n = h.numSimplices;
  h.dispose();
  return { simplices: n };
};

// Raw exports on an embind simplex list (built outside the timer).
function rawPairs(g, list, p) {
  const v = g.buildVectorSimplexData(list);
  return {
    run: () => {
      const r = g.module.getPersistentPairs(v, p);
      const out = [];
      for (let i = 0; i < r.size(); i++) {
        const q = r.get(i);
        out.push([q.dimension, q.birth_time, q.death_time]);
        q.birth_simplex.delete();
        q.death_simplex.delete();
        q.delete();
      }
      r.delete();
      return out;
    },
    reduce: (out) => ({ pairs: out.length, multiset: createHash('sha256').update(JSON.stringify(out.map((t) => t.map(String)).sort())).digest('hex').slice(0, 16) }),
    free: () => v.delete(),
  };
}
function rawBetti(g, list, p) {
  const v = g.buildVectorSimplexData(list);
  return {
    run: () => {
      const r = g.module.computePersistentBettiNumbers(v, 0.5, 0.75, p);
      const out = Array.from({ length: r.size() }, (_, i) => r.get(i));
      r.delete();
      return out;
    },
    reduce: (out) => ({ betti: out.join(',') }),
    free: () => v.delete(),
  };
}

const circle400 = circle(400, 11);
const circle1000 = circle(1000, 12);
const torus300 = torus(300, 13);
const torus1000 = torus(1000, 14);
const cube4d = cube(60, 4, 15);
const cube4dL = cube(120, 4, 16);

const CASES = [
  // ellipsoid (Rips-type): flag builder from its edges
  { name: 'computeEllipsoidRipsComplex', size: 'S: circle 400, k 8, axes 2, dim 2', call: (g) => g.computeEllipsoidRipsComplex(circle400, 2, 8, 2, 2, 0.3), reduce: complexOut },
  { name: 'computeEllipsoidRipsComplex', size: 'L: torus 1000, k 10, axes 2, dim 3', call: (g) => g.computeEllipsoidRipsComplex(torus1000, 3, 10, 2, 3, 0.25), reduce: complexOut },
  { name: 'computeEllipsoidRipsPipeline', size: 'S', call: (g) => g.computeEllipsoidRipsPipeline(circle400, 2, 8, 2, 2, 0.3, 2), reduce: pipelineOut },
  { name: 'computeEllipsoidRipsPipeline', size: 'L', call: (g) => g.computeEllipsoidRipsPipeline(torus1000, 3, 10, 2, 3, 0.25, 2), reduce: pipelineOut },
  { name: 'buildEllipsoidRipsComplexHandle', size: 'S', call: (g) => g.buildEllipsoidRipsComplexHandle(circle400, 2, 8, 2, 2, 0.3), reduce: handleOut },
  { name: 'buildEllipsoidRipsComplexHandle', size: 'L', call: (g) => g.buildEllipsoidRipsComplexHandle(torus1000, 3, 10, 2, 3, 0.25), reduce: handleOut },
  // ellipsoidal Čech: explicit path
  { name: 'computeEllipsoidCechComplex', size: 'S: circle 400, k 8, axes 2, dim 2', call: (g) => g.computeEllipsoidCechComplex(circle400, 2, 8, 2, 2, 0.3), reduce: complexOut },
  { name: 'computeEllipsoidCechComplex', size: 'L: torus 300, k 10, axes 2, dim 3', call: (g) => g.computeEllipsoidCechComplex(torus300, 3, 10, 2, 3, 0.3), reduce: complexOut },
  { name: 'computeEllipsoidCechPipeline', size: 'S', call: (g) => g.computeEllipsoidCechPipeline(circle400, 2, 8, 2, 2, 0.3, 2), reduce: pipelineOut },
  { name: 'computeEllipsoidCechPipeline', size: 'L', call: (g) => g.computeEllipsoidCechPipeline(torus300, 3, 10, 2, 3, 0.3, 2), reduce: pipelineOut },
  { name: 'buildEllipsoidCechComplexHandle', size: 'S', call: (g) => g.buildEllipsoidCechComplexHandle(circle400, 2, 8, 2, 2, 0.3), reduce: handleOut },
  { name: 'buildEllipsoidCechComplexHandle', size: 'L', call: (g) => g.buildEllipsoidCechComplexHandle(torus300, 3, 10, 2, 3, 0.3), reduce: handleOut },
  // wing: flag builder from its edges
  { name: 'computeWingComplex', size: 'S: circle 400, k 6, dim 2', call: (g) => g.computeWingComplex(circle400, 1 / 3, Math.PI / 2, 6, 2, 0.3), reduce: complexOut },
  { name: 'computeWingComplex', size: 'L: circle 1000, k 6, dim 3', call: (g) => g.computeWingComplex(circle1000, 1 / 3, Math.PI / 2, 6, 3, 0.05), reduce: complexOut },
  { name: 'computeWingPipeline', size: 'S', call: (g) => g.computeWingPipeline(circle400, 1 / 3, Math.PI / 2, 6, 2, 0.3, 2), reduce: pipelineOut },
  { name: 'computeWingPipeline', size: 'L', call: (g) => g.computeWingPipeline(circle1000, 1 / 3, Math.PI / 2, 6, 3, 0.05, 2), reduce: pipelineOut },
  { name: 'buildWingComplexHandle', size: 'S', call: (g) => g.buildWingComplexHandle(circle400, 1 / 3, Math.PI / 2, 6, 2, 0.3), reduce: handleOut },
  { name: 'buildWingComplexHandle', size: 'L', call: (g) => g.buildWingComplexHandle(circle1000, 1 / 3, Math.PI / 2, 6, 3, 0.05), reduce: handleOut },
  // box: flag builder from its edges
  { name: 'computeBoxFiltration', size: 'S: circle 400, step 0.01, alpha 0.5, dim 2', call: (g) => g.computeBoxFiltration(circle400, 2, 0.01, 0.5, 30, 2, false), reduce: complexOut },
  { name: 'computeBoxFiltration', size: 'L: torus 1000, step 0.02, alpha 0.5, dim 3', call: (g) => g.computeBoxFiltration(torus1000, 3, 0.02, 0.5, 8, 3, false), reduce: complexOut },
  { name: 'computeBoxFiltrationPipeline', size: 'S', call: (g) => g.computeBoxFiltrationPipeline(circle400, 2, 0.01, 0.5, 30, 2, false, 2), reduce: pipelineOut },
  { name: 'computeBoxFiltrationPipeline', size: 'L', call: (g) => g.computeBoxFiltrationPipeline(torus1000, 3, 0.02, 0.5, 8, 3, false, 2), reduce: pipelineOut },
  { name: 'buildBoxFiltrationHandle', size: 'S', call: (g) => g.buildBoxFiltrationHandle(circle400, 2, 0.01, 0.5, 30, 2, false), reduce: handleOut },
  { name: 'buildBoxFiltrationHandle', size: 'L', call: (g) => g.buildBoxFiltrationHandle(torus1000, 3, 0.02, 0.5, 8, 3, false), reduce: handleOut },
  // full Čech above dimension 3: explicit path, lowered for persistence
  { name: 'computeCechComplex', size: 'S: 60 points in [0,1]^4, r 0.35, dim 3', call: (g) => g.computeCechComplex(cube4d, 4, 0.35, 3), reduce: complexOut },
  { name: 'computeCechComplex', size: 'L: 120 points in [0,1]^4, r 0.3, dim 3', call: (g) => g.computeCechComplex(cube4dL, 4, 0.3, 3), reduce: complexOut },
  { name: 'computeCechPipeline', size: 'S (4D)', call: (g) => g.computeCechPipeline(cube4d, 4, 0.35, 3, 2), reduce: pipelineOut },
  { name: 'computeCechPipeline', size: 'L (4D)', call: (g) => g.computeCechPipeline(cube4dL, 4, 0.3, 3, 2), reduce: pipelineOut },
  { name: 'buildCechComplexHandle', size: 'S (4D)', call: (g) => g.buildCechComplexHandle(cube4d, 4, 0.35, 3), reduce: handleOut },
  { name: 'buildCechComplexHandle', size: 'L (4D)', call: (g) => g.buildCechComplexHandle(cube4dL, 4, 0.3, 3), reduce: handleOut },
  // cubical grids neither 2D nor 3D: Rust cells and the reducer
  { name: 'computeCubicalPersistence', size: '1D: 100,000 values', call: (g) => g.computeCubicalPersistence([100000], grid([100000], 21), 2), reduce: pairsOut },
  { name: 'computeCubicalPersistence', size: '4D: 12^4', call: (g) => g.computeCubicalPersistence([12, 12, 12, 12], grid([12, 12, 12, 12], 22), 2), reduce: pairsOut },
  { name: 'computeCubicalPersistence', size: '4D: 20^4', call: (g) => g.computeCubicalPersistence([20, 20, 20, 20], grid([20, 20, 20, 20], 23), 2), reduce: pairsOut },
  { name: 'computeCubicalPersistence', size: '5D: 7^5', call: (g) => g.computeCubicalPersistence([7, 7, 7, 7, 7], grid([7, 7, 7, 7, 7], 24), 2), reduce: pairsOut },
  { name: 'computeCubicalPersistence', size: '4D: 12^4, Z/3', call: (g) => g.computeCubicalPersistence([12, 12, 12, 12], grid([12, 12, 12, 12], 22), 3), reduce: pairsOut },
];

// Raw exports: the Rips complex of 200 torus points as a Simplex[] list.
const rawCases = [
  { name: 'getPersistentPairs (raw)', size: 'Rips of 200 torus points, r 0.5, dim 2', kind: rawPairs },
  { name: 'computePersistentBettiNumbers (raw)', size: 'Rips of 200 torus points, r 0.5, dim 2', kind: rawBetti },
];

const median = (v) => {
  const s = [...v].sort((a, b) => a - b);
  const m = s.length >> 1;
  return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
};

const gA = new before.GudhiPersistentCohomology();
await gA.initialize();
const gB = new after.GudhiPersistentCohomology();
await gB.initialize();
const sides = [
  { name: 'before', g: gA },
  { name: 'after', g: gB },
];

const rows = [];
const WARM = 2;
const RUNS = calibrate ? 1 : 9;
function measure(name, size, prep) {
  // prep(g) -> { run, reduce, free? }
  if (only && !only.test(`${name} ${size}`)) return;
  const bound = sides.map((s) => ({ ...s, ...prep(s.g), times: [] }));
  let results = [];
  for (const b of bound) for (let i = 0; i < (calibrate ? 0 : WARM); i++) b.reduce(b.run());
  for (let i = 0; i < RUNS; i++) {
    const order = i % 2 === 0 ? bound : [...bound].reverse();
    for (const b of order) {
      if (global.gc) global.gc();
      const t0 = performance.now();
      const r = b.run();
      b.times.push(performance.now() - t0);
      b.last = r;
    }
  }
  for (const b of bound) b.out = b.reduce(b.last);
  for (const b of bound) b.free?.();
  const same = JSON.stringify(bound[0].out) === JSON.stringify(bound[1].out);
  const row = {
    function: name,
    size,
    before: { median_ms: median(bound[0].times), min_ms: Math.min(...bound[0].times) },
    after: { median_ms: median(bound[1].times), min_ms: Math.min(...bound[1].times) },
    output: bound[1].out,
    same,
  };
  row.speedup_median = row.before.median_ms / row.after.median_ms;
  row.speedup_min = row.before.min_ms / row.after.min_ms;
  rows.push(row);
  console.log(`${name.padEnd(36)} ${size.padEnd(46)} before ${row.before.median_ms.toFixed(2).padStart(9)} after ${row.after.median_ms.toFixed(2).padStart(9)} ms  x${row.speedup_median.toFixed(2)} (min x${row.speedup_min.toFixed(2)})  ${same ? 'same' : 'DIFFERENT'} ${JSON.stringify(row.output)}`);
}

for (const c of CASES) {
  measure(c.name, c.size, (g) => ({ run: () => c.call(g), reduce: c.reduce }));
}
const ripsList = after.materialize(gB.computeRipsComplex(torus(200, 17), 3, 0.5, 2));
for (const c of rawCases) {
  measure(c.name, c.size, (g) => c.kind(g, ripsList, 2));
}
gA.dispose();
gB.dispose();

// A build directory as recorded: relative to this checkout, else a placeholder
// (results name no local directory).
const shown = (dir, placeholder) => {
  const rel = relative(root, dir);
  return rel && !rel.startsWith('..') && !isAbsolute(rel) ? rel : placeholder;
};
const info = (dir) => {
  try {
    return JSON.parse(readFileSync(join(dir, 'build_info.json'), 'utf8'));
  } catch {
    return null;
  }
};
if (!calibrate) {
  writeFileSync(out, JSON.stringify({
    metadata: {
      date: new Date().toISOString(),
      node: process.version,
      cpu: os.cpus()[0]?.model ?? 'unknown',
      platform: `${os.platform()} ${os.release()}`,
      load_average: os.loadavg(),
      runs: RUNS,
      warmup: WARM,
      before: { dir: shown(beforeDir, '<before dist>'), wasm_bytes: readFileSync(join(beforeDir, 'persistent_cohomology.wasm')).length, build: info(beforeDir) },
      after: { dir: shown(afterDir, '<after dist>'), wasm_bytes: readFileSync(join(afterDir, 'persistent_cohomology.wasm')).length, build: info(afterDir) },
    },
    rows,
  }, null, 1) + '\n');
}
const different = rows.filter((r) => !r.same).length;
const slower = rows.filter((r) => r.speedup_median < 0.9).length;
console.log(`${rows.length} cases; outputs equal in ${rows.length - different}; slower by more than 10% (median): ${slower}`);
if (different) process.exitCode = 1;
