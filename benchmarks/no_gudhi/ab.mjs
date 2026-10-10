/**
 * Before / after timing of the functions whose engine the removal of GUDHI
 * changed and that benchmarks/python_comparison cannot time against Python
 * (no counterpart: the ellipsoid, wing and box builders; or no case there:
 * cubical grids that are neither 2D nor 3D, the full Čech complex above
 * dimension 3, the raw export getPersistentPairs).
 *
 *   node --expose-gc benchmarks/no_gudhi/ab.mjs <before dist> <after dist> <out.json> [--calibrate] [--only=regex]
 *
 * The recorded run (ab.json, RESULTS.md) compared two 0.2 builds, with and
 * without GUDHI. This script now takes two builds of the 0.3 API (two dist/
 * directories, each with index.js and tda.wasm) and makes the same calls on
 * both. Rows that changed with the 0.3 API: the complex handles
 * (build…Handle) are gone, and a handle built the same complex as the
 * builder's row and timed no persistence, so they have no row; the raw
 * export computePersistentBettiNumbers is gone (bettiNumbers reads a
 * diagram); the ellipsoidal Čech cutoff 0.3 on twice the radius is
 * maxRadius 0.15.
 *
 * Both builds are loaded into one Node process (two module instances) and
 * every timed run alternates between them (before, after, after, before, ...),
 * so load from elsewhere lands on both. Per case: 2 warmups each, then 9 runs
 * each; medians and minimums. Each call's result is reduced outside the timer
 * to what must not change (a complex as the set of its simplices with their
 * value bits, a diagram as the multiset of its pairs with their value bits)
 * and the two builds are required to agree.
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
// The package, and its loaded Emscripten module for the raw export (an
// internal hook of dist/load.js, not public API).
const load = async (dir) => {
  const t = await import(pathToFileURL(join(dir, 'index.js')).href);
  await t.load();
  const { module } = await import(pathToFileURL(join(dir, 'load.js')).href);
  return { t, raw: module() };
};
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
  return { coords: Float64Array.from(pts), d: 2 };
}
function torus(n, seed) {
  const r = rng(seed);
  const pts = [];
  for (let i = 0; i < n; i++) {
    const u = 2 * Math.PI * r(), v = 2 * Math.PI * r();
    pts.push((1 + 0.4 * Math.cos(v)) * Math.cos(u) + 0.02 * (r() - 0.5), (1 + 0.4 * Math.cos(v)) * Math.sin(u) + 0.02 * (r() - 0.5), 0.4 * Math.sin(v) + 0.02 * (r() - 0.5));
  }
  return { coords: Float64Array.from(pts), d: 3 };
}
function cube(n, dim, seed) {
  const r = rng(seed);
  return { coords: Float64Array.from({ length: n * dim }, () => r()), d: dim };
}
/** A grid in NumPy's order (`shape`, the last axis fastest). */
function grid(shape, seed) {
  const r = rng(seed);
  const n = shape.reduce((a, b) => a * b, 1);
  return { values: Float64Array.from({ length: n }, () => Math.round(r() * 1000) / 1000), shape };
}

/** A diagram as `[dimension, birth, death] * m`. */
const triplets = (D) => Float64Array.from(D.pairs.flatMap((p, k) => {
  const o = [];
  for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  return o;
}));
const complexOut = (r) => ({ simplices: r.filtrations.length, set: setDigest(r) });
const diagramOut = (D) => {
  const flat = triplets(D);
  return { pairs: flat.length / 3, multiset: multisetDigest(flat) };
};

// The raw export on an embind simplex list (built outside the timer).
function rawPairs(raw, list, p) {
  const v = new raw.VectorSimplexData();
  for (const s of list) {
    const data = new raw.SimplexData();
    const vertices = new raw.VectorInt();
    for (const x of s.vertices) vertices.push_back(x);
    data.vertices = vertices;
    vertices.delete();
    data.filtration = s.filtration;
    v.push_back(data);
    data.delete();
  }
  return {
    run: () => {
      const r = raw.getPersistentPairs(v, p);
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

const circle400 = circle(400, 11);
const circle1000 = circle(1000, 12);
const torus300 = torus(300, 13);
const torus1000 = torus(1000, 14);
const cube4d = cube(60, 4, 15);
const cube4dL = cube(120, 4, 16);
const wing = (maxSimplexDim, maxEpsilon) => ({ q: 1 / 3, theta: Math.PI / 2, normals: 6, maxSimplexDim, maxEpsilon });

const CASES = [
  // ellipsoid (Rips-type): flag builder from its edges
  { name: 'ellipsoidRipsComplex', size: 'S: circle 400, k 8, axes 2, dim 2', call: (t) => t.ellipsoidRipsComplex(circle400, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 0.3 }), reduce: complexOut },
  { name: 'ellipsoidRipsComplex', size: 'L: torus 1000, k 10, axes 2, dim 3', call: (t) => t.ellipsoidRipsComplex(torus1000, { neighbors: 10, axes: 2, maxSimplexDim: 3, maxEdgeLength: 0.25 }), reduce: complexOut },
  { name: 'ellipsoidRipsPersistence', size: 'S', call: (t) => t.ellipsoidRipsPersistence(circle400, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 0.3 }), reduce: diagramOut },
  { name: 'ellipsoidRipsPersistence', size: 'L', call: (t) => t.ellipsoidRipsPersistence(torus1000, { neighbors: 10, axes: 2, maxSimplexDim: 3, maxEdgeLength: 0.25 }), reduce: diagramOut },
  // ellipsoidal Čech: explicit path (radius scale)
  { name: 'ellipsoidCechComplex', size: 'S: circle 400, k 8, axes 2, dim 2', call: (t) => t.ellipsoidCechComplex(circle400, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxRadius: 0.15 }), reduce: complexOut },
  { name: 'ellipsoidCechComplex', size: 'L: torus 300, k 10, axes 2, dim 3', call: (t) => t.ellipsoidCechComplex(torus300, { neighbors: 10, axes: 2, maxSimplexDim: 3, maxRadius: 0.15 }), reduce: complexOut },
  { name: 'ellipsoidCechPersistence', size: 'S', call: (t) => t.ellipsoidCechPersistence(circle400, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxRadius: 0.15 }), reduce: diagramOut },
  { name: 'ellipsoidCechPersistence', size: 'L', call: (t) => t.ellipsoidCechPersistence(torus300, { neighbors: 10, axes: 2, maxSimplexDim: 3, maxRadius: 0.15 }), reduce: diagramOut },
  // wing: flag builder from its edges
  { name: 'wingComplex', size: 'S: circle 400, k 6, dim 2', call: (t) => t.wingComplex(circle400, wing(2, 0.3)), reduce: complexOut },
  { name: 'wingComplex', size: 'L: circle 1000, k 6, dim 3', call: (t) => t.wingComplex(circle1000, wing(3, 0.05)), reduce: complexOut },
  { name: 'wingPersistence', size: 'S', call: (t) => t.wingPersistence(circle400, wing(2, 0.3)), reduce: diagramOut },
  { name: 'wingPersistence', size: 'L', call: (t) => t.wingPersistence(circle1000, wing(3, 0.05)), reduce: diagramOut },
  // box: flag builder from its edges
  { name: 'boxFiltration', size: 'S: circle 400, step 0.01, growth 0.5, dim 2', call: (t) => t.boxFiltration(circle400, { stepSize: 0.01, growth: 0.5, maxSteps: 30, maxSimplexDim: 2 }), reduce: complexOut },
  { name: 'boxFiltration', size: 'L: torus 1000, step 0.02, growth 0.5, dim 3', call: (t) => t.boxFiltration(torus1000, { stepSize: 0.02, growth: 0.5, maxSteps: 8, maxSimplexDim: 3 }), reduce: complexOut },
  { name: 'boxFiltrationPersistence', size: 'S', call: (t) => t.boxFiltrationPersistence(circle400, { stepSize: 0.01, growth: 0.5, maxSteps: 30, maxSimplexDim: 2 }), reduce: diagramOut },
  { name: 'boxFiltrationPersistence', size: 'L', call: (t) => t.boxFiltrationPersistence(torus1000, { stepSize: 0.02, growth: 0.5, maxSteps: 8, maxSimplexDim: 3 }), reduce: diagramOut },
  // full Čech above dimension 3: explicit path, lowered for persistence
  { name: 'cechComplex', size: 'S: 60 points in [0,1]^4, r 0.35, dim 3', call: (t) => t.cechComplex(cube4d, { maxRadius: 0.35, maxSimplexDim: 3 }), reduce: complexOut },
  { name: 'cechComplex', size: 'L: 120 points in [0,1]^4, r 0.3, dim 3', call: (t) => t.cechComplex(cube4dL, { maxRadius: 0.3, maxSimplexDim: 3 }), reduce: complexOut },
  { name: 'cechPersistence', size: 'S (4D)', call: (t) => t.cechPersistence(cube4d, { maxRadius: 0.35, maxSimplexDim: 3 }), reduce: diagramOut },
  { name: 'cechPersistence', size: 'L (4D)', call: (t) => t.cechPersistence(cube4dL, { maxRadius: 0.3, maxSimplexDim: 3 }), reduce: diagramOut },
  // cubical grids neither 2D nor 3D: Rust cells and the reducer
  { name: 'cubicalPersistence', size: '1D: 100,000 values', call: (t) => t.cubicalPersistence(grid([100000], 21)), reduce: diagramOut },
  { name: 'cubicalPersistence', size: '4D: 12^4', call: (t) => t.cubicalPersistence(grid([12, 12, 12, 12], 22)), reduce: diagramOut },
  { name: 'cubicalPersistence', size: '4D: 20^4', call: (t) => t.cubicalPersistence(grid([20, 20, 20, 20], 23)), reduce: diagramOut },
  { name: 'cubicalPersistence', size: '5D: 7^5', call: (t) => t.cubicalPersistence(grid([7, 7, 7, 7, 7], 24)), reduce: diagramOut },
  { name: 'cubicalPersistence', size: '4D: 12^4, Z/3', call: (t) => t.cubicalPersistence(grid([12, 12, 12, 12], 22), { coeff: 3 }), reduce: diagramOut },
];

const median = (v) => {
  const s = [...v].sort((a, b) => a - b);
  const m = s.length >> 1;
  return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
};

const sides = [
  { name: 'before', ...before },
  { name: 'after', ...after },
];

const rows = [];
const WARM = 2;
const RUNS = calibrate ? 1 : 9;
function measure(name, size, prep) {
  // prep(side) -> { run, reduce, free? }
  if (only && !only.test(`${name} ${size}`)) return;
  const bound = sides.map((s) => ({ ...s, ...prep(s), times: [] }));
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
  measure(c.name, c.size, (s) => ({ run: () => c.call(s.t), reduce: c.reduce }));
}
// The raw export: the Rips complex of 200 torus points as a simplex list.
const ripsList = after.t.materialize(after.t.ripsComplex(torus(200, 17), { maxEdgeLength: 0.5, maxSimplexDim: 2 }));
measure('getPersistentPairs (raw)', 'Rips of 200 torus points, r 0.5, dim 2', (s) => rawPairs(s.raw, ripsList, 2));
before.t.unload();
after.t.unload();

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
      before: { dir: shown(beforeDir, '<before dist>'), wasm_bytes: readFileSync(join(beforeDir, 'tda.wasm')).length, build: info(beforeDir) },
      after: { dir: shown(afterDir, '<after dist>'), wasm_bytes: readFileSync(join(afterDir, 'tda.wasm')).length, build: info(afterDir) },
    },
    rows,
  }, null, 1) + '\n');
}
const different = rows.filter((r) => !r.same).length;
const slower = rows.filter((r) => r.speedup_median < 0.9).length;
console.log(`${rows.length} cases; outputs equal in ${rows.length - different}; slower by more than 10% (median): ${slower}`);
if (different) process.exitCode = 1;
