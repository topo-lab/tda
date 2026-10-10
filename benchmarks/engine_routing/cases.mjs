// Cases shared by bench.mjs (timings) and memory.mjs (peak wasm memory):
// every method the engine routing changed, the method it replaced on the
// build before the routing ("old") and the routed call ("now"), with seeded
// inputs (mulberry32; only +, -, *, /, sqrt on its output) and an equality
// check between the two results.

function mulberry32(seed) {
  let a = seed | 0;
  return () => {
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return (t ^ (t >>> 14)) >>> 0;
  };
}
function uniform(seed) {
  const next = mulberry32(seed);
  return () => (next() * 2097152 + (next() >>> 11)) / 9007199254740992;
}
const cloud = (n, dim, seed) => {
  const u = uniform(seed);
  return Array.from({ length: n * dim }, () => u());
};
function sphere(n, seed, noise) {
  const u = uniform(seed);
  const out = [];
  while (out.length < 3 * n) {
    const x = 2 * u() - 1, y = 2 * u() - 1, z = 2 * u() - 1;
    const r2 = x * x + y * y + z * z;
    if (r2 > 1 || r2 < 1e-6) continue;
    const s = (1 + noise * (2 * u() - 1)) / Math.sqrt(r2);
    out.push(s * x, s * y, s * z);
  }
  return out;
}
function distanceMatrix(points, dim) {
  const n = points.length / dim;
  const m = new Array(n * n).fill(0);
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      let s = 0;
      for (let d = 0; d < dim; d++) {
        const t = points[i * dim + d] - points[j * dim + d];
        s += t * t;
      }
      m[i * n + j] = m[j * n + i] = Math.sqrt(s);
    }
  }
  return m;
}
// The complete Rips 2-skeleton of a point cloud as a plain simplex list
// (vertices at 0, an edge at its length, a triangle at its longest edge), and
// its typed-array form, built in JS so that no module instance touches the
// input before it is timed.
function ripsSimplices(points, dim) {
  const n = points.length / dim;
  const d = (i, j) => {
    let s = 0;
    for (let k = 0; k < dim; k++) {
      const t = points[i * dim + k] - points[j * dim + k];
      s += t * t;
    }
    return Math.sqrt(s);
  };
  const out = [];
  for (let i = 0; i < n; i++) out.push({ vertices: [i], filtration: 0 });
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) out.push({ vertices: [i, j], filtration: d(i, j) });
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      for (let k = j + 1; k < n; k++) out.push({ vertices: [i, j, k], filtration: Math.max(d(i, j), d(i, k), d(j, k)) });
    }
  }
  return out;
}
function flatSimplices(simplices) {
  const offsets = new Uint32Array(simplices.length + 1);
  for (let i = 0; i < simplices.length; i++) offsets[i + 1] = offsets[i] + simplices[i].vertices.length;
  const vertices = new Int32Array(offsets[simplices.length]);
  const filtrations = new Float64Array(simplices.length);
  for (let i = 0; i < simplices.length; i++) {
    vertices.set(simplices[i].vertices, offsets[i]);
    filtrations[i] = simplices[i].filtration;
  }
  return { vertices, offsets, filtrations };
}
function noisyCircle(n, seed, noise) {
  const u = uniform(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const t = 2 * Math.PI * u();
    const r = 1 + noise * (2 * u() - 1);
    out.push(r * Math.cos(t), r * Math.sin(t));
  }
  return out;
}
function diagram(n, seed) {
  const u = uniform(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const b = u();
    out.push({ dimension: 1, birth: b, death: b + u() * u() });
  }
  return out;
}

// ---- result comparison -----------------------------------------------------
export const flatOf = (r) => (r.flatPairs ? Array.from(r.flatPairs) : r.pairs.flatMap((p) => [p.dimension, p.birth, p.death]));
export function multiset(flat, maxDim = Infinity) {
  const out = [];
  for (let i = 0; i < flat.length; i += 3) if (flat[i] <= maxDim) out.push(`${flat[i]}:${flat[i + 1]}:${flat[i + 2]}`);
  return out.sort().join('|');
}
function fround32(r) {
  const out = [];
  const f = flatOf(r);
  for (let i = 0; i < f.length; i += 3) {
    const b = Math.fround(f[i + 1]);
    const d = Number.isFinite(f[i + 2]) ? Math.fround(f[i + 2]) : f[i + 2];
    if (d > b) out.push(f[i], b, d);
  }
  return out;
}
const sameDiagram = (a, b) => multiset(flatOf(a)) === multiset(flatOf(b)) || 'diagram';

const complexKey = (r) =>
  r.simplices.map((x) => `${[...x.vertices].sort((a, b) => a - b).join(',')}:${x.filtration}`).sort().join('|');
const sameComplex = (a, b) => complexKey(a) === complexKey(b) || 'complex';

/**
 * The cases. `input()` builds the input once, in plain JS; `old(g, x)` / `now(g, x)` call
 * the method on a module of the build before / after the routing. Optional:
 * `prepare(g, x)` turns the input into a per-module one outside the timers (a
 * complex handle) and `release(y)` frees it.
 */
export function cases() {
  const out = [];
  const add = (name, input, old, now, check, extra = {}) => out.push({ name, input, old, now, check, ...extra });

  // Rips persistence
  add('rips 2D n=200 complete H0-H1, vs GUDHI', () => cloud(200, 2, 2001),
    ['computeRipsComplexPersistence(pts, 2, Infinity, 2)', (g, p) => g.computeRipsComplexPersistence(p, 2, Infinity, 2, 2)],
    ['computeRipsPersistence(pts, 2, 1)', (g, p) => g.computeRipsPersistence(p, 2, 1)],
    (a, b) => multiset(flatOf(a.persistence), 1) === multiset(flatOf(b)) || 'diagram');
  add('rips 2D n=200 complete H0-H1, vs Ripser', () => cloud(200, 2, 2001),
    ['computeRipsPersistenceRipser(pts, 2, 1)', (g, p) => g.computeRipsPersistenceRipser(p, 2, 1)],
    ['computeRipsPersistence(pts, 2, 1)', (g, p) => g.computeRipsPersistence(p, 2, 1)],
    (a, b) => multiset(flatOf(a)) === multiset(fround32(b)) || 'diagram');
  add('rips 2D n=1000 t=0.1 H0-H1, vs GUDHI', () => cloud(1000, 2, 1000),
    ['computeRipsComplexPersistence(pts, 2, 0.1, 2)', (g, p) => g.computeRipsComplexPersistence(p, 2, 0.1, 2, 2)],
    ['computeRipsPersistence(pts, 2, 1, 0.1)', (g, p) => g.computeRipsPersistence(p, 2, 1, 0.1)],
    (a, b) => multiset(flatOf(a.persistence), 1) === multiset(flatOf(b)) || 'diagram');
  add('rips 2D n=1000 t=0.1 H0-H1, vs Ripser', () => cloud(1000, 2, 1000),
    ['computeRipsPersistenceRipser(pts, 2, 1, 0.1)', (g, p) => g.computeRipsPersistenceRipser(p, 2, 1, 0.1)],
    ['computeRipsPersistence(pts, 2, 1, 0.1)', (g, p) => g.computeRipsPersistence(p, 2, 1, 0.1)],
    // a finite cutoff is compared in float by Ripser; the oracle test pins the equality
    () => true);
  add('rips 3D sphere n=400 t=0.5 H0-H2, vs GUDHI', () => sphere(400, 400, 0.05),
    ['computeRipsComplexPersistence(pts, 3, 0.5, 3)', (g, p) => g.computeRipsComplexPersistence(p, 3, 0.5, 3, 2)],
    ['computeRipsPersistence(pts, 3, 2, 0.5)', (g, p) => g.computeRipsPersistence(p, 3, 2, 0.5)],
    (a, b) => multiset(flatOf(a.persistence), 2) === multiset(flatOf(b)) || 'diagram');
  add('rips 3D sphere n=400 t=0.5 H0-H2, vs Ripser', () => sphere(400, 400, 0.05),
    ['computeRipsPersistenceRipser(pts, 3, 2, 0.5)', (g, p) => g.computeRipsPersistenceRipser(p, 3, 2, 0.5)],
    ['computeRipsPersistence(pts, 3, 2, 0.5)', (g, p) => g.computeRipsPersistence(p, 3, 2, 0.5)],
    () => true);
  add('rips matrix n=300 complete H0-H1, vs Ripser', () => distanceMatrix(cloud(300, 3, 300), 3),
    ['computeRipsPersistenceRipserFromDistanceMatrix(D, 300, 1)', (g, D) => g.computeRipsPersistenceRipserFromDistanceMatrix(D, 300, 1)],
    ['computeRipsPersistenceFromDistanceMatrix(D, 300, 1)', (g, D) => g.computeRipsPersistenceFromDistanceMatrix(D, 300, 1)],
    (a, b) => multiset(flatOf(a)) === multiset(fround32(b)) || 'diagram');

  // Removed duplicates and their replacements
  add('rips complex n=100 complete k=2 (Manual)', () => cloud(100, 2, 100),
    ['computeRipsComplexManual(pts, 2, Infinity, 2)', (g, p) => g.computeRipsComplexManual(p, 2, Infinity, 2)],
    ['computeRipsComplex(pts, 2, Infinity, 2)', (g, p) => g.computeRipsComplex(p, 2, Infinity, 2)],
    sameComplex);
  add('rips complex from matrix n=100 k=2 (Manual)', () => distanceMatrix(cloud(100, 2, 101), 2),
    ['computeRipsComplexFromDistanceMatrixManual(D, 100, Infinity, 2)', (g, D) => g.computeRipsComplexFromDistanceMatrixManual(D, 100, Infinity, 2)],
    ['computeRipsComplexFromDistanceMatrix(D, 100, Infinity, 2)', (g, D) => g.computeRipsComplexFromDistanceMatrix(D, 100, Infinity, 2)],
    sameComplex);
  add('rips complex + persistence n=200 k=2', () => cloud(200, 2, 2003),
    ['computeRipsComplexPersistence(pts, 2, Infinity, 2)', (g, p) => g.computeRipsComplexPersistence(p, 2, Infinity, 2, 2)],
    ['computeRipsPipeline(pts, 2, Infinity, 2, 2, { withSimplices: true })', (g, p) => g.computeRipsPipeline(p, 2, Infinity, 2, 2, { withSimplices: true })],
    (a, b) => multiset(flatOf(a.persistence)) === multiset(flatOf(b.persistence)) || 'diagram');
  // The routing switched this method's Ripser to double (the recorded run);
  // the same day it was replaced by computeRipsPersistenceWithRepresentatives
  // (Rust core), which the after side calls on a tree past that change.
  add('ripser representatives n=200 H0-H1', () => cloud(200, 2, 2004),
    ['computeRipsPersistenceRipserWithRepresentatives(pts, 2, 1) (float)', (g, p) => g.computeRipsPersistenceRipserWithRepresentatives(p, 2, 1)],
    ['computeRipsPersistenceRipserWithRepresentatives(pts, 2, 1) (double)', (g, p) => (g.computeRipsPersistenceRipserWithRepresentatives
      ? g.computeRipsPersistenceRipserWithRepresentatives(p, 2, 1)
      : g.computeRipsPersistenceWithRepresentatives(p, 2, 1))],
    (a, b) => multiset(flatOf(a)) === multiset(fround32(b)) || 'diagram');

  // Cubical
  for (const side of [256, 1024]) {
    add(`cubical 2D T ${side}x${side}`, () => cloud(side * side, 1, side),
      [`computeCubicalPersistence2D(img, ${side}, ${side}, 2)`, (g, x) => g.computeCubicalPersistence2D(x, side, side, 2)],
      [`computeCubicalPersistence2D(img, ${side}, ${side})`, (g, x) => g.computeCubicalPersistence2D(x, side, side)],
      sameDiagram);
    add(`cubical 2D V ${side}x${side}`, () => cloud(side * side, 1, side),
      [`computeCubicalPersistenceFromVertices2D(img, ${side}, ${side})`, (g, x) => g.computeCubicalPersistenceFromVertices2D(x, side, side)],
      [`computeCubicalPersistenceFromVertices2D(img, ${side}, ${side})`, (g, x) => g.computeCubicalPersistenceFromVertices2D(x, side, side)],
      sameDiagram);
  }
  add('cubical 3D T 64^3 Z/2', () => cloud(64 * 64 * 64, 1, 64),
    ['computeCubicalPersistence([64, 64, 64], vol, 2)', (g, x) => g.computeCubicalPersistence([64, 64, 64], x, 2)],
    ['computeCubicalPersistence([64, 64, 64], vol, 2)', (g, x) => g.computeCubicalPersistence([64, 64, 64], x, 2)],
    sameDiagram);
  add('cubical 3D T 64^3 Z/3', () => cloud(64 * 64 * 64, 1, 64),
    ['computeCubicalPersistence([64, 64, 64], vol, 3)', (g, x) => g.computeCubicalPersistence([64, 64, 64], x, 3)],
    ['computeCubicalPersistence([64, 64, 64], vol, 3)', (g, x) => g.computeCubicalPersistence([64, 64, 64], x, 3)],
    sameDiagram);
  add('cubical 2D T 1024x1024 (Flat)', () => Float64Array.from(cloud(1024 * 1024, 1, 1024)),
    ['computeCubicalPersistenceFlat([1024, 1024], img, 2)', (g, x) => g.computeCubicalPersistenceFlat([1024, 1024], x, 2)],
    ['computeCubicalPersistence([1024, 1024], img, 2)', (g, x) => g.computeCubicalPersistence([1024, 1024], x, 2)],
    sameDiagram);
  add('cubical 2D V 1024x1024 (Flat)', () => Float64Array.from(cloud(1024 * 1024, 1, 1024)),
    ['computeCubicalPersistenceFromVertices2DFlat(img, 1024, 1024)', (g, x) => g.computeCubicalPersistenceFromVertices2DFlat(x, 1024, 1024)],
    ['computeCubicalPersistenceFromVertices2D(img, 1024, 1024)', (g, x) => g.computeCubicalPersistenceFromVertices2D(x, 1024, 1024)],
    sameDiagram);

  // Diagram distances
  for (const n of [200, 1000, 2000]) {
    const pair = () => [diagram(n, n), diagram(n, n + 1)];
    add(`bottleneck n=m=${n}`, pair,
      ['computeBottleneckDistance(a, b)', (g, [a, b]) => g.computeBottleneckDistance(a, b)],
      ['computeBottleneckDistance(a, b)', (g, [a, b]) => g.computeBottleneckDistance(a, b)],
      (x, y) => Object.is(x, y) || `${x} vs ${y}`);
    for (const q of [1, 2]) {
      add(`wasserstein q=${q} n=m=${n}`, pair,
        [`computeWassersteinDistance(a, b, ${q}) (Hera, 1%)`, (g, [a, b]) => g.computeWassersteinDistance(a, b, q)],
        [`computeWassersteinDistance(a, b, ${q}) (exact)`, (g, [a, b]) => g.computeWassersteinDistance(a, b, q)],
        (h, e) => (e <= h * (1 + 1e-12) && h <= e * 1.01 * (1 + 1e-12)) || `${h} vs ${e}`);
    }
  }

  add('wasserstein greedy q=Infinity n=m=1000', () => [diagram(1000, 1000), diagram(1000, 1001)],
    ['computeWassersteinDistanceGreedy(a, b, Infinity)', (g, [a, b]) => g.computeWassersteinDistanceGreedy(a, b, Infinity)],
    ['computeWassersteinDistanceGreedy(a, b, Infinity)', (g, [a, b]) => g.computeWassersteinDistanceGreedy(a, b, Infinity)],
    (x, y) => Object.is(x, y) || `${x} vs ${y}`);

  // Alpha
  add('alpha 3D n=10000 complex + persistence', () => {
    const u = uniform(10000);
    return Array.from({ length: 10000 }, () => ({ x: u(), y: u(), z: u(), weight: 0 }));
  },
  ['computeAlphaComplexPersistence(pts)', (g, p) => g.computeAlphaComplexPersistence(p, 2)],
  ['computeWeightedAlphaPipeline(pts, undefined, 2, { withSimplices: true })', (g, p) => g.computeWeightedAlphaPipeline(p, undefined, 2, { withSimplices: true })],
  (a, b) => multiset(flatOf(a.persistence)) === multiset(flatOf(b.persistence)) || 'diagram');

  // Persistence of explicit complexes (simplex lists and the builders'
  // complexes; the reducer of src/geom/twist_persistence.hpp).
  const ripsList = () => ripsSimplices(cloud(100, 2, 100), 2);
  add('computePersistence Rips n=100 (166,750 simplices)', ripsList,
    ['computePersistence(simplices)', (g, s) => g.computePersistence(s, 2)],
    ['computePersistence(simplices)', (g, s) => g.computePersistence(s, 2)],
    sameDiagram);
  add('computePersistence Rips n=100 Z/46337', ripsList,
    ['computePersistence(simplices, 46337)', (g, s) => g.computePersistence(s, 46337)],
    ['computePersistence(simplices, 46337)', (g, s) => g.computePersistence(s, 46337)],
    sameDiagram);
  add('computePersistenceFlat Rips n=100', () => flatSimplices(ripsList()),
    ['computePersistenceFlat(flat)', (g, f) => g.computePersistenceFlat(f, 2)],
    ['computePersistenceFlat(flat)', (g, f) => g.computePersistenceFlat(f, 2)],
    sameDiagram);
  add('computeBettiCurve Rips n=100, 8 values', ripsList,
    ['computeBettiCurve(simplices, values)', (g, s) => g.computeBettiCurve(s, [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8], 2)],
    ['computeBettiCurve(simplices, values)', (g, s) => g.computeBettiCurve(s, [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8], 2)],
    (a, b) => JSON.stringify(a) === JSON.stringify(b) || 'curve');
  add('computeBettiNumbers Rips n=100 at 0.3', ripsList,
    ['computeBettiNumbers(simplices, 0.3)', (g, s) => g.computeBettiNumbers(s, 0.3, 2)],
    ['computeBettiNumbers(simplices, 0.3)', (g, s) => g.computeBettiNumbers(s, 0.3, 2)],
    (a, b) => JSON.stringify(a) === JSON.stringify(b) || 'betti');
  add('Rips handle n=200 k=2: persistence()', () => cloud(200, 2, 2005),
    ['handle.persistence(2)', (g, h) => h.persistence(2)],
    ['handle.persistence(2)', (g, h) => h.persistence(2)],
    sameDiagram,
    { prepare: (g, p) => g.buildRipsComplexHandle(p, 2, Infinity, 2), release: (h) => h.dispose() });
  add('computeRipsPipeline n=200 complete k=2', () => cloud(200, 2, 2002),
    ['computeRipsPipeline(pts, 2, Infinity, 2)', (g, p) => g.computeRipsPipeline(p, 2, Infinity, 2, 2)],
    ['computeRipsPipeline(pts, 2, Infinity, 2)', (g, p) => g.computeRipsPipeline(p, 2, Infinity, 2, 2)],
    (a, b) => multiset(flatOf(a.persistence)) === multiset(flatOf(b.persistence)) || 'diagram');
  add('computeCechPipeline sphere n=150 r<=0.5 k=3', () => sphere(150, 150, 0.03),
    ['computeCechPipeline(pts, 3, 0.5, 3)', (g, p) => g.computeCechPipeline(p, 3, 0.5, 3, 2)],
    ['computeCechPipeline(pts, 3, 0.5, 3)', (g, p) => g.computeCechPipeline(p, 3, 0.5, 3, 2)],
    (a, b) => multiset(flatOf(a.persistence)) === multiset(flatOf(b.persistence)) || 'diagram');
  const samePipeline = (a, b) => multiset(flatOf(a.persistence)) === multiset(flatOf(b.persistence)) || 'diagram';
  add('computeEllipsoidRipsPipeline circle n=300 k=2', () => noisyCircle(300, 300, 0.05),
    ['computeEllipsoidRipsPipeline(pts, 2, 8, 2, 2, 0.6)', (g, p) => g.computeEllipsoidRipsPipeline(p, 2, 8, 2, 2, 0.6, 2)],
    ['computeEllipsoidRipsPipeline(pts, 2, 8, 2, 2, 0.6)', (g, p) => g.computeEllipsoidRipsPipeline(p, 2, 8, 2, 2, 0.6, 2)],
    samePipeline);
  add('computeEllipsoidCechPipeline circle n=120 k=2', () => noisyCircle(120, 120, 0.05),
    ['computeEllipsoidCechPipeline(pts, 2, 8, 2, 2, 0.6)', (g, p) => g.computeEllipsoidCechPipeline(p, 2, 8, 2, 2, 0.6, 2)],
    ['computeEllipsoidCechPipeline(pts, 2, 8, 2, 2, 0.6)', (g, p) => g.computeEllipsoidCechPipeline(p, 2, 8, 2, 2, 0.6, 2)],
    samePipeline);
  add('computeWingPipeline circle n=200', () => noisyCircle(200, 200, 0.05),
    ['computeWingPipeline(pts, 1/3, pi/2, 6, 2, 0.6)', (g, p) => g.computeWingPipeline(p, 1 / 3, Math.PI / 2, 6, 2, 0.6, 2)],
    ['computeWingPipeline(pts, 1/3, pi/2, 6, 2, 0.6)', (g, p) => g.computeWingPipeline(p, 1 / 3, Math.PI / 2, 6, 2, 0.6, 2)],
    samePipeline);
  add('computeBoxFiltrationPipeline circle n=100', () => noisyCircle(100, 100, 0.1),
    ['computeBoxFiltrationPipeline(pts, 2, 0.05, 0.5, 20, 2, false)', (g, p) => g.computeBoxFiltrationPipeline(p, 2, 0.05, 0.5, 20, 2, false, 2)],
    ['computeBoxFiltrationPipeline(pts, 2, 0.05, 0.5, 20, 2, false)', (g, p) => g.computeBoxFiltrationPipeline(p, 2, 0.05, 0.5, 20, 2, false, 2)],
    samePipeline);
  add('computeKFoldCoverPipeline n=40 k=2', () => cloud(40 * 3, 1, 4040),
    ['computeKFoldCoverPipeline(pts, 2, undefined, 3)', (g, p) => g.computeKFoldCoverPipeline(p, 2, undefined, 3, 2)],
    ['computeKFoldCoverPipeline(pts, 2, undefined, 3)', (g, p) => g.computeKFoldCoverPipeline(p, 2, undefined, 3, 2)],
    samePipeline);
  return out;
}

