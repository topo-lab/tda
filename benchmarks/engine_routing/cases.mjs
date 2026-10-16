// Cases shared by bench.mjs (timings) and memory.mjs (peak wasm memory): the
// functions the engine routing of 2026-10-05 changed, as the 0.3 API calls
// them, with seeded inputs (mulberry32; only +, -, *, /, sqrt on its output)
// and an equality check between the results of the two builds.
//
// The recorded run (results.json, memory.jsonl, RESULTS.md) timed the 0.2
// methods before the routing against their replacements. With the 0.3 API
// both builds take the same call: a case is one call, timed on two 0.3
// builds. Cases whose 0.2 methods were duplicates of one 0.3 call are merged
// into it (the "vs GUDHI" and "vs Ripser" Rips rows, the *Manual Rips
// complexes, the *Flat cubical calls); the greedy Wasserstein row is gone
// with computeWassersteinDistanceGreedy; the complex handle is replaced by
// persistence() of a complex built outside the timer.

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
const values = (n, seed) => {
  const u = uniform(seed);
  return Float64Array.from({ length: n }, () => u());
};
const cloud = (n, d, seed) => ({ coords: values(n * d, seed), d });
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
  return { coords: Float64Array.from(out), d: 3 };
}
function distanceMatrix({ coords, d: dim }) {
  const n = coords.length / dim;
  const m = new Float64Array(n * n);
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      let s = 0;
      for (let d = 0; d < dim; d++) {
        const t = coords[i * dim + d] - coords[j * dim + d];
        s += t * t;
      }
      m[i * n + j] = m[j * n + i] = Math.sqrt(s);
    }
  }
  return { distances: m };
}
// The complete Rips 2-skeleton of a point cloud as a plain simplex list
// (vertices at 0, an edge at its length, a triangle at its longest edge), and
// its typed-array form, built in JS so that no module instance touches the
// input before it is timed.
function ripsSimplices({ coords, d: dim }) {
  const n = coords.length / dim;
  const d = (i, j) => {
    let s = 0;
    for (let k = 0; k < dim; k++) {
      const t = coords[i * dim + k] - coords[j * dim + k];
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
  return { coords: Float64Array.from(out), d: 2 };
}
/** One dimension's pairs, `[birth, death, …]`. */
function diagram(n, seed) {
  const u = uniform(seed);
  const out = new Float64Array(2 * n);
  for (let i = 0; i < n; i++) {
    const b = u();
    out[2 * i] = b;
    out[2 * i + 1] = b + u() * u();
  }
  return out;
}

// ---- result comparison -----------------------------------------------------
/** A diagram `{ pairs }` (or a result with a `diagram` field) as `[dimension, birth, death] * m`. */
export const flatOf = (r) => {
  const pairs = (r.diagram ?? r).pairs;
  const out = [];
  pairs.forEach((p, k) => {
    for (let i = 0; i < p.length; i += 2) out.push(k, p[i], p[i + 1]);
  });
  return out;
};
export function multiset(flat, maxDim = Infinity) {
  const out = [];
  for (let i = 0; i < flat.length; i += 3) if (flat[i] <= maxDim) out.push(`${flat[i]}:${flat[i + 1]}:${flat[i + 2]}`);
  return out.sort().join('|');
}
const sameDiagram = (a, b) => multiset(flatOf(a)) === multiset(flatOf(b)) || 'diagram';

const complexKey = (r) => {
  const out = [];
  for (let i = 0; i + 1 < r.offsets.length; i++) {
    const v = Array.from(r.vertices.subarray(r.offsets[i], r.offsets[i + 1])).sort((a, b) => a - b);
    out.push(`${v.join(',')}:${r.filtrations[i]}`);
  }
  return out.sort().join('|');
};
const sameComplex = (a, b) => complexKey(a) === complexKey(b) || 'complex';
const sameArrays = (a, b) => JSON.stringify(a.map((x) => Array.from(x))) === JSON.stringify(b.map((x) => Array.from(x))) || 'arrays';

/**
 * The cases. `input()` builds the input once, in plain JS; `call[1](t, x)`
 * calls the 0.3 API on `t`, the loaded package of one build. Optional:
 * `prepare(t, x)` turns the input into a per-build one outside the timers
 * (a complex built by that build).
 */
export function cases() {
  const out = [];
  const add = (name, input, call, check, extra = {}) => out.push({ name, input, call, check, ...extra });

  // Rips persistence (the 0.2 GUDHI, Ripser and Rust-core paths are one call)
  add('rips 2D n=200 complete H0-H1', () => cloud(200, 2, 2001),
    ['ripsPersistence(pts, { maxDim: 1 })', (t, p) => t.ripsPersistence(p, { maxDim: 1 })],
    sameDiagram);
  add('rips 2D n=1000 t=0.1 H0-H1', () => cloud(1000, 2, 1000),
    ['ripsPersistence(pts, { maxDim: 1, maxEdgeLength: 0.1 })', (t, p) => t.ripsPersistence(p, { maxDim: 1, maxEdgeLength: 0.1 })],
    sameDiagram);
  add('rips 3D sphere n=400 t=0.5 H0-H2', () => sphere(400, 400, 0.05),
    ['ripsPersistence(pts, { maxDim: 2, maxEdgeLength: 0.5 })', (t, p) => t.ripsPersistence(p, { maxDim: 2, maxEdgeLength: 0.5 })],
    sameDiagram);
  add('rips matrix n=300 complete H0-H1', () => distanceMatrix(cloud(300, 3, 300)),
    ['ripsPersistence({ distances }, { maxDim: 1 })', (t, D) => t.ripsPersistence(D, { maxDim: 1 })],
    sameDiagram);

  // Rips complexes, and a complex with its persistence
  add('rips complex n=100 complete k=2', () => cloud(100, 2, 100),
    ['ripsComplex(pts, { maxEdgeLength: Infinity, maxSimplexDim: 2 })', (t, p) => t.ripsComplex(p, { maxEdgeLength: Infinity, maxSimplexDim: 2 })],
    sameComplex);
  add('rips complex from matrix n=100 k=2', () => distanceMatrix(cloud(100, 2, 101)),
    ['ripsComplex({ distances }, { maxEdgeLength: Infinity, maxSimplexDim: 2 })', (t, D) => t.ripsComplex(D, { maxEdgeLength: Infinity, maxSimplexDim: 2 })],
    sameComplex);
  add('rips complex + persistence n=200 k=2', () => cloud(200, 2, 2003),
    ['persistence(ripsComplex(pts, { maxEdgeLength: Infinity, maxSimplexDim: 2 }))', (t, p) => {
      const complex = t.ripsComplex(p, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
      return { complex, diagram: t.persistence(complex) };
    }],
    (a, b) => (sameComplex(a.complex, b.complex) === true && sameDiagram(a, b) === true) || 'complex or diagram');
  add('rips representatives n=200 H0-H1', () => cloud(200, 2, 2004),
    ['ripsPersistence(pts, { maxDim: 1, representatives: true })', (t, p) => t.ripsPersistence(p, { maxDim: 1, representatives: true })],
    sameDiagram);

  // Cubical
  for (const side of [256, 1024]) {
    add(`cubical 2D T ${side}x${side}`, () => ({ values: values(side * side, side), shape: [side, side] }),
      [`cubicalPersistence({ values, shape: [${side}, ${side}] })`, (t, x) => t.cubicalPersistence(x)],
      sameDiagram);
    add(`cubical 2D V ${side}x${side}`, () => ({ values: values(side * side, side), shape: [side, side] }),
      [`cubicalPersistence({ values, shape: [${side}, ${side}] }, { construction: 'V' })`, (t, x) => t.cubicalPersistence(x, { construction: 'V' })],
      sameDiagram);
  }
  add('cubical 3D T 64^3 Z/2', () => ({ values: values(64 * 64 * 64, 64), shape: [64, 64, 64] }),
    ['cubicalPersistence({ values, shape: [64, 64, 64] })', (t, x) => t.cubicalPersistence(x)],
    sameDiagram);
  add('cubical 3D T 64^3 Z/3', () => ({ values: values(64 * 64 * 64, 64), shape: [64, 64, 64] }),
    ['cubicalPersistence({ values, shape: [64, 64, 64] }, { coeff: 3 })', (t, x) => t.cubicalPersistence(x, { coeff: 3 })],
    sameDiagram);

  // Diagram distances (one dimension's pairs each)
  for (const n of [200, 1000, 2000]) {
    const pair = () => [diagram(n, n), diagram(n, n + 1)];
    add(`bottleneck n=m=${n}`, pair,
      ['diagramBottleneck(a, b).distance', (t, [a, b]) => t.diagramBottleneck(a, b).distance],
      (x, y) => Object.is(x, y) || `${x} vs ${y}`);
    for (const q of [1, 2]) {
      add(`wasserstein q=${q} n=m=${n}`, pair,
        [`diagramWasserstein(a, b, { order: ${q} }).distance`, (t, [a, b]) => t.diagramWasserstein(a, b, { order: q }).distance],
        (x, y) => Math.abs(x - y) <= 1e-12 * Math.max(Math.abs(x), Math.abs(y)) || `${x} vs ${y}`);
    }
  }

  // Alpha
  add('alpha 3D n=10000 complex + persistence', () => cloud(10000, 3, 10000),
    ['alphaPersistence(pts, { complex: true })', (t, p) => t.alphaPersistence(p, { complex: true })],
    (a, b) => (sameDiagram(a, b) === true && sameComplex(a.complex, b.complex) === true) || 'complex or diagram');

  // Persistence of explicit complexes (simplex lists and typed arrays; the
  // reducer in rust/tda-core/src/persistence, the port of the C++
  // archive/cpp:test/native/twist_persistence.hpp).
  const ripsList = () => ripsSimplices(cloud(100, 2, 100));
  add('persistence Rips n=100 (166,750 simplices), from a list', ripsList,
    ['persistence(flatten(simplices))', (t, s) => t.persistence(t.flatten(s))],
    sameDiagram);
  add('persistence Rips n=100 Z/46337, from a list', ripsList,
    ['persistence(flatten(simplices), { coeff: 46337 })', (t, s) => t.persistence(t.flatten(s), { coeff: 46337 })],
    sameDiagram);
  add('persistence Rips n=100', () => flatSimplices(ripsList()),
    ['persistence(complex)', (t, f) => t.persistence(f)],
    sameDiagram);
  add('bettiCurve Rips n=100, 8 values', ripsList,
    ['bettiCurve(persistence(flatten(simplices)), values)', (t, s) => t.bettiCurve(t.persistence(t.flatten(s)), [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8])],
    sameArrays);
  add('bettiNumbers Rips n=100 at 0.3', ripsList,
    ['bettiNumbers(persistence(flatten(simplices)), 0.3)', (t, s) => t.bettiNumbers(t.persistence(t.flatten(s)), 0.3)],
    (a, b) => sameArrays([a], [b]));
  add('Rips complex n=200 k=2: persistence(complex)', () => cloud(200, 2, 2005),
    ['persistence(complex)', (t, c) => t.persistence(c)],
    sameDiagram,
    { prepare: (t, p) => t.ripsComplex(p, { maxEdgeLength: Infinity, maxSimplexDim: 2 }) });
  add('ripsPersistence n=200 complete maxDim 1', () => cloud(200, 2, 2002),
    ['ripsPersistence(pts, { maxDim: 1 })', (t, p) => t.ripsPersistence(p, { maxDim: 1 })],
    sameDiagram);
  add('cechPersistence sphere n=150 r<=0.5 k=3', () => sphere(150, 150, 0.03),
    ['cechPersistence(pts, { maxRadius: 0.5, maxSimplexDim: 3 })', (t, p) => t.cechPersistence(p, { maxRadius: 0.5, maxSimplexDim: 3 })],
    sameDiagram);
  add('ellipsoidRipsPersistence circle n=300 k=2', () => noisyCircle(300, 300, 0.05),
    ['ellipsoidRipsPersistence(pts, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 0.6 })',
      (t, p) => t.ellipsoidRipsPersistence(p, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 0.6 })],
    sameDiagram);
  // The 0.2 cutoff maxFiltration 0.6 on twice the radius is maxRadius 0.3.
  add('ellipsoidCechPersistence circle n=120 k=2', () => noisyCircle(120, 120, 0.05),
    ['ellipsoidCechPersistence(pts, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxRadius: 0.3 })',
      (t, p) => t.ellipsoidCechPersistence(p, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxRadius: 0.3 })],
    sameDiagram);
  add('wingPersistence circle n=200', () => noisyCircle(200, 200, 0.05),
    ['wingPersistence(pts, { q: 1/3, theta: pi/2, normals: 6, maxSimplexDim: 2, maxEpsilon: 0.6 })',
      (t, p) => t.wingPersistence(p, { q: 1 / 3, theta: Math.PI / 2, normals: 6, maxSimplexDim: 2, maxEpsilon: 0.6 })],
    sameDiagram);
  add('boxFiltrationPersistence circle n=100', () => noisyCircle(100, 100, 0.1),
    ['boxFiltrationPersistence(pts, { stepSize: 0.05, growth: 0.5, maxSteps: 20, maxSimplexDim: 2 })',
      (t, p) => t.boxFiltrationPersistence(p, { stepSize: 0.05, growth: 0.5, maxSteps: 20, maxSimplexDim: 2 })],
    sameDiagram);
  add('kFoldCoverPersistence n=40 k=2', () => ({ coords: values(40 * 3, 4040), d: 3 }),
    ['kFoldCoverPersistence(pts, { k: 2, maxSimplexDim: 3 })', (t, p) => t.kFoldCoverPersistence(p, { k: 2, maxSimplexDim: 3 })],
    sameDiagram);
  return out;
}
