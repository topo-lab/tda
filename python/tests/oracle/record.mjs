/**
 * The oracle of the Python package's tests: runs every covered function of
 * the npm package, freshly built in the repository's dist/, on inputs
 * generated deterministically from seeds, and writes the inputs and the
 * outcomes (the result, or the error's class and message) as JSON.
 *
 *   node python/tests/oracle/record.mjs <dist directory> <output.json>
 *
 * Doubles are written exactly: every Float64Array as one hex string of its
 * IEEE-754 bit patterns (16 hex digits a value, big-endian), and every
 * number that is not a safe integer (fractions, -0, infinities, NaN) as
 * { f: "<16 hex digits>" }. Typed arrays keep their kind ({ i32: [...] },
 * { u32: [...] }, { u8: [...] }).
 *
 * A case is { id, fn, args, outcome }: `fn` names the npm function (or one
 * of the composite cases at the end), `args` its arguments as the npm
 * package takes them. tests/test_oracle.py makes the same call in Python.
 */
import { writeFileSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
import path from 'node:path';

const [distArg, outArg] = process.argv.slice(2);
if (!distArg || !outArg) {
  console.error('usage: node record.mjs <dist directory> <output.json>');
  process.exit(2);
}
const dist = path.resolve(distArg);
const tda = await import(pathToFileURL(path.join(dist, 'index.js')).href);
const ladder = await import(pathToFileURL(path.join(dist, 'ladder.js')).href);
const experimental = await import(pathToFileURL(path.join(dist, 'experimental.js')).href);
await tda.load();
await ladder.load();

// ---------------------------------------------------------------------------
// Exact JSON
// ---------------------------------------------------------------------------

const view = new DataView(new ArrayBuffer(8));
function bits(x) {
  view.setFloat64(0, x);
  return view.getBigUint64(0).toString(16).padStart(16, '0');
}
function hexOf(a) {
  let s = '';
  for (let i = 0; i < a.length; i++) s += bits(a[i]);
  return s;
}
function encode(v) {
  if (v === undefined) return undefined;
  if (v === null || typeof v === 'boolean' || typeof v === 'string') return v;
  if (typeof v === 'number') return Number.isSafeInteger(v) && !Object.is(v, -0) ? v : { f: bits(v) };
  if (v instanceof Float64Array) return { f64: hexOf(v) };
  if (v instanceof Int32Array) return { i32: Array.from(v) };
  if (v instanceof Uint32Array) return { u32: Array.from(v) };
  if (v instanceof Uint8Array) return { u8: Array.from(v) };
  if (Array.isArray(v)) return v.map((x) => (x === undefined ? null : encode(x)));
  if (typeof v === 'object') {
    const out = {};
    for (const [k, x] of Object.entries(v)) {
      const e = encode(x);
      if (e !== undefined) out[k] = e;
    }
    return { obj: out };
  }
  throw new Error(`cannot encode ${typeof v}`);
}

// ---------------------------------------------------------------------------
// Inputs
// ---------------------------------------------------------------------------

/** mulberry32: a deterministic generator of [0, 1). */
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
const cloud = (coords, d) => ({ coords: Float64Array.from(coords), d });
function uniform(seed, n, d, scale = 1) {
  const r = rng(seed);
  return cloud(Array.from({ length: n * d }, () => r() * scale), d);
}
function circle(seed, n, noise = 0.05, d = 2) {
  const r = rng(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    out.push(Math.cos(t) + noise * (r() - 0.5), Math.sin(t) + noise * (r() - 0.5));
    for (let c = 2; c < d; c++) out.push(noise * (r() - 0.5));
  }
  return cloud(out, d);
}
function lattice(k, d) {
  const out = [];
  const idx = new Array(d).fill(0);
  for (let i = 0; i < k ** d; i++) {
    let x = i;
    for (let c = 0; c < d; c++) {
      idx[c] = x % k;
      x = Math.floor(x / k);
    }
    out.push(...idx);
  }
  return cloud(out, d);
}
const square = cloud([0, 0, 1, 0, 1, 1, 0, 1], 2);
const single = cloud([0.5, 0.25], 2);
const duplicates = cloud([0, 0, 0, 0, 1, 0, 1, 0, 0.5, 0.9], 2);
function matrixOf(p) {
  const n = p.coords.length / p.d;
  const m = new Float64Array(n * n);
  for (let i = 0; i < n; i++)
    for (let j = 0; j < n; j++) {
      let s = 0;
      for (let c = 0; c < p.d; c++) s += (p.coords[i * p.d + c] - p.coords[j * p.d + c]) ** 2;
      m[i * n + j] = Math.sqrt(s);
    }
  return { distances: m };
}
function image(seed, shape, ties = false) {
  const r = rng(seed);
  const size = shape.reduce((a, b) => a * b, 1);
  return { values: Float64Array.from({ length: size }, () => (ties ? Math.floor(r() * 4) : r())), shape };
}
function diagramPairs(seed, n, essential = 0) {
  const r = rng(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const b = r();
    out.push(b, b + r());
  }
  for (let i = 0; i < essential; i++) out.push(r(), Infinity);
  return Float64Array.from(out);
}

// ---------------------------------------------------------------------------
// Cases
// ---------------------------------------------------------------------------

const cases = [];
let counter = 0;
function outcomeOf(f) {
  try {
    return { ok: encode(f()) };
  } catch (e) {
    return { error: { name: e.name, message: e.message, code: e.code ?? null } };
  }
}
/** The outcome of `f` inside a composite case, encoded with the case. */
function rawOutcome(f) {
  try {
    return { ok: f() };
  } catch (e) {
    return { error: { name: e.name, message: e.message, code: e.code ?? null } };
  }
}
/** A case of `fn(...args)`, `args` as the npm package takes them. */
function add(fn, ...args) {
  const call = () => {
    const target = fn.includes('.') ? null : (tda[fn] ?? ladder[fn] ?? experimental[fn]);
    if (!target) throw new Error(`no function ${fn}`);
    return target(...args);
  };
  cases.push({ id: `${String(counter++).padStart(4, '0')}-${fn}`, fn, args: encode(args), outcome: outcomeOf(call) });
}
/** A composite case whose outcome `f` computes. */
function addComposite(fn, args, f) {
  cases.push({ id: `${String(counter++).padStart(4, '0')}-${fn}`, fn, args: encode(args), outcome: outcomeOf(f) });
}

const clouds2 = [square, single, duplicates, uniform(1, 12, 2), circle(2, 16), uniform(3, 9, 2, 1e-3), lattice(3, 2)];
const clouds3 = [uniform(4, 14, 3), circle(5, 12, 0.1, 3), lattice(3, 3), uniform(6, 8, 3, 100)];

// pointCloud
add('pointCloud', [[0, 0], [1, 0], [1, 1]]);
add('pointCloud', []);
add('pointCloud', [[]]);
add('pointCloud', [[0, 0], [1]]);

// ripsPersistence
for (const [i, p] of [...clouds2, ...clouds3].entries()) {
  add('ripsPersistence', p, { maxDim: i % 3 === 0 ? 2 : 1 });
}
add('ripsPersistence', square);
add('ripsPersistence', uniform(7, 15, 2), { maxDim: 1, coeff: 3, maxEdgeLength: 0.5 });
add('ripsPersistence', uniform(7, 15, 2), { maxDim: 1, minPersistence: 0.05 });
add('ripsPersistence', lattice(3, 2), { maxDim: 1, minPersistence: 1e-12 });
add('ripsPersistence', uniform(8, 10, 3), { maxDim: 2, coeff: 5 });
add('ripsPersistence', uniform(8, 10, 3), { maxDim: 0 });
add('ripsPersistence', matrixOf(uniform(9, 10, 2)), { maxDim: 1 });
add('ripsPersistence', matrixOf(square), { maxDim: 1 });
add('ripsPersistence', { distances: Float64Array.from([0, 1, Infinity, 1, 0, 2, Infinity, 2, 0]) }, { maxDim: 1 });
add('ripsPersistence', circle(10, 14), { maxDim: 1, representatives: true });
add('ripsPersistence', circle(10, 14), { maxDim: 1, representatives: { kind: 'cocycles' } });
add('ripsPersistence', uniform(11, 10, 3), { maxDim: 2, representatives: { dims: [1, 2] }, coeff: 3 });
add('ripsPersistence', uniform(11, 10, 3), { maxDim: 2, representatives: { dims: [] } });
add('ripsPersistence', circle(12, 12), { maxDim: 1, representatives: true, minPersistence: 0.1 });
add('ripsPersistence', matrixOf(circle(13, 10)), { maxDim: 1, representatives: { kind: 'cocycles', dims: [1] } });
add('ripsPersistence', cloud([0, 0, NaN, 1], 2));
add('ripsPersistence', cloud([0, 0, Infinity, 1], 2));
add('ripsPersistence', cloud([0, 0, 1], 2));
add('ripsPersistence', cloud([0, 0, 1e300, 1e300], 2));
add('ripsPersistence', square, { maxDim: 10 });
add('ripsPersistence', square, { maxDim: 1.5 });
add('ripsPersistence', square, { maxEdgeLength: -1 });
add('ripsPersistence', square, { coeff: 4 });
add('ripsPersistence', square, { coeff: 2147483648 });
add('ripsPersistence', square, { minPersistence: -1 });
add('ripsPersistence', square, { minPersistence: Infinity });
add('ripsPersistence', square, { representatives: { kind: 'chains' } });
add('ripsPersistence', square, { representatives: { dims: [2] } });
add('ripsPersistence', { distances: Float64Array.from([0, 1, 1]) });
add('ripsPersistence', { distances: Float64Array.from([0, NaN, NaN, 0]) });
add('ripsPersistence', { distances: Float64Array.from([0, 1, -1, 0]) });
add('ripsPersistence', { distances: Float64Array.from([0, -1, 1, 0]) });
add('ripsPersistence', uniform(14, 60, 2), { maxDim: 9 });

// cubicalPersistence
for (const [i, shape] of [[5], [4, 5], [3, 4, 3], [2, 3, 2, 2], [1, 1], [6, 1]].entries()) {
  add('cubicalPersistence', image(20 + i, shape));
  add('cubicalPersistence', image(30 + i, shape, true), { coeff: 3 });
}
add('cubicalPersistence', image(40, [5, 6]), { construction: 'V' });
add('cubicalPersistence', image(41, [5, 6], true), { construction: 'V', minPersistence: 0.5 });
add('cubicalPersistence', image(42, [3, 3, 3]), { construction: 'V' });
add('cubicalPersistence', { values: Float64Array.from([0, -0, 0, -0]), shape: [2, 2] });
add('cubicalPersistence', { values: Float64Array.from([0, NaN, 1, 2]), shape: [2, 2] });
add('cubicalPersistence', { values: Float64Array.from([0, Infinity, 1, 2]), shape: [2, 2] });
add('cubicalPersistence', image(43, [4, 4]), { minPersistence: 0.2 });
add('cubicalPersistence', image(44, [3, 3, 3]), { coeff: 5, minPersistence: 0.1 });

add('cubicalPersistence', { values: Float64Array.from([1]), shape: new Array(17).fill(1) });
add('cubicalPersistence', { values: Float64Array.from([1, 2]), shape: [2, 0] });
add('cubicalPersistence', image(45, [3, 3]), { construction: 'W' });
add('boxFiltration', uniform(46, 5, 2), { stepSize: 0.1, growth: 0.5, maxSteps: 0 });
add('boxFiltration', uniform(46, 5, 2), { stepSize: Infinity, growth: 0.5 });
add('volumeOptimalCycles', tda.ripsComplex(square, { maxEdgeLength: 2 }), { dim: -1 });
add('volumeOptimalCycles', tda.ripsComplex(square, { maxEdgeLength: 2 }), { dim: 1, pair: [0, NaN] });
add('ripsPersistence', square, { coeff: 1 });
add('witnessComplex', square, { landmarks: 1.5, maxSquaredRelaxation: 1 });
add('witnessComplex', square, { landmarks: 2, maxSquaredRelaxation: -1 });
add('cechPersistence', square, { maxRadius: 1, minPersistence: NaN });
add('cubicalVineyard', [image(47, [2, 2]), { values: Float64Array.from([0, NaN, 1, 2]), shape: [2, 2] }]);
add('kFoldCoverComplex', uniform(48, 6, 3), { k: 0 });
add('kFoldCoverComplex', uniform(48, 6, 3), { k: 1, maxSquaredRadius: 0 });
// cubicalComplex
add('cubicalComplex', image(50, [3, 4]));
add('cubicalComplex', image(51, [2, 2, 2], true));
add('cubicalComplex', image(52, [4]));

// persistence of explicit complexes
for (const [i, p] of [square, uniform(60, 9, 2), circle(61, 8)].entries()) {
  const c = tda.ripsComplex(p, { maxEdgeLength: 1.5, maxSimplexDim: 2 });
  add('persistence', c);
  add('persistence', c, { coeff: [2, 3, 7][i], minPersistence: 0.05 });
  add('persistence', { vertices: Array.from(c.vertices), offsets: Array.from(c.offsets), filtrations: Array.from(c.filtrations) });
}
add('persistence', { vertices: [], offsets: [0], filtrations: [] });
add('persistence', { vertices: [0, 1, 1, 0], offsets: [0, 1, 2, 4], filtrations: [0, 0, 1], scale: 'radius' });
add('persistence', { vertices: [5, -3, -3, 5], offsets: [0, 1, 2, 4], filtrations: [0, Infinity, Infinity] });
add('persistence', { vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 0, -1] });
add('persistence', { vertices: [0, 0, 1], offsets: [0, 1, 3], filtrations: [0, 1] });
add('persistence', { vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, NaN, 1] });
add('persistence', { vertices: [0, 1, 0, 2], offsets: [0, 1, 2, 4], filtrations: [0, 0, 1] });
add('persistence', { vertices: [0, 1.5], offsets: [0, 1, 2], filtrations: [0, 0] });
add('persistence', { vertices: [0, 1], offsets: [0, 1, 3], filtrations: [0, 0] });
add('persistence', { vertices: [0, 0], offsets: [0, 1, 2], filtrations: [0, 0] });
add('persistence', { vertices: [0], offsets: [0, 1], filtrations: [0], scale: 'nope' });

// builders
for (const [i, p] of clouds2.entries()) {
  add('ripsComplex', p, { maxEdgeLength: 1.2, maxSimplexDim: i % 3 });
}
add('ripsComplex', uniform(70, 8, 3), { maxEdgeLength: Infinity });
add('ripsComplex', matrixOf(uniform(71, 7, 2)), { maxEdgeLength: 0.6 });
add('ripsComplex', square, { maxEdgeLength: 0 });
add('ripsComplex', square, { maxEdgeLength: 1, maxSimplexDim: -1 });
for (const p of [square, uniform(72, 7, 2), uniform(73, 6, 3), circle(74, 6), duplicates]) {
  add('cechComplex', p, { maxRadius: 0.8 });
  add('cechPersistence', p, { maxRadius: 0.8, complex: true });
}
add('cechComplex', uniform(75, 6, 4), { maxRadius: 1, maxSimplexDim: 2 });
add('cechPersistence', uniform(75, 6, 4), { maxRadius: 1, maxSimplexDim: 2, coeff: 3, minPersistence: 0.01 });
add('cechComplex', single, { maxRadius: 1 });
for (const p of [square, uniform(76, 10, 2), uniform(77, 10, 3), cloud([0, 1, 3, 3.5, 7], 1), lattice(3, 2), duplicates]) {
  add('delaunayCechComplex', p, { maxRadius: Infinity });
  add('delaunayCechComplex', p, { maxRadius: 0.6, maxSimplexDim: 1 });
}
add('delaunayCechComplex', cloud([0, 0, 1, 1e-9, 2, 0, 3, 1e-9, 1, 1], 2), { maxRadius: Infinity, flatTolerance: 1e-6 });
add('delaunayCechComplex', uniform(78, 6, 4), { maxRadius: 1 });
for (const p of clouds3) {
  add('alphaComplex', p);
  add('alphaPersistence', p, { complex: true });
}
add('alphaComplex', uniform(80, 10, 3), { weights: Array.from({ length: 10 }, (_, i) => 0.01 * i), maxSquaredRadius: 0.2 });
add('alphaPersistence', uniform(80, 10, 3), { weights: Float64Array.from({ length: 10 }, (_, i) => 0.01 * i), coeff: 3, minPersistence: 0.001 });
add('alphaComplex', cloud([0, 0, 0, 1, 0, 1e-9, 0, 1, 0, 1, 1, 1e-9, 0.5, 0.5, 0.3], 3), { flatTolerance: 1e-6 });
add('alphaPersistence', cloud([0, 0, 0, 1, 0, 1e-9, 0, 1, 0, 1, 1, 1e-9, 0.5, 0.5, 0.3], 3), { flatTolerance: 1e-6, complex: true });
add('alphaComplex', uniform(81, 5, 2));
add('alphaComplex', uniform(81, 5, 3), { weights: [1, 2] });
add('alphaComplex', uniform(81, 5, 3), { weights: [1, 2, -1, 0, 0] });
add('alphaComplex', uniform(81, 5, 3), { flatTolerance: -1 });
const colors = (n, seed) => {
  const r = rng(seed);
  return Array.from({ length: n }, () => (r() < 0.4 ? 1 : 0));
};
const chromaticCloud = uniform(237, 9, 3);
const chromaticLabels = [0, 1, 2, 0, 1, 2, 0, 1, 2];
add('chromaticAlphaComplex', chromaticCloud, { colors: chromaticLabels });
add('nestedAlphaComplex', chromaticCloud, { colors: chromaticLabels, layerCount: 3 });
add('colorSubcomplex', tda.chromaticAlphaComplex(chromaticCloud, { colors: chromaticLabels }), chromaticLabels, [0, 2]);
add('coupledAlphaComplex', uniform(82, 7, 2), { colors: colors(7, 1) });
add('coupledAlphaComplex', uniform(83, 6, 2), { colors: colors(6, 2), maxSquaredRadius: 0.05, maxSimplexDim: 2 });
add('coupledAlphaComplex', uniform(84, 25, 2), { colors: colors(25, 3) });
add('coupledAlphaComplex', uniform(84, 5, 2), { colors: [0, 1, 2, 0, 0] });
add('coupledAlphaComplex', uniform(84, 5, 2), { colors: [0, 1] });
for (const p of [uniform(85, 20, 2), circle(86, 24), uniform(87, 15, 3)]) {
  add('witnessComplex', p, { landmarks: 6, maxSquaredRelaxation: 0.1 });
  add('witnessComplex', p, { landmarks: 4, maxSquaredRelaxation: Infinity, maxSimplexDim: 2 });
}
add('witnessComplex', square, { landmarks: 0, maxSquaredRelaxation: 1 });
for (const [i, p] of [uniform(88, 9, 3), uniform(89, 11, 3)].entries()) {
  add('kFoldCoverComplex', p, { k: i + 1 });
  add('kFoldCoverPersistence', p, { k: 2, complex: true, maxSquaredRadius: 0.3 });
}
add('kFoldCoverPersistence', uniform(90, 10, 3), { k: 1, coeff: 3 });
add('kFoldCoverComplex', uniform(90, 4, 3), { k: 2 });
add('kFoldCoverComplex', lattice(3, 3), { k: 2 });

// ellipsoids
for (const [i, p] of [circle(91, 14), uniform(92, 10, 2), circle(93, 10, 0.1, 3)].entries()) {
  const axes = [2, 'pca', 1][i];
  add('ellipsoids', p, { neighbors: 4, axes });
  add('ellipsoidRipsComplex', p, { neighbors: 4, axes, maxEdgeLength: 1 });
  add('ellipsoidRipsPersistence', p, { neighbors: 5, axes, complex: true });
  add('ellipsoidCechComplex', p, { neighbors: 4, axes, maxRadius: 0.5 });
  add('ellipsoidCechPersistence', p, { neighbors: 4, axes, maxRadius: 0.6, coeff: 3 });
}
add('ellipsoidRipsComplex', circle(94, 8), { neighbors: 3, axes: 3 });
add('ellipsoidRipsComplex', circle(94, 8), { neighbors: 3, axes: 3, maxEdgeLength: Infinity });
add('ellipsoids', circle(94, 8), { neighbors: 1, axes: 2 });
add('ellipsoids', circle(94, 8), { neighbors: 3, axes: 0.5 });
add('ellipsoids', uniform(94, 8, 4), { neighbors: 3, axes: 2 });

// wings
for (const [i, p] of [circle(95, 16), circle(96, 12, 0.2)].entries()) {
  const normals = i === 0 ? 5 : Float64Array.from({ length: 24 }, (_, k) => (k % 2 === 0 ? Math.cos((Math.PI * k) / 12) : Math.sin((Math.PI * (k - 1)) / 12)));
  add('wings', p, { q: 0.3, theta: 0.8, normals });
  add('wingComplex', p, { q: 0.3, theta: 0.8, normals, maxEpsilon: 1 });
  add('wingPersistence', p, { q: 0.5, theta: Math.PI / 2, normals, complex: true });
}
add('wingComplex', circle(97, 8), { q: 1.5, theta: 1, normals: 3 });
add('wingComplex', circle(97, 8), { q: 0.5, theta: 2, normals: 3 });
add('wingComplex', circle(97, 8), { q: 0.5, theta: 1, normals: [1, 0] });

// box filtration
for (const [i, p] of [uniform(98, 8, 2), uniform(99, 7, 3), duplicates].entries()) {
  add('boxFiltration', p, { stepSize: 0.1, growth: 0.5, boxes: i === 0 });
  add('boxFiltrationPersistence', p, { stepSize: 0.15, growth: [0, 0.5, 1][i], complex: true, maxSteps: 6 });
}
add('boxFiltration', uniform(100, 5, 2), { stepSize: 0, growth: 0.5 });
add('boxFiltration', uniform(100, 5, 2), { stepSize: 0.1, growth: 2 });

// zigzag
const ins = (cell, boundary, dim, value) => tda.insertOp(cell, boundary, dim, value);
const rem = (cell, value) => tda.removeOp(cell, value);
const zz = [ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 1), rem(2), ins(3, [], 0), ins(4, [1, 3], 1), ins(5, [0, 3], 1), rem(4)];
add('zigzagPersistence', zz);
add('zigzagPersistence', zz, { minPersistence: 1 });
add('zigzagPersistence', zz.map((op, i) => ({ ...op, value: i * 0.5 })));
add('zigzagPersistence', zz.map((op, i) => ({ ...op, value: 10 - i })), { minPersistence: 0.5 });
add('zigzagPersistence', [ins(0, [], 0), ins(1, [], 0), ins(2, [], 0), ins(3, [0, 1], 1), ins(4, [1, 2], 1), ins(5, [0, 2], 1), ins(6, [3, 4, 5], 2), rem(6), rem(3)]);
add('zigzagPersistence', { records: Float64Array.from([0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 2, 1, 2, 2, 0, 1, 1, 2, 0, 0, 0]) });
add('zigzagPersistence', { records: Float64Array.from([0, 0, 0, 1, 0, 0, 1, 0, 2, 0, 1, 1, 0, 5, 0]), withValues: true });
add('zigzagPersistence', []);
add('zigzagPersistence', [ins(0, [], 0), rem(1)]);
add('zigzagPersistence', [ins(0, [], 0, 1), ins(1, [], 0)]);
add('zigzagPersistence', [ins(0, [], 0, 1), ins(1, [], 0, 0), ins(2, [], 0, 2)]);
add('zigzagPersistence', [ins(0, [5], 1)]);
add('zigzagPersistence', { records: Float64Array.from([0, 0, 0]) });
add('zigzagPersistence', { records: Float64Array.from([0, 0, 0, 0, 3]) });

// volume-optimal cycles
for (const [i, p] of [uniform(101, 12, 2), circle(102, 10)].entries()) {
  const c = tda.delaunayCechComplex(p, { maxRadius: Infinity });
  add('volumeOptimalCycles', c, { dim: 1 });
  add('volumeOptimalCycles', c, { dim: 1, minPersistence: 0.01 * i });
  const d = tda.persistence(c);
  if (d.pairs[1] && d.pairs[1].length >= 2) add('volumeOptimalCycles', c, { dim: 1, pair: [d.pairs[1][0], d.pairs[1][1]] });
}
{
  const c = tda.alphaComplex(uniform(103, 14, 3));
  add('volumeOptimalCycles', c, { dim: 2 });
}
add('volumeOptimalCycles', { vertices: [], offsets: [0], filtrations: [] }, { dim: 1 });
add('volumeOptimalCycles', { vertices: [], offsets: [0], filtrations: [] }, { dim: 1, pair: [0, 1] });
add('volumeOptimalCycles', tda.ripsComplex(square, { maxEdgeLength: 2 }), { dim: 1, pair: [0, Infinity] });

// diagram functions
const dgms = [
  { pairs: [diagramPairs(110, 6, 1), diagramPairs(111, 4)], scale: 'value', coeff: 2 },
  { pairs: [new Float64Array(0)], scale: 'value', coeff: 2 },
  { pairs: [], scale: 'value', coeff: 2 },
  { pairs: [Float64Array.from([0, 1, 0, 1, 0.5, 0.5, -Infinity, Infinity])], scale: 'value', coeff: 2 },
  tda.ripsPersistence(circle(112, 12)),
];
for (const d of dgms) {
  for (const t of [-1, 0, 0.5, 1, Infinity, -Infinity]) add('bettiNumbers', d, t);
  add('bettiCurve', d, [-1, 0, 0.25, 0.5, 1, 2, Infinity]);
}
add('bettiNumbers', dgms[0], NaN);
add('bettiCurve', dgms[0], [0, NaN]);
add('bettiNumbers', { pairs: [Float64Array.from([1, 0])] }, 0);
add('bettiNumbers', { pairs: [Float64Array.from([1, 2, 3])] }, 0);
add('bettiNumbers', { pairs: [Float64Array.from([NaN, 2])] }, 0);
for (const [i, p] of [diagramPairs(113, 8, 2), new Float64Array(0), Float64Array.from([0, 1, 0, 1, 0, 1]), diagramPairs(114, 20)].entries()) {
  add('persistenceLandscape', p, { grid: [-0.5, 0, 0.1, 0.5, 0.75, 1, 1.5, 2] });
  add('persistenceLandscape', p, { grid: Float64Array.from({ length: 11 }, (_, k) => k / 5), layers: 3 + i });
  add('persistenceImage', p, { resolution: 4 });
  add('persistenceImage', p, { resolution: [3, 5], sigma: 0.2, weightPower: 2, bounds: { birthMin: 0, birthMax: 1, persMin: 0, persMax: 1 } });
  add('persistenceImage', p, { resolution: [2, 3], weightPower: 0 });
}
add('persistenceLandscape', Float64Array.from([0, 1]), { grid: [0, Infinity] });
add('persistenceLandscape', Float64Array.from([Infinity, Infinity]), { grid: [0] });
add('persistenceLandscape', Float64Array.from([0, 1]), { grid: [0], layers: 0 });
add('persistenceLandscape', Float64Array.from([0, 1]), { grid: new Float64Array(1 << 14), layers: 8193 });
add('persistenceImage', Float64Array.from([0, Infinity]), { resolution: 3 });
add('persistenceImage', Float64Array.from([0, 1]), { resolution: 3, sigma: 0 });
add('persistenceImage', Float64Array.from([0, 1]), { resolution: 3, bounds: { birthMin: 1, birthMax: 0, persMin: 0, persMax: 1 } });
add('persistenceImage', Float64Array.from([0, 1]), { resolution: 3, bounds: { birthMin: 0, birthMax: 1, persMin: 0, persMax: Infinity } });
add('persistenceImage', Float64Array.from([0, 1]), { resolution: [0, 3] });
add('persistenceImage', Float64Array.from([0, 1]), { resolution: [20000, 20000] });
add('persistenceImage', Float64Array.from([2, 1]), { resolution: 3 });
const distancePairs = [
  [diagramPairs(120, 5), diagramPairs(121, 7)],
  [diagramPairs(122, 4, 1), diagramPairs(123, 3, 1)],
  [diagramPairs(124, 4, 1), diagramPairs(125, 3, 2)],
  [new Float64Array(0), diagramPairs(126, 3)],
  [new Float64Array(0), new Float64Array(0)],
  [Float64Array.from([0, 1, 0, 1, 2, 3]), Float64Array.from([0, 1, 2, 3, 2, 3])],
  [Float64Array.from([-Infinity, 1, 0, Infinity, -Infinity, Infinity]), Float64Array.from([-Infinity, 2, 1, Infinity, -Infinity, Infinity])],
  [Float64Array.from([0, 1e308, -1e308, Infinity]), Float64Array.from([0, 1, 1e308, Infinity])],
];
for (const [D, E] of distancePairs) {
  add('diagramBottleneck', D, E);
  for (const [order, internalP] of [[1, undefined], [2, 2], [1, 1], [3.5, Infinity]]) {
    add('diagramWasserstein', D, E, internalP === undefined ? { order } : { order, internalP });
  }
}
add('diagramBottleneck', Float64Array.from([0, 1, 2]), new Float64Array(0));
add('diagramBottleneck', Float64Array.from([0, NaN]), new Float64Array(0));
add('diagramBottleneck', Float64Array.from([1, 0]), new Float64Array(0));
add('diagramWasserstein', diagramPairs(127, 2), diagramPairs(128, 2), { order: 0.5 });
add('diagramWasserstein', diagramPairs(127, 2), diagramPairs(128, 2), { order: Infinity });
add('diagramWasserstein', diagramPairs(127, 2), diagramPairs(128, 2), { order: 1, internalP: 0.5 });
add('diagramWasserstein', Float64Array.from([0, 1e300]), new Float64Array(0), { order: 3 });
add('diagramWasserstein', Float64Array.from([0, 1e-300]), Float64Array.from([0, 2e-300]), { order: 4 });
add('diagramWasserstein', diagramPairs(129, 4100), diagramPairs(130, 4100), { order: 1 });

// vineyards
{
  const c = tda.ripsComplex(uniform(140, 6, 2), { maxEdgeLength: Infinity, maxSimplexDim: 2 });
  const r = rng(141);
  const frames = [0, 1].map(() => Float64Array.from(c.filtrations, (v) => v * (0.5 + r())));
  const monotone = frames.map((f) => tda.ripsComplex(uniform(142, 6, 2), { maxEdgeLength: Infinity, maxSimplexDim: 2 }).filtrations);
  add('vineyard', c, []);
  add('vineyard', c, monotone);
  add('vineyard', c, monotone, { coeff: 3, minPersistence: 0.05, representatives: { times: [0, 1, 2, 1.5] } });
  add('vineyard', c, monotone, { representatives: { times: [0.5], dims: [1] } });
  add('vineyard', c, frames);
  add('vineyard', c, [new Float64Array(3)]);
  add('vineyard', c, monotone, { representatives: { times: [3] } });
  add('vineyard', { vertices: [], offsets: [0], filtrations: [] }, [[]]);
}
{
  const images = [image(150, [4, 5]), image(151, [4, 5]), image(152, [4, 5], true)];
  add('cubicalVineyard', images);
  add('cubicalVineyard', images.slice(0, 1));
  add('cubicalVineyard', [image(153, [3, 3, 2]), image(154, [3, 3, 2])], { coeff: 5, representatives: { times: [0, 1], dims: [0, 1] } });
  add('cubicalVineyard', images, { minPersistence: 0.1, representatives: { times: [0.5, 2] } });
  add('cubicalVineyard', []);
  add('cubicalVineyard', [image(155, [3, 3]), image(156, [3, 4])]);
}
{
  const clouds = [uniform(160, 7, 2), uniform(161, 7, 2), uniform(162, 7, 2)];
  add('ripsVineyard', clouds);
  add('ripsVineyard', clouds, { maxDim: 1, maxEdgeLength: 0.5, coeff: 3, representatives: { times: [0, 2] } });
  add('ripsVineyard', clouds.slice(0, 1), { maxDim: 2 });
  add('ripsVineyard', clouds, { minPersistence: 0.05, representatives: { times: [1], dims: [0] } });
  add('ripsVineyard', [uniform(163, 5, 3), uniform(164, 5, 3)], { maxDim: 2 });
  add('ripsVineyard', []);
  add('ripsVineyard', [uniform(165, 5, 2), uniform(166, 6, 2)]);
  add('ripsVineyard', clouds, { representatives: { times: [0], dims: [2] } });
}

// materialize and flatten
{
  const c = tda.ripsComplex(uniform(170, 5, 2), { maxEdgeLength: 1 });
  add('materialize', c);
  add('materialize', { vertices: [0, 1], offsets: [0, 1, 1, 2], filtrations: [0, 0, 0] });
  add('materialize', { vertices: [0, 1], offsets: [0, 1], filtrations: [0, 0] });
  add('materialize', tda.ripsPersistence(circle(171, 10), { representatives: true }).representatives);
  add('materialize', tda.volumeOptimalCycles(tda.delaunayCechComplex(uniform(172, 10, 2), { maxRadius: Infinity }), { dim: 1 }));
  add('flatten', [{ vertices: [1, 0], filtration: 1 }, { vertices: [2], filtration: 0 }]);
  add('flatten', [{ vertices: [1, 0], filtration: 1 }], 'radius');
  add('flatten', [{ vertices: [1, 1], filtration: 1 }]);
  add('flatten', [{ vertices: [2 ** 31], filtration: 1 }]);
  add('flatten', [{ vertices: [0.5], filtration: 1 }]);
  add('flatten', [], 'speed');
}

// prepareComplex (experimental)
{
  const c = tda.ripsComplex(circle(180, 10), { maxEdgeLength: 1.5, maxSimplexDim: 2 });
  const opts = [undefined, { coeff: 3 }, { minPersistence: 0.1 }, { coeff: 4 }];
  addComposite('prepareComplex', [c, opts], () => {
    const p = experimental.prepareComplex(c);
    const out = { size: p.size, scale: p.scale, diagrams: opts.map((o) => rawOutcome(() => p.persistence(o))) };
    p.dispose();
    return { ...out, disposed: p.disposed, after: rawOutcome(() => p.persistence()) };
  });
  addComposite('prepareComplex', [{ vertices: [0, 0], offsets: [0, 2], filtrations: [0] }, []], () => experimental.prepareComplex({ vertices: [0, 0], offsets: [0, 2], filtrations: [0] }));
}

// ladder
const twoRows = (p, keep, lengths, maxSimplexDim) => ladder.ripsThinningLadder(p, { keep, edgeLengths: lengths, maxSimplexDim });
const ladders = [
  { n: 2, simplices: [[0], [1], [0, 1]], lower: [1, 1, 2], upper: [1, 1, 1] },
  { n: 1, simplices: [[0], [1], [2], [0, 1], [1, 2], [0, 2]], lower: [1, 1, 1, 1, 1, 1], upper: [1, 1, 1, 1, 1, 1] },
  twoRows(uniform(190, 10, 2), [1, 0, 1, 1, 0, 1, 0, 1, 1, 0], [0.2, 0.35, 0.5, 0.7], 2),
  twoRows(circle(191, 10), [true, false, true, true, false, true, true, false, true, true], [0.3, 0.6, 0.9], 2),
];
add('ripsThinningLadder', uniform(190, 10, 2), { keep: [1, 0, 1, 1, 0, 1, 0, 1, 1, 0], edgeLengths: [0.2, 0.35, 0.5, 0.7] });
add('ripsThinningLadder', uniform(192, 6, 3), { keep: [1, 1, 0, 1, 0, 1], edgeLengths: [0, 0.5], maxSimplexDim: 3 });
add('ripsThinningLadder', uniform(192, 6, 3), { keep: [1, 1], edgeLengths: [0.5] });
add('ripsThinningLadder', uniform(192, 3, 2), { keep: [1, 1, 0], edgeLengths: [0.5, 0.5] });
add('ripsThinningLadder', uniform(192, 3, 2), { keep: [1, 1, 0], edgeLengths: [] });
add('ripsThinningLadder', uniform(192, 3, 2), { keep: [1, 1, 0], edgeLengths: [0.5], maxSimplexDim: 9 });
add('flattenLadderFiltration', ladders[0]);
add('flattenLadderFiltration', { n: 2, offsets: [0, 1, 2, 4], vertices: [0, 1, 1, 0], lower: [1, 1, 2], upper: [1, 1, 1] });
add('flattenLadderFiltration', { ...ladders[0], simplices: [[0], [1], [0, -1]] });
add('flattenLadderFiltration', { ...ladders[0], n: 0 });
add('intervalName', { upper: [1, 2], lower: [2, 3] });
add('intervalName', { upper: null, lower: [2, 3] });
add('intervalName', { upper: [2, 1], lower: null });
add('intervalName', { upper: null, lower: null });
add('intervalName', { upper: [2, 3], lower: [1, 3] });
for (const [i, f] of ladders.entries()) {
  for (const dim of [0, 1]) {
    add('intervalApproximation', f, { dim, coeff: i % 2 === 0 ? 2 : 3 });
    if (f.n <= 4) add('decomposeCL4', f, { dim });
  }
  add('courseRank', f, [[1, 1], [1, 2]], { dim: 0 });
  if (f.n >= 2) add('courseRank', f, [[1, 1], [2, 1], [2, 2]], { dim: 1, coeff: 5 });
}
add('intervalApproximation', { ...ladders[0], lower: [1, 1] }, { dim: 0 });
add('intervalApproximation', { ...ladders[0], lower: [2, 1, 1] }, { dim: 0 });
add('intervalApproximation', ladders[0], { dim: 62 });
add('decomposeCL4', { n: 5, simplices: [[0]], lower: [1], upper: [1] }, { dim: 0 });
add('courseRank', ladders[2], [[1, 3]], { dim: 0 });
add('courseRank', ladders[2], [[1, 1, 1]], { dim: 0 });
add('cl4Catalogue');
for (const n of [1, 2, 3, 4]) add('clnCatalogue', n);
add('clnCatalogue', 5);
for (const [i, f] of ladders.entries()) {
  if (f.n < 2) continue;
  const meta = { title: `ladder ${i}`, provenance: 'seeded test input', generator: 'oracle', rows: { 1: 'thinned' }, synthetic: i === 0 };
  addComposite('connectedPersistenceDiagram', [f, { dim: 1 }, meta], () => ladder.connectedPersistenceDiagram(ladder.intervalApproximation(f, { dim: 1 }), meta));
  addComposite('connectedPersistenceDiagram', [f, { dim: 0 }, { title: 'x', provenance: 'y', generator: 'z' }], () =>
    ladder.connectedPersistenceDiagram(ladder.intervalApproximation(f, { dim: 0 }), { title: 'x', provenance: 'y', generator: 'z' }));
}
addComposite('connectedPersistenceDiagram', [ladders[0], { dim: 0 }, { title: ' ', provenance: 'y' }], () =>
  ladder.connectedPersistenceDiagram(ladder.intervalApproximation(ladders[0], { dim: 0 }), { title: ' ', provenance: 'y' }));
addComposite('connectedPersistenceDiagram', [ladders[0], { dim: 0 }, { title: 'x', provenance: 'y', rows: { 3: 'z' } }], () =>
  ladder.connectedPersistenceDiagram(ladder.intervalApproximation(ladders[0], { dim: 0 }), { title: 'x', provenance: 'y', rows: { 3: 'z' } }));
addComposite('connectedPersistenceDiagram', [ladders[1], { dim: 0 }, { title: 'x', provenance: 'y' }], () =>
  ladder.connectedPersistenceDiagram(ladder.intervalApproximation(ladders[1], { dim: 0 }), { title: 'x', provenance: 'y' }));

// two-parameter persistence
const fnValues = (seed, n) => {
  const r = rng(seed);
  return Float64Array.from({ length: n }, () => Math.floor(r() * 8) / 4);
};
const squareCentre = cloud([0, 0, 1, 0, 1, 1, 0, 1, 0.5, 0.5], 2);
const presentations = [
  tda.functionRipsPresentation(squareCentre, [0, 0, 0, 0, 1]),
  tda.functionRipsPresentation(circle(200, 14), fnValues(201, 14)),
  tda.functionRipsPresentation(uniform(202, 12, 2), fnValues(203, 12), { degree: 0 }),
  tda.degreeRipsPresentation(circle(204, 10, 0.2)),
  tda.functionRipsPresentation(lattice(3, 2), fnValues(205, 9)),
];
add('functionRipsPresentation', squareCentre, [0, 0, 0, 0, 1]);
add('functionRipsPresentation', circle(200, 14), fnValues(201, 14));
add('functionRipsPresentation', uniform(202, 12, 2), fnValues(203, 12), { degree: 0 });
add('functionRipsPresentation', uniform(206, 9, 3), fnValues(207, 9), { degree: 2, maxEdgeLength: 0.9 });
add('functionRipsPresentation', uniform(208, 7, 3), fnValues(209, 7), { degree: 3 });
add('functionRipsPresentation', matrixOf(circle(210, 10)), Array.from(fnValues(211, 10)), { degree: 1 });
add('functionRipsPresentation', duplicates, [1, 0, 0.5, 0.5, 0]);
add('functionRipsPresentation', lattice(3, 2), fnValues(205, 9), { maxEdgeLength: 1.2 });
add('functionRipsPresentation', square, [0, 0, 0]);
add('functionRipsPresentation', square, [0, NaN, 0, 0]);
add('functionRipsPresentation', square, [0, 0, 0, 0], { degree: 255 });
add('functionRipsPresentation', square, [0, 0, 0, 0], { degree: 1.5 });
add('functionRipsPresentation', square, [0, 0, 0, 0], { maxEdgeLength: -1 });
add('functionRipsPresentation', cloud([0, 0, NaN, 1], 2), [0, 0]);
add('functionRipsPresentation', { distances: Float64Array.from([0, -1, -1, 0]) }, [0, 0]);
add('functionRipsPresentation', { distances: Float64Array.from([0, 1, 1]) }, [0]);
add('functionRipsPresentation', square, 'values');
add('degreeRipsPresentation', circle(204, 10, 0.2));
add('degreeRipsPresentation', uniform(212, 9, 2), { degree: 0 });
add('degreeRipsPresentation', uniform(213, 8, 2), { maxEdgeLength: 0.5 });
add('degreeRipsPresentation', matrixOf(uniform(214, 8, 2)), { degree: 1 });
add('degreeRipsPresentation', uniform(215, 6, 3), { degree: 2 });
add('degreeRipsPresentation', single);
add('degreeRipsPresentation', square, { degree: -1 });
add('degreeRipsPresentation', square, { maxEdgeLength: NaN });
add('degreeRipsPresentation', cloud([0, Infinity], 2));
{
  // The boundary of a triangle, filled later: vertices at (0, 0), edges at
  // (1, 0), (0, 1) and (1, 1), the triangle at (2, 2).
  const triangle = {
    dims: Uint8Array.from([0, 0, 0, 1, 1, 1, 2]),
    grades: Float64Array.from([0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 1, 2, 2]),
    offsets: Uint32Array.from([0, 0, 0, 0, 2, 4, 6, 9]),
    facets: Uint32Array.from([0, 1, 1, 2, 0, 2, 3, 4, 5]),
  };
  add('bifiltrationPresentation', triangle);
  add('bifiltrationPresentation', triangle, { degree: 0 });
  add('bifiltrationPresentation', triangle, { degree: 2 });
  // Multicritical: the third edge at (1, 1) or (2, 0).
  const multi = { ...triangle, grades: Float64Array.from([0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 1, 1, 2, 0, 2, 2]), gradeOffsets: Uint32Array.from([0, 1, 2, 3, 4, 5, 7, 8]) };
  add('bifiltrationPresentation', multi);
  add('bifiltrationPresentation', multi, { degree: 0 });
  add('bifiltrationPresentation', { ...triangle, grades: Float64Array.from([0, 0, 0, 0, 3, 0, 1, 0, 0, 1, 1, 1, 2, 2]) });
  add('bifiltrationPresentation', { ...triangle, grades: Float64Array.from([0, 0, 0, 0]) });
  add('bifiltrationPresentation', { ...triangle, facets: Uint32Array.from([0, 1, 1, 2, 0, 9, 3, 4, 5]) });
  add('bifiltrationPresentation', { ...triangle, grades: Float64Array.from([0, 0, 0, 0, 0, NaN, 1, 0, 0, 1, 1, 1, 2, 2]) });
  add('bifiltrationPresentation', { ...multi, gradeOffsets: Uint32Array.from([0, 1, 2, 3, 4, 5, 7]) });
  add('bifiltrationPresentation', triangle, { degree: 255 });
}
for (const p of presentations) add('bigradedBetti', p);
add('bigradedBetti', tda.degreeRipsPresentation(square));
add('bigradedBetti', { ...presentations[0], xs: Float64Array.from([1, 0]) });
add('bigradedBetti', { ...presentations[0], generators: Uint32Array.from([0]) });
add('bigradedBetti', { ...presentations[0], rows: Uint32Array.from([0, 5]) });
const lines = [
  { point: [0, 0], direction: [0, 1] },
  { point: [0, 0], direction: [1, 1] },
  { point: [-0.5, 0.25], direction: [1, 2] },
  { point: [0.3, -1], direction: [3, 0.5] },
  { point: [0, 0.7], angle: 0 },
  { point: [0.25, 0], angle: 90 },
  { point: [-1, -1], angle: 45 },
  { point: [0, 0], direction: [1e-300, 1] },
];
for (const p of presentations) {
  add('fiberedBarcode', p, lines);
  add('fiberedBarcode', p, lines[2]);
}
add('fiberedBarcode', presentations[1], []);
add('fiberedBarcode', presentations[0], { point: [0, 0], direction: [0, 0] });
add('fiberedBarcode', presentations[0], { point: [0, 0], direction: [-1, 1] });
add('fiberedBarcode', presentations[0], { point: [0, 0], direction: [Infinity, 1] });
add('fiberedBarcode', presentations[0], { point: [NaN, 0], direction: [1, 1] });
add('fiberedBarcode', presentations[0], [lines[0], { point: [0, 0], angle: -5 }]);
add('fiberedBarcode', presentations[0], { point: [0, 0], angle: 90.5 });
add('fiberedBarcode', presentations[0], { point: [0], direction: [1, 1] });
add('fiberedBarcode', presentations[0], { point: [0, 0] });
add('fiberedBarcode', { ...presentations[0], ys: Float64Array.from([2, 1]) }, lines[0]);
// Angles other than 0, 45 and 90: the Rust crate takes the cosine and sine
// for both packages, so they agree bit for bit as every other case does.
addComposite('fiberedBarcodeAngles', [presentations[1], [10, 30, 33.3, 60, 89]], () =>
  [10, 30, 33.3, 60, 89].map((angle) => tda.fiberedBarcode(presentations[1], { point: [-0.25, 0.1], angle })));
for (const p of presentations.slice(1, 4)) {
  add('coarsenPresentation', p, { xbins: 3 });
  add('coarsenPresentation', p, { ybins: 2 });
  add('coarsenPresentation', p, { xbins: 4, ybins: 4, xRange: [p.xs[0] - 1, p.xs[p.xs.length - 1] + 1], yRange: [0, 3] });
}
add('coarsenPresentation', presentations[1]);
add('coarsenPresentation', { ...presentations[1], degree: 'one' }, { xbins: 2 });
add('coarsenPresentation', presentations[1], { xRange: [1, 0] });
add('coarsenPresentation', presentations[1], { xbins: 2, xRange: [0, 0.1] });
add('coarsenPresentation', presentations[1], { xbins: -1 });
add('coarsenPresentation', presentations[1], { yRange: [0, Infinity] });
add('coarsenPresentation', presentations[1], { xRange: [0] });
{
  // C2 → C1 → C0: a filled triangle's boundary map, edges with grades.
  const firep = {
    high: { grades: Float64Array.from([2, 2]), offsets: Uint32Array.from([0, 3]), rows: Uint32Array.from([0, 1, 2]) },
    low: { grades: Float64Array.from([1, 0, 0, 1, 1, 1]), offsets: Uint32Array.from([0, 2, 4, 6]), rows: Uint32Array.from([0, 1, 1, 2, 0, 2]) },
    lowRank: 3,
  };
  add('firepPresentation', firep);
  add('firepPresentation', firep, { degree: 0 });
  add('firepPresentation', { ...firep, lowRank: -1 });
  add('firepPresentation', { ...firep, high: { ...firep.high, rows: Uint32Array.from([0, 1]) } });
  add('firepPresentation', { ...firep, high: { ...firep.high, grades: Float64Array.from([0, 0]) } });
  add('firepPresentation', { ...firep, low: { ...firep.low, rows: Uint32Array.from([0, 1, 1, 2, 0, 7]) } });
  add('firepPresentation', firep, { degree: 300 });
  add('firepPresentation', { ...firep, low: 3 });
}

// RIVET input files
const coordsText = (p, sep = ' ') => {
  const out = [];
  for (let i = 0; i < p.coords.length / p.d; i++) out.push(Array.from(p.coords.slice(i * p.d, (i + 1) * p.d)).map(String).join(sep));
  return out.join('\n');
};
const upperText = (m) => {
  const n = Math.round(Math.sqrt(m.distances.length));
  const out = [];
  for (let i = 0; i < n - 1; i++) out.push(Array.from(m.distances.slice(i * n + i + 1, (i + 1) * n)).map(String).join(' '));
  return out.join('\n');
};
const fullText = (m) => {
  const n = Math.round(Math.sqrt(m.distances.length));
  const out = [];
  for (let i = 0; i < n; i++) out.push(Array.from(m.distances.slice(i * n, (i + 1) * n)).map(String).join(', '));
  return out.join('\n');
};
const c1 = circle(220, 12, 0.1);
const c2 = uniform(221, 10, 2);
const c3 = uniform(222, 8, 3);
const v1 = Array.from(fnValues(223, 12)).join(', ');
const v2 = Array.from(fnValues(224, 10)).join(' ');
const m1 = matrixOf(circle(225, 9, 0.2));
const m2 = matrixOf(uniform(226, 8, 2));
const bifiltrationText = [
  '# a triangle whose boundary is filled later',
  '--datatype bifiltration',
  '0 ; 0 0', '1 ; 0 0', '2 ; 0 0',
  '0 1 ; 1 0', '1 2 ; 0 1', '0 2 ; 1 1',
  '0 1 2 ; 2 2',
].join('\n');
const rivetFiles = {
  points: `# points, no --datatype\n${coordsText(c1)}\n`,
  pointsComma: `--datatype points\r\n--maxdist 1.1\r\n\r\n${coordsText(c2, ', ').replace(/\n/g, '\r\n')}\r\n`,
  points3: `--datatype points\n--maxdist 0.8\n# a 3-D cloud\n${coordsText(c3, ',')}`,
  pointsFn: `--datatype points_fn\n${v1}\n${coordsText(c1)}\n`,
  pointsFnReverse: `--datatype points_fn\n--xreverse\n--maxdist 1.5\n${v2}\n${coordsText(c2)}\n`,
  pointsFnDegree: `--datatype points_fn\n--bifil degree\n${v2}\n${coordsText(c2)}\n`,
  metricUpper: `--datatype metric\n${upperText(m1)}\n`,
  metricFull: `--datatype metric\n--maxdist 1\n${fullText(m2)}\n`,
  metricFn: `--datatype metric_fn\n${Array.from(fnValues(227, 9)).join(',')}\n${upperText(m1)}\n`,
  metricFnFull: `--datatype metric_fn\n--xreverse\n${Array.from(fnValues(228, 8)).join(' ')}\n${fullText(m2)}\n`,
  metricFnTwo: `--datatype metric_fn\n1 2\n0.5\n`,
  metricOne: `--datatype metric\n0\n`,
  bifiltration: bifiltrationText,
  bifiltrationReverse: `${bifiltrationText}\n--xreverse\n--yreverse`,
  bifiltrationMulti: '--datatype bifiltration\n0 ; 0 0\n1 ; 0 0 1 -1\n2 ; 0 0\n0 1 ; 1 0 0 1\n1 2 ; 1 1\n0 2 ; 2 0\n',
  firep: '--datatype firep\n# t s r\n1 3 3\n2 2 ; 0 1 2\n1 0 ; 0 1\n0 1 ; 1 2\n1 1 ; 0 2\n',
  firepEmpty: '--datatype firep\n0 0 0\n',
  bifiltrationEmpty: '--datatype bifiltration\n--xlabel a\n',
  // --homology is the degree without one; --xbins and --ybins coarsen as RIVET does.
  pointsFnHomology: `--datatype points_fn\n--homology 1\n${v1}\n${coordsText(c1)}\n`,
  pointsFnBins: `--datatype points_fn\n--xbins 3\n--ybins 4\n${v1}\n${coordsText(c1)}\n`,
  pointsBins: `--xbins 2\n--ybins 5\n--maxdist 1.1\n${coordsText(c2)}\n`,
  metricFnBins: `--datatype metric_fn\n--homology 1\n--ybins 3\n${Array.from(fnValues(227, 9)).join(',')}\n${upperText(m1)}\n`,
  bifiltrationBins: `${bifiltrationText}\n--xbins 1\n--ybins 1`,
  bifiltrationMultiBins: '--datatype bifiltration\n--xbins 2\n--ybins 2\n0 ; 1 0 0 2\n1 ; 0 1\n0 1 ; 3 4 7 1\n',
  firepBins: '--datatype firep\n--xbins 3\n--homology 7\n2 3 3\n2 1 ; 0 1 2\n20 30 ; 0 1 2\n0.5 0.25 ; 1 2\n0 0.5 ; 0 2\n2 0 ; 0 1\n',
  decimalTies: '--datatype points_fn\n--xbins 3\n0 0.1 0.2 0.3\n0 0\n1 0\n3 0\n6 0\n',
};
for (const text of Object.values(rivetFiles)) {
  add('parseRivetInput', text);
  add('rivetPresentation', text);
  add('rivetPresentation', text, { degree: 1 });
}
// rivetPresentation takes the text of a file only: parseRivetInput's result is refused.
add('rivetPresentation', tda.parseRivetInput(rivetFiles.points), { degree: 1 });
for (const fn of ['balldensity[]', 'balldensity[0.6]', 'gaussian[1.5]', 'gaussian[ ]', 'eccentricity[2]', 'eccentricity[]', 'eccentricity[1.5]']) {
  add('rivetPresentation', `--function ${fn}\n${coordsText(c2)}\n`, { degree: 1 });
  add('rivetPresentation', `--datatype metric\n--function ${fn}\n${upperText(m1)}\n`);
  add('rivetPresentation', `--datatype points_fn\n--function ${fn}\n--maxdist 1.2\n${v1}\n${coordsText(c1)}\n`);
  add('rivetPresentation', `--datatype metric_fn\n--function ${fn}\n${Array.from(fnValues(227, 9)).join(',')}\n${upperText(m1)}\n`, { degree: 0 });
}
add('rivetPresentation', `--bifil function\n${coordsText(c2)}\n`, { degree: 1 });
add('rivetPresentation', `--datatype metric\n--bifil function\n${upperText(m1)}\n`);
add('rivetPresentation', `--datatype points_fn\n--function user\n${v1}\n${coordsText(c1)}\n`);
add('rivetPresentation', `--function balldensity[]\n0 0\n0 0\n1 0\n`);
add('rivetPresentation', `--function user\n${coordsText(c2)}\n`);
add('rivetPresentation', `--function density[]\n${coordsText(c2)}\n`);
add('rivetPresentation', `--function balldensity[abc]\n${coordsText(c2)}\n`);
add('rivetPresentation', `--function balldensity\n${coordsText(c2)}\n`);
add('rivetPresentation', `--function\n${coordsText(c2)}\n`);
add('rivetPresentation', `--function gaussian[-1]\n${coordsText(c2)}\n`);
add('rivetPresentation', `--function eccentricity[0.5]\n${coordsText(c2)}\n`);
add('rivetPresentation', `--yreverse\n${coordsText(c2)}\n`);
add('rivetPresentation', `--maxdist -1\n${coordsText(c2)}\n`);
add('rivetPresentation', rivetFiles.points, { degree: 255 });
add('rivetPresentation', rivetFiles.pointsFnHomology, { degree: 0 });
add('rivetPresentation', rivetFiles.pointsFnHomology, {});
add('rivetPresentation', `--homology x\n${coordsText(c2)}\n`, { degree: 0 });
add('rivetPresentation', 42);
add('rivetPresentation', '--datatype bifiltration\n0 1 ; 0 0\n');
// Refusals of the parser, one per message.
for (const text of [
  '', '# only a comment\n', '--\n0 0\n', '--datatype\n0 0\n', '--datatype cloud\n0 0\n', '--maxdist\n0 0\n', '--maxdist far\n0 0\n',
  '0 0\n0 x\n', '0 0\n1e999 0\n', '0 0\n1 2 3\n', ',\n', '--datatype points_fn\n', '--datatype points_fn\n1 2\n0 0\n',
  '--datatype metric\n', '--datatype metric\n1 2\n3\n', '--datatype metric\n0 1 2\n0 1 2\n0 1\n', '--datatype metric\n1 2 3\n4 5\n6 7\n',
  '--datatype metric_fn\n', '--datatype metric_fn\n1 2\n', '--datatype metric_fn\n1 2 3\n0.5\n',
  '--homology x\n0 0\n', '--homology\n0 0\n', '--homology -1\n0 0\n', '--homology 1.5\n0 0\n', '--homology 255\n0 0\n',
  '--xbins two\n0 0\n', '--xbins\n0 0\n', '--ybins -1\n0 0\n', '--ybins 2.5\n0 0\n',
  '--datatype bifiltration\n0 0\n', '--datatype bifiltration\n0 ; 0 0 ; 1\n', '--datatype bifiltration\n ; 0 0\n',
  '--datatype bifiltration\n0 0 ; 0 0\n', '--datatype bifiltration\n0 ; 0\n', '--datatype bifiltration\n0 ; \n',
  '--datatype bifiltration\n0 ; 0 0\n0 ; 1 1\n', '--datatype bifiltration\n0 1 ; 0 0\n', '--datatype bifiltration\n-1 ; 0 0\n',
  '--datatype bifiltration\n0.5 ; 0 0\n', '--datatype bifiltration\na ; 0 0\n', '--datatype bifiltration\n0 ; 0 y\n',
  `--datatype bifiltration\n${Array.from({ length: 257 }, (_, i) => i).join(' ')} ; 0 0\n`,
  '--datatype firep\n', '--datatype firep\n1 2\n', '--datatype firep\n1 1 1\n0 0 ; 0\n', '--datatype firep\n0 1 1\n0 0 ; 0\n1 1 ; 0\n',
  '--datatype firep\n0 1 1\n0 0 0\n', '--datatype firep\n0 1 1\n0 ; 0\n', '--datatype firep\n0 1 1\n0 0 ; 1\n',
  '--datatype firep\n0 1 1\n0 0 ; -1\n', '--datatype firep\n1.5 0 0\n', '--datatype firep\n9007199254740991 9007199254740991 0\n',
]) {
  add('parseRivetInput', text);
}
add('parseRivetInput', 7);

// augmentedArrangement (experimental), its barcodes beside fiberedBarcode's:
// [presentation, lines, full] (full: lines[3] alone, a refused line, dispose).
for (const [i, p] of presentations.entries()) {
  const arrangementCase = (q) => {
    const a = experimental.augmentedArrangement(q);
    const out = {
      anchors: a.anchors,
      cells: a.cells,
      templates: a.templates,
      barcodes: a.fiberedBarcode(lines),
      one: a.fiberedBarcode(lines[3]),
      direct: tda.fiberedBarcode(q, lines),
      refused: rawOutcome(() => a.fiberedBarcode({ point: [0, 0], direction: [0, 0] })),
      disposedBefore: a.disposed,
    };
    a.dispose();
    a.dispose();
    return { ...out, disposed: a.disposed, after: rawOutcome(() => a.fiberedBarcode(lines[0])) };
  };
  addComposite('augmentedArrangement', [p, lines, true], () => arrangementCase(p));
  if (i === 1) {
    const coarse = tda.coarsenPresentation(p, { xbins: 3, ybins: 3 });
    addComposite('augmentedArrangement', [coarse, lines, true], () => arrangementCase(coarse));
  }
}
addComposite('augmentedArrangement', [tda.degreeRipsPresentation(square), lines, false], () => {
  const a = experimental.augmentedArrangement(tda.degreeRipsPresentation(square));
  const out = { anchors: a.anchors, cells: a.cells, templates: a.templates, barcodes: a.fiberedBarcode(lines) };
  a.dispose();
  return out;
});
addComposite('augmentedArrangement', [{ ...presentations[0], xs: Float64Array.from([1, 0]) }, lines, false], () =>
  experimental.augmentedArrangement({ ...presentations[0], xs: Float64Array.from([1, 0]) }));

writeFileSync(outArg, JSON.stringify({ package: '@topolab/tda', version: tda.version(), cases }));
console.log(`record.mjs: ${cases.length} cases written to ${outArg}`);
