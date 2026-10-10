/**
 * Vertex order within a simplex (decided 2026-10-11): every simplex the
 * package returns lists its vertex ids in increasing order, and the
 * complexes are in the documented order (value, then dimension, then
 * lexicographic on the increasing vertex lists); every function that takes
 * simplices accepts each simplex's vertices in any order and sorts them,
 * and refuses a vertex listed twice with a RangeError.
 *
 * FAILURE LIST, written before the tests:
 *  O1 a builder (or a builder's xPersistence with `complex: true`) listing
 *     a simplex's vertices decreasing, or in input order
 *  O2 ties of value and dimension broken in colex order (the largest
 *     vertices compared first: 0.2's order) instead of lexicographically on
 *     the increasing lists
 *  O3 Rips representatives or volume-optimal cycles listing a simplex's
 *     vertices in another order
 *  O4 an input that lists a simplex's vertices out of order refused, or
 *     giving another result than the sorted listing (persistence,
 *     volumeOptimalCycles, flatten, the ladder filtrations, zigzag faces)
 *  O5 a vertex listed twice in one simplex accepted, or refused with
 *     something other than a RangeError
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as tda from '@topolab/tda-wasm';
import * as ladder from '@topolab/tda-wasm/ladder';

await tda.load();
await ladder.load();

/** Deterministic coordinates in [0, 1). */
function cloud(n, d, seed) {
  let s = seed;
  const coords = new Float64Array(n * d);
  for (let i = 0; i < coords.length; i++) {
    s = (s * 1103515245 + 12345) % 2147483648;
    coords[i] = s / 2147483648;
  }
  return { coords, d };
}

/** Each simplex's vertices strictly increasing; the documented order between simplices. */
function assertIncreasingAndOrdered(c, what) {
  const row = (i) => c.vertices.subarray(c.offsets[i], c.offsets[i + 1]);
  for (let i = 0; i + 1 < c.offsets.length; i++) {
    const r = row(i);
    for (let j = 1; j < r.length; j++) assert.ok(r[j - 1] < r[j], `${what}: simplex ${i} [${r}] is not increasing`);
    if (i === 0) continue;
    const p = row(i - 1);
    const a = c.filtrations[i - 1], b = c.filtrations[i];
    let cmp = a < b ? -1 : a > b ? 1 : p.length - r.length;
    for (let j = 0; cmp === 0 && j < r.length; j++) cmp = p[j] - r[j];
    assert.ok(cmp < 0, `${what}: simplex ${i - 1} [${p}] is not before simplex ${i} [${r}]`);
  }
}

const P2 = cloud(14, 2, 7);
const P3 = cloud(14, 3, 11);
const grid = tda.pointCloud([[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1], [0, 2], [1, 2], [2, 2]]);

const BUILDERS = {
  ripsComplex: () => tda.ripsComplex(P2, { maxEdgeLength: 0.6, maxSimplexDim: 3 }),
  'ripsComplex (lattice: many ties)': () => tda.ripsComplex(grid, { maxEdgeLength: 1.5, maxSimplexDim: 3 }),
  cechComplex: () => tda.cechComplex(P2, { maxRadius: 0.3, maxSimplexDim: 3 }),
  delaunayCechComplex: () => tda.delaunayCechComplex(P3, { maxRadius: 0.5 }),
  alphaComplex: () => tda.alphaComplex(P3),
  'alphaComplex (weighted)': () => tda.alphaComplex(P3, { weights: Array.from({ length: 14 }, (_, i) => 0.001 * (i % 4)) }),
  coupledAlphaComplex: () => tda.coupledAlphaComplex(cloud(8, 2, 3), { colors: [0, 1, 0, 1, 0, 1, 0, 1] }),
  witnessComplex: () => tda.witnessComplex(P3, { landmarks: 8, maxSquaredRelaxation: 0.2, maxSimplexDim: 3 }),
  kFoldCoverComplex: () => tda.kFoldCoverComplex(P3, { k: 2 }),
  ellipsoidRipsComplex: () => tda.ellipsoidRipsComplex(P2, { neighbors: 4, axes: 2, maxEdgeLength: 1 }),
  ellipsoidCechComplex: () => tda.ellipsoidCechComplex(P2, { neighbors: 4, axes: 2, maxRadius: 0.5 }),
  wingComplex: () => tda.wingComplex(P2, { q: 0.5, theta: 1, normals: 4, maxEpsilon: 1 }),
  boxFiltration: () => tda.boxFiltration(P2, { stepSize: 0.1, growth: 0.5, maxSimplexDim: 3 }),
  'boxFiltration (lattice: many ties)': () => tda.boxFiltration(grid, { stepSize: 0.25, growth: 0.5, maxSimplexDim: 3 })
};

test('O1: every builder lists each simplex increasing, in the documented order', () => {
  for (const [name, build] of Object.entries(BUILDERS)) {
    const c = build();
    assert.ok(c.filtrations.length > 0, `${name}: empty`);
    assertIncreasingAndOrdered(c, name);
  }
});

test("O1: each builder's xPersistence with complex: true returns its complex in the same order", () => {
  const fused = {
    ripsPersistence: () => tda.ripsComplex(P2, { maxEdgeLength: 0.6, maxSimplexDim: 2 }),
    cechPersistence: () => tda.cechPersistence(P2, { maxRadius: 0.3, complex: true }).complex,
    alphaPersistence: () => tda.alphaPersistence(P3, { complex: true }).complex,
    kFoldCoverPersistence: () => tda.kFoldCoverPersistence(P3, { k: 2, complex: true }).complex,
    ellipsoidRipsPersistence: () => tda.ellipsoidRipsPersistence(P2, { neighbors: 4, axes: 2, maxEdgeLength: 1, complex: true }).complex,
    ellipsoidCechPersistence: () => tda.ellipsoidCechPersistence(P2, { neighbors: 4, axes: 2, maxRadius: 0.5, complex: true }).complex,
    wingPersistence: () => tda.wingPersistence(P2, { q: 0.5, theta: 1, normals: 4, maxEpsilon: 1, complex: true }).complex,
    boxFiltrationPersistence: () => tda.boxFiltrationPersistence(P2, { stepSize: 0.1, growth: 0.5, complex: true }).complex
  };
  for (const [name, get] of Object.entries(fused)) assertIncreasingAndOrdered(get(), name);
});

test('O2: ties of value and dimension are lexicographic on the increasing lists, not colex', () => {
  // A unit square 0 1 2 3 and a point 4 to the right of 1: five unit edges
  // tie. Lexicographic: [0, 1], [0, 2], [1, 3], [1, 4], [2, 3]. Colex (0.2's
  // order, the largest vertices compared first) put [2, 3] before [1, 4].
  const want = [[0, 1], [0, 2], [1, 3], [1, 4], [2, 3]];
  const rows = [[0, 0], [1, 0], [0, 1], [1, 1], [2, 0]];
  const firstEdges = (c) => {
    const edges = tda.materialize(c).filter((x) => x.vertices.length === 2);
    return edges.filter((x) => x.filtration === edges[0].filtration).map((x) => x.vertices);
  };
  // The flag path, the explicit path and the bulk (alpha) path.
  assert.deepEqual(firstEdges(tda.ripsComplex(tda.pointCloud(rows), { maxEdgeLength: 1, maxSimplexDim: 1 })), want);
  assert.deepEqual(firstEdges(tda.cechComplex(tda.pointCloud(rows), { maxRadius: 0.5, maxSimplexDim: 1 })), want);
  assert.deepEqual(firstEdges(tda.alphaComplex(tda.pointCloud(rows.map(([x, y]) => [x, y, 0])))), want);
});

test('O3: Rips representatives and volume-optimal cycles list each simplex increasing', () => {
  const circle = tda.pointCloud(Array.from({ length: 12 }, (_, i) => [Math.cos((2 * Math.PI * i) / 12), Math.sin((2 * Math.PI * i) / 12)]));
  for (const kind of ['cycles', 'cocycles']) {
    const reps = tda.ripsPersistence(circle, { representatives: { kind }, coeff: 3 }).representatives;
    for (const r of tda.materialize(reps)) {
      for (const s of r.simplices) for (let j = 1; j < s.length; j++) assert.ok(s[j - 1] < s[j], `${kind}: [${s}]`);
    }
  }
  const alpha = tda.alphaComplex(cloud(40, 3, 5));
  const voc = tda.materialize(tda.volumeOptimalCycles(alpha, { dim: 2 }));
  assert.ok(voc.length > 0);
  for (const c of voc) {
    for (const s of [...c.cycleSimplices, ...c.volumeSimplices]) for (let j = 1; j < s.length; j++) assert.ok(s[j - 1] < s[j], `[${s}]`);
  }
});

/** A complex with every simplex's vertices listed in a scrambled order. */
function scrambled(c) {
  const out = tda.materialize(c).map((s, i) => ({ vertices: i % 2 ? [...s.vertices].reverse() : [...s.vertices.slice(1), s.vertices[0]], filtration: s.filtration }));
  const vertices = new Int32Array(out.reduce((n, s) => n + s.vertices.length, 0));
  let at = 0;
  for (const s of out) for (const v of s.vertices) vertices[at++] = v;
  return { vertices, offsets: c.offsets, filtrations: c.filtrations, scale: c.scale };
}

test('O4: inputs take each simplex in any vertex order, with the result of the sorted listing', () => {
  const alpha = tda.alphaComplex(cloud(40, 3, 5));
  const mixed = scrambled(alpha);
  assert.notDeepEqual(mixed.vertices, alpha.vertices);
  for (const coeff of [2, 3]) assert.deepEqual(tda.persistence(mixed, { coeff }), tda.persistence(alpha, { coeff }));
  assert.deepEqual(tda.volumeOptimalCycles(mixed, { dim: 2 }), tda.volumeOptimalCycles(alpha, { dim: 2 }));
  // flatten sorts each list (and keeps the order of the simplices).
  const flat = tda.flatten([{ vertices: [5, -1, 3], filtration: 2 }, { vertices: [7], filtration: 0 }]);
  assert.deepEqual(Array.from(flat.vertices), [-1, 3, 5, 7]);
  assert.deepEqual(Array.from(flat.offsets), [0, 3, 4]);
  // The ladder filtrations.
  const hollow = { n: 2, simplices: [[0], [1], [2], [0, 1], [1, 2], [0, 2], [0, 1, 2]], lower: [1, 1, 1, 1, 1, 1, 0], upper: [1, 1, 1, 1, 1, 1, 2] };
  const reversed = { ...hollow, simplices: hollow.simplices.map((s) => [...s].reverse()) };
  assert.deepEqual(ladder.intervalApproximation(reversed, { dim: 1 }), ladder.intervalApproximation(hollow, { dim: 1 }));
  assert.deepEqual(ladder.decomposeCL4(reversed, { dim: 1, coeff: 3 }), ladder.decomposeCL4(hollow, { dim: 1, coeff: 3 }));
  // Zigzag faces are cell ids, in any order.
  const tri = (faces) => [
    tda.insertOp(0, [], 0, 0), tda.insertOp(1, [], 0, 0), tda.insertOp(2, [], 0, 0),
    tda.insertOp(3, [0, 1], 1, 1), tda.insertOp(4, [1, 2], 1, 1), tda.insertOp(5, [0, 2], 1, 1),
    tda.insertOp(6, faces, 2, 2), tda.removeOp(6, 3)
  ];
  assert.deepEqual(tda.zigzagPersistence(tri([5, 3, 4])), tda.zigzagPersistence(tri([3, 4, 5])));
});

test('O5: a vertex listed twice in one simplex is a RangeError everywhere', () => {
  const twice = { vertices: [0, 1, 0, 0, 1], offsets: [0, 1, 2, 5], filtrations: [0, 0, 1] };
  assert.throws(() => tda.persistence(twice), { name: 'RangeError', message: 'invalid input: simplex 2 lists the vertex 0 twice; a simplex is a set of distinct vertices' });
  assert.throws(() => tda.volumeOptimalCycles(twice, { dim: 0 }), { name: 'RangeError', message: 'volume_optimal_cycle: simplex has duplicate vertices' });
  assert.throws(() => tda.flatten([{ vertices: [0], filtration: 0 }, { vertices: [1, 1], filtration: 1 }]), {
    name: 'RangeError',
    message: 'simplices[1].vertices lists the vertex 1 twice; a simplex is a set of distinct vertices'
  });
  const bad = { n: 1, simplices: [[0], [1], [0, 0]], lower: [1, 1, 1], upper: [1, 1, 1] };
  assert.throws(() => ladder.intervalApproximation(bad, { dim: 0 }), { name: 'RangeError' });
});
