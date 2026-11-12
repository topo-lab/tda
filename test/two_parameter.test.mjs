/**
 * Two-parameter persistence through the built WASM module:
 * functionRipsPresentation, bifiltrationPresentation, bigradedBetti and
 * fiberedBarcode (rust/tda-core/src/two_parameter). The Rust tests hold the
 * oracles (ranks of boundary matrices for the Hilbert function, the
 * one-parameter reducer on the pushed filtration for the barcodes along
 * lines, on random complexes); these tests check the bridge: worked
 * examples, agreement between the two routes to a presentation, agreement of
 * a line's barcode with ripsPersistence where the two must coincide, and the
 * input checks.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';

import {
  load,
  functionRipsPresentation,
  degreeRipsPresentation,
  bifiltrationPresentation,
  bigradedBetti,
  fiberedBarcode,
  ripsComplex,
  ripsPersistence,
  pointCloud
} from '@topolab/tda';

await load();

function generator(seed) {
  let s = seed >>> 0;
  return () => {
    s = (s + 0x6d2b79f5) >>> 0;
    let t = s;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

const pairsOf = (flat) => {
  const out = [];
  for (let i = 0; i < flat.length; i += 2) out.push([flat[i], flat[i + 1]]);
  return out;
};

test('a square with a late centre: one generator, killed along two routes', () => {
  // Four corners with value 0, the centre with value 1.
  const points = pointCloud([[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0.5]]);
  const p = functionRipsPresentation(points, [0, 0, 0, 0, 1], { degree: 1 });
  assert.equal(p.degree, 1);
  const b = bigradedBetti(p);
  // The square is born at (0, 1) and dies at (0, √2) (its diagonals) and at
  // (1, 1) (the centre fills it at once, its edges being shorter than 1).
  assert.deepEqual(pairsOf(b.b0), [[0, 1]]);
  assert.deepEqual(pairsOf(b.b1), [[1, 1], [0, Math.SQRT2]]);
  assert.deepEqual(pairsOf(b.b2), [[1, Math.SQRT2]]);
  assert.deepEqual([...b.xs], [0, 1]);
  assert.deepEqual([...b.ys], [1, Math.SQRT2]);
  // Dimension 1 at (0, 1) only.
  assert.deepEqual([...b.hilbert], [1, 0, 0, 0]);
  // Up the second axis at function value 0: the square's Rips bar.
  const up = fiberedBarcode(p, { point: [0, 0], angle: 90 });
  assert.deepEqual(pairsOf(up.pairs), [[1, Math.SQRT2]]);
  assert.deepEqual(up.direction, [0, 1]);
  // At function value 1 the centre is there from the start: no bar.
  assert.equal(fiberedBarcode(p, { point: [1, 0], angle: 90 }).pairs.length, 0);
  // Along the first axis at distance 1: born at 0, dead at 1.
  assert.deepEqual(pairsOf(fiberedBarcode(p, { point: [0, 1], direction: [2, 0] }).pairs), [[0, 1]]);
});

test('a vertical line at the largest function value is the Rips barcode', () => {
  const u = generator(11);
  for (const n of [12, 30, 60]) {
    const rows = Array.from({ length: n }, () => [u(), u()]);
    const points = pointCloud(rows);
    const values = Float64Array.from({ length: n }, () => Math.floor(4 * u()));
    for (const degree of [0, 1]) {
      const p = functionRipsPresentation(points, values, { degree });
      const got = pairsOf(fiberedBarcode(p, { point: [3, 0], angle: 90 }).pairs);
      const rips = pairsOf(ripsPersistence(points, { maxDim: degree }).pairs[degree]);
      rips.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
      assert.deepEqual(got, rips, `n = ${n}, degree ${degree}`);
    }
  }
});

test('the complex and the distances give the same module', () => {
  const u = generator(5);
  const n = 14;
  const rows = Array.from({ length: n }, () => [u(), u(), u()]);
  const points = pointCloud(rows);
  const values = Float64Array.from({ length: n }, () => u());
  const distances = new Float64Array(n * n);
  // The explicit bifiltration of the Rips complex up to triangles.
  const complex = ripsComplex(points, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
  const cells = complex.filtrations.length;
  const key = (vertices) => vertices.join(',');
  const index = new Map();
  const dims = new Uint8Array(cells);
  const grades = new Float64Array(2 * cells);
  const offsets = new Uint32Array(cells + 1);
  const facets = [];
  for (let k = 0; k < cells; k++) {
    const vertices = Array.from(complex.vertices.subarray(complex.offsets[k], complex.offsets[k + 1]));
    index.set(key(vertices), k);
    dims[k] = vertices.length - 1;
    grades[2 * k] = Math.max(...vertices.map((v) => values[v]));
    grades[2 * k + 1] = complex.filtrations[k];
    // The matrix holds the engine's own distances (Math.hypot can differ in the last bit).
    if (vertices.length === 2) distances[vertices[0] * n + vertices[1]] = distances[vertices[1] * n + vertices[0]] = complex.filtrations[k];
  }
  for (let k = 0; k < cells; k++) {
    const vertices = Array.from(complex.vertices.subarray(complex.offsets[k], complex.offsets[k + 1]));
    if (vertices.length > 1) for (let j = 0; j < vertices.length; j++) facets.push(index.get(key(vertices.filter((_, i) => i !== j))));
    offsets[k + 1] = facets.length;
  }
  const bifiltration = { dims, grades, offsets, facets: Uint32Array.from(facets) };
  const lines = [{ point: [0.2, 0], angle: 90 }, { point: [0, 0], angle: 30 }, { point: [0.1, 0.2], direction: [1, 3] }];
  for (const degree of [0, 1]) {
    const full = bifiltrationPresentation(bifiltration, { degree });
    for (const fast of [functionRipsPresentation(points, values, { degree }), functionRipsPresentation({ distances }, values, { degree })]) {
      assert.deepEqual(bigradedBetti(fast), bigradedBetti(full));
      assert.deepEqual(fiberedBarcode(fast, lines), fiberedBarcode(full, lines));
    }
  }
});

test('degree 2: the octahedron, and a centre that fills it', () => {
  // The six vertices of an octahedron: a sphere from edge length √2 until the three diagonals of length 2.
  const rows = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];
  const p = functionRipsPresentation(pointCloud(rows), [0, 0, 0, 0, 0, 0], { degree: 2 });
  const b = bigradedBetti(p);
  assert.deepEqual(pairsOf(b.b0), [[0, Math.SQRT2]]);
  assert.deepEqual(pairsOf(b.b1), [[0, 2]]);
  assert.equal(b.b2.length, 0);
  // With the centre at value 1 (distance 1 from every vertex) the sphere is filled from (1, √2) on.
  const q = functionRipsPresentation(pointCloud([...rows, [0, 0, 0]]), [0, 0, 0, 0, 0, 0, 1], { degree: 2 });
  const c = bigradedBetti(q);
  assert.deepEqual(pairsOf(c.b0), [[0, Math.SQRT2]]);
  assert.deepEqual(pairsOf(c.b1), [[1, Math.SQRT2], [0, 2]]);
  assert.deepEqual(pairsOf(c.b2), [[1, 2]]);
  assert.deepEqual(pairsOf(fiberedBarcode(q, { point: [0, 0], angle: 90 }).pairs), [[Math.SQRT2, 2]]);
  assert.equal(fiberedBarcode(q, { point: [1, 0], angle: 90 }).pairs.length, 0);
});

test('degree-Rips: an isolated point joins only at degree 0', () => {
  // A unit square and a far point. The far point has no neighbour within 2.
  const points = pointCloud([[0, 0], [1, 0], [1, 1], [0, 1], [5, 5]]);
  const p0 = degreeRipsPresentation(points, { degree: 0 });
  const b0 = bigradedBetti(p0);
  const at = (x, y) => {
    let ix = -1, iy = -1;
    while (ix + 1 < b0.xs.length && b0.xs[ix + 1] <= x) ix++;
    while (iy + 1 < b0.ys.length && b0.ys[iy + 1] <= y) iy++;
    return ix < 0 || iy < 0 ? 0 : b0.hilbert[iy * b0.xs.length + ix];
  };
  assert.equal(at(0, 0.5), 5);   // five points, no edge
  assert.equal(at(0, 1), 2);     // the square and the far point
  assert.equal(at(-1, 0.5), 0);  // nobody has a neighbour within 0.5
  assert.equal(at(-2, 1), 1);    // degree 2 at scale 1: the square only
  assert.equal(at(-3, 1), 0);
  assert.equal(at(-3, 1.5), 1);  // the diagonals give degree 3
  // H1 of the square at degree 2: born at 1, dead at √2.
  const p1 = degreeRipsPresentation(points, { degree: 1 });
  assert.deepEqual(pairsOf(fiberedBarcode(p1, { point: [-2, 0], angle: 90 }).pairs), [[1, Math.SQRT2]]);
  // The same module from the explicit multicritical bifiltration of two points and an edge.
  const two = degreeRipsPresentation(pointCloud([[0, 0], [3, 0]]), { degree: 0 });
  const explicit = bifiltrationPresentation({
    dims: Uint8Array.of(0, 0, 1),
    gradeOffsets: Uint32Array.of(0, 2, 4, 6),
    grades: Float64Array.of(0, 0, -1, 3, 0, 0, -1, 3, 0, 3, -1, 3),
    offsets: Uint32Array.of(0, 0, 0, 2),
    facets: Uint32Array.of(0, 1)
  }, { degree: 0 });
  assert.deepEqual(bigradedBetti(two), bigradedBetti(explicit));
});

test('several lines in one call, and a presentation that survives structuredClone', () => {
  const points = pointCloud([[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0.5]]);
  const p = structuredClone(functionRipsPresentation(points, [0, 0, 0, 0, 1]));
  const lines = [{ point: [0, 0], angle: 90 }, { point: [1, 0], angle: 90 }, { point: [0, 0], angle: 45 }];
  const all = fiberedBarcode(p, lines);
  assert.equal(all.length, 3);
  lines.forEach((line, i) => assert.deepEqual(all[i], fiberedBarcode(p, line)));
  assert.deepEqual(fiberedBarcode(p, []), []);
});

test('the checks', () => {
  const points = pointCloud([[0, 0], [1, 0], [0, 1]]);
  assert.throws(() => functionRipsPresentation(points, [0, 1]), RangeError);
  assert.throws(() => functionRipsPresentation(points, [0, 1, NaN]), RangeError);
  assert.throws(() => functionRipsPresentation(points, [0, 1, 2], { degree: 1.5 }), RangeError);
  assert.throws(() => functionRipsPresentation(points, [0, 1, 2], { maxEdgeLength: -1 }), RangeError);
  const p = functionRipsPresentation(points, [0, 1, 2], { degree: 0 });
  assert.throws(() => fiberedBarcode(p, { point: [0, 0], direction: [0, 0] }), RangeError);
  assert.throws(() => fiberedBarcode(p, { point: [0, 0], direction: [-1, 1] }), RangeError);
  assert.throws(() => fiberedBarcode(p, { point: [0, 0] }), TypeError);
  assert.throws(() => bigradedBetti({ ...p, rows: Uint32Array.of(99, 99, 99, 99).subarray(0, p.rows.length) }), RangeError);
  // A facet above its cell is refused with the engine's message.
  assert.throws(
    () => bifiltrationPresentation({ dims: Uint8Array.of(0, 0, 1), grades: Float64Array.of(0, 0, 2, 0, 1, 1), offsets: Uint32Array.of(0, 0, 0, 2), facets: Uint32Array.of(0, 1) }),
    { name: 'RangeError', message: 'bifiltration: facet 1 of cell 2 has a larger grade than the cell' }
  );
});
