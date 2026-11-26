/**
 * Test Suite for Rips Complex
 *
 * Validates WASM Rips complex implementation against Python GUDHI ground truth
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import * as tda from '@topolab/tda';

const __filename = fileURLToPath(import.meta.url);
const __dirname = dirname(__filename);

await tda.load();

// Load ground truth from Python GUDHI
const groundTruthPath = join(__dirname, 'ground_truth.json');
const groundTruthJSON = await readFile(groundTruthPath, 'utf-8');
const GROUND_TRUTH = JSON.parse(groundTruthJSON);

// Test data: Simple 4-point square from ground truth
const RIPS_DATA = GROUND_TRUTH.rips_complex;
const SQUARE = tda.pointCloud(RIPS_DATA.points);  // 3D points (z=0 for all)

/** The highest simplex dimension of a complex (-1 when empty), read off its offsets. */
function topDimension(complex) {
  let top = -1;
  for (let i = 0; i + 1 < complex.offsets.length; i++) top = Math.max(top, complex.offsets[i + 1] - complex.offsets[i] - 1);
  return top;
}

/** A diagram as `dimension:birth:death` keys, sorted. */
const keys = (D, maxDim = Infinity) =>
  D.pairs.flatMap((p, k) => {
    if (k > maxDim) return [];
    const out = [];
    for (let i = 0; i < p.length; i += 2) out.push(`${k}:${p[i]}:${p[i + 1]}`);
    return out;
  }).sort();

test('ripsComplex - maxEdgeLength 0.5 (only vertices)', () => {
  const result = tda.ripsComplex(SQUARE, { maxEdgeLength: 0.5 });
  const expected = RIPS_DATA.thresholds['0.5'];
  const simplices = tda.materialize(result);

  assert.strictEqual(simplices.length, expected.num_simplices,
    `Should have ${expected.num_simplices} simplices at threshold 0.5`);
  assert.strictEqual(topDimension(result), expected.dimension,
    `Max dimension should be ${expected.dimension}`);

  // All simplices should be vertices (dimension 0)
  const vertices = simplices.filter(s => s.vertices.length === 1);
  assert.strictEqual(vertices.length, 4, 'Should have 4 vertices');
});

test('ripsComplex - maxEdgeLength 1.0 (vertices + edges)', () => {
  const result = tda.ripsComplex(SQUARE, { maxEdgeLength: 1.0 });
  const expected = RIPS_DATA.thresholds['1.0'];
  const simplices = tda.materialize(result);

  assert.strictEqual(simplices.length, expected.num_simplices,
    `Should have ${expected.num_simplices} simplices at threshold 1.0`);
  assert.strictEqual(topDimension(result), expected.dimension,
    `Max dimension should be ${expected.dimension}`);

  // Count edges (dimension 1)
  const edges = simplices.filter(s => s.vertices.length === 2);
  assert.strictEqual(edges.length, 4, 'Should have 4 edges forming square');

  // Validate edge filtrations (all should be 1.0)
  edges.forEach(edge => {
    assert.ok(Math.abs(edge.filtration - 1.0) < 1e-10,
      `Edge filtration should be 1.0, got ${edge.filtration}`);
  });
});

test('ripsComplex - maxEdgeLength 1.5 (with tetrahedron)', () => {
  // Use maxSimplexDim 3 to match Python GUDHI ground truth
  const result = tda.ripsComplex(SQUARE, { maxEdgeLength: 1.5, maxSimplexDim: 3 });
  const expected = RIPS_DATA.thresholds['1.5'];
  const simplices = tda.materialize(result);

  assert.strictEqual(simplices.length, expected.num_simplices,
    `Should have ${expected.num_simplices} simplices at threshold 1.5`);
  assert.strictEqual(topDimension(result), expected.dimension,
    `Max dimension should be ${expected.dimension}`);

  // Count by dimension
  const byDim = {};
  simplices.forEach(s => {
    const dim = s.vertices.length - 1;
    byDim[dim] = (byDim[dim] || 0) + 1;
  });

  assert.strictEqual(byDim[0], 4, 'Should have 4 vertices');
  assert.strictEqual(byDim[1], 6, 'Should have 6 edges (4 square + 2 diagonals)');
  assert.strictEqual(byDim[2], 4, 'Should have 4 triangles');
  assert.strictEqual(byDim[3], 1, 'Should have 1 tetrahedron');
});

test('ripsComplex from a distance matrix - precomputed distances', () => {
  // Manually compute distance matrix for square
  const distances = Float64Array.from([
    0, 1, Math.sqrt(2), 1,
    1, 0, 1, Math.sqrt(2),
    Math.sqrt(2), 1, 0, 1,
    1, Math.sqrt(2), 1, 0
  ]);

  const result = tda.ripsComplex({ distances }, { maxEdgeLength: 1.0, maxSimplexDim: 2 });

  // Should match point cloud version at threshold 1.0
  const expected = RIPS_DATA.thresholds['1.0'];
  assert.strictEqual(result.filtrations.length, expected.num_simplices,
    'Distance matrix version should match point cloud version');
  assert.strictEqual(result.scale, 'edgeLength');
});

test('ripsComplex - maxSimplexDim limit', () => {
  // maxSimplexDim 1: only vertices and edges
  const result = tda.ripsComplex(SQUARE, { maxEdgeLength: 1.5, maxSimplexDim: 1 });

  assert.strictEqual(topDimension(result), 1, 'Should respect maxSimplexDim = 1');

  // Should have no triangles
  const triangles = tda.materialize(result).filter(s => s.vertices.length === 3);
  assert.strictEqual(triangles.length, 0, 'Should have no triangles when maxSimplexDim = 1');
});

test('the point-cloud Rips complex validates its input', () => {
  const pc = (coords, d) => ({ coords: Float64Array.from(coords), d });
  const rips = (points, opts) => tda.ripsComplex(points, opts);

  assert.throws(() => rips(pc([0, 0, 1, 1], 0), { maxEdgeLength: 1 }),
    { name: 'RangeError', message: 'points.d must be an integer from 1 to 4294967295, got 0' });
  assert.throws(() => rips(pc([0, 0, 1], 2), { maxEdgeLength: 1 }),
    { name: 'RangeError', message: 'points.coords must hold a positive whole number of points of 2 coordinates, got length 3' });
  assert.throws(() => rips(pc([0, 0, 1, 1], 2), { maxEdgeLength: 0 }),
    { name: 'RangeError', message: 'maxEdgeLength must be positive, got 0' });
  // NaN used to slip through (no edge was ever <= NaN): refused.
  assert.throws(() => rips(pc([0, 0, 1, 1], 2), { maxEdgeLength: NaN }),
    { name: 'RangeError', message: 'maxEdgeLength must be positive, got NaN' });
  // maxEdgeLength is required.
  assert.throws(() => rips(pc([0, 0, 1, 1], 2), {}),
    { name: 'TypeError', message: 'maxEdgeLength must be a number, got undefined' });
  assert.throws(() => rips(pc([0, 0, 1, 1], 2), { maxEdgeLength: 1, maxSimplexDim: -1 }),
    { name: 'RangeError', message: 'maxSimplexDim must be an integer from 0 to 2147483647, got -1' });
  // A fractional cap used to be truncated by embind: refused.
  assert.throws(() => rips(pc([0, 0, 1, 1], 2), { maxEdgeLength: 1, maxSimplexDim: 1.5 }),
    { name: 'RangeError', message: 'maxSimplexDim must be an integer from 0 to 2147483647, got 1.5' });
  // Coordinates are a Float64Array: a plain array is a TypeError, not a silent conversion.
  assert.throws(() => rips({ coords: [0, 0, 1, 1], d: 2 }, { maxEdgeLength: 1 }),
    { name: 'TypeError', message: 'points.coords must be a Float64Array, got an array; pointCloud(rows) builds a point cloud from one array of numbers per point' });
  // One entry point: the raw flat builder is not part of the API.
  assert.equal(tda.ripsComplexFlat, undefined);
});

test('the distance-matrix Rips complex validates its input', () => {
  const rips = (distances, opts) => tda.ripsComplex({ distances: Float64Array.from(distances) }, opts);

  assert.throws(() => rips([0, 1, 1], { maxEdgeLength: 1 }),
    { name: 'RangeError', message: 'points.distances must hold n × n entries for a positive integer n, got length 3' });
  // A 1 x 1 matrix is one vertex; no point is still refused.
  const single = rips([0], { maxEdgeLength: 1 });
  assert.deepStrictEqual(Array.from(single.vertices), [0]);
  assert.deepStrictEqual(Array.from(single.filtrations), [0]);
  assert.throws(() => rips([], { maxEdgeLength: 1 }),
    { name: 'RangeError', message: 'points.distances must hold n × n entries for a positive integer n, got length 0' });
  assert.throws(() => rips([0, 1, 1, 0], { maxEdgeLength: 0 }),
    { name: 'RangeError', message: 'maxEdgeLength must be positive, got 0' });
  assert.throws(() => rips([0, 1, 1, 0], { maxEdgeLength: 1, maxSimplexDim: -1 }),
    { name: 'RangeError', message: 'maxSimplexDim must be an integer from 0 to 2147483647, got -1' });
  // Negative distances used to be taken (an edge valued below its vertices): the engine refuses them.
  assert.throws(() => rips([0, -1, -1, 0], { maxEdgeLength: 1 }),
    { name: 'RangeError', message: /^points\.distances\[2\] \(row 1, column 0\) must be non-negative or Infinity, got -1$/ });
  assert.throws(() => rips([0, NaN, NaN, 0], { maxEdgeLength: 1 }),
    { name: 'RangeError', message: 'points.distances[1] must not be NaN' });
  assert.throws(() => tda.ripsComplex({ distances: [0, 1, 1, 0] }, { maxEdgeLength: 1 }),
    { name: 'TypeError', message: 'points.distances must be a Float64Array, got an array' });
});

test('ripsPersistence and ripsComplex + persistence - complete pipeline', () => {
  // The complex (maxSimplexDim 2) and its persistence in two calls.
  const complex = tda.ripsComplex(SQUARE, { maxEdgeLength: 1.0, maxSimplexDim: 2 });
  assert.ok(complex.filtrations.length > 0, 'Should compute complex');
  const D = tda.persistence(complex);
  assert.ok(D.pairs.every((p) => p instanceof Float64Array), 'Pairs come back as Float64Arrays');
  const pairs = keys(D);
  assert.ok(pairs.length > 0, 'Should compute persistence');

  // Expected persistence at threshold 1.0 (no triangle exists there yet)
  const expectedPersistence = RIPS_DATA.thresholds['1.0'].persistence;
  assert.strictEqual(pairs.length, expectedPersistence.length,
    'Should match ground truth persistence pair count');
  assert.deepStrictEqual(pairs,
    expectedPersistence.map((p) => `${p.dimension}:${p.birth}:${p.death ?? Infinity}`).sort(),
    'Should match the ground truth pairs');

  // The diagram alone, without a complex (maxDim = maxSimplexDim - 1): the same pairs.
  const rips = tda.ripsPersistence(SQUARE, { maxDim: 1, maxEdgeLength: 1.0 });
  assert.strictEqual(rips.scale, 'edgeLength');
  assert.strictEqual(rips.coeff, 2);
  assert.deepStrictEqual(keys(rips), keys(D, 1));
});
