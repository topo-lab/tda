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
import { GudhiPersistentCohomology, materialize, flatComplexStats } from '../dist/persistent_cohomology.js';

const __filename = fileURLToPath(import.meta.url);
const __dirname = dirname(__filename);

// Load ground truth from Python GUDHI
const groundTruthPath = join(__dirname, 'ground_truth.json');
const groundTruthJSON = await readFile(groundTruthPath, 'utf-8');
const GROUND_TRUTH = JSON.parse(groundTruthJSON);

// Test data: Simple 4-point square from ground truth
const RIPS_DATA = GROUND_TRUTH.rips_complex;
const SQUARE_POINTS_2D = RIPS_DATA.points.flat();  // Flatten [[0,0,0], [1,0,0], ...] -> [0,0,0,1,0,0,...]
const DIMENSION = 3;  // 3D points (z=0 for all)

function normalizedSimplices(result) {
  return materialize(result)
    .map((simplex) => ({
      vertices: [...simplex.vertices].sort((a, b) => a - b),
      filtration: simplex.filtration
    }))
    .sort((lhs, rhs) =>
      lhs.filtration - rhs.filtration ||
      lhs.vertices.length - rhs.vertices.length ||
      lhs.vertices.join(',').localeCompare(rhs.vertices.join(',')));
}

test('computeRipsComplex - threshold 0.5 (only vertices)', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const result = gudhi.computeRipsComplex(SQUARE_POINTS_2D, DIMENSION, 0.5);
  const expected = RIPS_DATA.thresholds['0.5'];
  const simplices = materialize(result);

  assert.strictEqual(simplices.length, expected.num_simplices,
    `Should have ${expected.num_simplices} simplices at threshold 0.5`);
  assert.strictEqual(flatComplexStats(result).dimension, expected.dimension,
    `Max dimension should be ${expected.dimension}`);

  // All simplices should be vertices (dimension 0)
  const vertices = simplices.filter(s => s.vertices.length === 1);
  assert.strictEqual(vertices.length, 4, 'Should have 4 vertices');

  gudhi.dispose();
});

test('computeRipsComplex - threshold 1.0 (vertices + edges)', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const result = gudhi.computeRipsComplex(SQUARE_POINTS_2D, DIMENSION, 1.0);
  const expected = RIPS_DATA.thresholds['1.0'];
  const simplices = materialize(result);

  assert.strictEqual(simplices.length, expected.num_simplices,
    `Should have ${expected.num_simplices} simplices at threshold 1.0`);
  assert.strictEqual(flatComplexStats(result).dimension, expected.dimension,
    `Max dimension should be ${expected.dimension}`);

  // Count edges (dimension 1)
  const edges = simplices.filter(s => s.vertices.length === 2);
  assert.strictEqual(edges.length, 4, 'Should have 4 edges forming square');

  // Validate edge filtrations (all should be 1.0)
  edges.forEach(edge => {
    assert.ok(Math.abs(edge.filtration - 1.0) < 1e-10,
      `Edge filtration should be 1.0, got ${edge.filtration}`);
  });

  gudhi.dispose();
});

test('computeRipsComplex - threshold 1.5 (with tetrahedron)', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Use max_simplex_dimension=3 to match Python GUDHI ground truth
  const result = gudhi.computeRipsComplex(SQUARE_POINTS_2D, DIMENSION, 1.5, 3);
  const expected = RIPS_DATA.thresholds['1.5'];
  const simplices = materialize(result);

  assert.strictEqual(simplices.length, expected.num_simplices,
    `Should have ${expected.num_simplices} simplices at threshold 1.5`);
  assert.strictEqual(flatComplexStats(result).dimension, expected.dimension,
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

  gudhi.dispose();
});

test('computeRipsComplexFromDistanceMatrix - precomputed distances', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Manually compute distance matrix for square
  const numPoints = 4;
  const distanceMatrix = [
    0, 1, Math.sqrt(2), 1,
    1, 0, 1, Math.sqrt(2),
    Math.sqrt(2), 1, 0, 1,
    1, Math.sqrt(2), 1, 0
  ];

  const result = gudhi.computeRipsComplexFromDistanceMatrix(
    distanceMatrix,
    numPoints,
    1.0,
    2
  );

  // Should match point cloud version at threshold 1.0
  const expected = RIPS_DATA.thresholds['1.0'];
  assert.strictEqual(result.filtrations.length, expected.num_simplices,
    'Distance matrix version should match point cloud version');

  gudhi.dispose();
});

test('computeRipsComplex - max dimension limit', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Test max_dim = 1 (only vertices and edges)
  const result = gudhi.computeRipsComplex(SQUARE_POINTS_2D, DIMENSION, 1.5, 1);

  assert.strictEqual(flatComplexStats(result).dimension, 1, 'Should respect max dimension = 1');

  // Should have no triangles
  const triangles = materialize(result).filter(s => s.vertices.length === 3);
  assert.strictEqual(triangles.length, 0, 'Should have no triangles when max_dim=1');

  gudhi.dispose();
});

test('the point-cloud Rips complex validates its input', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // computeRipsComplexFlat was merged into computeRipsComplex (typed arrays
  // are its only result now); the plain array and the Float64Array take the
  // same checks.
  for (const method of [
    (p, ...rest) => gudhi.computeRipsComplex(p, ...rest),
    (p, ...rest) => gudhi.computeRipsComplex(Float64Array.from(p), ...rest)
  ]) {
    assert.throws(() => method([0, 0, 1, 1], 0, 1), /Dimension must be a positive integer/);
    assert.throws(() => method([0, 0, 1], 2, 1), /multiple of dimension/);
    assert.throws(() => method([0, 0, 1, 1], 2, 0), /Max edge length must be positive/);
    // NaN used to slip through (no edge was ever <= NaN): now refused.
    assert.throws(() => method([0, 0, 1, 1], 2, NaN), /Max edge length must be positive/);
    assert.throws(
      () => method([0, 0, 1, 1], 2, 1, -1),
      /Max simplex dimension must be a non-negative integer/
    );
    // A fractional cap used to be truncated by embind: now refused.
    assert.throws(
      () => method([0, 0, 1, 1], 2, 1, 1.5),
      /Max simplex dimension must be a non-negative integer/
    );
  }
  assert.equal(typeof gudhi.computeRipsComplexFlat, 'undefined');

  gudhi.dispose();
});

test('the distance-matrix Rips complex validates its input', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  for (const method of [
    gudhi.computeRipsComplexFromDistanceMatrix.bind(gudhi)
  ]) {
    assert.throws(() => method([0, 1, 1], 2, 1), /must equal numPoints\^2/);
    // A 1 x 1 matrix is one vertex now (it used to need 2 points); no point is still refused.
    const single = method([0], 1, 1);
    assert.deepStrictEqual(Array.from(single.vertices), [0]);
    assert.deepStrictEqual(Array.from(single.filtrations), [0]);
    assert.throws(() => method([], 0, 1), /at least 1 point/);
    assert.throws(() => method([0, 1, 1, 0], 2, 0), /Max edge length must be positive/);
    assert.throws(
      () => method([0, 1, 1, 0], 2, 1, -1),
      /Max simplex dimension must be a non-negative integer/
    );
    // Negative distances used to be taken (an edge valued below its vertices): now refused.
    assert.throws(() => method([0, -1, -1, 0], 2, 1), /non-negative/);
  }

  gudhi.dispose();
});

test('computeRipsPipeline and computeRipsPersistence - complete pipeline', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // The complex and its persistence in one call.
  const result = gudhi.computeRipsPipeline(SQUARE_POINTS_2D, DIMENSION, 1.0, 2, 2, { withSimplices: true });
  assert.ok(result.complex.filtrations.length > 0, 'Should compute complex');
  assert.ok(result.pairs instanceof Float64Array, 'Pairs come back as a Float64Array');
  const pairs = materialize(result.pairs);
  assert.ok(pairs.length > 0, 'Should compute persistence');

  // Expected persistence at threshold 1.0 (no triangle exists there yet)
  const expectedPersistence = RIPS_DATA.thresholds['1.0'].persistence;
  assert.strictEqual(pairs.length, expectedPersistence.length,
    'Should match ground truth persistence pair count');

  // The diagram alone, without a complex: the same pairs.
  const rips = gudhi.computeRipsPersistence(SQUARE_POINTS_2D, DIMENSION, 1, 1.0);
  const key = (p) => `${p.dimension}:${p.birth}:${p.death}`;
  assert.deepStrictEqual(materialize(rips).map(key).sort(), pairs.map(key).sort());

  gudhi.dispose();
});
