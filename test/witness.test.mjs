/**
 * Euclidean witness complex
 *
 * Tests the relaxed *weak* Euclidean witness complex (de Silva and Carlsson
 * 2004, relaxed as in Boissonnat, Guibas and Oudot 2009; the definitions are
 * at the top of src/geom/witness_complex.hpp), with landmarks chosen by
 * deterministic farthest-point sampling (src/geom/sampling.hpp: the greedy
 * permutation seeded at index 0, an exact tie to the smallest index). There
 * is no WASM export of the sampling helpers themselves; this file is the
 * integration contract for that path. Native numerical checks live in
 * test/native/test_sampling.cpp. Strong witness complex is not implemented.
 *
 * The "right triangle" case below is derived by hand from the definitions:
 *
 *   p0 = (0, 0), p1 = (3, 0), p2 = (0, 4)
 *   squared distances: d^2(p0,p1) = 9, d^2(p0,p2) = 16, d^2(p1,p2) = 25
 *
 * With numLandmarks = 3, every point becomes a landmark, in the order: L0 =
 * p0 (seed), then the point farthest from L0, p2 (d^2 = 16 > 9), so L1 = p2,
 * then L2 = p1 (the only point left). So landmark id 0 = p0, id 1 = p2,
 * id 2 = p1.
 *
 * A simplex s is a-witnessed by w when D - a <= m, D the largest squared
 * distance from w to s and m the smallest to a landmark outside s; its value
 * for w is D - m when D > m and 0 otherwise, and its value is the smallest
 * over its witnesses, raised to its facets' values.
 *   witness p0: L0 0, L2 9, L1 16      witness p1: L2 0, L0 9, L1 25
 *   witness p2: L1 0, L0 16, L2 25
 * - vertices: each landmark is its own witness (D = 0), value 0.
 * - edge {0,2} = {L0,L2}, witness p0: D = 9, m = 16, value 0.
 * - edge {0,1} = {L0,L1}, witness p2: D = 16, m = 25, value 0.
 *   So edges {0,1} and {0,2} both appear at filtration 0 for ANY
 *   max_alpha_square >= 0.
 * - edge {1,2} = {L1,L2}: witness p2 gives D - m = 25 - 16 = 9, p1 gives
 *   25 - 9 = 16, p0 gives 16 - 0 = 16; the value is 9, and the edge appears
 *   only once max_alpha_square >= 9.
 * - triangle {0,1,2}: no landmark outside it (m = +inf), so 0 for every
 *   witness, raised to its facets' largest value: 9, present from
 *   max_alpha_square >= 9.
 *
 * This derivation was cross-checked against this module's actual WASM
 * output at max_alpha_square in {0, 5, 9, 9.5, 10, 25, 100}; all match
 * exactly.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

function summarize(result) {
  const byKey = new Map();
  for (const s of materialize(result)) {
    const key = [...s.vertices].sort((a, b) => a - b).join(',');
    byKey.set(key, s.filtration);
  }
  return byKey;
}

test('computeEuclideanWitnessComplex - hand-verified right triangle, below edge threshold', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 3, 0, 0, 4]; // p0, p1, p2
  const result = gudhi.computeEuclideanWitnessComplex(points, 2, 3, 5.0, 3);
  const byKey = summarize(result);

  console.log('Triangle @ alpha^2=5:', [...byKey.entries()]);

  // All three vertices born at filtration 0 (self-witnessed).
  assert.strictEqual(byKey.get('0'), 0);
  assert.strictEqual(byKey.get('1'), 0);
  assert.strictEqual(byKey.get('2'), 0);

  // Edges {0,1} and {0,2} are unconditionally witnessed at filtration 0.
  assert.strictEqual(byKey.get('0,1'), 0);
  assert.strictEqual(byKey.get('0,2'), 0);

  // Edge {1,2} needs alpha^2 >= 9; at alpha^2=5 it must be absent, and so
  // must the triangle that depends on it.
  assert.strictEqual(byKey.has('1,2'), false, 'edge {1,2} needs alpha^2 >= 9');
  assert.strictEqual(byKey.has('0,1,2'), false, 'triangle needs edge {1,2}');

  assert.strictEqual(materialize(result).length, 5, '3 vertices + 2 edges only');

  gudhi.dispose();
});

test('computeEuclideanWitnessComplex - hand-verified right triangle, at/above edge threshold', async () => {
  for (const alpha2 of [9, 9.5, 25, 100]) {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const points = [0, 0, 3, 0, 0, 4]; // p0, p1, p2
    const result = gudhi.computeEuclideanWitnessComplex(points, 2, 3, alpha2, 3);
    const byKey = summarize(result);

    assert.strictEqual(byKey.get('1,2'), 9, `edge {1,2} filtration at alpha^2=${alpha2}`);
    assert.strictEqual(byKey.get('0,1,2'), 9, `triangle filtration at alpha^2=${alpha2}`);
    assert.strictEqual(materialize(result).length, 7, '3 vertices + 3 edges + 1 triangle');

    gudhi.dispose();
  }
});

test('computeEuclideanWitnessComplex - maxSimplexDimension caps output dimension', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 3, 0, 0, 4];
  // alpha^2=100 is large enough for the triangle, but capping
  // maxSimplexDimension at 1 must suppress it.
  const result = gudhi.computeEuclideanWitnessComplex(points, 2, 3, 100, 1);
  const byKey = summarize(result);

  assert.strictEqual(byKey.has('0,1,2'), false, 'triangle suppressed by maxSimplexDimension=1');
  assert.strictEqual(byKey.get('1,2'), 9, 'edges still present up to the cap');
  assert.strictEqual(materialize(result).length, 6, '3 vertices + 3 edges, no triangle');

  gudhi.dispose();
});

test('computeEuclideanWitnessComplex - full complex on a unit square with generous relaxation', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Unit square; max squared distance between any two corners is 2
  // (diagonal). alpha^2=4 is generous enough to witness every subset.
  const points = [0, 0, 1, 0, 1, 1, 0, 1];
  const result = gudhi.computeEuclideanWitnessComplex(points, 2, 4, 4.0, 3);

  const counts = { 0: 0, 1: 0, 2: 0, 3: 0 };
  for (const s of materialize(result)) {
    const dim = s.vertices.length - 1;
    counts[dim] = (counts[dim] || 0) + 1;
  }

  // 4 landmarks -> 2^4 - 1 = 15 non-empty subsets when fully relaxed.
  assert.strictEqual(materialize(result).length, 15);
  assert.strictEqual(counts[0], 4, '4 vertices');
  assert.strictEqual(counts[1], 6, '6 edges (complete graph K4)');
  assert.strictEqual(counts[2], 4, '4 triangles');
  assert.strictEqual(counts[3], 1, '1 tetrahedron (full 4-landmark simplex)');

  gudhi.dispose();
});

test('computeEuclideanWitnessComplex - deterministic landmark selection', async () => {
  const points = [0, 0, 3, 0, 0, 4, 5, 5, -2, 3];

  const gudhi1 = new GudhiPersistentCohomology();
  await gudhi1.initialize();
  const first = gudhi1.computeEuclideanWitnessComplex(points, 2, 3, 20, 3);
  gudhi1.dispose();

  const gudhi2 = new GudhiPersistentCohomology();
  await gudhi2.initialize();
  const second = gudhi2.computeEuclideanWitnessComplex(points, 2, 3, 20, 3);
  gudhi2.dispose();

  assert.deepStrictEqual(
    summarize(first),
    summarize(second),
    'farthest-point sampling with a fixed starting index must be reproducible'
  );
});

test('computeEuclideanWitnessComplex - numLandmarks clamped to point count', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 10, 0]; // 2 points, 2D

  const requestedTooMany = gudhi.computeEuclideanWitnessComplex(points, 2, 5, 100, 3);
  const exact = gudhi.computeEuclideanWitnessComplex(points, 2, 2, 100, 3);

  assert.deepStrictEqual(
    summarize(requestedTooMany),
    summarize(exact),
    'numLandmarks > numPoints should clamp to numPoints'
  );
  assert.strictEqual(materialize(requestedTooMany).length, 3, '2 vertices + 1 edge, no phantom landmarks');

  gudhi.dispose();
});

test('computeEuclideanWitnessComplex - dimension validation', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 1, 1];

  assert.throws(
    () => gudhi.computeEuclideanWitnessComplex(points, 0, 1, 1.0, 2),
    /Dimension must be positive/,
    'Should reject dimension = 0'
  );

  assert.throws(
    () => gudhi.computeEuclideanWitnessComplex(points, -1, 1, 1.0, 2),
    /Dimension must be positive/,
    'Should reject negative dimension'
  );

  gudhi.dispose();
});

test('computeEuclideanWitnessComplex - points length validation', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 1]; // Length 3, dimension 2 = invalid

  assert.throws(
    () => gudhi.computeEuclideanWitnessComplex([], 2, 1, 1.0, 2),
    /Need at least 1 point/,
    'Should reject an empty point cloud'
  );

  assert.throws(
    () => gudhi.computeEuclideanWitnessComplex(points, 2, 1, 1.0, 2),
    /Points.*length.*must be multiple of dimension/,
    'Should reject mismatched points/dimension'
  );

  gudhi.dispose();
});

test('computeEuclideanWitnessComplex - numLandmarks validation', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 1, 1];

  assert.throws(
    () => gudhi.computeEuclideanWitnessComplex(points, 2, 0, 1.0, 2),
    /numLandmarks must be at least 1/,
    'Should reject numLandmarks = 0'
  );

  assert.throws(
    () => gudhi.computeEuclideanWitnessComplex(points, 2, -1, 1.0, 2),
    /numLandmarks must be at least 1/,
    'Should reject negative numLandmarks'
  );

  gudhi.dispose();
});

test('computeEuclideanWitnessComplex - maxAlphaSquare validation', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 1, 1];

  assert.throws(
    () => gudhi.computeEuclideanWitnessComplex(points, 2, 1, -1.0, 2),
    /maxAlphaSquare must be non-negative/,
    'Should reject negative maxAlphaSquare'
  );

  gudhi.dispose();
});

test('computeEuclideanWitnessComplex - maxSimplexDimension validation', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 1, 1];

  assert.throws(
    () => gudhi.computeEuclideanWitnessComplex(points, 2, 1, 1.0, -1),
    /maxSimplexDimension must be non-negative/,
    'Should reject negative maxSimplexDimension'
  );

  gudhi.dispose();
});
