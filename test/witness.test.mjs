/**
 * GUDHI WASM Euclidean Witness Complex Test
 *
 * Tests the *weak* Euclidean witness complex (GUDHI
 * Gudhi::witness_complex::Euclidean_witness_complex), with landmarks chosen
 * via deterministic farthest-point sampling in src/geom/sampling.hpp
 * (GUDHI choose_n_farthest_points, starting_point = 0). There is no WASM
 * export of the sampling helpers themselves; this file is the integration
 * contract for that path. Native numerical checks live in
 * test/native/test_sampling.cpp. Strong witness complex is not implemented.
 *
 * The "right triangle" case below is hand-verified by tracing GUDHI's
 * Witness_complex::add_all_faces_of_dimension recursion directly (see
 * .build_temp/include/gudhi/Witness_complex.h) rather than assumed:
 *
 *   p0 = (0, 0), p1 = (3, 0), p2 = (0, 4)
 *   squared distances: d^2(p0,p1) = 9, d^2(p0,p2) = 16, d^2(p1,p2) = 25
 *
 * With numLandmarks = 3, every point becomes a landmark. GUDHI's
 * choose_n_farthest_points(starting_point=0) selects landmarks in the
 * order: L0 = p0 (seed), then the farthest remaining point from L0, which
 * is p2 (d^2=16 > d^2=9 for p1), so L1 = p2, then L2 = p1 (the only point
 * left). So landmark id 0 = p0, id 1 = p2, id 2 = p1, and:
 *   d^2(L0,L1) = d^2(p0,p2) = 16
 *   d^2(L0,L2) = d^2(p0,p1) = 9
 *   d^2(L1,L2) = d^2(p2,p1) = 25
 *
 * Each witness's sorted (landmark id, squared distance) list:
 *   witness p0 (=L0): L0(0), L2(9), L1(16)
 *   witness p1 (=L2): L2(0), L0(9), L1(25)
 *   witness p2 (=L1): L1(0), L0(16), L2(25)
 *
 * Tracing Witness_complex::create_complex's per-witness recursion:
 * - k=0 (vertices): each landmark self-witnesses at distance 0, so all
 *   three vertices are born at filtration 0 for any max_alpha_square >= 0.
 * - k=1 (edges), witness p0: the recursion's first branch (extending the
 *   nearest landmark, L0, directly to the next-nearest, L2) always costs
 *   0 extra relaxation (norelax_dist2 starts at +inf for that branch), so
 *   edge {L0,L2} = {0,2} is witnessed at filtration 0 unconditionally
 *   (present even when max_alpha_square = 0). The same first-branch
 *   argument from witness p2 (nearest landmark L1, next L0) gives edge
 *   {0,1} = {L0,L1} unconditionally at filtration 0 too.
 *   So edges {0,1} and {0,2} both appear at filtration 0 for ANY
 *   max_alpha_square >= 0.
 * - k=1, edge {1,2} = {L1,L2}: witness p2's sorted list is L1(0), L0(16),
 *   L2(25). Reaching L2 means *skipping* L0 (rank 2), which requires
 *   relaxation = d^2(L2) - d^2(L0) = 25 - 16 = 9. So edge {1,2} is
 *   witnessed at filtration 9, and only appears once max_alpha_square >= 9.
 * - k=2 (triangle {0,1,2}): needs edge {1,2} as a face, so it also
 *   requires max_alpha_square >= 9, at filtration 9 (matching the WASM
 *   output below).
 *
 * This derivation was cross-checked against this module's actual WASM
 * output at max_alpha_square in {0, 5, 9, 9.5, 10, 25, 100} before being
 * written down; all match exactly.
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
    'numLandmarks > numPoints should clamp to numPoints, matching GUDHI choose_n_farthest_points'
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
