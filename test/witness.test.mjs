/**
 * Euclidean witness complex
 *
 * Tests the relaxed *weak* Euclidean witness complex (de Silva and Carlsson
 * 2004, relaxed as in Boissonnat, Guibas and Oudot 2009; the definitions are
 * at the top of rust/tda-core/src/geometry/witness.rs), with landmarks chosen
 * by deterministic farthest-point sampling
 * (rust/tda-core/src/geometry/sampling.rs: the greedy permutation seeded at
 * index 0, an exact tie to the smallest index). There is no WASM export of
 * the sampling helpers themselves; this file is the integration contract for
 * that path. The numerical checks of the C++
 * archive/cpp:test/native/test_sampling.cpp (on the branch archive/cpp) are
 * ported in rust/tda-core/tests/geometry_witness_properties.rs. Strong
 * witness complex is not implemented.
 *
 * The "right triangle" case below is derived by hand from the definitions:
 *
 *   p0 = (0, 0), p1 = (3, 0), p2 = (0, 4)
 *   squared distances: d^2(p0,p1) = 9, d^2(p0,p2) = 16, d^2(p1,p2) = 25
 *
 * With landmarks = 3, every point becomes a landmark, in the order: L0 =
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
 *   maxSquaredRelaxation >= 0.
 * - edge {1,2} = {L1,L2}: witness p2 gives D - m = 25 - 16 = 9, p1 gives
 *   25 - 9 = 16, p0 gives 16 - 0 = 16; the value is 9, and the edge appears
 *   only once maxSquaredRelaxation >= 9.
 * - triangle {0,1,2}: no landmark outside it (m = +inf), so 0 for every
 *   witness, raised to its facets' largest value: 9, present from
 *   maxSquaredRelaxation >= 9.
 *
 * This derivation was cross-checked against this module's actual WASM
 * output at maxSquaredRelaxation in {0, 5, 9, 9.5, 10, 25, 100}; all match
 * exactly.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { load, unload, witnessComplex, materialize } from '@topolab/tda-wasm';

await load();

/** The 0.2 argument list (flat points, dimension, landmarks, relaxation, simplex cap) as a 0.3 call. */
const witness = (points, d, landmarks, maxSquaredRelaxation, maxSimplexDim) =>
  witnessComplex({ coords: Float64Array.from(points), d }, { landmarks, maxSquaredRelaxation, maxSimplexDim });

function summarize(result) {
  const byKey = new Map();
  for (const s of materialize(result)) {
    const key = [...s.vertices].sort((a, b) => a - b).join(',');
    byKey.set(key, s.filtration);
  }
  return byKey;
}

test('witnessComplex - hand-verified right triangle, below edge threshold', () => {
  const points = [0, 0, 3, 0, 0, 4]; // p0, p1, p2
  const result = witness(points, 2, 3, 5.0, 3);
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
});

test('witnessComplex - hand-verified right triangle, at/above edge threshold', () => {
  for (const alpha2 of [9, 9.5, 25, 100]) {

    const points = [0, 0, 3, 0, 0, 4]; // p0, p1, p2
    const result = witness(points, 2, 3, alpha2, 3);
    const byKey = summarize(result);

    assert.strictEqual(byKey.get('1,2'), 9, `edge {1,2} filtration at alpha^2=${alpha2}`);
    assert.strictEqual(byKey.get('0,1,2'), 9, `triangle filtration at alpha^2=${alpha2}`);
    assert.strictEqual(materialize(result).length, 7, '3 vertices + 3 edges + 1 triangle');
  }
});

test('witnessComplex - maxSimplexDim caps output dimension', () => {
  const points = [0, 0, 3, 0, 0, 4];
  // alpha^2=100 is large enough for the triangle, but capping
  // maxSimplexDim at 1 must suppress it.
  const result = witness(points, 2, 3, 100, 1);
  const byKey = summarize(result);

  assert.strictEqual(byKey.has('0,1,2'), false, 'triangle suppressed by maxSimplexDim=1');
  assert.strictEqual(byKey.get('1,2'), 9, 'edges still present up to the cap');
  assert.strictEqual(materialize(result).length, 6, '3 vertices + 3 edges, no triangle');
});

test('witnessComplex - full complex on a unit square with generous relaxation', () => {

  // Unit square; max squared distance between any two corners is 2
  // (diagonal). alpha^2=4 is generous enough to witness every subset.
  const points = [0, 0, 1, 0, 1, 1, 0, 1];
  const result = witness(points, 2, 4, 4.0, 3);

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
});

test('witnessComplex - deterministic landmark selection', async () => {
  const points = [0, 0, 3, 0, 0, 4, 5, 5, -2, 3];

  // two module instances: the call, an unload, a fresh load, the call again
  const first = witness(points, 2, 3, 20, 3);
  unload();
  await load();
  const second = witness(points, 2, 3, 20, 3);

  assert.deepStrictEqual(
    summarize(first),
    summarize(second),
    'farthest-point sampling with a fixed starting index must be reproducible'
  );
});

test('witnessComplex - landmarks clamped to point count', () => {
  const points = [0, 0, 10, 0]; // 2 points, 2D

  const requestedTooMany = witness(points, 2, 5, 100, 3);
  const exact = witness(points, 2, 2, 100, 3);

  assert.deepStrictEqual(
    summarize(requestedTooMany),
    summarize(exact),
    'landmarks > number of points should clamp to the number of points'
  );
  assert.strictEqual(materialize(requestedTooMany).length, 3, '2 vertices + 1 edge, no phantom landmarks');
});

test('witnessComplex - dimension validation', () => {
  const points = [0, 0, 1, 1];

  assert.throws(
    () => witness(points, 0, 1, 1.0, 2),
    { name: 'RangeError', message: 'points.d must be an integer from 1 to 4294967295, got 0' },
    'Should reject dimension = 0'
  );

  assert.throws(
    () => witness(points, -1, 1, 1.0, 2),
    { name: 'RangeError', message: 'points.d must be an integer from 1 to 4294967295, got -1' },
    'Should reject negative dimension'
  );
});

test('witnessComplex - points length validation', () => {
  const points = [0, 0, 1]; // Length 3, dimension 2 = invalid

  assert.throws(
    () => witness([], 2, 1, 1.0, 2),
    { name: 'RangeError', message: 'points.coords must hold a positive whole number of points of 2 coordinates, got length 0' },
    'Should reject an empty point cloud'
  );

  assert.throws(
    () => witness(points, 2, 1, 1.0, 2),
    { name: 'RangeError', message: 'points.coords must hold a positive whole number of points of 2 coordinates, got length 3' },
    'Should reject mismatched points/dimension'
  );
});

test('witnessComplex - landmarks validation', () => {
  const points = [0, 0, 1, 1];

  assert.throws(
    () => witness(points, 2, 0, 1.0, 2),
    { name: 'RangeError', message: 'landmarks must be an integer from 1 to 2147483647, got 0' },
    'Should reject landmarks = 0'
  );

  assert.throws(
    () => witness(points, 2, -1, 1.0, 2),
    { name: 'RangeError', message: 'landmarks must be an integer from 1 to 2147483647, got -1' },
    'Should reject negative landmarks'
  );
});

test('witnessComplex - maxSquaredRelaxation validation', () => {
  const points = [0, 0, 1, 1];

  assert.throws(
    () => witness(points, 2, 1, -1.0, 2),
    { name: 'RangeError', message: 'maxSquaredRelaxation must be non-negative, got -1' },
    'Should reject negative maxSquaredRelaxation'
  );
});

test('witnessComplex - maxSimplexDim validation', () => {
  const points = [0, 0, 1, 1];

  assert.throws(
    () => witness(points, 2, 1, 1.0, -1),
    { name: 'RangeError', message: 'maxSimplexDim must be an integer from 0 to 2147483647, got -1' },
    'Should reject negative maxSimplexDim'
  );
});
