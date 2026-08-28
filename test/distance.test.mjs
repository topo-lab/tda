/**
 * Test Suite for Distance Metrics
 *
 * Bottleneck is the exact `src/geom` implementation. The default Wasserstein path uses Hera
 * optimal transport; explicitly named *Greedy methods retain the former
 * one-sided approximation for differential testing and fallback use.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

// Test persistence diagrams
const DIAGRAM_A = [
  { dimension: 0, birth: 0.0, death: 1.0 },
  { dimension: 1, birth: 0.5, death: 2.0 },
  { dimension: 1, birth: 1.0, death: 1.5 },
];

const DIAGRAM_B = [
  { dimension: 0, birth: 0.0, death: 1.1 },  // Slightly different
  { dimension: 1, birth: 0.6, death: 2.1 },  // Slightly different
  { dimension: 1, birth: 0.9, death: 1.4 },  // Slightly different
];

const DIAGRAM_IDENTICAL = [...DIAGRAM_A];

test('computeBottleneckDistance - identical diagrams should be 0', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const distance = gudhi.computeBottleneckDistance(DIAGRAM_A, DIAGRAM_IDENTICAL);

  assert.strictEqual(distance, 0.0, 'Bottleneck distance of identical diagrams should be 0');

  gudhi.dispose();
});

test('computeBottleneckDistance - should compute correct distance', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const distance = gudhi.computeBottleneckDistance(DIAGRAM_A, DIAGRAM_B);

  // Bottleneck distance is the maximum distance over all matched pairs
  // DIAGRAM_A vs DIAGRAM_B differences:
  // - (0, 1.0) vs (0, 1.1): diff = 0.1
  // - (1, 2.0) vs (1, 2.1): diff = 0.1
  // - (1, 1.5) vs (1, 1.4): diff = 0.1
  // Maximum difference is 0.1 (approx, may vary slightly due to matching)

  assert.ok(distance >= 0.1, `Distance should be >= 0.1, got ${distance}`);
  assert.ok(distance <= 0.2, `Distance should be <= 0.2, got ${distance}`);

  gudhi.dispose();
});

test('computeBottleneckDistance - filter by dimension', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Test dimension 0 (H0 features only)
  const distance0 = gudhi.computeBottleneckDistanceForDimension(DIAGRAM_A, DIAGRAM_B, 0);
  assert.ok(distance0 >= 0, 'Distance for dimension 0 should be non-negative');

  // Test dimension 1 (H1 features only)
  const distance1 = gudhi.computeBottleneckDistanceForDimension(DIAGRAM_A, DIAGRAM_B, 1);
  assert.ok(distance1 >= 0, 'Distance for dimension 1 should be non-negative');

  // Both diagrams have features in both dimensions, so both distances should be positive
  assert.ok(distance0 > 0, 'Should have non-zero distance for dimension 0');
  assert.ok(distance1 > 0, 'Should have non-zero distance for dimension 1');

  gudhi.dispose();
});

test('computeWassersteinDistance - identical diagrams should be 0', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Test 2-Wasserstein
  const distance2 = gudhi.computeWassersteinDistance(DIAGRAM_A, DIAGRAM_IDENTICAL, 2);
  assert.strictEqual(distance2, 0.0, '2-Wasserstein distance of identical diagrams should be 0');

  // Test 1-Wasserstein
  const distance1 = gudhi.computeWassersteinDistance(DIAGRAM_A, DIAGRAM_IDENTICAL, 1);
  assert.strictEqual(distance1, 0.0, '1-Wasserstein distance of identical diagrams should be 0');

  gudhi.dispose();
});

test('computeWassersteinDistance - should compute q-Wasserstein', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Test 1-Wasserstein
  const distance1 = gudhi.computeWassersteinDistance(DIAGRAM_A, DIAGRAM_B, 1);
  assert.ok(distance1 > 0, '1-Wasserstein distance should be positive');
  assert.ok(distance1 < 1.0, `1-Wasserstein distance should be reasonable, got ${distance1}`);

  // Test 2-Wasserstein (most common)
  const distance2 = gudhi.computeWassersteinDistance(DIAGRAM_A, DIAGRAM_B, 2);
  assert.ok(distance2 > 0, '2-Wasserstein distance should be positive');
  assert.ok(distance2 < 1.0, `2-Wasserstein distance should be reasonable, got ${distance2}`);

  // Test that infinity-Wasserstein equals bottleneck
  const distanceInf = gudhi.computeWassersteinDistance(DIAGRAM_A, DIAGRAM_B, Infinity);
  const bottleneck = gudhi.computeBottleneckDistance(DIAGRAM_A, DIAGRAM_B);
  assert.strictEqual(distanceInf, bottleneck, 'Infinity-Wasserstein should equal bottleneck distance');

  gudhi.dispose();
});

test('computeWassersteinDistance - Hera OT preserves the legacy golden on this fixture', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const distance1 = gudhi.computeWassersteinDistance(DIAGRAM_A, DIAGRAM_B, 1);
  const distance2 = gudhi.computeWassersteinDistance(DIAGRAM_A, DIAGRAM_B, 2);
  const greedy1 = gudhi.computeWassersteinDistanceGreedy(DIAGRAM_A, DIAGRAM_B, 1);
  const greedy2 = gudhi.computeWassersteinDistanceGreedy(DIAGRAM_A, DIAGRAM_B, 2);

  // The former goldens happen to describe an already-optimal matching, so the
  // backend change correctly leaves them unchanged.
  assert.ok(Math.abs(distance1 - 0.3) < 1e-12, `Hera 1-W should be 0.3, got ${distance1}`);
  assert.ok(Math.abs(distance2 - Math.sqrt(0.03)) < 1e-12, `Hera 2-W should be sqrt(0.03), got ${distance2}`);
  assert.ok(Math.abs(greedy1 - distance1) < 1e-12);
  assert.ok(Math.abs(greedy2 - distance2) < 1e-12);

  gudhi.dispose();
});

test('Hera OT and greedy Wasserstein differ on the same adversarial diagrams', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Greedy consumes the birth-3 point for the birth-4 bidder first, forcing
  // birth 0 -> birth 5. OT instead matches 4 -> 5 and 0 -> 3.
  const diagram1 = [
    { dimension: 1, birth: 4, death: 100 },
    { dimension: 1, birth: 0, death: 100 },
  ];
  const diagram2 = [
    { dimension: 1, birth: 3, death: 100 },
    { dimension: 1, birth: 5, death: 100 },
  ];

  assert.strictEqual(gudhi.computeWassersteinDistance(diagram1, diagram2, 1), 4);
  assert.strictEqual(gudhi.computeWassersteinDistanceGreedy(diagram1, diagram2, 1), 6);
  assert.ok(Math.abs(gudhi.computeWassersteinDistance(diagram1, diagram2, 2) - Math.sqrt(10)) < 1e-12);
  assert.ok(Math.abs(gudhi.computeWassersteinDistanceGreedy(diagram1, diagram2, 2) - Math.sqrt(26)) < 1e-12);

  assert.strictEqual(gudhi.computeWassersteinDistanceForDimension(diagram1, diagram2, 1, 1), 4);
  assert.strictEqual(gudhi.computeWassersteinDistanceForDimensionGreedy(diagram1, diagram2, 1, 1), 6);

  const bottleneck = gudhi.computeBottleneckDistance(diagram1, diagram2);
  assert.strictEqual(gudhi.computeWassersteinDistanceGreedy(diagram1, diagram2, Infinity), bottleneck);

  gudhi.dispose();
});

test('Wasserstein methods reject q < 1 and cleanly wrap backend errors', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  assert.throws(
    () => gudhi.computeWassersteinDistance(DIAGRAM_A, DIAGRAM_B, 0),
    /Wasserstein exponent q must be at least 1, got 0/
  );
  assert.throws(
    () => gudhi.computeWassersteinDistanceForDimension(DIAGRAM_A, DIAGRAM_B, 1, Number.NaN),
    /Wasserstein exponent q must be at least 1, got NaN/
  );
  assert.throws(
    () => gudhi.computeWassersteinDistanceGreedy(DIAGRAM_A, DIAGRAM_B, 0),
    /Wasserstein exponent q must be at least 1, got 0/
  );
  assert.throws(
    () => gudhi.computeWassersteinDistanceForDimensionGreedy(DIAGRAM_A, DIAGRAM_B, 1, Number.NaN),
    /Wasserstein exponent q must be at least 1, got NaN/
  );

  gudhi.dispose();
});

test('Wasserstein methods require initialization', () => {
  const gudhi = new GudhiPersistentCohomology();
  const calls = [
    () => gudhi.computeWassersteinDistance([], []),
    () => gudhi.computeWassersteinDistanceForDimension([], [], 0),
    () => gudhi.computeWassersteinDistanceGreedy([], []),
    () => gudhi.computeWassersteinDistanceForDimensionGreedy([], [], 0),
  ];

  for (const call of calls) {
    assert.throws(call, /Module not initialized/);
  }
});
