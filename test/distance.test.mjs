/**
 * Test Suite for Distance Metrics
 *
 * TDD: Tests written FIRST
 *
 * Bottleneck and Wasserstein distances for comparing persistence diagrams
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
  t.todo('Wasserstein distance of identical diagrams = 0');
});

test('computeWassersteinDistance - should compute q-Wasserstein', async (t) => {
  t.todo('Validate Wasserstein distance for different q values');

  // Test cases:
  // 1. q = 1 -> 1-Wasserstein
  // 2. q = 2 -> 2-Wasserstein (most common)
  // 3. q = Infinity -> Bottleneck
});

test('computeWassersteinDistance - matches GUDHI implementation', async (t) => {
  t.todo('Validate against Python GUDHI Wasserstein');
});
