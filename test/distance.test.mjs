/**
 * Test Suite for Distance Metrics
 *
 * TDD: Tests written FIRST
 *
 * Bottleneck and Wasserstein distances for comparing persistence diagrams
 */

import { test } from 'node:test';
import assert from 'node:assert';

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
  t.todo('Bottleneck distance of identical diagrams = 0');

  // bottleneck(DIAGRAM_A, DIAGRAM_IDENTICAL) should equal 0.0
});

test('computeBottleneckDistance - should compute correct distance', async (t) => {
  t.todo('Validate bottleneck distance computation');

  // Bottleneck = max over all matched pairs of |death_a - death_b|
  // For DIAGRAM_A vs DIAGRAM_B, should be ~0.1
});

test('computeBottleneckDistance - filter by dimension', async (t) => {
  t.todo('Compute bottleneck for specific dimension only');

  // Test cases:
  // 1. dimension = 0 -> only H0 features
  // 2. dimension = 1 -> only H1 features
  // 3. dimension = -1 -> all dimensions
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
