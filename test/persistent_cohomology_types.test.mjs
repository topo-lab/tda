/**
 * Test Suite for persistent_cohomology_types utility functions
 *
 * Tests pure TypeScript utility functions: lifetime, isEssential,
 * filterPairsByLifetime, groupPairsByDimension, getEssentialFeatures,
 * createPersistenceDiagram
 */

import { describe, test } from 'node:test';
import assert from 'node:assert';
import {
  lifetime,
  isEssential,
  filterPairsByLifetime,
  groupPairsByDimension,
  getEssentialFeatures,
  createPersistenceDiagram
} from '../dist/persistent_cohomology_types.js';

const SAMPLE_PAIRS = [
  { dimension: 0, birth: 0.0, death: 1.0 },     // lifetime = 1.0
  { dimension: 0, birth: 0.0, death: 0.5 },     // lifetime = 0.5
  { dimension: 0, birth: 0.0, death: Infinity }, // essential
  { dimension: 1, birth: 1.0, death: 3.0 },     // lifetime = 2.0
  { dimension: 1, birth: 2.0, death: Infinity }, // essential
  { dimension: 2, birth: 5.0, death: 6.0 },     // lifetime = 1.0
];

describe('lifetime', () => {
  test('computes finite lifetime', () => {
    assert.strictEqual(lifetime({ dimension: 0, birth: 0, death: 1 }), 1);
    assert.strictEqual(lifetime({ dimension: 0, birth: 2, death: 5 }), 3);
    assert.strictEqual(lifetime({ dimension: 0, birth: -4, death: -2 }), 2);
  });

  test('returns Infinity for essential features', () => {
    assert.strictEqual(lifetime({ dimension: 0, birth: 0, death: Infinity }), Infinity);
  });

  test('returns 0 for zero-lifetime pairs', () => {
    assert.strictEqual(lifetime({ dimension: 0, birth: 1, death: 1 }), 0);
  });
});

describe('isEssential', () => {
  test('returns true for infinite death', () => {
    assert.strictEqual(isEssential({ dimension: 0, birth: 0, death: Infinity }), true);
  });

  test('returns false for finite death', () => {
    assert.strictEqual(isEssential({ dimension: 0, birth: 0, death: 1 }), false);
    assert.strictEqual(isEssential({ dimension: 0, birth: 0, death: 0 }), false);
  });
});

describe('filterPairsByLifetime', () => {
  test('min lifetime 0 keeps all pairs', () => {
    const result = filterPairsByLifetime(SAMPLE_PAIRS, 0);
    assert.strictEqual(result.length, SAMPLE_PAIRS.length);
  });

  test('filters short-lived features', () => {
    const result = filterPairsByLifetime(SAMPLE_PAIRS, 0.8);
    // Keeps: lifetime=1.0, essential (Inf), lifetime=2.0, essential (Inf), lifetime=1.0
    // Drops: lifetime=0.5
    assert.strictEqual(result.length, 5);
    assert.ok(result.every(p => p.death === Infinity || (p.death - p.birth) >= 0.8));
  });

  test('large threshold keeps only essentials', () => {
    const result = filterPairsByLifetime(SAMPLE_PAIRS, 100);
    assert.strictEqual(result.length, 2); // only the 2 essential pairs
    assert.ok(result.every(p => p.death === Infinity));
  });

  test('handles empty array', () => {
    const result = filterPairsByLifetime([], 0);
    assert.deepStrictEqual(result, []);
  });
});

describe('groupPairsByDimension', () => {
  test('groups pairs correctly', () => {
    const grouped = groupPairsByDimension(SAMPLE_PAIRS);
    assert.ok(grouped instanceof Map);
    assert.strictEqual(grouped.get(0).length, 3);
    assert.strictEqual(grouped.get(1).length, 2);
    assert.strictEqual(grouped.get(2).length, 1);
  });

  test('handles empty array', () => {
    const grouped = groupPairsByDimension([]);
    assert.strictEqual(grouped.size, 0);
  });

  test('single dimension', () => {
    const pairs = [
      { dimension: 1, birth: 0, death: 1 },
      { dimension: 1, birth: 2, death: 3 },
    ];
    const grouped = groupPairsByDimension(pairs);
    assert.strictEqual(grouped.size, 1);
    assert.strictEqual(grouped.get(1).length, 2);
  });
});

describe('getEssentialFeatures', () => {
  test('extracts essential features', () => {
    const essential = getEssentialFeatures(SAMPLE_PAIRS);
    assert.strictEqual(essential.length, 2);
    assert.ok(essential.every(p => p.death === Infinity));
  });

  test('returns empty for no essentials', () => {
    const pairs = [
      { dimension: 0, birth: 0, death: 1 },
      { dimension: 1, birth: 1, death: 2 },
    ];
    const essential = getEssentialFeatures(pairs);
    assert.strictEqual(essential.length, 0);
  });

  test('handles all essential', () => {
    const pairs = [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 1, birth: 1, death: Infinity },
    ];
    const essential = getEssentialFeatures(pairs);
    assert.strictEqual(essential.length, 2);
  });
});

describe('createPersistenceDiagram', () => {
  test('creates complete diagram', () => {
    const diagram = createPersistenceDiagram(SAMPLE_PAIRS);

    assert.strictEqual(diagram.pairs.length, SAMPLE_PAIRS.length);
    assert.ok(diagram.byDimension instanceof Map);
    assert.strictEqual(diagram.byDimension.get(0).length, 3);
    assert.strictEqual(diagram.byDimension.get(1).length, 2);
    assert.strictEqual(diagram.byDimension.get(2).length, 1);
    assert.strictEqual(diagram.essential.length, 2);
  });

  test('creates diagram from empty pairs', () => {
    const diagram = createPersistenceDiagram([]);
    assert.strictEqual(diagram.pairs.length, 0);
    assert.strictEqual(diagram.byDimension.size, 0);
    assert.strictEqual(diagram.essential.length, 0);
  });
});
