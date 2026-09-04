/**
 * Heap-growth regression test.
 *
 * Repeatedly runs an alpha complex + persistence computation and asserts that
 * process memory does not grow without bound. Guards against reintroducing
 * Emscripten vector leaks in the TypeScript wrapper (vectors must be deleted
 * on both success and error paths).
 *
 * Thresholds are deliberately generous: the goal is to catch unbounded
 * per-iteration growth (a leak), not micro-regressions.
 */

import { describe, test, before } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

const FIVE_POINTS = [
  { x: 1, y: -1, z: -1, weight: 4.0 },
  { x: -1, y: 1, z: -1, weight: 4.0 },
  { x: -1, y: -1, z: 1, weight: 4.0 },
  { x: 1, y: 1, z: 1, weight: 4.0 },
  { x: 2, y: 2, z: 2, weight: 1.0 },
];

const WARMUP_ITERATIONS = 50;
const MEASURED_ITERATIONS = 150;
const MAX_GROWTH_BYTES = 64 * 1024 * 1024; // 64 MB across 150 iterations

describe('WASM heap growth under repeated computation', () => {
  let gudhi;

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
  });

  test('repeated alpha complex + persistence does not grow memory unboundedly', () => {
    const runOnce = () => {
      const complex = gudhi.computeWeightedAlphaComplex(FIVE_POINTS);
      const persistence = gudhi.computePersistence(complex.simplices);
      assert.ok(persistence.pairs.length > 0, 'computation should produce persistence pairs');
    };

    // Warm up: let the WASM heap, caches, and JIT reach steady state.
    for (let i = 0; i < WARMUP_ITERATIONS; i++) runOnce();

    if (typeof globalThis.gc === 'function') globalThis.gc();
    const baseline = process.memoryUsage().rss;

    for (let i = 0; i < MEASURED_ITERATIONS; i++) runOnce();

    if (typeof globalThis.gc === 'function') globalThis.gc();
    const growth = process.memoryUsage().rss - baseline;

    assert.ok(
      growth < MAX_GROWTH_BYTES,
      `RSS grew by ${(growth / 1024 / 1024).toFixed(1)} MB over ${MEASURED_ITERATIONS} iterations ` +
        `(limit ${(MAX_GROWTH_BYTES / 1024 / 1024).toFixed(0)} MB) — possible Emscripten vector leak`
    );
  });

  test('repeated cubical persistence does not grow memory unboundedly', () => {
    const width = 16;
    const height = 16;
    const image = Array.from({ length: width * height }, (_, index) => {
      const x = index % width;
      const y = Math.floor(index / width);
      return Math.min(x, y, width - 1 - x, height - 1 - y);
    });
    const runOnce = () => {
      const persistence = gudhi.computeCubicalPersistence2D(image, width, height);
      assert.ok(persistence.pairs.length > 0, 'computation should produce persistence pairs');
    };

    for (let i = 0; i < WARMUP_ITERATIONS; i++) runOnce();

    if (typeof globalThis.gc === 'function') globalThis.gc();
    const baseline = process.memoryUsage().rss;

    for (let i = 0; i < MEASURED_ITERATIONS; i++) runOnce();

    if (typeof globalThis.gc === 'function') globalThis.gc();
    const growth = process.memoryUsage().rss - baseline;

    assert.ok(
      growth < MAX_GROWTH_BYTES,
      `RSS grew by ${(growth / 1024 / 1024).toFixed(1)} MB over ${MEASURED_ITERATIONS} iterations ` +
        `(limit ${(MAX_GROWTH_BYTES / 1024 / 1024).toFixed(0)} MB) — possible cubical vector leak`
    );
  });

  test('repeated vertex cubical persistence does not grow memory unboundedly', () => {
    const width = 16;
    const height = 16;
    const vertices = Float64Array.from(
      { length: width * height },
      (_, index) => ((index * 17 + Math.floor(index / width) * 11) % 23)
    );
    const runOnce = () => {
      const persistence = gudhi.computeCubicalPersistenceFromVertices2D(
        vertices, width, height
      );
      assert.ok(persistence.pairs.length > 0, 'computation should produce persistence pairs');
    };

    for (let i = 0; i < WARMUP_ITERATIONS; i++) runOnce();

    if (typeof globalThis.gc === 'function') globalThis.gc();
    const baseline = process.memoryUsage().rss;

    for (let i = 0; i < MEASURED_ITERATIONS; i++) runOnce();

    if (typeof globalThis.gc === 'function') globalThis.gc();
    const growth = process.memoryUsage().rss - baseline;

    assert.ok(
      growth < MAX_GROWTH_BYTES,
      `RSS grew by ${(growth / 1024 / 1024).toFixed(1)} MB over ${MEASURED_ITERATIONS} iterations ` +
        `(limit ${(MAX_GROWTH_BYTES / 1024 / 1024).toFixed(0)} MB) — possible vertex cubical vector leak`
    );
  });
});
