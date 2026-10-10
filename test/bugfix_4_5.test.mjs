/**
 * Regression tests for issues #4 and #5.
 *
 * #4: computeRipsComplex ignored maxSimplexDimension=0 — a falsy-zero gap in
 *     the C++ Rips reimplementation inserted edges unconditionally, so 0
 *     behaved like 1. maxSimplexDimension=0 must return vertices only.
 * #5: computePersistenceLandscape is 1-indexed; level=0 used to return silent
 *     zeros. The wrapper now throws on level < 1, and 1-indexing is documented.
 */

import { describe, test, before } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, materialize, flatComplexStats } from '../dist/persistent_cohomology.js';

// Triangle with all edges short enough to connect at maxEdgeLength >= 1.5
const TRIANGLE_2D = [0, 0, 1, 0, 0, 1];

describe('issue #4: computeRipsComplex respects maxSimplexDimension=0', () => {
  let gudhi;

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
  });

  test('maxSimplexDimension=0 returns vertices only', () => {
    const result = gudhi.computeRipsComplex(TRIANGLE_2D, 2, 1.5, 0);
    const simplices = materialize(result);
    const sizes = simplices.map(s => s.vertices.length);
    assert.ok(sizes.every(n => n === 1), `expected only vertices, got sizes ${sizes}`);
    assert.strictEqual(simplices.length, 3, 'three vertices');
    assert.strictEqual(flatComplexStats(result).dimension, 0, 'complex dimension is 0');
  });

  test('maxSimplexDimension=1 still includes edges (no regression)', () => {
    const simplices = materialize(gudhi.computeRipsComplex(TRIANGLE_2D, 2, 1.5, 1));
    const edges = simplices.filter(s => s.vertices.length === 2);
    assert.strictEqual(edges.length, 3, 'three edges at dim 1');
    const triangles = simplices.filter(s => s.vertices.length === 3);
    assert.strictEqual(triangles.length, 0, 'no triangles at dim 1');
  });

  test('maxSimplexDimension=2 includes the filled triangle', () => {
    const simplices = materialize(gudhi.computeRipsComplex(TRIANGLE_2D, 2, 1.5, 2));
    const triangles = simplices.filter(s => s.vertices.length === 3);
    assert.strictEqual(triangles.length, 1, 'one triangle at dim 2');
  });
});

describe('issue #5: persistence landscape level is 1-indexed', () => {
  let gudhi;
  const pairs = [{ dimension: 1, birth: 0.2, death: 1.0 }];
  const evalPoints = [0, 0.3, 0.6, 0.9, 1.2];

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
  });

  test('level=0 throws instead of returning silent zeros', () => {
    assert.throws(
      () => gudhi.computePersistenceLandscape(pairs, 0, evalPoints),
      /level must be at least 1/i
    );
  });

  test('negative level throws', () => {
    assert.throws(
      () => gudhi.computePersistenceLandscape(pairs, -1, evalPoints),
      /level must be at least 1/i
    );
  });

  test('level=1 returns a non-zero tent function', () => {
    const result = gudhi.computePersistenceLandscape(pairs, 1, evalPoints);
    assert.strictEqual(result.length, evalPoints.length);
    assert.ok(result.some(v => v > 0), `expected a non-zero tent, got ${result}`);
  });
});
