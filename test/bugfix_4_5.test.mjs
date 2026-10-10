/**
 * Regression tests for issues #4 and #5.
 *
 * #4: computeRipsComplex ignored maxSimplexDimension=0 — a falsy-zero gap in
 *     the C++ Rips reimplementation inserted edges unconditionally, so 0
 *     behaved like 1. ripsComplex with maxSimplexDim 0 must return vertices only.
 * #5: computePersistenceLandscape was 1-indexed; level=0 used to return silent
 *     zeros. persistenceLandscape now takes the number of layers (at least 1)
 *     and returns λ_1 … λ_layers, layer k − 1 being the old level k; 0 or a
 *     negative count is refused.
 */

import { describe, test } from 'node:test';
import assert from 'node:assert';
import * as tda from '@topolab/tda-wasm';

await tda.load();

// Triangle with all edges short enough to connect at maxEdgeLength >= 1.5
const TRIANGLE_2D = { coords: Float64Array.from([0, 0, 1, 0, 0, 1]), d: 2 };

/** The highest simplex dimension of a complex, read off its offsets. */
function topDimension(complex) {
  let top = -1;
  for (let i = 0; i + 1 < complex.offsets.length; i++) top = Math.max(top, complex.offsets[i + 1] - complex.offsets[i] - 1);
  return top;
}

describe('issue #4: ripsComplex respects maxSimplexDim 0', () => {
  test('maxSimplexDim 0 returns vertices only', () => {
    const result = tda.ripsComplex(TRIANGLE_2D, { maxEdgeLength: 1.5, maxSimplexDim: 0 });
    const simplices = tda.materialize(result);
    const sizes = simplices.map(s => s.vertices.length);
    assert.ok(sizes.every(n => n === 1), `expected only vertices, got sizes ${sizes}`);
    assert.strictEqual(simplices.length, 3, 'three vertices');
    assert.strictEqual(topDimension(result), 0, 'complex dimension is 0');
  });

  test('maxSimplexDim 1 still includes edges (no regression)', () => {
    const simplices = tda.materialize(tda.ripsComplex(TRIANGLE_2D, { maxEdgeLength: 1.5, maxSimplexDim: 1 }));
    const edges = simplices.filter(s => s.vertices.length === 2);
    assert.strictEqual(edges.length, 3, 'three edges at dim 1');
    const triangles = simplices.filter(s => s.vertices.length === 3);
    assert.strictEqual(triangles.length, 0, 'no triangles at dim 1');
  });

  test('maxSimplexDim 2 includes the filled triangle', () => {
    const simplices = tda.materialize(tda.ripsComplex(TRIANGLE_2D, { maxEdgeLength: 1.5, maxSimplexDim: 2 }));
    const triangles = simplices.filter(s => s.vertices.length === 3);
    assert.strictEqual(triangles.length, 1, 'one triangle at dim 2');
  });
});

describe('issue #5: persistence landscape layers start at λ_1', () => {
  // One H1 pair (0.2, 1.0): D.pairs[1] of a diagram.
  const pairs = [0.2, 1.0];
  const grid = [0, 0.3, 0.6, 0.9, 1.2];

  test('layers 0 throws instead of returning silent zeros', () => {
    assert.throws(
      () => tda.persistenceLandscape(pairs, { grid, layers: 0 }),
      { name: 'RangeError', message: 'layers must be an integer from 1 to 2147483647, got 0' }
    );
  });

  test('negative layers throws', () => {
    assert.throws(
      () => tda.persistenceLandscape(pairs, { grid, layers: -1 }),
      { name: 'RangeError', message: 'layers must be an integer from 1 to 2147483647, got -1' }
    );
  });

  test('layer 1 (the old level 1) is a non-zero tent function', () => {
    const result = tda.persistenceLandscape(pairs, { grid, layers: 1 });
    assert.strictEqual(result.length, 1, 'one layer by request');
    assert.strictEqual(result[0].length, grid.length);
    assert.ok(result[0].some(v => v > 0), `expected a non-zero tent, got ${result[0]}`);
    // layers defaults to 1, and λ_1 does not depend on how many layers are asked for.
    assert.deepStrictEqual(tda.persistenceLandscape(pairs, { grid }), result);
    const two = tda.persistenceLandscape(pairs, { grid, layers: 2 });
    assert.deepStrictEqual(two[0], result[0]);
    assert.ok(two[1].every(v => v === 0), 'one pair: λ_2 is zero');
  });
});
