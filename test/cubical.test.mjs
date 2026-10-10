/**
 * Test Suite for Cubical Complex
 *
 * Validates the WASM cubical complex and cubical persistence for 1D, 2D and 3D
 * grids. Images are `{ values: Float64Array, shape }` in NumPy's order: a
 * height × width image is `shape: [height, width]`, row-major (the last axis
 * fastest). The axis order itself is pinned in test/cubical_axes.test.mjs.
 */

import { test, describe } from 'node:test';
import assert from 'node:assert';
import * as tda from '@topolab/tda-wasm';

await tda.load();

/** An image `{ values, shape }` from a plain array of values. */
const grid = (values, shape) => ({ values: Float64Array.from(values), shape });

/** Pairs as objects `{ dimension, birth, death }`, read off a diagram's per-dimension arrays. */
function pairObjects(diagram) {
  const out = [];
  diagram.pairs.forEach((pairs, dimension) => {
    for (let i = 0; i < pairs.length; i += 2) out.push({ dimension, birth: pairs[i], death: pairs[i + 1] });
  });
  return out;
}

/**
 * The per-dimension pair counts, the essential count and the top dimension
 * with a pair (what the removed PersistenceResult object used to carry; a
 * dimension without pairs is not listed).
 */
function summary(diagram) {
  const list = pairObjects(diagram);
  const pairsByDimension = {};
  let essentialCount = 0;
  for (const p of list) {
    pairsByDimension[p.dimension] = (pairsByDimension[p.dimension] || 0) + 1;
    if (p.death === Infinity) essentialCount++;
  }
  const dimension = list.reduce((max, p) => (p.dimension > max ? p.dimension : max), 0);
  return { pairsByDimension, essentialCount, dimension };
}

function sortedPairs(diagram) {
  return pairObjects(diagram)
    .sort((a, b) =>
      a.dimension - b.dimension ||
      a.birth - b.birth ||
      a.death - b.death
    );
}

// ===========================================================================
// THE CUBICAL COMPLEX
// ===========================================================================

describe('cubicalComplex', () => {
  test('computes cubical complex from 2x2 grid', () => {
    // Simple 2x2 grid with increasing values
    const result = tda.cubicalComplex(grid([0, 1, 2, 3], [2, 2]));

    assert.ok(result.cells.length > 0, 'Should produce cells');
    assert.deepStrictEqual(result.shape, [2, 2]);
    assert.strictEqual(result.scale, 'value');
    // One dimension and one value per cell (the old totalCells == simplices.length)
    assert.strictEqual(result.dims.length, result.cells.length);
    assert.strictEqual(result.filtrations.length, result.cells.length);
  });

  test('computes cubical complex from 3x3 grid', () => {
    const data = [
      0, 1, 2,
      3, 4, 5,
      6, 7, 8
    ];
    const result = tda.cubicalComplex(grid(data, [3, 3]));

    assert.ok(result.cells.length > 0, 'Should produce cells');
    assert.deepStrictEqual(result.shape, [3, 3]);

    // Filtration values should be non-decreasing in the result
    for (let i = 1; i < result.filtrations.length; i++) {
      assert.ok(
        result.filtrations[i] >= result.filtrations[i - 1],
        'Filtration values should be non-decreasing'
      );
    }
  });

  test('rejects an empty shape', () => {
    assert.throws(
      () => tda.cubicalComplex(grid([1, 2, 3], [])),
      { name: 'RangeError', message: /^image\.shape must have from 1 to 16 axes, got 0$/ }
    );
  });

  test('rejects mismatched data size', () => {
    assert.throws(
      () => tda.cubicalComplex(grid([1, 2, 3], [2, 2])),
      { name: 'RangeError', message: /^image\.values must have one value per cell of the shape \(4\), got length 3$/ }
    );
  });

  test('rejects non-finite values', () => {
    assert.throws(
      () => tda.cubicalComplex(grid([1, NaN, 3, 4], [2, 2])),
      { name: 'RangeError', message: /^image\.values\[1\] must be finite, got NaN$/ }
    );
  });
});

// ===========================================================================
// 2D IMAGES (was computeCubicalComplex2D)
// ===========================================================================

describe('cubicalComplex of a 2D image', () => {
  test('computes 2D cubical complex', () => {
    // 4x3 image (width=4, height=3)
    const imageData = [
      0, 50, 100, 150,
      200, 100, 50, 0,
      100, 150, 200, 250
    ];
    const result = tda.cubicalComplex(grid(imageData, [3, 4]));

    assert.ok(result.cells.length > 0, 'Should produce cells');
    // NumPy's order, slowest axis first: [height, width].
    assert.deepStrictEqual(result.shape, [3, 4]);
  });

  test('rejects mismatched width*height', () => {
    assert.throws(
      () => tda.cubicalComplex(grid([1, 2, 3], [2, 2])),
      { name: 'RangeError', message: /^image\.values must have one value per cell of the shape \(4\), got length 3$/ }
    );
  });
});

// ===========================================================================
// 3D VOLUMES (was computeCubicalComplex3D)
// ===========================================================================

describe('cubicalComplex of a 3D volume', () => {
  test('computes 3D cubical complex', () => {
    // 2x2x2 volume
    const volumeData = [0, 1, 2, 3, 4, 5, 6, 7];
    const result = tda.cubicalComplex(grid(volumeData, [2, 2, 2]));

    assert.ok(result.cells.length > 0, 'Should produce cells');
    // NumPy's order, slowest axis first: [depth, height, width].
    assert.deepStrictEqual(result.shape, [2, 2, 2]);
  });

  test('rejects mismatched volume size', () => {
    assert.throws(
      () => tda.cubicalComplex(grid([1, 2, 3, 4, 5], [2, 2, 2])),
      { name: 'RangeError', message: /^image\.values must have one value per cell of the shape \(8\), got length 5$/ }
    );
  });
});

// ===========================================================================
// CUBICAL PERSISTENCE
// ===========================================================================

describe('cubicalPersistence', () => {
  test('1D valley has two components until the middle interval appears', () => {
    const diagram = tda.cubicalPersistence(grid([0, 1, 0], [3]));

    assert.ok(diagram.pairs.every((p) => p instanceof Float64Array), 'each dimension\'s pairs come back as a Float64Array');
    assert.strictEqual(diagram.scale, 'value');
    assert.strictEqual(diagram.coeff, 2);
    assert.deepStrictEqual(sortedPairs(diagram), [
      { dimension: 0, birth: 0, death: 1 },
      { dimension: 0, birth: 0, death: Infinity },
    ]);
    assert.deepStrictEqual(summary(diagram).pairsByDimension, { 0: 2 });
    assert.strictEqual(summary(diagram).essentialCount, 1);
  });

  test('2D ring has exactly one H1 class born at 0 and killed at 100', () => {
    // Low pixels form a one-pixel-thick ring. The high centre fills its hole.
    const imageData = [
      100, 100, 100, 100, 100,
      100,   0,   0,   0, 100,
      100,   0, 100,   0, 100,
      100,   0,   0,   0, 100,
      100, 100, 100, 100, 100,
    ];

    const diagram = tda.cubicalPersistence(grid(imageData, [5, 5]));

    assert.deepStrictEqual(sortedPairs(diagram), [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 1, birth: 0, death: 100 },
    ]);
    assert.deepStrictEqual(summary(diagram).pairsByDimension, { 0: 1, 1: 1 });
    assert.strictEqual(summary(diagram).dimension, 1);
    assert.strictEqual(summary(diagram).essentialCount, 1);
  });

  test('3D voxel shell has exactly one H2 cavity killed by its centre voxel', () => {
    // A 3x3x3 solid shell at value 0, with the centre voxel delayed to 100.
    const volumeData = Array(27).fill(0);
    volumeData[13] = 100;

    const diagram = tda.cubicalPersistence(grid(volumeData, [3, 3, 3]));

    assert.deepStrictEqual(sortedPairs(diagram), [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 2, birth: 0, death: 100 },
    ]);
    assert.deepStrictEqual(summary(diagram).pairsByDimension, { 0: 1, 2: 1 });
    assert.strictEqual(summary(diagram).dimension, 2);
    assert.strictEqual(summary(diagram).essentialCount, 1);
  });

  test('constant image has trivial persistence', () => {
    const diagram = tda.cubicalPersistence(grid(Array(9).fill(42), [3, 3]));

    // All pairs should have zero lifetime (birth == death) except possibly one essential
    const nonTrivial = pairObjects(diagram).filter(p =>
      p.death !== Infinity && Math.abs(p.death - p.birth) > 1e-10
    );
    assert.strictEqual(nonTrivial.length, 0,
      'Constant image should have no non-trivial persistence pairs');
  });

  test('gradient image produces expected H0 features', () => {
    // Linear gradient: values increase left to right (5 wide, 3 tall)
    const imageData = [
      0,  50, 100, 150, 200,
      0,  50, 100, 150, 200,
      0,  50, 100, 150, 200,
    ];

    const diagram = tda.cubicalPersistence(grid(imageData, [3, 5]));
    assert.ok(pairObjects(diagram).length > 0, 'Should have persistence pairs');

    // Check that there are H0 pairs
    assert.ok(summary(diagram).pairsByDimension[0] > 0, 'Should have H0 count');
  });

  test('accepts prime coefficient fields up to 2^31 - 1 and rejects the rest', () => {
    const image = grid([
      100, 100, 100, 100, 100,
      100,   0,   0,   0, 100,
      100,   0, 100,   0, 100,
      100,   0,   0,   0, 100,
      100, 100, 100, 100, 100,
    ], [5, 5]);
    // A 2D diagram does not depend on the field; the field is checked anyway.
    const over2 = sortedPairs(tda.cubicalPersistence(image, { coeff: 2 }));
    assert.deepStrictEqual(sortedPairs(tda.cubicalPersistence(image)), over2);

    // 46349 was refused in 0.2 (above 46337); every prime up to 2^31 - 1 is a field now.
    for (const prime of [3, 5, 46349, 2147483647]) {
      const diagram = tda.cubicalPersistence(image, { coeff: prime });
      assert.strictEqual(diagram.coeff, prime);
      assert.deepStrictEqual(
        sortedPairs(diagram),
        over2,
        `this torsion-free ring should have the same barcode over F_${prime}`
      );
    }

    for (const invalid of [0, 1, 4, 2147483659]) {
      assert.throws(
        () => tda.cubicalPersistence(image, { coeff: invalid }),
        { name: 'RangeError', message: new RegExp(`^coeff must be a prime from 2 to 2147483647, got ${invalid}$`) },
        `coefficient characteristic ${invalid} must be rejected`
      );
    }
  });
});
