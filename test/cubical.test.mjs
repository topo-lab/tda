/**
 * Test Suite for Cubical Complex
 *
 * Validates WASM cubical complex implementation for 2D/3D grids.
 */

import { test, describe } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

/** Pairs as objects: persistence methods return a Float64Array [dimension, birth, death] * m. */
function pairObjects(pairs) {
  return pairs instanceof Float64Array ? materialize(pairs) : pairs;
}

/**
 * The per-dimension pair counts, the essential count and the top dimension of
 * a diagram (what the removed PersistenceResult object used to carry).
 */
function summary(pairs) {
  const list = pairObjects(pairs);
  const pairsByDimension = {};
  let essentialCount = 0;
  for (const p of list) {
    pairsByDimension[p.dimension] = (pairsByDimension[p.dimension] || 0) + 1;
    if (p.death === Infinity) essentialCount++;
  }
  const dimension = list.reduce((max, p) => (p.dimension > max ? p.dimension : max), 0);
  return { pairsByDimension, essentialCount, dimension };
}

function sortedPairs(pairs) {
  return pairObjects(pairs)
    .map(({ dimension, birth, death }) => ({ dimension, birth, death }))
    .sort((a, b) =>
      a.dimension - b.dimension ||
      a.birth - b.birth ||
      a.death - b.death
    );
}

// ===========================================================================
// GENERAL CUBICAL COMPLEX
// ===========================================================================

describe('computeCubicalComplex', () => {
  test('computes cubical complex from 2x2 grid', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    // Simple 2x2 grid with increasing values
    const result = gudhi.computeCubicalComplex([2, 2], [0, 1, 2, 3]);

    assert.ok(result.cells.length > 0, 'Should produce cells');
    assert.deepStrictEqual(result.shape, [2, 2]);
    // One dimension and one value per cell (the old totalCells == simplices.length)
    assert.strictEqual(result.dimensions.length, result.cells.length);
    assert.strictEqual(result.filtrations.length, result.cells.length);

    gudhi.dispose();
  });

  test('computes cubical complex from 3x3 grid', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const data = [
      0, 1, 2,
      3, 4, 5,
      6, 7, 8
    ];
    const result = gudhi.computeCubicalComplex([3, 3], data);

    assert.ok(result.cells.length > 0, 'Should produce cells');
    assert.deepStrictEqual(result.shape, [3, 3]);

    // Filtration values should be non-decreasing in the result
    for (let i = 1; i < result.filtrations.length; i++) {
      assert.ok(
        result.filtrations[i] >= result.filtrations[i - 1],
        'Filtration values should be non-decreasing'
      );
    }

    gudhi.dispose();
  });

  test('rejects empty dimensions', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    assert.throws(
      () => gudhi.computeCubicalComplex([], [1, 2, 3]),
      /non-empty/
    );

    gudhi.dispose();
  });

  test('rejects mismatched data size', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    assert.throws(
      () => gudhi.computeCubicalComplex([2, 2], [1, 2, 3]),
      /does not match/
    );

    gudhi.dispose();
  });

  test('rejects non-finite values', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    assert.throws(
      () => gudhi.computeCubicalComplex([2, 2], [1, NaN, 3, 4]),
      /finite/
    );

    gudhi.dispose();
  });
});

// ===========================================================================
// 2D CONVENIENCE METHOD
// ===========================================================================

describe('computeCubicalComplex2D', () => {
  test('computes 2D cubical complex', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    // 4x3 image (width=4, height=3)
    const imageData = [
      0, 50, 100, 150,
      200, 100, 50, 0,
      100, 150, 200, 250
    ];
    const result = gudhi.computeCubicalComplex2D(imageData, 4, 3);

    assert.ok(result.cells.length > 0, 'Should produce cells');
    // Bitmap axis order is fastest-varying first, so [width, height].
    assert.deepStrictEqual(result.shape, [4, 3]);

    gudhi.dispose();
  });

  test('matches general method with equivalent dimensions', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const data = [10, 20, 30, 40, 50, 60];
    const width = 3, height = 2;

    const result2D = gudhi.computeCubicalComplex2D(data, width, height);
    const resultGeneral = gudhi.computeCubicalComplex([width, height], data);

    assert.strictEqual(result2D.cells.length, resultGeneral.cells.length,
      '2D and general should produce same number of cells');

    // Compare filtration values
    for (let i = 0; i < result2D.filtrations.length; i++) {
      assert.strictEqual(
        result2D.filtrations[i],
        resultGeneral.filtrations[i],
        `Filtration at index ${i} should match`
      );
    }

    gudhi.dispose();
  });

  test('rejects mismatched width*height', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    assert.throws(
      () => gudhi.computeCubicalComplex2D([1, 2, 3], 2, 2),
      /does not match/
    );

    gudhi.dispose();
  });
});

// ===========================================================================
// 3D CONVENIENCE METHOD
// ===========================================================================

describe('computeCubicalComplex3D', () => {
  test('computes 3D cubical complex', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    // 2x2x2 volume
    const volumeData = [0, 1, 2, 3, 4, 5, 6, 7];
    const result = gudhi.computeCubicalComplex3D(volumeData, 2, 2, 2);

    assert.ok(result.cells.length > 0, 'Should produce cells');
    // Bitmap axis order is fastest-varying first, so [width, height, depth].
    assert.deepStrictEqual(result.shape, [2, 2, 2]);

    gudhi.dispose();
  });

  test('rejects mismatched volume size', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    assert.throws(
      () => gudhi.computeCubicalComplex3D([1, 2, 3, 4, 5], 2, 2, 2),
      /does not match/
    );

    gudhi.dispose();
  });
});

// ===========================================================================
// CUBICAL + PERSISTENCE PIPELINE
// ===========================================================================

describe('Cubical persistence (direct)', () => {
  test('1D valley has two components until the middle interval appears', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const persistence = gudhi.computeCubicalPersistence([3], [0, 1, 0]);

    assert.ok(persistence instanceof Float64Array, 'pairs come back as a Float64Array');
    assert.deepStrictEqual(sortedPairs(persistence), [
      { dimension: 0, birth: 0, death: 1 },
      { dimension: 0, birth: 0, death: Infinity },
    ]);
    assert.deepStrictEqual(summary(persistence).pairsByDimension, { 0: 2 });
    assert.strictEqual(summary(persistence).essentialCount, 1);

    gudhi.dispose();
  });

  test('2D ring has exactly one H1 class born at 0 and killed at 100', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    // Low pixels form a one-pixel-thick ring. The high centre fills its hole.
    const imageData = [
      100, 100, 100, 100, 100,
      100,   0,   0,   0, 100,
      100,   0, 100,   0, 100,
      100,   0,   0,   0, 100,
      100, 100, 100, 100, 100,
    ];

    const persistence = gudhi.computeCubicalPersistence2D(imageData, 5, 5);

    assert.deepStrictEqual(sortedPairs(persistence), [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 1, birth: 0, death: 100 },
    ]);
    assert.deepStrictEqual(summary(persistence).pairsByDimension, { 0: 1, 1: 1 });
    assert.strictEqual(summary(persistence).dimension, 1);
    assert.strictEqual(summary(persistence).essentialCount, 1);

    gudhi.dispose();
  });

  test('3D voxel shell has exactly one H2 cavity killed by its centre voxel', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    // A 3x3x3 solid shell at value 0, with the centre voxel delayed to 100.
    const volumeData = Array(27).fill(0);
    volumeData[13] = 100;

    const persistence = gudhi.computeCubicalPersistence([3, 3, 3], volumeData);

    assert.deepStrictEqual(sortedPairs(persistence), [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 2, birth: 0, death: 100 },
    ]);
    assert.deepStrictEqual(summary(persistence).pairsByDimension, { 0: 1, 2: 1 });
    assert.strictEqual(summary(persistence).dimension, 2);
    assert.strictEqual(summary(persistence).essentialCount, 1);

    gudhi.dispose();
  });

  test('general method matches 2D convenience method', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const data = [10, 20, 30, 40, 50, 60];
    const width = 3, height = 2;

    const result2D = gudhi.computeCubicalPersistence2D(data, width, height);
    const resultGeneral = gudhi.computeCubicalPersistence([width, height], data);

    assert.strictEqual(result2D.length, resultGeneral.length,
      'Should have same number of persistence pairs');

    // Same pairs in the same order: [dimension, birth, death] triple by triple
    for (let i = 0; i < result2D.length; i++) {
      assert.strictEqual(result2D[i], resultGeneral[i]);
    }

    gudhi.dispose();
  });

  test('constant image has trivial persistence', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const imageData = Array(9).fill(42);
    const persistence = gudhi.computeCubicalPersistence2D(imageData, 3, 3);

    // All pairs should have zero lifetime (birth == death) except possibly one essential
    const nonTrivial = materialize(persistence).filter(p =>
      p.death !== Infinity && Math.abs(p.death - p.birth) > 1e-10
    );
    assert.strictEqual(nonTrivial.length, 0,
      'Constant image should have no non-trivial persistence pairs');

    gudhi.dispose();
  });

  test('gradient image produces expected H0 features', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    // Linear gradient: values increase left to right
    const imageData = [
      0,  50, 100, 150, 200,
      0,  50, 100, 150, 200,
      0,  50, 100, 150, 200,
    ];

    const persistence = gudhi.computeCubicalPersistence2D(imageData, 5, 3);
    assert.ok(persistence.length > 0, 'Should have persistence pairs');

    // Check that there are H0 pairs
    assert.ok(summary(persistence).pairsByDimension[0] > 0, 'Should have H0 count');

    gudhi.dispose();
  });

  test('accepts odd-prime coefficient fields and rejects non-fields', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const imageData = [
      100, 100, 100, 100, 100,
      100,   0,   0,   0, 100,
      100,   0, 100,   0, 100,
      100,   0,   0,   0, 100,
      100, 100, 100, 100, 100,
    ];
    // computeCubicalPersistence2D has no field (a 2D diagram does not depend
    // on it); the general method takes one and validates it.
    const over2 = sortedPairs(gudhi.computeCubicalPersistence([5, 5], imageData, 2));
    assert.deepStrictEqual(sortedPairs(gudhi.computeCubicalPersistence2D(imageData, 5, 5)), over2);

    for (const prime of [3, 5]) {
      assert.deepStrictEqual(
        sortedPairs(gudhi.computeCubicalPersistence([5, 5], imageData, prime)),
        over2,
        `this torsion-free ring should have the same barcode over F_${prime}`
      );
    }

    for (const invalid of [0, 1, 4, 46349]) {
      assert.throws(
        () => gudhi.computeCubicalPersistence([5, 5], imageData, invalid),
        undefined,
        `coefficient characteristic ${invalid} must be rejected`
      );
    }

    gudhi.dispose();
  });
});
