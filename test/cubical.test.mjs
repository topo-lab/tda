/**
 * Test Suite for Cubical Complex
 *
 * Validates WASM cubical complex implementation for 2D/3D grids.
 */

import { test, describe } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

// ===========================================================================
// GENERAL CUBICAL COMPLEX
// ===========================================================================

describe('computeCubicalComplex', () => {
  test('computes cubical complex from 2x2 grid', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    // Simple 2x2 grid with increasing values
    const result = gudhi.computeCubicalComplex([2, 2], [0, 1, 2, 3]);

    assert.ok(result.simplices.length > 0, 'Should produce cells');
    assert.deepStrictEqual(result.dimensions, [2, 2]);
    assert.strictEqual(result.totalCells, result.simplices.length);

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

    assert.ok(result.simplices.length > 0, 'Should produce cells');
    assert.deepStrictEqual(result.dimensions, [3, 3]);

    // Filtration values should be non-decreasing in the result
    for (let i = 1; i < result.simplices.length; i++) {
      assert.ok(
        result.simplices[i].filtration >= result.simplices[i - 1].filtration,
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

    assert.ok(result.simplices.length > 0, 'Should produce cells');
    assert.deepStrictEqual(result.dimensions, [3, 4]); // [height, width]

    gudhi.dispose();
  });

  test('matches general method with equivalent dimensions', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const data = [10, 20, 30, 40, 50, 60];
    const width = 3, height = 2;

    const result2D = gudhi.computeCubicalComplex2D(data, width, height);
    const resultGeneral = gudhi.computeCubicalComplex([height, width], data);

    assert.strictEqual(result2D.simplices.length, resultGeneral.simplices.length,
      '2D and general should produce same number of cells');

    // Compare filtration values
    for (let i = 0; i < result2D.simplices.length; i++) {
      assert.strictEqual(
        result2D.simplices[i].filtration,
        resultGeneral.simplices[i].filtration,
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

    assert.ok(result.simplices.length > 0, 'Should produce cells');
    assert.deepStrictEqual(result.dimensions, [2, 2, 2]); // [depth, height, width]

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
  test('computes persistence on 2D image with hole pattern', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    // Low values form a ring around a high center value
    const imageData = [
      0,   0,   0,   0,   0,
      0, 100, 100, 100,   0,
      0, 100,   0, 100,   0,
      0, 100, 100, 100,   0,
      0,   0,   0,   0,   0
    ];

    const persistence = gudhi.computeCubicalPersistence2D(imageData, 5, 5);
    assert.ok(persistence.pairs.length > 0, 'Should have persistence pairs');

    // Should have H0 features (connected components)
    const h0 = persistence.pairs.filter(p => p.dimension === 0);
    assert.ok(h0.length > 0, 'Should have H0 features');

    gudhi.dispose();
  });

  test('general method matches 2D convenience method', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const data = [10, 20, 30, 40, 50, 60];
    const width = 3, height = 2;

    const result2D = gudhi.computeCubicalPersistence2D(data, width, height);
    const resultGeneral = gudhi.computeCubicalPersistence([height, width], data);

    assert.strictEqual(result2D.pairs.length, resultGeneral.pairs.length,
      'Should have same number of persistence pairs');

    for (let i = 0; i < result2D.pairs.length; i++) {
      assert.strictEqual(result2D.pairs[i].dimension, resultGeneral.pairs[i].dimension);
      assert.strictEqual(result2D.pairs[i].birth, resultGeneral.pairs[i].birth);
      assert.strictEqual(result2D.pairs[i].death, resultGeneral.pairs[i].death);
    }

    gudhi.dispose();
  });

  test('constant image has trivial persistence', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const imageData = Array(9).fill(42);
    const persistence = gudhi.computeCubicalPersistence2D(imageData, 3, 3);

    // All pairs should have zero lifetime (birth == death) except possibly one essential
    const nonTrivial = persistence.pairs.filter(p =>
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
    assert.ok(persistence.pairs.length > 0, 'Should have persistence pairs');

    // Check that pairsByDimension is populated
    assert.ok(persistence.pairsByDimension[0] > 0, 'Should have H0 count');

    gudhi.dispose();
  });
});
