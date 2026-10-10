/**
 * Vertex lower-star (V-construction) cubical persistence tests:
 * `cubicalPersistence(image, { construction: 'V' })`.
 *
 * The production implementation is an independent primal/dual union-find,
 * in the Rust core since 2026-10-05 (C++17 before).
 * These fixtures pin positive-length barcodes; zero-length pairs are omitted.
 * Images are `{ values, shape: [height, width] }`, row-major.
 */
import { describe, test } from 'node:test';
import assert from 'node:assert';
import * as tda from '@topolab/tda-wasm';

await tda.load();

/** Sorted pair objects `{ dimension, birth, death }`, read off a diagram's per-dimension arrays. */
function sortedPairs(diagram) {
  const out = [];
  diagram.pairs.forEach((pairs, dimension) => {
    for (let i = 0; i < pairs.length; i += 2) out.push({ dimension, birth: pairs[i], death: pairs[i + 1] });
  });
  return out.sort((a, b) =>
    a.dimension - b.dimension || a.birth - b.birth || a.death - b.death
  );
}

/** The V-construction diagram of a row-major width × height image. */
const vertexPersistence = (values, width, height) =>
  tda.cubicalPersistence({ values: Float64Array.from(values), shape: [height, width] }, { construction: 'V' });

describe("cubicalPersistence, construction 'V'", () => {
  test('a delayed centre creates exactly one H1 interval', () => {
    const result = vertexPersistence([
      0, 0, 0,
      0, 5, 0,
      0, 0, 0,
    ], 3, 3);

    assert.ok(result.pairs.every((p) => p instanceof Float64Array), 'each dimension\'s pairs come back as a Float64Array');
    assert.strictEqual(result.scale, 'value');
    assert.deepStrictEqual(sortedPairs(result), [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 1, birth: 0, death: 5 },
    ]);
    // one pair per dimension, one essential (was result.pairsByDimension / essentialCount)
    const list = sortedPairs(result);
    assert.deepStrictEqual(list.map((p) => p.dimension).sort(), [0, 1]);
    assert.strictEqual(list.filter((p) => p.death === Infinity).length, 1);
  });

  test('axis adjacency does not connect diagonal vertices early', () => {
    const result = vertexPersistence([
      0, 2,
      2, 1,
    ], 2, 2);
    assert.deepStrictEqual(sortedPairs(result), [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 0, birth: 1, death: 2 },
    ]);
  });

  test('two delayed centres preserve H1 multiplicity and non-square layout', () => {
    // 5 wide, 3 tall: shape [3, 5]; the delayed vertices are (row 1, column 1)
    // and (row 1, column 3).
    const values = new Float64Array(15);
    values[6] = 3;
    values[8] = 5;
    const result = tda.cubicalPersistence({ values, shape: [3, 5] }, { construction: 'V' });
    assert.deepStrictEqual(sortedPairs(result), [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 1, birth: 0, death: 3 },
      { dimension: 1, birth: 0, death: 5 },
    ]);
  });

  test('values must be a Float64Array; equal input gives identical results', () => {
    // 0.2 accepted an Array as well as a Float64Array; 0.3 takes the
    // Float64Array only and names the field it refuses.
    const values = [0, 4, 1, 3, 2, 5, 0, 2, 4, 1, 3, 0];
    assert.throws(
      () => tda.cubicalPersistence({ values, shape: [3, 4] }, { construction: 'V' }),
      { name: 'TypeError', message: /^image\.values must be a Float64Array, got an array$/ }
    );
    const first = vertexPersistence(values, 4, 3);
    const second = tda.cubicalPersistence({ values: Float64Array.from(values), shape: [3, 4] }, { construction: 'V' });
    assert.deepStrictEqual(second, first);
  });

  test('constant plateaus omit all zero-length intervals', () => {
    const result = tda.cubicalPersistence(
      { values: new Float64Array(12).fill(7), shape: [3, 4] }, { construction: 'V' }
    );
    // H0 holds the one essential class; every other dimension is empty.
    assert.deepStrictEqual(result.pairs[0], Float64Array.of(7, Infinity));
    for (let k = 1; k < result.pairs.length; k++) {
      assert.strictEqual(result.pairs[k].length, 0, `H${k} must be empty`);
    }
  });

  test('rejects invalid shapes, sizes, and values', () => {
    const range = (message) => ({ name: 'RangeError', message });
    assert.throws(
      () => tda.cubicalPersistence({ values: new Float64Array(0), shape: [1, 0] }, { construction: 'V' }),
      range(/^image\.shape\[1\] must be an integer from 1 to 4294967295, got 0$/)
    );
    assert.throws(
      () => tda.cubicalPersistence({ values: Float64Array.of(0), shape: [1, 2] }, { construction: 'V' }),
      range(/^image\.values must have one value per cell of the shape \(2\), got length 1$/)
    );
    assert.throws(
      () => tda.cubicalPersistence({ values: Float64Array.of(NaN), shape: [1, 1] }, { construction: 'V' }),
      range(/^image\.values\[0\] must be finite, got NaN$/)
    );
    // The V-construction is 2-D only.
    assert.throws(
      () => tda.cubicalPersistence({ values: new Float64Array(8), shape: [2, 2, 2] }, { construction: 'V' }),
      range(/^construction 'V' takes a 2-D image \(image\.shape of length 2\), got 3 axes$/)
    );
  });
});
