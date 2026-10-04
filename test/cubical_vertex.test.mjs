/**
 * Vertex lower-star (V-filtration) cubical persistence tests.
 *
 * The production implementation is independent C++17 primal/dual union-find.
 * These fixtures pin positive-length barcodes; zero-length pairs are omitted.
 */
import { before, after, describe, test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

/** Sorted pair objects; persistence methods return a Float64Array [dimension, birth, death] * m. */
function sortedPairs(pairs) {
  return (pairs instanceof Float64Array ? materialize(pairs) : pairs)
    .map(({ dimension, birth, death }) => ({ dimension, birth, death }))
    .sort((a, b) =>
      a.dimension - b.dimension || a.birth - b.birth || a.death - b.death
    );
}

describe('computeCubicalPersistenceFromVertices2D', () => {
  let gudhi;

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
  });

  after(() => gudhi.dispose());

  test('a delayed centre creates exactly one H1 interval', () => {
    const result = gudhi.computeCubicalPersistenceFromVertices2D([
      0, 0, 0,
      0, 5, 0,
      0, 0, 0,
    ], 3, 3);

    assert.ok(result instanceof Float64Array, 'pairs come back as a Float64Array');
    assert.deepStrictEqual(sortedPairs(result), [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 1, birth: 0, death: 5 },
    ]);
    // one pair per dimension, one essential (was result.pairsByDimension / essentialCount)
    const list = materialize(result);
    assert.deepStrictEqual(list.map((p) => p.dimension).sort(), [0, 1]);
    assert.strictEqual(list.filter((p) => p.death === Infinity).length, 1);
  });

  test('axis adjacency does not connect diagonal vertices early', () => {
    const result = gudhi.computeCubicalPersistenceFromVertices2D([
      0, 2,
      2, 1,
    ], 2, 2);
    assert.deepStrictEqual(sortedPairs(result), [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 0, birth: 1, death: 2 },
    ]);
  });

  test('two delayed centres preserve H1 multiplicity and non-square layout', () => {
    const values = new Float64Array(15);
    values[6] = 3;
    values[8] = 5;
    const result = gudhi.computeCubicalPersistenceFromVertices2D(values, 5, 3);
    assert.deepStrictEqual(sortedPairs(result), [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 1, birth: 0, death: 3 },
      { dimension: 1, birth: 0, death: 5 },
    ]);
  });

  test('Array and Float64Array inputs produce identical results', () => {
    const values = [0, 4, 1, 3, 2, 5, 0, 2, 4, 1, 3, 0];
    const fromArray = gudhi.computeCubicalPersistenceFromVertices2D(values, 4, 3);
    const fromTyped = gudhi.computeCubicalPersistenceFromVertices2D(
      Float64Array.from(values), 4, 3
    );
    assert.deepStrictEqual(fromTyped, fromArray);
  });

  test('constant plateaus omit all zero-length intervals', () => {
    const result = gudhi.computeCubicalPersistenceFromVertices2D(
      new Float64Array(12).fill(7), 4, 3
    );
    assert.deepStrictEqual(materialize(result), [
      { dimension: 0, birth: 7, death: Infinity },
    ]);
  });

  test('rejects invalid dimensions, sizes, and values', () => {
    assert.throws(
      () => gudhi.computeCubicalPersistenceFromVertices2D([], 0, 1),
      /positive integer/
    );
    assert.throws(
      () => gudhi.computeCubicalPersistenceFromVertices2D([0], 2, 1),
      /does not match/
    );
    assert.throws(
      () => gudhi.computeCubicalPersistenceFromVertices2D([NaN], 1, 1),
      /finite/
    );
  });
});
