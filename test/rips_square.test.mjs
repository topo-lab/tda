/**
 * Vietoris-Rips persistence (computeRipsPersistence*, the Rust core) vs the
 * GUDHI Rips complex + computePersistence, and the representative path
 * (computeRipsPersistenceWithRepresentatives, the Rust core on the
 * uncollapsed filtration) on the same input. Until 2026-10-05 the third
 * side was the vendored Ripser.
 *
 * maxDim = 1 uses implicit 2-cofacets for H1 deaths; the GUDHI complex needs
 * maxSimplexDimension >= 2 to materialize those triangles. All three compute
 * distances in double in the same order, so the pairs are compared exactly.
 */

import { test } from 'node:test';
import assert from 'node:assert/strict';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

const SQUARE_2D = [0, 0, 1, 0, 1, 1, 0, 1];
const THRESHOLD = 1.5;
const TOL = 0;

function normalizePairs(pairs) {
  return pairs
    .map((p) => ({
      dimension: p.dimension,
      birth: p.birth,
      death: Number.isFinite(p.death) ? p.death : Number.POSITIVE_INFINITY
    }))
    .sort(
      (a, b) =>
        a.dimension - b.dimension ||
        a.birth - b.birth ||
        (Number.isFinite(a.death) ? a.death : Number.POSITIVE_INFINITY) -
          (Number.isFinite(b.death) ? b.death : Number.POSITIVE_INFINITY)
    );
}

function assertPairsClose(actual, expected, label) {
  assert.equal(actual.length, expected.length, `${label}: pair count`);
  for (let i = 0; i < actual.length; i++) {
    assert.equal(actual[i].dimension, expected[i].dimension, `${label}[${i}].dimension`);
    assert.ok(
      Math.abs(actual[i].birth - expected[i].birth) <= TOL,
      `${label}[${i}].birth ${actual[i].birth} vs ${expected[i].birth}`
    );
    const aInf = !Number.isFinite(actual[i].death);
    const eInf = !Number.isFinite(expected[i].death);
    assert.equal(aInf, eInf, `${label}[${i}].death finiteness`);
    if (!aInf) {
      assert.ok(
        Math.abs(actual[i].death - expected[i].death) <= TOL,
        `${label}[${i}].death ${actual[i].death} vs ${expected[i].death}`
      );
    }
  }
}

test('computeRipsPersistence matches GUDHI H0/H1 on unit square, and the representative path', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const rips = gudhi.computeRipsPersistence(SQUARE_2D, 2, 1, THRESHOLD, 2);
  const complex = gudhi.computeRipsComplex(SQUARE_2D, 2, THRESHOLD, 2);
  const gudhiPers = gudhi.computePersistence(complex, 2);

  const ripsPairs = normalizePairs(materialize(rips));
  const gudhiPairs = normalizePairs(materialize(gudhiPers).filter((p) => p.dimension <= 1));
  assertPairsClose(ripsPairs, gudhiPairs, 'square H0/H1');

  const reps = gudhi.computeRipsPersistenceWithRepresentatives(SQUARE_2D, 2, 1, THRESHOLD, 2, { dimensions: [] });
  assertPairsClose(normalizePairs(materialize(reps.pairs)), ripsPairs, 'square vs the representative path');
});

test('computeRipsPersistenceFromDistanceMatrix agrees with the points path', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const fromPoints = gudhi.computeRipsPersistence(SQUARE_2D, 2, 1, THRESHOLD, 2);

  // Dense 4x4 Euclidean distance matrix for the unit square.
  const n = 4;
  const dim = 2;
  const matrix = new Array(n * n).fill(0);
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      let sum = 0;
      for (let d = 0; d < dim; d++) {
        const diff = SQUARE_2D[i * dim + d] - SQUARE_2D[j * dim + d];
        sum += diff * diff;
      }
      const dist = Math.sqrt(sum);
      matrix[i * n + j] = dist;
      matrix[j * n + i] = dist;
    }
  }

  const fromMatrix = gudhi.computeRipsPersistenceFromDistanceMatrix(
    matrix,
    n,
    1,
    THRESHOLD,
    2
  );

  assertPairsClose(normalizePairs(materialize(fromPoints)), normalizePairs(materialize(fromMatrix)), 'points vs matrix');
});
