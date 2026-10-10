/**
 * Vietoris-Rips persistence (ripsPersistence, the Rust core) vs the Rips
 * complex + persistence, and the representative path (ripsPersistence with
 * `representatives`, the Rust core on the uncollapsed filtration) on the
 * same input. Until 2026-10-05 the third side was the vendored Ripser.
 *
 * maxDim = 1 uses implicit 2-cofacets for H1 deaths; the complex needs
 * maxSimplexDim >= 2 to materialize those triangles. All three compute
 * distances in double in the same order, so the pairs are compared exactly.
 */

import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const SQUARE_2D = { coords: Float64Array.from([0, 0, 1, 0, 1, 1, 0, 1]), d: 2 };
const THRESHOLD = 1.5;
const TOL = 0;

/** A diagram as `{ dimension, birth, death }` objects, dimension after dimension. */
const pairObjects = (D) =>
  D.pairs.flatMap((p, dimension) => {
    const out = [];
    for (let i = 0; i < p.length; i += 2) out.push({ dimension, birth: p[i], death: p[i + 1] });
    return out;
  });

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

test('ripsPersistence matches the complex H0/H1 on unit square, and the representative path', () => {
  const rips = tda.ripsPersistence(SQUARE_2D, { maxDim: 1, maxEdgeLength: THRESHOLD, coeff: 2 });
  const complex = tda.ripsComplex(SQUARE_2D, { maxEdgeLength: THRESHOLD, maxSimplexDim: 2 });
  const gudhiPers = tda.persistence(complex, { coeff: 2 });

  const ripsPairs = normalizePairs(pairObjects(rips));
  const gudhiPairs = normalizePairs(pairObjects(gudhiPers).filter((p) => p.dimension <= 1));
  assertPairsClose(ripsPairs, gudhiPairs, 'square H0/H1');

  const reps = tda.ripsPersistence(SQUARE_2D, {
    maxDim: 1, maxEdgeLength: THRESHOLD, coeff: 2, representatives: { dims: [] }
  });
  assert.equal(reps.representatives.pairIndex.length, 0);
  assertPairsClose(normalizePairs(pairObjects(reps)), ripsPairs, 'square vs the representative path');
});

test('ripsPersistence of a distance matrix agrees with the points path', () => {
  const fromPoints = tda.ripsPersistence(SQUARE_2D, { maxDim: 1, maxEdgeLength: THRESHOLD, coeff: 2 });

  // Dense 4x4 Euclidean distance matrix for the unit square.
  const n = 4;
  const dim = 2;
  const pts = SQUARE_2D.coords;
  const matrix = new Float64Array(n * n);
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      let sum = 0;
      for (let d = 0; d < dim; d++) {
        const diff = pts[i * dim + d] - pts[j * dim + d];
        sum += diff * diff;
      }
      const dist = Math.sqrt(sum);
      matrix[i * n + j] = dist;
      matrix[j * n + i] = dist;
    }
  }

  const fromMatrix = tda.ripsPersistence({ distances: matrix }, { maxDim: 1, maxEdgeLength: THRESHOLD, coeff: 2 });

  assertPairsClose(normalizePairs(pairObjects(fromPoints)), normalizePairs(pairObjects(fromMatrix)), 'points vs matrix');
});
