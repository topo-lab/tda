/**
 * Deterministic differential and algebraic-oracle tests for Rips persistence.
 *
 * The Rips complex (GUDHI's Rips_complex) takes two input representations
 * (coordinates and a distance matrix), and Rips persistence runs an
 * independent engine (the Rust core) on both. Integer-valued, tie-heavy clouds
 * stress exact-threshold handling, including duplicates.
 *
 * The Euler-Poincare check is independent of the persistence reduction: at
 * every filtration value, the alternating sum of Betti numbers must equal the
 * alternating sum of active simplex counts.
 */
import { after, before, test } from 'node:test';
import assert from 'node:assert/strict';

import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

let gudhi;

before(async () => {
  gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
});

after(() => gudhi.dispose());

function randomIntegerCloud(numPoints, dimension, random) {
  return Array.from(
    { length: numPoints * dimension },
    () => Math.floor(random() * 5) - 2
  );
}

function distanceMatrix(points, dimension) {
  const numPoints = points.length / dimension;
  const matrix = [];
  for (let i = 0; i < numPoints; i++) {
    for (let j = 0; j < numPoints; j++) {
      let squared = 0;
      for (let d = 0; d < dimension; d++) {
        squared += (points[i * dimension + d] - points[j * dimension + d]) ** 2;
      }
      matrix.push(Math.sqrt(squared));
    }
  }
  return matrix;
}

function normalizedSimplices(result) {
  return materialize(result)
    .map((simplex) => ({
      key: [...simplex.vertices].sort((a, b) => a - b).join(','),
      filtration: simplex.filtration,
    }))
    .sort((a, b) => a.key.localeCompare(b.key));
}

function assertSameFilteredComplex(actual, expected, context) {
  assert.strictEqual(actual.length, expected.length, `${context}: simplex count`);
  for (let i = 0; i < expected.length; i++) {
    assert.strictEqual(actual[i].key, expected[i].key, `${context}: simplex ${i}`);
    assert.ok(
      Math.abs(actual[i].filtration - expected[i].filtration) < 1e-12,
      `${context}: filtration of ${expected[i].key}`
    );
  }
}

function alternatingSum(values) {
  return values.reduce((sum, value, dimension) =>
    sum + (dimension % 2 === 0 ? value : -value), 0);
}

test('tie-heavy clouds agree across point/matrix Rips builders and the Rust Rips engine', () => {
  let state = 0x12345678;
  const random = () => {
    state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
    return state / 2 ** 32;
  };

  for (let trial = 0; trial < 24; trial++) {
    const dimension = 1 + trial % 4;
    const numPoints = 3 + trial % 5;
    const points = randomIntegerCloud(numPoints, dimension, random);

    // Duplicate sites are legitimate distinct Rips vertices joined at time 0.
    if (trial % 4 === 0 && numPoints > 3) {
      points.splice((numPoints - 1) * dimension, dimension, ...points.slice(0, dimension));
    }

    const matrix = distanceMatrix(points, dimension);
    const pairDistances = matrix.filter((_, index) => {
      const row = Math.floor(index / numPoints);
      const column = index % numPoints;
      return row < column;
    });
    const threshold = trial % 3 === 0
      ? pairDistances[trial % pairDistances.length]
      : 0.5 + trial % 4;
    const positiveThreshold = threshold > 0 ? threshold : 0.25;
    const maxDimension = trial % 4;

    const complexes = [
      gudhi.computeRipsComplex(points, dimension, positiveThreshold, maxDimension),
      gudhi.computeRipsComplexFromDistanceMatrix(
        matrix, numPoints, positiveThreshold, maxDimension
      ),
    ];
    const results = complexes.map(normalizedSimplices);
    assertSameFilteredComplex(results[1], results[0], `trial ${trial}, matrix builder`);

    // Rips persistence below the top dimension of the complex: the Rust
    // engine from points and from the matrix, and GUDHI's complex.
    if (maxDimension >= 1) {
      const key = (pairs) => pairs.map((p) => `${p.dimension}:${p.birth}:${p.death}`).sort();
      const fromComplex = key(materialize(gudhi.computePersistence(complexes[0], 2)).filter((p) => p.dimension < maxDimension));
      const fromPoints = key(materialize(gudhi.computeRipsPersistence(points, dimension, maxDimension - 1, positiveThreshold)));
      const fromMatrix = key(materialize(gudhi.computeRipsPersistenceFromDistanceMatrix(matrix, numPoints, maxDimension - 1, positiveThreshold)));
      assert.deepStrictEqual(fromPoints, fromComplex, `trial ${trial}: Rips persistence from points`);
      assert.deepStrictEqual(fromMatrix, fromComplex, `trial ${trial}: Rips persistence from the matrix`);
    }
  }
});

test('Rips Betti numbers obey barcode counting and Euler-Poincare over F2 and F3', () => {
  const clouds = [
    { points: [0, 0, 1, 0, 1, 1, 0, 1], dimension: 2, threshold: Math.SQRT2 },
    { points: [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1], dimension: 3, threshold: 1.5 },
    { points: [-2, -1, 0, 0, 1, 2], dimension: 1, threshold: 2 },
  ];

  for (const [cloudIndex, cloud] of clouds.entries()) {
    const flat = gudhi.computeRipsComplex(
      cloud.points, cloud.dimension, cloud.threshold, 3
    );
    const complex = materialize(flat);

    for (const coefficientField of [2, 3]) {
      const persistence = materialize(gudhi.computePersistence(flat, coefficientField));
      for (const filtration of [0, cloud.threshold / 2, cloud.threshold]) {
        const betti = Array.from(gudhi.computeBettiNumbers(
          flat, filtration, coefficientField
        ));
        const activePairs = persistence.filter(
          (pair) => pair.birth <= filtration && filtration < pair.death
        );

        for (let dimension = 0; dimension < betti.length; dimension++) {
          assert.strictEqual(
            activePairs.filter((pair) => pair.dimension === dimension).length,
            betti[dimension],
            `cloud ${cloudIndex}, F${coefficientField}, t=${filtration}, H${dimension}`
          );
        }

        const simplexCounts = [];
        for (const simplex of complex) {
          if (simplex.filtration > filtration) continue;
          const dimension = simplex.vertices.length - 1;
          simplexCounts[dimension] = (simplexCounts[dimension] ?? 0) + 1;
        }
        for (let dimension = 0; dimension < betti.length; dimension++) {
          simplexCounts[dimension] ??= 0;
        }
        assert.strictEqual(
          alternatingSum(betti),
          alternatingSum(simplexCounts),
          `Euler characteristic: cloud ${cloudIndex}, F${coefficientField}, t=${filtration}`
        );
      }
    }
  }
});
