/**
 * Coefficient-field regression tests.
 *
 * The minimal six-vertex triangulation of RP^2 distinguishes characteristic 2
 * from odd characteristic.  This is stronger than checking that the optional
 * coeffField argument is accepted: it proves that the selected field reaches
 * GUDHI and changes the homology computed by the compiled WASM module.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, flatten, materialize } from '../dist/persistent_cohomology.js';

const RP2_FACETS = [
  [0, 1, 2],
  [0, 1, 3],
  [0, 2, 4],
  [0, 3, 5],
  [0, 4, 5],
  [1, 2, 5],
  [1, 3, 4],
  [1, 4, 5],
  [2, 3, 4],
  [2, 3, 5],
];

function projectivePlane() {
  const faces = new Map();
  for (const facet of RP2_FACETS) {
    for (let mask = 1; mask < 8; mask++) {
      const vertices = facet.filter((_, index) => mask & (1 << index));
      faces.set(vertices.join(','), { vertices, filtration: 0 });
    }
  }
  return [...faces.values()].sort((a, b) =>
    a.vertices.length - b.vertices.length ||
    a.vertices.join(',').localeCompare(b.vertices.join(','))
  );
}

function essentialDimensions(flatPairs) {
  return materialize(flatPairs)
    .filter(pair => pair.death === Infinity)
    .map(pair => pair.dimension)
    .sort((a, b) => a - b);
}

function pairsByDimension(flatPairs) {
  const counts = {};
  for (const pair of materialize(flatPairs)) counts[pair.dimension] = (counts[pair.dimension] ?? 0) + 1;
  return counts;
}

test('RP2 detects characteristic 2 and loses torsion over odd fields', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const simplices = projectivePlane();
  assert.strictEqual(simplices.length, 31, 'RP2 has 6 vertices, 15 edges, and 10 faces');
  const complex = flatten(simplices);

  const over2 = gudhi.computePersistence(complex, 2);
  assert.deepStrictEqual(essentialDimensions(over2), [0, 1, 2]);
  assert.deepStrictEqual(pairsByDimension(over2), { 0: 1, 1: 1, 2: 1 });

  for (const prime of [3, 5]) {
    const result = gudhi.computePersistence(complex, prime);
    assert.deepStrictEqual(
      essentialDimensions(result),
      [0],
      `H1(RP2; F_${prime}) and H2(RP2; F_${prime}) should vanish`
    );
    assert.deepStrictEqual(pairsByDimension(result), { 0: 1 });
  }

  gudhi.dispose();
});

test('simplicial persistence rejects invalid coefficient characteristics', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  const complex = flatten(projectivePlane());

  for (const invalid of [-2, 0, 1, 4, 46349]) {
    assert.throws(
      () => gudhi.computePersistence(complex, invalid),
      undefined,
      `coefficient characteristic ${invalid} must be rejected`
    );
  }

  gudhi.dispose();
});
