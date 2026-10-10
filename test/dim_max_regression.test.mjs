/**
 * Regression tests for issues #2 and #3 (persistence_dim_max).
 *
 * #2: computePersistence dropped essential classes in the complex's top
 *     dimension because GUDHI's Persistent_cohomology was constructed
 *     without persistence_dim_max=true.
 * #3: computeBettiNumbers returned wrong values below max filtration —
 *     the truncated simplex tree's top dimension was skipped entirely
 *     (e.g. a vertices-only tree had H0 skipped).
 */

import { describe, test, before } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, flatten, materialize } from '../dist/persistent_cohomology.js';

// 3-cycle: 3 vertices at filtration 0, 3 edges at filtration 1
const THREE_CYCLE = flatten([
  { vertices: [0], filtration: 0 },
  { vertices: [1], filtration: 0 },
  { vertices: [2], filtration: 0 },
  { vertices: [0, 1], filtration: 1 },
  { vertices: [1, 2], filtration: 1 },
  { vertices: [0, 2], filtration: 1 },
]);

// Octahedron vertices: all pairwise non-antipodal distances are sqrt(2)
const OCTAHEDRON_POINTS = [
  1, 0, 0, -1, 0, 0,
  0, 1, 0, 0, -1, 0,
  0, 0, 1, 0, 0, -1,
];

describe('issue #2: essential classes in top dimension', () => {
  let gudhi;

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
  });

  test('3-cycle has an essential H1 class (top dimension = 1)', () => {
    const pairs = materialize(gudhi.computePersistence(THREE_CYCLE));

    const h0 = pairs.filter(p => p.dimension === 0);
    const h1 = pairs.filter(p => p.dimension === 1);

    assert.strictEqual(h0.length, 3, `expected 3 H0 pairs, got ${h0.length}`);
    assert.strictEqual(h1.length, 1, `expected 1 H1 pair, got ${h1.length}`);
    assert.strictEqual(h1[0].birth, 1, 'H1 class born when the cycle closes');
    assert.strictEqual(h1[0].death, Infinity, 'H1 class is essential');
  });

  test('octahedron Rips complex has an essential H2 class (top dimension = 2)', () => {
    // maxEdgeLength 1.5: edges sqrt(2) included, antipodal (2) excluded →
    // the boundary of the octahedron, a triangulated 2-sphere
    const complex = gudhi.computeRipsComplex(OCTAHEDRON_POINTS, 3, 1.5, 2);
    const pairs = materialize(gudhi.computePersistence(complex));

    const h2 = pairs.filter(p => p.dimension === 2);
    assert.strictEqual(h2.length, 1, `expected 1 H2 pair, got ${h2.length}`);
    assert.strictEqual(h2[0].death, Infinity, 'H2 class is essential');

    const essentialH0 = pairs.filter(p => p.dimension === 0 && p.death === Infinity);
    assert.strictEqual(essentialH0.length, 1, 'sphere is connected');
  });
});

describe('issue #3: Betti numbers below max filtration', () => {
  let gudhi;

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
  });

  test('3-cycle at t=0.5: three disconnected vertices', () => {
    const betti = Array.from(gudhi.computeBettiNumbers(THREE_CYCLE, 0.5, 2));
    assert.deepStrictEqual(betti, [3]);
  });

  test('3-cycle at t=1.5: one component, one loop', () => {
    const betti = Array.from(gudhi.computeBettiNumbers(THREE_CYCLE, 1.5, 2));
    assert.deepStrictEqual(betti, [1, 1]);
  });

  test('computeBettiNumbers agrees with computeBettiCurve', () => {
    // One curve per dimension: curves[d][i] is beta_d at the i-th value.
    const curves = gudhi.computeBettiCurve(THREE_CYCLE, [0.5, 1.5], 2).map(c => Array.from(c));
    assert.deepStrictEqual(curves, [[3, 1], [0, 1]]);
    const curve = [0, 1].map(i => curves.map(c => c[i]));

    const at05 = Array.from(gudhi.computeBettiNumbers(THREE_CYCLE, 0.5, 2));
    const at15 = Array.from(gudhi.computeBettiNumbers(THREE_CYCLE, 1.5, 2));
    // curve is evaluated on the full complex, so pad betti to compare
    assert.deepStrictEqual([...at05, ...Array(2 - at05.length).fill(0)], curve[0]);
    assert.deepStrictEqual(at15, curve[1]);
  });
});
