/**
 * Experimental: volume-optimal cycles (merge-tree / Alexander duality).
 * Obayashi 2018 §5 — clean-room MIT, no HomCloud code.
 */
import { before, after, describe, test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

describe('computeVolumeOptimalCycle (experimental)', () => {
  let gudhi;

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
  });

  after(() => gudhi.dispose());

  test('triangle cavity in R^2: non-empty cycle vertices for the long H1', () => {
    const simplices = [
      { vertices: [0], filtration: 0 },
      { vertices: [1], filtration: 0 },
      { vertices: [2], filtration: 0 },
      { vertices: [0, 1], filtration: 1 },
      { vertices: [1, 2], filtration: 1 },
      { vertices: [0, 2], filtration: 2 },
      { vertices: [0, 1, 2], filtration: 3 },
    ];

    const pairs = gudhi.computePersistence(simplices).pairs
      .filter((p) => p.dimension === 1 && Number.isFinite(p.death));
    assert.ok(pairs.length >= 1, 'expected a finite H1 pair');
    const longest = pairs.reduce((a, b) =>
      (b.death - b.birth) > (a.death - a.birth) ? b : a
    );

    const cycle = gudhi.computeVolumeOptimalCycle(
      simplices, /*ambientDim=*/2, longest.birth, longest.death
    );
    assert.strictEqual(cycle.found, true);
    assert.strictEqual(cycle.method, 'merge_tree');
    assert.strictEqual(cycle.dimension, 1);
    assert.ok(cycle.cycleVertices.length >= 3, 'cycle vertices should be non-empty');
    assert.deepStrictEqual(cycle.cycleVertices, [0, 1, 2]);
  });

  test('tetrahedron cavity in R^3: H2 cycle uses all four vertices', () => {
    const simplices = [
      { vertices: [0], filtration: 0 },
      { vertices: [1], filtration: 0 },
      { vertices: [2], filtration: 0 },
      { vertices: [3], filtration: 0 },
      { vertices: [0, 1], filtration: 1 },
      { vertices: [0, 2], filtration: 1 },
      { vertices: [0, 3], filtration: 1 },
      { vertices: [1, 2], filtration: 1 },
      { vertices: [1, 3], filtration: 1 },
      { vertices: [2, 3], filtration: 1 },
      { vertices: [0, 1, 2], filtration: 2 },
      { vertices: [0, 1, 3], filtration: 2 },
      { vertices: [0, 2, 3], filtration: 2 },
      { vertices: [1, 2, 3], filtration: 3 },
      { vertices: [0, 1, 2, 3], filtration: 4 },
    ];

    const all = gudhi.computeVolumeOptimalCyclesMergeTree(simplices, 3);
    assert.ok(all.length >= 1);
    const hit = all.find((r) => r.found && r.dimension === 2);
    assert.ok(hit, 'expected an H2 volume-optimal cycle');
    assert.deepStrictEqual(hit.cycleVertices, [0, 1, 2, 3]);
    assert.ok(hit.volumeSimplices.length >= 1);
  });

  test('existing computePersistence still returns dimension/birth/death only', () => {
    const simplices = [
      { vertices: [0], filtration: 0 },
      { vertices: [1], filtration: 0 },
      { vertices: [0, 1], filtration: 1 },
    ];
    const result = gudhi.computePersistence(simplices);
    assert.ok(result.pairs.length >= 1);
    for (const p of result.pairs) {
      assert.ok('dimension' in p && 'birth' in p && 'death' in p);
      assert.ok(!('cycleVertices' in p));
    }
  });
});
