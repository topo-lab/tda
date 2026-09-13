/**
 * The README's Representative Cycles and Volume-Optimal Cycles examples are
 * run here exactly as written, and the numbers printed in their comments are
 * asserted. If the engine's output moves, these fail rather than the README
 * quietly going wrong.
 */
import { readFileSync } from 'node:fs';
import { before, after, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

const readme = readFileSync(new URL('../README.md', import.meta.url), 'utf8');

describe('README usage examples', () => {
  let gudhi;

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
  });

  after(() => gudhi.dispose());

  test('representative cycle example: the octagon loop', () => {
    const points = [];
    for (let i = 0; i < 8; i++) {
      points.push(Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8));
    }

    const result = gudhi.computeRipsPersistenceRipserWithRepresentatives(
      points,
      2,
      1,
      Number.POSITIVE_INFINITY,
      2,
      [1]
    );

    assert.equal(result.representatives.length, 1);
    const [loop] = result.representatives;
    assert.equal(loop.dimension, 1);
    assert.equal(loop.birth, 0.7653668522834778);
    assert.equal(loop.death, 1.8477590084075928);
    assert.deepEqual(loop.simplices, [
      [0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 6], [0, 7], [6, 7]
    ]);
    assert.deepEqual(loop.vertices, [0, 1, 2, 3, 4, 5, 6, 7]);

    // The birth and death are the two chord lengths of a regular octagon on
    // the unit circle, to float32 (Ripser's filtration precision).
    assert.ok(Math.abs(loop.birth - 2 * Math.sin(Math.PI / 8)) < 1e-7);
    assert.ok(Math.abs(loop.death - 2 * Math.sin((3 * Math.PI) / 8)) < 1e-7);

    // The README prints these values verbatim.
    assert.ok(readme.includes('0.7653668522834778'));
    assert.ok(readme.includes('1.8477590084075928'));
    assert.ok(readme.includes('[[0,1],[1,2],[2,3],[3,4],[4,5],[5,6],[0,7],[6,7]]'));
  });

  test('volume-optimal cycle example: the hollow tetrahedron', () => {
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
      { vertices: [0, 1, 2, 3], filtration: 4 }
    ];

    const all = gudhi.computeVolumeOptimalCyclesMergeTree(simplices, 3);
    assert.equal(all.length, 1);
    const [shell] = all;
    assert.equal(shell.found, true);
    assert.equal(shell.method, 'merge_tree');
    assert.equal(shell.dimension, 2);
    assert.equal(shell.birth, 3);
    assert.equal(shell.death, 4);
    assert.deepEqual(shell.cycleVertices, [0, 1, 2, 3]);
    assert.deepEqual(shell.cycleSimplices, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]);
    assert.deepEqual(shell.volumeSimplices, [[0, 1, 2, 3]]);

    const one = gudhi.computeVolumeOptimalCycle(simplices, 3, 3, 4);
    assert.deepEqual(one, shell);

    assert.ok(readme.includes('[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]'));
    assert.ok(readme.includes('[[0,1,2,3]]'));
  });

  test('both examples are present in the README Usage Examples', () => {
    assert.ok(readme.includes('### Representative Cycles (Ripser)'));
    assert.ok(readme.includes('### Volume-Optimal Cycles'));
    assert.ok(
      readme.indexOf('### Representative Cycles (Ripser)') < readme.indexOf('## API Reference')
    );
  });
});
