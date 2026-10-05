/**
 * The README's Representatives of Rips Bars and Volume-Optimal Cycles examples are
 * run here exactly as written, and the numbers printed in their comments are
 * asserted. If the engine's output moves, these fail rather than the README
 * quietly going wrong.
 */
import { readFileSync } from 'node:fs';
import { before, after, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { GudhiPersistentCohomology, materialize, flatten } from '../dist/persistent_cohomology.js';

const readme = readFileSync(new URL('../README.md', import.meta.url), 'utf8');

describe('README usage examples', () => {
  let gudhi;

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
  });

  after(() => gudhi.dispose());

  test('representative example: the octagon loop and its cocycle', () => {
    const points = [];
    for (let i = 0; i < 8; i++) {
      points.push(Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8));
    }

    const result = gudhi.computeRipsPersistenceWithRepresentatives(
      points,
      2,
      1,
      Number.POSITIVE_INFINITY,
      2,
      { dimensions: [1] }
    );

    assert.equal(result.kind, 'cycles');
    const representatives = materialize(result);
    assert.equal(representatives.length, 1);
    const [loop] = representatives;
    assert.equal(loop.dimension, 1);
    assert.equal(loop.birth, 0.7653668647301798);
    assert.equal(loop.death, 1.8477590650225735);
    assert.deepEqual(loop.simplices, [
      [0, 1], [1, 2], [3, 4], [5, 6], [4, 5], [6, 7], [2, 3], [0, 7]
    ]);
    assert.deepEqual(loop.vertices, [0, 1, 2, 3, 4, 5, 6, 7]);
    assert.equal(loop.pairIndex, 8);
    assert.deepEqual(materialize(result.pairs)[loop.pairIndex], { dimension: 1, birth: loop.birth, death: loop.death });

    // The birth and death are the two chord lengths of a regular octagon on
    // the unit circle (in double, to the rounding of the input coordinates).
    assert.ok(Math.abs(loop.birth - 2 * Math.sin(Math.PI / 8)) < 1e-15);
    assert.ok(Math.abs(loop.death - 2 * Math.sin((3 * Math.PI) / 8)) < 1e-15);
    // The same pairs as computeRipsPersistence.
    const key = (p) => `${p.dimension}:${p.birth}:${p.death}`;
    assert.deepEqual(materialize(result.pairs).map(key).sort(), materialize(gudhi.computeRipsPersistence(points, 2, 1)).map(key).sort());

    const [cocycle] = materialize(gudhi.computeRipsPersistenceWithRepresentatives(
      points, 2, 1, Number.POSITIVE_INFINITY, 2, { kind: 'cocycles', dimensions: [1] }
    ));
    assert.deepEqual(cocycle.simplices, [[0, 7], [0, 6], [1, 7]]);

    // The README prints these values verbatim.
    assert.ok(readme.includes('0.7653668647301798'));
    assert.ok(readme.includes('1.8477590650225735'));
    assert.ok(readme.includes('[[0,1],[1,2],[3,4],[5,6],[4,5],[6,7],[2,3],[0,7]]'));
    assert.ok(readme.includes('[[0,7],[0,6],[1,7]]'));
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

    const complex = flatten(simplices);
    const all = materialize(gudhi.computeVolumeOptimalCyclesMergeTree(complex, 3));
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

    const [one] = materialize(gudhi.computeVolumeOptimalCycle(complex, 3, 3, 4));
    assert.deepEqual(one, shell);
    assert.ok(readme.includes('const [shell] = materialize(gudhi.computeVolumeOptimalCyclesMergeTree(complex, 3));'));

    assert.ok(readme.includes('[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]'));
    assert.ok(readme.includes('[[0,1,2,3]]'));
  });

  test('volume-optimal cycle example: points in through the typed-array alpha complex', () => {
    const points3d = [
      { x: 0, y: 0, z: 0, weight: 0 },
      { x: 1, y: 0, z: 0, weight: 0 },
      { x: 0.5, y: Math.sqrt(3) / 2, z: 0, weight: 0 },
      { x: 0.5, y: Math.sqrt(3) / 6, z: Math.sqrt(2 / 3), weight: 0 }
    ];
    const alpha = gudhi.computeWeightedAlphaComplex(points3d);
    const cycles = gudhi.computeVolumeOptimalCyclesMergeTree(alpha, 3);
    assert.deepEqual(Array.from(cycles.births), [0.3333333333333333]);
    assert.deepEqual(Array.from(cycles.deaths), [0.375]);
    assert.deepEqual(Array.from(cycles.volumeVertices), [0, 1, 2, 3]);
    const all = materialize(cycles);
    assert.equal(all.length, 1);
    const [cavity] = all;
    assert.equal(cavity.birth, 0.3333333333333333);
    assert.equal(cavity.death, 0.375);
    assert.deepEqual(cavity.volumeSimplices, [[0, 1, 2, 3]]);
    assert.deepEqual(cavity.cycleSimplices, [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]]);
    // The same results from the object list (through flatten()) and from the bare arrays.
    assert.deepEqual(materialize(gudhi.computeVolumeOptimalCyclesMergeTree(flatten(materialize(alpha)), 3)), all);
    const { vertices, offsets, filtrations } = alpha;
    assert.deepEqual(materialize(gudhi.computeVolumeOptimalCyclesMergeTree({ vertices, offsets, filtrations }, 3)), all);

    assert.ok(readme.includes('console.log(cycles.births, cycles.deaths); // Float64Array [0.3333333333333333] Float64Array [0.375]'));
    assert.ok(readme.includes('const cycles = gudhi.computeVolumeOptimalCyclesMergeTree(alpha, 3);'));
    assert.ok(readme.includes('console.log(cavity.volumeSimplices);       // [[0,1,2,3]]'));
  });

  test('both examples are present in the README Usage Examples', () => {
    assert.ok(readme.includes('### Representatives of Rips Bars'));
    assert.ok(readme.includes('### Volume-Optimal Cycles'));
    assert.ok(
      readme.indexOf('### Representatives of Rips Bars') < readme.indexOf('## API Reference')
    );
  });
});
