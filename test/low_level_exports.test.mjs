/**
 * Contract tests for Embind exports that sit below the public class wrapper.
 *
 * These functions used to be touched only by cpp_coverage_driver.mjs.  That
 * made them count as covered without checking their returned values.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import {
  GudhiPersistentCohomology,
  createInsertOp,
  operationsToFlat,
} from '../dist/persistent_cohomology.js';

function makePairVector(module, pairs) {
  const vector = new module.VectorPersistencePair();
  for (const pair of pairs) vector.push_back(pair);
  return vector;
}

function takePairVector(vector) {
  try {
    const pairs = [];
    for (let i = 0; i < vector.size(); i++) pairs.push(vector.get(i));
    return pairs;
  } finally {
    vector.delete();
  }
}

function takeIntVector(vector) {
  try {
    const values = [];
    for (let i = 0; i < vector.size(); i++) values.push(vector.get(i));
    return values;
  } finally {
    vector.delete();
  }
}

test('low-level persistence-pair filters return the requested pairs', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  const module = gudhi.module;
  const input = [
    { dimension: 0, birth: 0, death: 0.5 },
    { dimension: 1, birth: 1, death: 3 },
    { dimension: 2, birth: 2, death: Infinity },
  ];
  const pairs = makePairVector(module, input);

  try {
    assert.deepStrictEqual(takePairVector(module.filterByLifetime(pairs, 1)), input.slice(1));
    assert.deepStrictEqual(
      takePairVector(module.getPersistencePairsByDimension(pairs, 1)),
      [input[1]]
    );
    assert.deepStrictEqual(
      takePairVector(module.getPersistencePairsByDimension(pairs, -1)),
      input
    );
    assert.deepStrictEqual(takePairVector(module.getEssentialPairs(pairs)), [input[2]]);
    assert.strictEqual(
      module.outputDiagram(pairs),
      '0 0.000000 0.500000\n1 1.000000 3.000000\n2 2.000000 inf\n'
    );
  } finally {
    pairs.delete();
    gudhi.dispose();
  }
});

test('low-level persistent Betti and simplex-pair exports have exact cycle results', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  const module = gudhi.module;
  const cycle = [
    { vertices: [0], filtration: 0 },
    { vertices: [1], filtration: 0 },
    { vertices: [2], filtration: 0 },
    { vertices: [0, 1], filtration: 1 },
    { vertices: [1, 2], filtration: 1 },
    { vertices: [0, 2], filtration: 1 },
  ];
  const simplices = gudhi.buildVectorSimplexData(cycle);

  try {
    assert.deepStrictEqual(
      takeIntVector(module.computePersistentBettiNumbers(simplices, 1, 2, 2)),
      [1, 1]
    );
    assert.strictEqual(module.computePersistentBettiNumber(simplices, 1, 1, 2, 2), 1);
    assert.strictEqual(module.computePersistentBettiNumber(simplices, -1, 1, 2, 2), 0);
    assert.strictEqual(module.computePersistentBettiNumber(simplices, 7, 1, 2, 2), 0);

    const simplexPairs = module.getPersistentPairs(simplices, 2);
    try {
      assert.strictEqual(simplexPairs.size(), 4);
      let essentialLoop = null;
      for (let i = 0; i < simplexPairs.size(); i++) {
        const pair = simplexPairs.get(i);
        const birthSimplex = pair.birth_simplex;
        const deathSimplex = pair.death_simplex;
        try {
          if (pair.dimension === 1 && pair.death_time === Infinity) {
            essentialLoop = {
              birth: pair.birth_time,
              birthDimension: birthSimplex.size() - 1,
              deathSimplexSize: deathSimplex.size(),
            };
          }
        } finally {
          birthSimplex.delete();
          deathSimplex.delete();
          pair.delete();
        }
      }
      assert.deepStrictEqual(essentialLoop, {
        birth: 1,
        birthDimension: 1,
        deathSimplexSize: 0,
      });
    } finally {
      simplexPairs.delete();
    }
  } finally {
    simplices.delete();
    gudhi.dispose();
  }
});

test('low-level zigzag constructors and flat-array entry points preserve the contract', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  const module = gudhi.module;

  const boundary = new module.VectorInt();
  boundary.push_back(3);
  boundary.push_back(4);
  const insert = module.createInsertOperation(8, boundary, 1, 2.5);
  const remove = module.createRemoveOperation(8, 3.5);
  try {
    assert.deepStrictEqual(
      {
        op_type: insert.op_type,
        cell_id: insert.cell_id,
        dimension: insert.dimension,
        filtration: insert.filtration,
        boundary: takeIntVector(insert.boundary),
      },
      { op_type: 0, cell_id: 8, dimension: 1, filtration: 2.5, boundary: [3, 4] }
    );
    assert.deepStrictEqual(
      {
        op_type: remove.op_type,
        cell_id: remove.cell_id,
        dimension: remove.dimension,
        filtration: remove.filtration,
        boundary: takeIntVector(remove.boundary),
      },
      { op_type: 1, cell_id: 8, dimension: 0, filtration: 3.5, boundary: [] }
    );
  } finally {
    boundary.delete();
  }

  const operations = [
    createInsertOp(0, [], 0, 0),
    createInsertOp(1, [], 0, 0.1),
    createInsertOp(2, [], 0, 0.2),
    createInsertOp(3, [0, 1], 1, 0.3),
    createInsertOp(4, [1, 2], 1, 0.4),
    createInsertOp(5, [0, 2], 1, 0.5),
    createInsertOp(6, [3, 4, 5], 2, 0.6),
  ];
  const flat = new module.VectorDouble();
  for (const value of operationsToFlat(operations)) flat.push_back(value);

  try {
    assert.deepStrictEqual(module.computeZigzagPersistenceFromFlat(flat), [
      { dimension: 0, birth: 1, death: 3 },
      { dimension: 0, birth: 2, death: 4 },
      { dimension: 1, birth: 5, death: 6 },
      { dimension: 0, birth: 0, death: -1 },
    ]);
    assert.deepStrictEqual(module.computeFilteredZigzagPersistenceFromFlat(flat), [
      { dimension: 0, birth: 0.1, death: 0.3 },
      { dimension: 0, birth: 0.2, death: 0.4 },
      { dimension: 1, birth: 0.5, death: 0.6 },
      { dimension: 0, birth: 0, death: Infinity },
    ]);
  } finally {
    flat.delete();
    gudhi.dispose();
  }
});
