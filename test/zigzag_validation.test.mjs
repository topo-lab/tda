/**
 * Test Suite for the input checks of zigzagPersistence, the operation
 * builders insertOp / removeOp, and the input checks of cubicalPersistence.
 *
 * 0.2 exported checking and conversion helpers (validateZigzagOperations,
 * operationsToFlat, ZigzagOpType, validateCubicalInput); 0.3 removed them:
 * the functions check their own input. A wrong type is a TypeError and a
 * value out of range a RangeError, both naming ops[i].field (the TypeScript
 * checks); an operation sequence that is not a zigzag of cell complexes is a
 * RangeError carrying the engine's message, which names the operation.
 * operationsToFlat (the flat record layout handed to the module) is internal
 * now and its tests are gone with it.
 */

import { describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { load, insertOp, removeOp, zigzagPersistence, cubicalPersistence } from '@topolab/tda';

await load();

const typeError = (message) => ({ name: 'TypeError', message });
const rangeError = (message) => ({ name: 'RangeError', message });

describe('insertOp', () => {
  test('creates a vertex insertion', () => {
    assert.deepStrictEqual(insertOp(0, [], 0, 0.0), { type: 'insert', cell: 0, boundary: [], dim: 0, value: 0 });
  });

  test('creates an edge insertion with its boundary', () => {
    const op = insertOp(2, [0, 1], 1, 0.5);
    assert.strictEqual(op.type, 'insert');
    assert.strictEqual(op.cell, 2);
    assert.deepStrictEqual(op.boundary, [0, 1]);
    assert.strictEqual(op.dim, 1);
    assert.strictEqual(op.value, 0.5);
  });

  test('without a value the operation has none (no default 0)', () => {
    const op = insertOp(0, [], 0);
    assert.deepStrictEqual(op, { type: 'insert', cell: 0, boundary: [], dim: 0 });
    assert.ok(!('value' in op));
  });
});

describe('removeOp', () => {
  test('creates a removal', () => {
    assert.deepStrictEqual(removeOp(2, 1.0), { type: 'remove', cell: 2, value: 1 });
  });

  test('without a value the operation has none (no default 0)', () => {
    const op = removeOp(5);
    assert.deepStrictEqual(op, { type: 'remove', cell: 5 });
    assert.ok(!('value' in op));
  });
});

describe('zigzagPersistence checks its operations', () => {
  test('accepts a valid insert-only sequence', () => {
    const ops = [insertOp(0, [], 0), insertOp(1, [], 0), insertOp(2, [0, 1], 1)];
    assert.doesNotThrow(() => zigzagPersistence(ops));
  });

  test('accepts a valid insert+remove sequence', () => {
    const ops = [insertOp(0, [], 0), insertOp(1, [], 0), insertOp(2, [0, 1], 1), removeOp(2)];
    assert.doesNotThrow(() => zigzagPersistence(ops));
  });

  test('rejects a non-array', () => {
    assert.throws(() => zigzagPersistence('not an array'), typeError('ops must be an array of operations, got string not an array'));
    assert.throws(() => zigzagPersistence(undefined), typeError('ops must be an array of operations, got undefined'));
  });

  test('rejects an empty packed sequence as it rejects an empty array', () => {
    assert.throws(() => zigzagPersistence({ records: new Float64Array(0) }), rangeError('ops.records must hold at least one operation'));
    assert.throws(() => zigzagPersistence({ records: new Float64Array(0), withValues: true }), rangeError('ops.records must hold at least one operation'));
  });

  test('rejects an empty sequence', () => {
    assert.throws(() => zigzagPersistence([]), rangeError('ops must hold at least one operation'));
  });

  test('rejects an operation that is not an object', () => {
    assert.throws(() => zigzagPersistence([insertOp(0, [], 0), null]), typeError('ops[1] must be an operation, got null'));
  });

  test('rejects an invalid operation type', () => {
    assert.throws(() => zigzagPersistence([{ type: 'add', cell: 0, boundary: [], dim: 0 }]), rangeError('ops[0].type must be "insert" or "remove", got "add"'));
    // The 0.2 numeric op_type is not an operation type.
    assert.throws(() => zigzagPersistence([{ type: 5, cell: 0, boundary: [], dim: 0 }]), typeError('ops[0].type must be a string, got number 5'));
  });

  test('rejects a cell id that is not a 32-bit integer', () => {
    assert.throws(() => zigzagPersistence([{ type: 'insert', cell: 1.5, boundary: [], dim: 0 }]), rangeError('ops[0].cell must be an integer from -2147483648 to 2147483647, got 1.5'));
    assert.throws(() => zigzagPersistence([{ type: 'insert', cell: 2 ** 31, boundary: [], dim: 0 }]), rangeError('ops[0].cell must be an integer from -2147483648 to 2147483647, got 2147483648'));
    assert.throws(() => zigzagPersistence([{ type: 'insert', cell: '1', boundary: [], dim: 0 }]), typeError('ops[0].cell must be a number, got string 1'));
  });

  test('rejects a negative or missing dimension', () => {
    assert.throws(() => zigzagPersistence([{ type: 'insert', cell: 0, boundary: [], dim: -1 }]), rangeError('ops[0].dim must be an integer from 0 to 2147483647, got -1'));
    assert.throws(() => zigzagPersistence([{ type: 'insert', cell: 0, boundary: [] }]), typeError('ops[0].dim must be a number, got undefined'));
  });

  test('rejects a missing boundary or a boundary id that is not an integer', () => {
    assert.throws(() => zigzagPersistence([{ type: 'insert', cell: 0, dim: 0 }]), typeError('ops[0].boundary must be an array of cell ids, got undefined'));
    assert.throws(() => zigzagPersistence([insertOp(0, [], 0), insertOp(1, [0, 1.5], 1)]), rangeError('ops[1].boundary[1] must be an integer from -2147483648 to 2147483647, got 1.5'));
    // A hole or an entry that is not a number: a TypeError naming the operation and the index.
    const hole = [0, 1];
    delete hole[1];
    for (const [boundary, got] of [[hole, 'undefined'], [[0, '1'], 'string 1'], [[0, null], 'null'], [[0, true], 'boolean true']]) {
      assert.throws(() => zigzagPersistence([insertOp(0, [], 0), insertOp(1, [], 0), insertOp(2, boundary, 1)]),
        typeError(`ops[2].boundary[1] must be a number, got ${got}`));
    }
    // A hole among the operations is refused too.
    const ops = [insertOp(0, [], 0), insertOp(1, [], 0), insertOp(2, [0, 1], 1)];
    delete ops[1];
    assert.throws(() => zigzagPersistence(ops), typeError('ops[1] must be an operation, got undefined'));
  });

  test('rejects a value that is not a number, and values on some operations only', () => {
    assert.throws(() => zigzagPersistence([insertOp(0, [], 0, '1')]), typeError('ops[0].value must be a number, got string 1'));
    assert.throws(() => zigzagPersistence([insertOp(0, [], 0, 0), insertOp(1, [], 0)]), rangeError('ops[1].value is missing: give every operation a value, or none'));
    assert.throws(() => zigzagPersistence([insertOp(0, [], 0), insertOp(1, [], 0, 1)]), rangeError('ops[0].value is missing: give every operation a value, or none'));
  });

  // Refused by the engine: the sequence is not a zigzag of cell complexes,
  // or its values are not monotone. The engine's message names the operation.
  test('rejects a boundary referencing a cell that is not in the complex', () => {
    const ops = [insertOp(0, [], 0), insertOp(2, [0, 99], 1)]; // cell 99 does not exist
    assert.throws(() => zigzagPersistence(ops), rangeError('zigzag: operation 1 inserts cell 2 with the face 99, which is not in the complex'));
  });

  test('rejects removing a cell that is not in the complex', () => {
    assert.throws(() => zigzagPersistence([insertOp(0, [], 0), removeOp(99)]), rangeError('zigzag: operation 1 removes cell 99, which is not in the complex'));
    assert.throws(() => zigzagPersistence([removeOp(0)]), rangeError('zigzag: operation 0 removes cell 0, which is not in the complex'));
  });

  test('rejects inserting a cell twice and removing a cell before its coface', () => {
    assert.throws(() => zigzagPersistence([insertOp(0, [], 0), insertOp(0, [], 0)]), rangeError('zigzag: operation 1 inserts cell 0, which is already in the complex'));
    assert.throws(
      () => zigzagPersistence([insertOp(0, [], 0), insertOp(1, [], 0), insertOp(2, [0, 1], 1), removeOp(0)]),
      rangeError('zigzag: operation 3 removes cell 0 while its coface 2 is still in the complex'),
    );
  });

  test('rejects boundaries of the wrong size or dimension', () => {
    assert.throws(() => zigzagPersistence([insertOp(0, [], 0), insertOp(2, [0], 1)]), rangeError('zigzag: operation 1 inserts the edge 2 with 1 face; an edge has two vertices'));
    assert.throws(() => zigzagPersistence([insertOp(0, [], 0), insertOp(1, [0], 0)]), rangeError('zigzag: operation 1 inserts the vertex 1 with faces'));
    assert.throws(
      () => zigzagPersistence([insertOp(0, [], 0), insertOp(1, [], 0), insertOp(2, [0, 1], 1), insertOp(3, [0, 1, 2], 2)]),
      rangeError('zigzag: operation 3 inserts cell 3 of dimension 2 with the face 0 of dimension 0'),
    );
  });

  test('rejects a cell whose faces do not form a cycle, and accepts a bigon', () => {
    const triangle = [insertOp(0, [], 0), insertOp(1, [], 0), insertOp(2, [], 0), insertOp(3, [0, 1], 1), insertOp(4, [1, 2], 1), insertOp(5, [0, 2], 1)];
    assert.throws(
      () => zigzagPersistence([...triangle, insertOp(6, [3, 4], 2)]),
      rangeError('zigzag: operation 6 inserts cell 6, whose faces do not form a cycle: the cell 0 is a face of 1 of them, an odd number'),
    );
    assert.deepEqual(zigzagPersistence([...triangle, insertOp(6, [3, 4, 5], 2)]).indexPairs.map((a) => Array.from(a)), [[1, 3, 2, 4, 0, Infinity], [5, 6], []]);
    // Two edges on the same two vertices bound a disc over Z/2.
    const bigon = [insertOp(0, [], 0), insertOp(1, [], 0), insertOp(2, [0, 1], 1), insertOp(3, [0, 1], 1), insertOp(4, [2, 3], 2)];
    assert.deepEqual(zigzagPersistence(bigon).indexPairs.map((a) => Array.from(a)), [[1, 2, 0, Infinity], [3, 4], []]);
  });

  test('rejects NaN and non-monotone values', () => {
    assert.throws(() => zigzagPersistence([insertOp(0, [], 0, 0), insertOp(1, [], 0, NaN)]), rangeError('zigzag: operation 1 has a NaN filtration value'));
    assert.throws(
      () => zigzagPersistence([insertOp(0, [], 0, 0), insertOp(1, [], 0, 2), insertOp(2, [0, 1], 1, 1)]),
      rangeError('zigzag: filtration values must be monotone (all non-decreasing or all non-increasing); operation 2 goes from 2.000000 to 1.000000 after the values went the other way'),
    );
  });
});

describe('cubicalPersistence checks its image (was validateCubicalInput)', () => {
  // 0.2 dimensions [width, height] (fastest axis first) are 0.3 shape [height, width].
  const image = (shape, values) => ({ values: Float64Array.from(values), shape });

  test('accepts a valid 2D image', () => {
    assert.doesNotThrow(() => cubicalPersistence(image([3, 2], [1, 2, 3, 4, 5, 6])));
  });

  test('accepts a valid 3D volume', () => {
    assert.doesNotThrow(() => cubicalPersistence(image([2, 2, 2], [1, 2, 3, 4, 5, 6, 7, 8])));
  });

  test('rejects an empty shape', () => {
    assert.throws(() => cubicalPersistence(image([], [1, 2])), rangeError('image.shape must have from 1 to 16 axes, got 0'));
  });

  test('rejects a non-positive extent', () => {
    assert.throws(() => cubicalPersistence(image([3, 0], [1, 2, 3])), rangeError('image.shape[1] must be an integer from 1 to 4294967295, got 0'));
  });

  test('rejects a value count that does not match the shape', () => {
    assert.throws(() => cubicalPersistence(image([3, 2], [1, 2, 3])), rangeError('image.values must have one value per cell of the shape (6), got length 3'));
  });

  test('rejects NaN values', () => {
    assert.throws(() => cubicalPersistence(image([2, 2], [1, NaN, 3, 4])), rangeError('image.values[1] must be finite, got NaN'));
  });

  test('rejects Infinity values', () => {
    assert.throws(() => cubicalPersistence(image([2, 2], [1, Infinity, 3, 4])), rangeError('image.values[1] must be finite, got Infinity'));
  });

  test('rejects values that are not a Float64Array', () => {
    assert.throws(() => cubicalPersistence({ values: [1, 2, 3, 4], shape: [2, 2] }), typeError('image.values must be a Float64Array, got an array'));
  });
});
