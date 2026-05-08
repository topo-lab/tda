/**
 * Test Suite for Zigzag Persistence Validation & Utility Functions
 *
 * Tests createInsertOp, createRemoveOp, operationsToFlat, validateZigzagOperations
 */

import { describe, test } from 'node:test';
import assert from 'node:assert';
import {
  createInsertOp,
  createRemoveOp,
  operationsToFlat,
  validateZigzagOperations,
  ZigzagOpType,
  validateCubicalInput
} from '../dist/types.js';

describe('createInsertOp', () => {
  test('creates vertex insert operation', () => {
    const op = createInsertOp(0, [], 0, 0.0);
    assert.strictEqual(op.op_type, ZigzagOpType.INSERT);
    assert.strictEqual(op.cell_id, 0);
    assert.deepStrictEqual(op.boundary, []);
    assert.strictEqual(op.dimension, 0);
    assert.strictEqual(op.filtration, 0.0);
  });

  test('creates edge insert operation with boundary', () => {
    const op = createInsertOp(2, [0, 1], 1, 0.5);
    assert.strictEqual(op.op_type, ZigzagOpType.INSERT);
    assert.strictEqual(op.cell_id, 2);
    assert.deepStrictEqual(op.boundary, [0, 1]);
    assert.strictEqual(op.dimension, 1);
    assert.strictEqual(op.filtration, 0.5);
  });

  test('uses default filtration 0', () => {
    const op = createInsertOp(0, [], 0);
    assert.strictEqual(op.filtration, 0);
  });
});

describe('createRemoveOp', () => {
  test('creates remove operation', () => {
    const op = createRemoveOp(2, 1.0);
    assert.strictEqual(op.op_type, ZigzagOpType.REMOVE);
    assert.strictEqual(op.cell_id, 2);
    assert.deepStrictEqual(op.boundary, []);
    assert.strictEqual(op.dimension, 0);
    assert.strictEqual(op.filtration, 1.0);
  });

  test('uses default filtration 0', () => {
    const op = createRemoveOp(5);
    assert.strictEqual(op.filtration, 0);
  });
});

describe('operationsToFlat', () => {
  test('converts single vertex insert', () => {
    const ops = [createInsertOp(0, [], 0, 0.1)];
    const flat = operationsToFlat(ops);
    // [op_type, cell_id, dimension, filtration, boundary_size]
    assert.deepStrictEqual(flat, [0, 0, 0, 0.1, 0]);
  });

  test('converts edge insert with boundary', () => {
    const ops = [createInsertOp(3, [0, 1], 1, 0.5)];
    const flat = operationsToFlat(ops);
    // [op_type, cell_id, dimension, filtration, boundary_size, ...boundary]
    assert.deepStrictEqual(flat, [0, 3, 1, 0.5, 2, 0, 1]);
  });

  test('converts remove operation', () => {
    const ops = [createRemoveOp(3, 1.0)];
    const flat = operationsToFlat(ops);
    assert.deepStrictEqual(flat, [1, 3, 0, 1.0, 0]);
  });

  test('converts sequence of operations', () => {
    const ops = [
      createInsertOp(0, [], 0, 0.0),
      createInsertOp(1, [], 0, 0.1),
      createInsertOp(2, [0, 1], 1, 0.2),
      createRemoveOp(2, 0.3),
    ];
    const flat = operationsToFlat(ops);
    assert.deepStrictEqual(flat, [
      0, 0, 0, 0.0, 0,       // insert vertex 0
      0, 1, 0, 0.1, 0,       // insert vertex 1
      0, 2, 1, 0.2, 2, 0, 1, // insert edge {0,1}
      1, 2, 0, 0.3, 0,       // remove edge
    ]);
  });

  test('handles empty operations', () => {
    const flat = operationsToFlat([]);
    assert.deepStrictEqual(flat, []);
  });
});

describe('validateZigzagOperations', () => {
  test('accepts valid insert-only sequence', () => {
    const ops = [
      createInsertOp(0, [], 0),
      createInsertOp(1, [], 0),
      createInsertOp(2, [0, 1], 1),
    ];
    assert.doesNotThrow(() => validateZigzagOperations(ops));
  });

  test('accepts valid insert+remove sequence', () => {
    const ops = [
      createInsertOp(0, [], 0),
      createInsertOp(1, [], 0),
      createInsertOp(2, [0, 1], 1),
      createRemoveOp(2),
    ];
    assert.doesNotThrow(() => validateZigzagOperations(ops));
  });

  test('rejects non-array input', () => {
    assert.throws(
      () => validateZigzagOperations('not an array'),
      /must be an array/
    );
  });

  test('rejects empty operations', () => {
    assert.throws(
      () => validateZigzagOperations([]),
      /cannot be empty/
    );
  });

  test('rejects invalid operation type', () => {
    const ops = [{ op_type: 5, cell_id: 0, boundary: [], dimension: 0, filtration: 0 }];
    assert.throws(
      () => validateZigzagOperations(ops),
      /Invalid operation type/
    );
  });

  test('rejects non-integer cell_id', () => {
    const ops = [{ op_type: 0, cell_id: 1.5, boundary: [], dimension: 0, filtration: 0 }];
    assert.throws(
      () => validateZigzagOperations(ops),
      /Invalid cell_id/
    );
  });

  test('rejects negative dimension', () => {
    const ops = [{ op_type: 0, cell_id: 0, boundary: [], dimension: -1, filtration: 0 }];
    assert.throws(
      () => validateZigzagOperations(ops),
      /Invalid dimension/
    );
  });

  test('rejects boundary referencing non-existent cell', () => {
    const ops = [
      createInsertOp(0, [], 0),
      createInsertOp(2, [0, 99], 1),  // cell 99 doesn't exist
    ];
    assert.throws(
      () => validateZigzagOperations(ops),
      /non-existent cell/
    );
  });

  test('rejects removing non-existent cell', () => {
    const ops = [
      createInsertOp(0, [], 0),
      createRemoveOp(99),  // cell 99 doesn't exist
    ];
    assert.throws(
      () => validateZigzagOperations(ops),
      /does not exist/
    );
  });
});

describe('validateCubicalInput', () => {
  test('accepts valid 2D input', () => {
    assert.doesNotThrow(() => validateCubicalInput([2, 3], [1, 2, 3, 4, 5, 6]));
  });

  test('accepts valid 3D input', () => {
    assert.doesNotThrow(() => validateCubicalInput([2, 2, 2], [1, 2, 3, 4, 5, 6, 7, 8]));
  });

  test('rejects empty dimensions', () => {
    assert.throws(
      () => validateCubicalInput([], [1, 2]),
      /non-empty array/
    );
  });

  test('rejects non-positive dimension', () => {
    assert.throws(
      () => validateCubicalInput([0, 3], [1, 2, 3]),
      /positive integer/
    );
  });

  test('rejects mismatched data size', () => {
    assert.throws(
      () => validateCubicalInput([2, 3], [1, 2, 3]),  // expects 6
      /does not match/
    );
  });

  test('rejects non-finite values', () => {
    assert.throws(
      () => validateCubicalInput([2, 2], [1, NaN, 3, 4]),
      /finite numbers/
    );
  });

  test('rejects Infinity values', () => {
    assert.throws(
      () => validateCubicalInput([2, 2], [1, Infinity, 3, 4]),
      /finite numbers/
    );
  });
});
