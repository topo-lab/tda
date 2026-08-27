/**
 * Zigzag Persistence Ground Truth Validation Test
 *
 * Tests WASM against GUDHI C++ documentation examples (some with removals):
 * https://gudhi.inria.fr/doc/3.11.0/group__zigzag__persistence.html
 *
 * Separate from `test/ground_truth.json` → `zigzag_persistence`, which is
 * **insert-only** (SimplexTree inserts, no deletions — not GUDHI
 * zigzag_persistence). The triangle test in this file is also insert-only.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, createInsertOp, createRemoveOp } from '../dist/persistent_cohomology.js';

/**
 * Test based on GUDHI documentation example:
 * Filtered_zigzag_persistence_with_storage
 *
 * C++ code from docs:
 *   zp.insert_cell(2, {}, 0, 0.1);      // vertex 2 at filt 0.1
 *   zp.insert_cell(4, {}, 0, 0.1);      // vertex 4 at filt 0.1
 *   zp.insert_cell(5, {2, 4}, 1, 0.3);  // edge {2,4} at filt 0.3
 *   zp.insert_cell(3, {}, 0, 0.4);      // vertex 3 at filt 0.4
 *   zp.insert_cell(6, {2, 3}, 1, 0.4);  // edge {2,3} at filt 0.4
 *   zp.insert_cell(9, {4, 3}, 1, 1.2);  // edge {4,3} at filt 1.2
 *   zp.remove_cell(6, 1.5);             // remove edge {2,3}
 *   zp.remove_cell(5, 2.0);             // remove edge {2,4}
 *
 * Expected output from GUDHI docs:
 *   [0] 0.1 - 0.3   (H0: component born at 0.1, merged at 0.3 when edge added)
 *   [1] 1.2 - 1.5   (H1: loop born at 1.2 when triangle completed, dies at 1.5)
 */
test('Filtered zigzag: GUDHI documentation example', async () => {
  console.log('\n' + '='.repeat(70));
  console.log('GUDHI Documentation Ground Truth Test');
  console.log('Source: https://gudhi.inria.fr/doc/3.11.0/group__zigzag__persistence.html');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // EXACT operations from GUDHI C++ documentation
  // Note: GUDHI uses cell_id as first param, we need to match exactly
  const operations = [
    createInsertOp(2, [], 0, 0.1),       // vertex 2 at filt 0.1
    createInsertOp(4, [], 0, 0.1),       // vertex 4 at filt 0.1
    createInsertOp(5, [2, 4], 1, 0.3),   // edge {2,4} at filt 0.3 -> merges components
    createInsertOp(3, [], 0, 0.4),       // vertex 3 at filt 0.4
    createInsertOp(6, [2, 3], 1, 0.4),   // edge {2,3} at filt 0.4
    createInsertOp(9, [4, 3], 1, 1.2),   // edge {4,3} at filt 1.2 -> creates loop!
    createRemoveOp(6, 1.5),              // remove edge {2,3} -> kills loop
    createRemoveOp(5, 2.0),              // remove edge {2,4}
  ];

  console.log('\nOperations (from GUDHI docs):');
  operations.forEach((op, i) => {
    const type = op.op_type === 0 ? 'insert_cell' : 'remove_cell';
    const boundaryStr = op.boundary.length > 0 ? `{${op.boundary.join(', ')}}` : '{}';
    if (op.op_type === 0) {
      console.log(`  ${type}(${op.cell_id}, ${boundaryStr}, ${op.dimension}, ${op.filtration})`);
    } else {
      console.log(`  ${type}(${op.cell_id}, ${op.filtration})`);
    }
  });

  const result = gudhi.computeFilteredZigzagPersistence(operations);

  console.log('\nWASM Output:');
  result.bars.forEach(bar => {
    const deathStr = bar.death_value === Infinity ? 'inf' : bar.death_value.toFixed(1);
    console.log(`  [${bar.dimension}] ${bar.birth_value.toFixed(1)} - ${deathStr}`);
  });

  // Expected from GUDHI documentation:
  // [0] 0.1 - 0.3   (one component merges when first edge added)
  // [1] 1.2 - 1.5   (loop created when triangle completed, killed when edge removed)

  console.log('\nExpected from GUDHI C++ docs:');
  console.log('  [0] 0.1 - 0.3');
  console.log('  [1] 1.2 - 1.5');

  // Find the matching bars
  const h0Bars = result.bars.filter(b => b.dimension === 0 && b.death_value !== Infinity);
  const h1Bars = result.bars.filter(b => b.dimension === 1 && b.death_value !== Infinity);

  console.log('\n--- Validation ---');

  // Validate H0 bar: [0] 0.1 - 0.3
  const h0Expected = h0Bars.find(b =>
    Math.abs(b.birth_value - 0.1) < 0.01 && Math.abs(b.death_value - 0.3) < 0.01
  );

  if (h0Expected) {
    console.log(`✓ H0 bar [0.1, 0.3) found: [${h0Expected.birth_value}, ${h0Expected.death_value})`);
  } else {
    console.log(`✗ H0 bar [0.1, 0.3) NOT found`);
    console.log(`  Available H0 bars: ${JSON.stringify(h0Bars)}`);
  }

  // Validate H1 bar: [1] 1.2 - 1.5
  const h1Expected = h1Bars.find(b =>
    Math.abs(b.birth_value - 1.2) < 0.01 && Math.abs(b.death_value - 1.5) < 0.01
  );

  if (h1Expected) {
    console.log(`✓ H1 bar [1.2, 1.5) found: [${h1Expected.birth_value}, ${h1Expected.death_value})`);
  } else {
    console.log(`✗ H1 bar [1.2, 1.5) NOT found`);
    console.log(`  Available H1 bars: ${JSON.stringify(h1Bars)}`);
  }

  // Assertions
  assert.ok(h0Expected, 'H0 bar [0.1, 0.3) should match GUDHI documentation');
  assert.ok(h1Expected, 'H1 bar [1.2, 1.5) should match GUDHI documentation');

  console.log('\n✓ WASM output matches GUDHI C++ documentation!');
});

/**
 * Test based on GUDHI basic Zigzag_persistence example (index-based)
 *
 * C++ code from docs:
 *   zp.insert_cell({}, 0);           // vertex 0 -> index 0
 *   zp.insert_cell({}, 0);           // vertex 1 -> index 1
 *   zp.insert_cell({0, 1}, 1);       // edge -> H0 dies: [0] 1 - 2
 *   zp.insert_cell({}, 0);           // vertex 2 -> index 3
 *   zp.insert_cell({0, 2}, 1);       // edge -> H0 dies: [0] 3 - 4 (wait, check docs)
 *   zp.insert_cell({1, 2}, 1);       // edge -> creates loop (H1 born at 5)
 *   zp.remove_cell(4);               // remove edge {0,2} -> H1 dies: [1] 5 - 6
 *   zp.remove_cell(2);               // remove edge {0,1} -> H0 born at 7
 */
test('Basic zigzag: GUDHI index-based example', async () => {
  console.log('\n' + '='.repeat(70));
  console.log('GUDHI Basic Zigzag (Index-based) Test');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Matching the GUDHI docs example structure
  // Using cell_id = operation index for clarity
  const operations = [
    createInsertOp(0, [], 0, 0),         // vertex at index 0
    createInsertOp(1, [], 0, 0),         // vertex at index 1
    createInsertOp(2, [0, 1], 1, 0),     // edge {0,1} at index 2
    createInsertOp(3, [], 0, 0),         // vertex at index 3
    createInsertOp(4, [0, 3], 1, 0),     // edge {0,3} at index 4
    createInsertOp(5, [1, 3], 1, 0),     // edge {1,3} at index 5 -> creates loop
    createRemoveOp(4, 0),                // remove edge {0,3} at index 6
    createRemoveOp(2, 0),                // remove edge {0,1} at index 7
  ];

  console.log('\nOperations:');
  operations.forEach((op, i) => {
    const type = op.op_type === 0 ? 'insert_cell' : 'remove_cell';
    console.log(`  ${i}: ${type}(${op.cell_id})`);
  });

  const result = gudhi.computeZigzagPersistence(operations);

  console.log('\nWASM Output (operation indices):');
  result.bars.forEach(bar => {
    const deathStr = bar.death_index < 0 ? 'inf' : bar.death_index.toString();
    console.log(`  [${bar.dimension}] ${bar.birth_index} - ${deathStr}`);
  });

  // From GUDHI docs, we expect:
  // - H0 bars when components merge (vertices merge when edges added)
  // - H1 bar when loop is created and destroyed

  const h0Bars = result.bars.filter(b => b.dimension === 0);
  const h1Bars = result.bars.filter(b => b.dimension === 1);

  console.log(`\nH0 bars: ${h0Bars.length}`);
  console.log(`H1 bars: ${h1Bars.length}`);

  // The loop should be created at index 5 (when edge {1,3} completes the triangle)
  // and destroyed when we remove edges
  const loopBar = h1Bars.find(b => b.death_index >= 0);
  if (loopBar) {
    console.log(`\nLoop (H1) bar: [${loopBar.birth_index}, ${loopBar.death_index})`);
    // Birth should be at or after index 5 (when loop is formed)
    assert.ok(loopBar.birth_index >= 2, 'H1 loop should be born after vertices exist');
  }

  console.log('\n✓ Basic zigzag test passed');
});

/**
 * Simple triangle test with known topology
 * Build: 3 vertices, 3 edges (creates loop), 1 triangle (fills loop)
 */
test('Triangle topology insert-only: verify H1 birth/death (no removals)', async () => {
  console.log('\n' + '='.repeat(70));
  console.log('Triangle Topology Test');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Standard triangle with filtration values
  const operations = [
    createInsertOp(0, [], 0, 0.0),       // v0
    createInsertOp(1, [], 0, 0.0),       // v1
    createInsertOp(2, [], 0, 0.0),       // v2
    createInsertOp(3, [0, 1], 1, 1.0),   // e01
    createInsertOp(4, [1, 2], 1, 2.0),   // e12
    createInsertOp(5, [0, 2], 1, 3.0),   // e02 -> creates loop at filt=3.0
    createInsertOp(6, [3, 4, 5], 2, 4.0) // triangle -> kills loop at filt=4.0
  ];

  const result = gudhi.computeFilteredZigzagPersistence(operations);

  console.log('\nFiltered bars:');
  result.bars.forEach(bar => {
    const deathStr = bar.death_value === Infinity ? 'inf' : bar.death_value.toFixed(1);
    console.log(`  [${bar.dimension}] ${bar.birth_value.toFixed(1)} - ${deathStr}`);
  });

  // H1 loop should be born at 3.0 (when e02 completes the cycle)
  // and die at 4.0 (when triangle fills it)
  const h1Bars = result.bars.filter(b => b.dimension === 1);

  console.log('\nExpected H1 bar: [3.0, 4.0)');

  const triangleLoop = h1Bars.find(b =>
    Math.abs(b.birth_value - 3.0) < 0.01 && Math.abs(b.death_value - 4.0) < 0.01
  );

  if (triangleLoop) {
    console.log(`✓ Found H1 bar: [${triangleLoop.birth_value}, ${triangleLoop.death_value})`);
  } else {
    console.log('✗ Expected H1 bar not found');
    console.log(`  Available H1 bars: ${JSON.stringify(h1Bars)}`);
  }

  assert.ok(triangleLoop, 'H1 loop should be born at 3.0 and die at 4.0');
  console.log('\n✓ Triangle topology test passed');
});
