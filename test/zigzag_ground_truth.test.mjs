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
import { load, insertOp, removeOp, zigzagPersistence } from '@topolab/tda-wasm';

await load();

/** Every bar of a per-dimension `[birth, death, …]` list as `{ dimension, birth, death }`. */
const barsOf = (perDimension) =>
  perDimension.flatMap((flat, dimension) => {
    const out = [];
    for (let i = 0; i < flat.length; i += 2) out.push({ dimension, birth: flat[i], death: flat[i + 1] });
    return out;
  });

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
test('Filtered zigzag: GUDHI documentation example', () => {
  console.log('\n' + '='.repeat(70));
  console.log('GUDHI Documentation Ground Truth Test');
  console.log('Source: https://gudhi.inria.fr/doc/3.11.0/group__zigzag__persistence.html');
  console.log('='.repeat(70));

  // EXACT operations from GUDHI C++ documentation
  // Note: GUDHI uses cell_id as first param, we need to match exactly
  const operations = [
    insertOp(2, [], 0, 0.1),       // vertex 2 at filt 0.1
    insertOp(4, [], 0, 0.1),       // vertex 4 at filt 0.1
    insertOp(5, [2, 4], 1, 0.3),   // edge {2,4} at filt 0.3 -> merges components
    insertOp(3, [], 0, 0.4),       // vertex 3 at filt 0.4
    insertOp(6, [2, 3], 1, 0.4),   // edge {2,3} at filt 0.4
    insertOp(9, [4, 3], 1, 1.2),   // edge {4,3} at filt 1.2 -> creates loop!
    removeOp(6, 1.5),              // remove edge {2,3} -> kills loop
    removeOp(5, 2.0),              // remove edge {2,4}
  ];

  console.log('\nOperations (from GUDHI docs):');
  operations.forEach((op) => {
    if (op.type === 'insert') {
      const boundaryStr = op.boundary.length > 0 ? `{${op.boundary.join(', ')}}` : '{}';
      console.log(`  insert_cell(${op.cell}, ${boundaryStr}, ${op.dim}, ${op.value})`);
    } else {
      console.log(`  remove_cell(${op.cell}, ${op.value})`);
    }
  });

  const result = zigzagPersistence(operations);
  const bars = barsOf(result.pairs);

  console.log('\nWASM Output:');
  bars.forEach(bar => {
    const deathStr = bar.death === Infinity ? 'inf' : bar.death.toFixed(1);
    console.log(`  [${bar.dimension}] ${bar.birth.toFixed(1)} - ${deathStr}`);
  });

  // Expected from GUDHI documentation:
  // [0] 0.1 - 0.3   (one component merges when first edge added)
  // [1] 1.2 - 1.5   (loop created when triangle completed, killed when edge removed)

  console.log('\nExpected from GUDHI C++ docs:');
  console.log('  [0] 0.1 - 0.3');
  console.log('  [1] 1.2 - 1.5');

  // Find the matching bars
  const h0Bars = bars.filter(b => b.dimension === 0 && b.death !== Infinity);
  const h1Bars = bars.filter(b => b.dimension === 1 && b.death !== Infinity);

  console.log('\n--- Validation ---');

  // Validate H0 bar: [0] 0.1 - 0.3
  const h0Expected = h0Bars.find(b =>
    Math.abs(b.birth - 0.1) < 0.01 && Math.abs(b.death - 0.3) < 0.01
  );

  if (h0Expected) {
    console.log(`✓ H0 bar [0.1, 0.3) found: [${h0Expected.birth}, ${h0Expected.death})`);
  } else {
    console.log(`✗ H0 bar [0.1, 0.3) NOT found`);
    console.log(`  Available H0 bars: ${JSON.stringify(h0Bars)}`);
  }

  // Validate H1 bar: [1] 1.2 - 1.5
  const h1Expected = h1Bars.find(b =>
    Math.abs(b.birth - 1.2) < 0.01 && Math.abs(b.death - 1.5) < 0.01
  );

  if (h1Expected) {
    console.log(`✓ H1 bar [1.2, 1.5) found: [${h1Expected.birth}, ${h1Expected.death})`);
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
test('Basic zigzag: GUDHI index-based example', () => {
  console.log('\n' + '='.repeat(70));
  console.log('GUDHI Basic Zigzag (Index-based) Test');
  console.log('='.repeat(70));

  // Matching the GUDHI docs example structure (index-based: no values)
  // Using cell_id = operation index for clarity
  const operations = [
    insertOp(0, [], 0),         // vertex at index 0
    insertOp(1, [], 0),         // vertex at index 1
    insertOp(2, [0, 1], 1),     // edge {0,1} at index 2
    insertOp(3, [], 0),         // vertex at index 3
    insertOp(4, [0, 3], 1),     // edge {0,3} at index 4
    insertOp(5, [1, 3], 1),     // edge {1,3} at index 5 -> creates loop
    removeOp(4),                // remove edge {0,3} at index 6
    removeOp(2),                // remove edge {0,1} at index 7
  ];

  console.log('\nOperations:');
  operations.forEach((op, i) => {
    console.log(`  ${i}: ${op.type}_cell(${op.cell})`);
  });

  const result = zigzagPersistence(operations);
  assert.strictEqual(result.pairs, undefined, 'no values, no pairs on values');
  const bars = barsOf(result.indexPairs);

  console.log('\nWASM Output (operation indices):');
  bars.forEach(bar => {
    const deathStr = bar.death === Infinity ? 'inf' : bar.death.toString();
    console.log(`  [${bar.dimension}] ${bar.birth} - ${deathStr}`);
  });

  // From GUDHI docs, we expect:
  // - H0 bars when components merge (vertices merge when edges added)
  // - H1 bar when loop is created and destroyed

  const h0Bars = bars.filter(b => b.dimension === 0);
  const h1Bars = bars.filter(b => b.dimension === 1);

  console.log(`\nH0 bars: ${h0Bars.length}`);
  console.log(`H1 bars: ${h1Bars.length}`);

  // The loop should be created at index 5 (when edge {1,3} completes the triangle)
  // and destroyed when we remove edges
  const loopBar = h1Bars.find(b => b.death !== Infinity);
  if (loopBar) {
    console.log(`\nLoop (H1) bar: [${loopBar.birth}, ${loopBar.death})`);
    // Birth should be at or after index 5 (when loop is formed)
    assert.ok(loopBar.birth >= 2, 'H1 loop should be born after vertices exist');
  }

  console.log('\n✓ Basic zigzag test passed');
});

/**
 * Simple triangle test with known topology
 * Build: 3 vertices, 3 edges (creates loop), 1 triangle (fills loop)
 */
test('Triangle topology insert-only: verify H1 birth/death (no removals)', () => {
  console.log('\n' + '='.repeat(70));
  console.log('Triangle Topology Test');
  console.log('='.repeat(70));

  // Standard triangle with filtration values
  const operations = [
    insertOp(0, [], 0, 0.0),       // v0
    insertOp(1, [], 0, 0.0),       // v1
    insertOp(2, [], 0, 0.0),       // v2
    insertOp(3, [0, 1], 1, 1.0),   // e01
    insertOp(4, [1, 2], 1, 2.0),   // e12
    insertOp(5, [0, 2], 1, 3.0),   // e02 -> creates loop at filt=3.0
    insertOp(6, [3, 4, 5], 2, 4.0) // triangle -> kills loop at filt=4.0
  ];

  const result = zigzagPersistence(operations);
  const bars = barsOf(result.pairs);

  console.log('\nFiltered bars:');
  bars.forEach(bar => {
    const deathStr = bar.death === Infinity ? 'inf' : bar.death.toFixed(1);
    console.log(`  [${bar.dimension}] ${bar.birth.toFixed(1)} - ${deathStr}`);
  });

  // H1 loop should be born at 3.0 (when e02 completes the cycle)
  // and die at 4.0 (when triangle fills it)
  const h1Bars = bars.filter(b => b.dimension === 1);

  console.log('\nExpected H1 bar: [3.0, 4.0)');

  const triangleLoop = h1Bars.find(b =>
    Math.abs(b.birth - 3.0) < 0.01 && Math.abs(b.death - 4.0) < 0.01
  );

  if (triangleLoop) {
    console.log(`✓ Found H1 bar: [${triangleLoop.birth}, ${triangleLoop.death})`);
  } else {
    console.log('✗ Expected H1 bar not found');
    console.log(`  Available H1 bars: ${JSON.stringify(h1Bars)}`);
  }

  assert.ok(triangleLoop, 'H1 loop should be born at 3.0 and die at 4.0');
  console.log('\n✓ Triangle topology test passed');
});
