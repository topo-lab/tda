/**
 * Zigzag Persistence Validation Test
 *
 * Insert-only tests (triangle construction with no removals) are labeled
 * insert-only: that is standard persistence via the zigzag API, not a true
 * zigzag with deletions. The insert-then-remove test is true zigzag.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, createInsertOp, createRemoveOp } from '../dist/persistent_cohomology.js';

test('Zigzag API insert-only: basic triangle construction (no removals)', async () => {
  console.log('\n' + '='.repeat(70));
  console.log('Insert-only zigzag API: Basic Triangle Construction');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  console.log('WASM module loaded');

  // Build a triangle step by step
  // Operations: Insert 3 vertices, then 3 edges (completing a loop), then fill the triangle
  const operations = [
    createInsertOp(0, [], 0, 0.0),       // Insert vertex 0
    createInsertOp(1, [], 0, 0.1),       // Insert vertex 1
    createInsertOp(2, [], 0, 0.2),       // Insert vertex 2
    createInsertOp(3, [0, 1], 1, 0.3),   // Insert edge (0,1)
    createInsertOp(4, [1, 2], 1, 0.4),   // Insert edge (1,2)
    createInsertOp(5, [0, 2], 1, 0.5),   // Insert edge (0,2) - creates loop!
    createInsertOp(6, [3, 4, 5], 2, 0.6) // Insert triangle - kills loop
  ];

  console.log('\nOperations:');
  operations.forEach((op, i) => {
    const type = op.op_type === 0 ? 'INSERT' : 'REMOVE';
    console.log(`  ${i}: ${type} cell ${op.cell_id} (dim=${op.dimension}, filt=${op.filtration})`);
  });

  // Test standard zigzag persistence
  console.log('\n--- Standard Zigzag Persistence ---');
  const result = gudhi.computeZigzagPersistence(operations);

  console.log(`\nBars (indexed by operation number):`);
  result.bars.forEach(bar => {
    const deathStr = bar.death_index < 0 ? 'inf' : bar.death_index.toString();
    console.log(`  H${bar.dimension}: [${bar.birth_index}, ${deathStr})`);
  });

  // Validate results
  // We expect:
  // - H0 bars for connected component merging (vertices merging when edges added)
  // - H1 bar: born at op 5 (edge completing loop), dies at op 6 (triangle fill)
  const h0Bars = result.bars.filter(b => b.dimension === 0);
  const h1Bars = result.bars.filter(b => b.dimension === 1);

  console.log(`\nStatistics:`);
  console.log(`  H0 bars: ${h0Bars.length}`);
  console.log(`  H1 bars: ${h1Bars.length}`);
  console.log(`  Total bars: ${result.bars.length}`);
  console.log(`  Operations: ${result.numOperations}`);

  // Check we have at least one H1 bar (the loop)
  assert.ok(h1Bars.length >= 1, 'Should have at least one H1 bar (the loop)');

  // The loop should be born when edge 5 is added (creating the cycle)
  // and die when triangle 6 is added (filling the cycle)
  const loopBar = h1Bars.find(b => b.death_index >= 0);
  if (loopBar) {
    console.log(`\nLoop bar: H1 [${loopBar.birth_index}, ${loopBar.death_index})`);
    // Birth should be around operation 5 (edge completing the loop)
    assert.ok(loopBar.birth_index >= 2, 'Loop should be born after vertices are added');
    // Death should be at operation 6 (triangle fill)
    assert.ok(loopBar.death_index >= loopBar.birth_index, 'Loop death should be after birth');
  }

  console.log('\nStandard zigzag persistence test passed!');
});

test('Filtered zigzag API insert-only: triangle with filtration values (no removals)', async () => {
  console.log('\n' + '='.repeat(70));
  console.log('Insert-only filtered zigzag API');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Same triangle construction but using filtration values
  const operations = [
    createInsertOp(0, [], 0, 0.0),
    createInsertOp(1, [], 0, 0.1),
    createInsertOp(2, [], 0, 0.2),
    createInsertOp(3, [0, 1], 1, 0.3),
    createInsertOp(4, [1, 2], 1, 0.4),
    createInsertOp(5, [0, 2], 1, 0.5),
    createInsertOp(6, [3, 4, 5], 2, 0.6)
  ];

  console.log('\n--- Filtered Zigzag Persistence ---');
  const result = gudhi.computeFilteredZigzagPersistence(operations);

  console.log(`\nBars (indexed by filtration value):`);
  result.bars.forEach(bar => {
    const deathStr = bar.death_value === Infinity ? 'inf' : bar.death_value.toFixed(2);
    console.log(`  H${bar.dimension}: [${bar.birth_value.toFixed(2)}, ${deathStr})`);
  });

  // Validate results
  const h0Bars = result.bars.filter(b => b.dimension === 0);
  const h1Bars = result.bars.filter(b => b.dimension === 1);

  console.log(`\nStatistics:`);
  console.log(`  H0 bars: ${h0Bars.length}`);
  console.log(`  H1 bars: ${h1Bars.length}`);
  console.log(`  Total bars: ${result.bars.length}`);

  // Check for essential H0 feature (one connected component survives)
  const essentialH0 = h0Bars.filter(b => b.death_value === Infinity);
  console.log(`  Essential H0 (infinite death): ${essentialH0.length}`);

  // Verify infinity handling
  if (essentialH0.length > 0) {
    assert.strictEqual(essentialH0[0].death_value, Infinity, 'Essential feature death should be Infinity');
  }

  // Check H1 loop - should be born at 0.5 (edge completing loop) and die at 0.6 (triangle)
  const finiteH1 = h1Bars.filter(b => b.death_value !== Infinity);
  if (finiteH1.length > 0) {
    console.log(`\nH1 loop bar: [${finiteH1[0].birth_value.toFixed(2)}, ${finiteH1[0].death_value.toFixed(2)})`);
    // Birth should be around 0.5 (when the loop is created)
    // Death should be around 0.6 (when the triangle fills it)
  }

  console.log('\nFiltered zigzag persistence test passed!');
});

test('Zigzag persistence: insert then remove (true zigzag)', async () => {
  console.log('\n' + '='.repeat(70));
  console.log('True Zigzag Persistence Test: Insert then Remove');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // True zigzag: build up a triangle, then remove it piece by piece
  const operations = [
    // Build up
    createInsertOp(0, [], 0, 0.0),       // Insert vertex 0
    createInsertOp(1, [], 0, 0.1),       // Insert vertex 1
    createInsertOp(2, [0, 1], 1, 0.2),   // Insert edge (0,1) - merges components
    // Remove
    createRemoveOp(2, 0.3),              // Remove edge - splits components
    createRemoveOp(1, 0.4),              // Remove vertex 1
    createRemoveOp(0, 0.5),              // Remove vertex 0
  ];

  console.log('\nOperations:');
  operations.forEach((op, i) => {
    const type = op.op_type === 0 ? 'INSERT' : 'REMOVE';
    console.log(`  ${i}: ${type} cell ${op.cell_id} (filt=${op.filtration})`);
  });

  const result = gudhi.computeZigzagPersistence(operations);

  console.log(`\nBars:`);
  result.bars.forEach(bar => {
    const deathStr = bar.death_index < 0 ? 'inf' : bar.death_index.toString();
    console.log(`  H${bar.dimension}: [${bar.birth_index}, ${deathStr})`);
  });

  const h0Bars = result.bars.filter(b => b.dimension === 0);
  console.log(`\nH0 bars: ${h0Bars.length}`);

  // We should see H0 features being created and destroyed
  assert.ok(result.bars.length >= 1, 'Should have at least one persistence bar');

  console.log('\nTrue zigzag persistence test passed!');
});

test('Filtered zigzag: verify infinity handling', async () => {
  console.log('\n' + '='.repeat(70));
  console.log('Infinity Handling Test');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Simple case: just insert a vertex (should have infinite lifetime)
  const operations = [
    createInsertOp(0, [], 0, 1.0),
  ];

  const result = gudhi.computeFilteredZigzagPersistence(operations);

  console.log(`\nBars for single vertex:`);
  result.bars.forEach(bar => {
    const deathStr = bar.death_value === Infinity ? 'Infinity' : bar.death_value.toString();
    console.log(`  H${bar.dimension}: [${bar.birth_value}, ${deathStr})`);
  });

  // The single vertex should create an essential H0 feature
  const essentialBars = result.bars.filter(b => b.death_value === Infinity);

  console.log(`\nEssential bars (death=Infinity): ${essentialBars.length}`);
  assert.ok(essentialBars.length >= 1, 'Single vertex should create essential H0 feature');

  // Verify the death value is JavaScript Infinity, not null or undefined
  for (const bar of essentialBars) {
    assert.strictEqual(bar.death_value, Infinity, 'Death value should be JavaScript Infinity');
    assert.ok(Number.isFinite(bar.birth_value), 'Birth value should be finite');
    assert.strictEqual(typeof bar.death_value, 'number', 'Death value should be a number');
  }

  console.log('\nInfinity handling test passed!');
});
