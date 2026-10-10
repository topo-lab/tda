/**
 * Zigzag Persistence Validation Test
 *
 * Insert-only tests (triangle construction with no removals) are labeled
 * insert-only: that is standard persistence via the zigzag API, not a true
 * zigzag with deletions. The insert-then-remove test is true zigzag.
 *
 * zigzagPersistence(ops) returns indexPairs[k] = [birth, death, …] on
 * operation indices for H_k (Infinity for a class alive after the last
 * operation; 0.2's computeZigzagPersistence bars) and, when every operation
 * has a value, pairs[k] on those values (0.2's
 * computeFilteredZigzagPersistence bars).
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { load, insertOp, removeOp, zigzagPersistence } from '@topolab/tda-wasm';

await load();

/** `[birth, death, …]` as `{ birth, death }` objects, in the result's order. */
const bars = (flat) => {
  const out = [];
  for (let i = 0; i < flat.length; i += 2) out.push({ birth: flat[i], death: flat[i + 1] });
  return out;
};
const fmt = (x, digits) => (x === Infinity ? 'inf' : digits === undefined ? String(x) : x.toFixed(digits));

test('Zigzag API insert-only: basic triangle construction (no removals)', () => {
  console.log('\n' + '='.repeat(70));
  console.log('Insert-only zigzag API: Basic Triangle Construction');
  console.log('='.repeat(70));

  // Build a triangle step by step
  // Operations: Insert 3 vertices, then 3 edges (completing a loop), then fill the triangle
  const operations = [
    insertOp(0, [], 0, 0.0),       // Insert vertex 0
    insertOp(1, [], 0, 0.1),       // Insert vertex 1
    insertOp(2, [], 0, 0.2),       // Insert vertex 2
    insertOp(3, [0, 1], 1, 0.3),   // Insert edge (0,1)
    insertOp(4, [1, 2], 1, 0.4),   // Insert edge (1,2)
    insertOp(5, [0, 2], 1, 0.5),   // Insert edge (0,2) - creates loop!
    insertOp(6, [3, 4, 5], 2, 0.6) // Insert triangle - kills loop
  ];

  console.log('\nOperations:');
  operations.forEach((op, i) => {
    console.log(`  ${i}: ${op.type.toUpperCase()} cell ${op.cell} (dim=${op.dim}, value=${op.value})`);
  });

  // Index-based zigzag persistence
  console.log('\n--- Zigzag Persistence on operation indices ---');
  const result = zigzagPersistence(operations);
  assert.strictEqual(result.scale, 'value');
  assert.strictEqual(result.coeff, 2);
  assert.strictEqual(result.indexPairs.length, 3, 'one array per dimension 0..2 (the top cell dimension)');
  for (const p of result.indexPairs) assert.ok(p instanceof Float64Array);

  console.log(`\nBars (indexed by operation number):`);
  result.indexPairs.forEach((flat, k) => bars(flat).forEach((bar) => console.log(`  H${k}: [${bar.birth}, ${fmt(bar.death)})`)));

  // Validate results
  // We expect:
  // - H0 bars for connected component merging (vertices merging when edges added)
  // - H1 bar: born at op 5 (edge completing loop), dies at op 6 (triangle fill)
  const h0Bars = bars(result.indexPairs[0]);
  const h1Bars = bars(result.indexPairs[1]);

  console.log(`\nStatistics:`);
  console.log(`  H0 bars: ${h0Bars.length}`);
  console.log(`  H1 bars: ${h1Bars.length}`);
  console.log(`  Operations: ${operations.length}`);

  // Check we have at least one H1 bar (the loop)
  assert.ok(h1Bars.length >= 1, 'Should have at least one H1 bar (the loop)');

  // The loop should be born when edge 5 is added (creating the cycle)
  // and die when triangle 6 is added (filling the cycle)
  const loopBar = h1Bars.find(b => b.death !== Infinity);
  assert.ok(loopBar, 'the loop is filled by the triangle');
  console.log(`\nLoop bar: H1 [${loopBar.birth}, ${loopBar.death})`);
  // Birth should be around operation 5 (edge completing the loop)
  assert.ok(loopBar.birth >= 2, 'Loop should be born after vertices are added');
  // Death should be at operation 6 (triangle fill)
  assert.ok(loopBar.death >= loopBar.birth, 'Loop death should be after birth');
  assert.deepStrictEqual(h1Bars, [{ birth: 5, death: 6 }]);
  // One component survives; the other two vertices die at the edges that merge them.
  assert.deepStrictEqual(h0Bars.sort((a, b) => a.birth - b.birth), [{ birth: 0, death: Infinity }, { birth: 1, death: 3 }, { birth: 2, death: 4 }]);
  assert.deepStrictEqual(Array.from(result.indexPairs[2]), []);

  console.log('\nStandard zigzag persistence test passed!');
});

test('Filtered zigzag API insert-only: triangle with filtration values (no removals)', () => {
  console.log('\n' + '='.repeat(70));
  console.log('Insert-only filtered zigzag API');
  console.log('='.repeat(70));

  // Same triangle construction but using filtration values
  const operations = [
    insertOp(0, [], 0, 0.0),
    insertOp(1, [], 0, 0.1),
    insertOp(2, [], 0, 0.2),
    insertOp(3, [0, 1], 1, 0.3),
    insertOp(4, [1, 2], 1, 0.4),
    insertOp(5, [0, 2], 1, 0.5),
    insertOp(6, [3, 4, 5], 2, 0.6)
  ];

  console.log('\n--- Zigzag Persistence on the operations\' values ---');
  const result = zigzagPersistence(operations);
  assert.ok(result.pairs, 'every operation has a value, so the pairs on values are present');
  assert.strictEqual(result.pairs.length, 3);

  console.log(`\nBars (indexed by filtration value):`);
  result.pairs.forEach((flat, k) => bars(flat).forEach((bar) => console.log(`  H${k}: [${fmt(bar.birth, 2)}, ${fmt(bar.death, 2)})`)));

  // Validate results
  const h0Bars = bars(result.pairs[0]);
  const h1Bars = bars(result.pairs[1]);

  console.log(`\nStatistics:`);
  console.log(`  H0 bars: ${h0Bars.length}`);
  console.log(`  H1 bars: ${h1Bars.length}`);

  // Check for essential H0 feature (one connected component survives)
  const essentialH0 = h0Bars.filter(b => b.death === Infinity);
  console.log(`  Essential H0 (infinite death): ${essentialH0.length}`);

  // Verify infinity handling
  assert.strictEqual(essentialH0.length, 1, 'one component survives');
  assert.strictEqual(essentialH0[0].death, Infinity, 'Essential feature death should be Infinity');

  // H1 loop - born at 0.5 (edge completing loop), dies at 0.6 (triangle)
  const finiteH1 = h1Bars.filter(b => b.death !== Infinity);
  assert.strictEqual(finiteH1.length, 1);
  console.log(`\nH1 loop bar: [${finiteH1[0].birth.toFixed(2)}, ${finiteH1[0].death.toFixed(2)})`);
  // Endpoints are the operations' values copied through: exact.
  assert.deepStrictEqual(finiteH1[0], { birth: 0.5, death: 0.6 });

  console.log('\nFiltered zigzag persistence test passed!');
});

test('Zigzag persistence: insert then remove (true zigzag)', () => {
  console.log('\n' + '='.repeat(70));
  console.log('True Zigzag Persistence Test: Insert then Remove');
  console.log('='.repeat(70));

  // True zigzag: build up an edge, then remove it piece by piece
  const operations = [
    // Build up
    insertOp(0, [], 0, 0.0),       // Insert vertex 0
    insertOp(1, [], 0, 0.1),       // Insert vertex 1
    insertOp(2, [0, 1], 1, 0.2),   // Insert edge (0,1) - merges components
    // Remove
    removeOp(2, 0.3),              // Remove edge - splits components
    removeOp(1, 0.4),              // Remove vertex 1
    removeOp(0, 0.5),              // Remove vertex 0
  ];

  console.log('\nOperations:');
  operations.forEach((op, i) => {
    console.log(`  ${i}: ${op.type.toUpperCase()} cell ${op.cell} (value=${op.value})`);
  });

  const result = zigzagPersistence(operations);

  console.log(`\nBars:`);
  result.indexPairs.forEach((flat, k) => bars(flat).forEach((bar) => console.log(`  H${k}: [${bar.birth}, ${fmt(bar.death)})`)));

  const h0Bars = bars(result.indexPairs[0]);
  console.log(`\nH0 bars: ${h0Bars.length}`);

  // We should see H0 features being created and destroyed
  const total = result.indexPairs.reduce((n, p) => n + p.length / 2, 0);
  assert.ok(total >= 1, 'Should have at least one persistence bar');
  // Everything is removed by the end: no class is alive after the last operation.
  for (const p of result.indexPairs) for (let i = 1; i < p.length; i += 2) assert.ok(Number.isFinite(p[i]));

  console.log('\nTrue zigzag persistence test passed!');
});

test('Filtered zigzag: verify infinity handling', () => {
  console.log('\n' + '='.repeat(70));
  console.log('Infinity Handling Test');
  console.log('='.repeat(70));

  // Simple case: just insert a vertex (should have infinite lifetime)
  const operations = [
    insertOp(0, [], 0, 1.0),
  ];

  const result = zigzagPersistence(operations);

  console.log(`\nBars for single vertex:`);
  result.pairs.forEach((flat, k) => bars(flat).forEach((bar) => console.log(`  H${k}: [${bar.birth}, ${fmt(bar.death)})`)));

  // The single vertex should create an essential H0 feature
  const essentialBars = result.pairs.flatMap((flat) => bars(flat)).filter(b => b.death === Infinity);

  console.log(`\nEssential bars (death=Infinity): ${essentialBars.length}`);
  assert.ok(essentialBars.length >= 1, 'Single vertex should create essential H0 feature');

  // Verify the death value is JavaScript Infinity, not null, undefined or -1
  for (const bar of essentialBars) {
    assert.strictEqual(bar.death, Infinity, 'Death value should be JavaScript Infinity');
    assert.ok(Number.isFinite(bar.birth), 'Birth value should be finite');
    assert.strictEqual(typeof bar.death, 'number', 'Death value should be a number');
  }
  // The index form marks the same class with Infinity (0.2 used death_index -1).
  assert.deepStrictEqual(Array.from(result.indexPairs[0]), [0, Infinity]);
  assert.deepStrictEqual(Array.from(result.pairs[0]), [1, Infinity]);

  console.log('\nInfinity handling test passed!');
});
