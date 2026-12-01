/**
 * Test Suite for Distance Metrics
 *
 * diagramBottleneck and diagramWasserstein, one homology dimension at a time
 * (each a flat [birth, death, ...] array, such as D.pairs[k]). The code is
 * @topolab/ot's (topolab_tda::distances, through rust/tda-wasm): exact
 * bottleneck, exact Wasserstein (network simplex on the diagonal-augmented
 * transport problem), and ot-wasm's checks and messages, word for word. The
 * 0.2 calls without a dimension matched the points of every dimension
 * together, as one diagram; the tests are rewritten per dimension (the 0.2
 * …ForDimension calls), and where a 0.2 golden was an all-dimension value it
 * is checked both ways: from the per-dimension distances (the identity
 * matching is optimal on these diagrams, so W_q^q adds up over dimensions)
 * and as the distance between the concatenated pairs. The greedy
 * Wasserstein methods (the cost of a greedy matching, not the distance) are
 * removed, and their tests with them.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import * as tda from '@topolab/tda';

await tda.load();

// Test persistence diagrams, as pairs[k] = [birth, death, ...] for H_k
const DIAGRAM_A = [
  [0.0, 1.0],
  [0.5, 2.0, 1.0, 1.5],
];

const DIAGRAM_B = [
  [0.0, 1.1],            // Slightly different
  [0.6, 2.1, 0.9, 1.4],  // Slightly different
];

const DIAGRAM_IDENTICAL = DIAGRAM_A.map((p) => [...p]);

/** The L-infinity cost of a matched pair (index -1: the diagonal), as the solver computes it. */
function pairCost(D, E, i, j) {
  if (i < 0) return (E[2 * j + 1] - E[2 * j]) * 0.5;
  if (j < 0) return (D[2 * i + 1] - D[2 * i]) * 0.5;
  return Math.max(Math.abs(D[2 * i] - E[2 * j]), Math.abs(D[2 * i + 1] - E[2 * j + 1]));
}

/**
 * The result's shape: { distance, matching: Int32Array }, the matching
 * [i0, j0, i1, j1, ...] covering every point of D and of E exactly once,
 * -1 for the diagonal, never diagonal to diagonal; empty when the distance is
 * Infinity. Returns the matched pairs.
 */
function assertMatching(result, D, E, label) {
  assert.deepStrictEqual(Object.keys(result), ['distance', 'matching'], label);
  assert.strictEqual(typeof result.distance, 'number', label);
  assert.ok(result.matching instanceof Int32Array, `${label}: matching is an Int32Array`);
  if (result.distance === Infinity) {
    assert.strictEqual(result.matching.length, 0, `${label}: no matching at Infinity`);
    return [];
  }
  assert.strictEqual(result.matching.length % 2, 0, `${label}: matching length`);
  const seenD = new Array(D.length / 2).fill(0);
  const seenE = new Array(E.length / 2).fill(0);
  const pairs = [];
  for (let k = 0; k < result.matching.length; k += 2) {
    const i = result.matching[k];
    const j = result.matching[k + 1];
    assert.ok(i >= -1 && i < seenD.length && j >= -1 && j < seenE.length, `${label}: index out of range`);
    assert.ok(i >= 0 || j >= 0, `${label}: diagonal matched to diagonal`);
    if (i >= 0) seenD[i]++;
    if (j >= 0) seenE[j]++;
    pairs.push([i, j]);
  }
  assert.ok(seenD.every((c) => c === 1) && seenE.every((c) => c === 1), `${label}: every point exactly once`);
  return pairs;
}

const DIMENSIONS = [0, 1];

test('diagramBottleneck - identical diagrams should be 0', () => {
  for (const k of DIMENSIONS) {
    const r = tda.diagramBottleneck(DIAGRAM_A[k], DIAGRAM_IDENTICAL[k]);
    assert.strictEqual(r.distance, 0.0, `H${k}: bottleneck distance of identical diagrams should be 0`);
    assertMatching(r, DIAGRAM_A[k], DIAGRAM_IDENTICAL[k], `H${k}`);
  }
});

test('diagramBottleneck - should compute correct distance', () => {
  // Per dimension, the optimal matching pairs each point with its shifted
  // copy (the diagonal costs 0.25 to 0.75):
  // - H0 (0, 1.0) vs (0, 1.1): 0.1
  // - H1 (0.5, 2.0) vs (0.6, 2.1) and (1.0, 1.5) vs (0.9, 1.4): 0.1
  // The 0.2 all-dimension distance (every point together) is 0.1 as well.
  const all = [];
  for (const k of DIMENSIONS) {
    const r = tda.diagramBottleneck(DIAGRAM_A[k], DIAGRAM_B[k]);
    const pairs = assertMatching(r, DIAGRAM_A[k], DIAGRAM_B[k], `H${k}`);
    // The distance is the largest cost of the matching it reports, bit for bit.
    const worst = Math.max(...pairs.map(([i, j]) => pairCost(DIAGRAM_A[k], DIAGRAM_B[k], i, j)));
    assert.strictEqual(r.distance, worst, `H${k}: the reported matching attains the distance`);
    assert.ok(pairs.every(([i, j]) => i >= 0 && j >= 0), `H${k}: no point goes to the diagonal`);
    assert.ok(r.distance >= 0.1 - 1e-15 && r.distance <= 0.1 + 1e-15, `H${k}: distance ${r.distance}`);
    all.push(r.distance);
  }
  const distance = tda.diagramBottleneck(DIAGRAM_A.flat(), DIAGRAM_B.flat()).distance;
  assert.strictEqual(distance, Math.max(...all));
  assert.ok(distance >= 0.1, `Distance should be >= 0.1, got ${distance}`);
  assert.ok(distance <= 0.2, `Distance should be <= 0.2, got ${distance}`);
  // Symmetric, bit for bit.
  for (const k of DIMENSIONS) {
    assert.strictEqual(tda.diagramBottleneck(DIAGRAM_B[k], DIAGRAM_A[k]).distance, all[k]);
  }
});

test('diagramBottleneck - one dimension at a time', () => {
  // Dimension 0 (H0 features only)
  const distance0 = tda.diagramBottleneck(DIAGRAM_A[0], DIAGRAM_B[0]).distance;
  assert.ok(distance0 >= 0, 'Distance for dimension 0 should be non-negative');

  // Dimension 1 (H1 features only)
  const distance1 = tda.diagramBottleneck(DIAGRAM_A[1], DIAGRAM_B[1]).distance;
  assert.ok(distance1 >= 0, 'Distance for dimension 1 should be non-negative');

  // Both diagrams have features in both dimensions, so both distances should be positive
  assert.ok(distance0 > 0, 'Should have non-zero distance for dimension 0');
  assert.ok(distance1 > 0, 'Should have non-zero distance for dimension 1');

  // A dimension with no pairs on either side: 0, an empty matching.
  const empty = tda.diagramBottleneck([], new Float64Array(0));
  assert.strictEqual(empty.distance, 0);
  assert.strictEqual(empty.matching.length, 0);
});

test('diagramWasserstein - identical diagrams should be 0', () => {
  for (const k of DIMENSIONS) {
    for (const order of [1, 2]) {
      const r = tda.diagramWasserstein(DIAGRAM_A[k], DIAGRAM_IDENTICAL[k], { order });
      assert.strictEqual(r.distance, 0.0, `H${k}: ${order}-Wasserstein distance of identical diagrams should be 0`);
      assertMatching(r, DIAGRAM_A[k], DIAGRAM_IDENTICAL[k], `H${k} q=${order}`);
    }
  }
});

test('diagramWasserstein - should compute q-Wasserstein', () => {
  for (const k of DIMENSIONS) {
    const D = DIAGRAM_A[k];
    const E = DIAGRAM_B[k];
    const bottleneck = tda.diagramBottleneck(D, E).distance;
    for (const order of [1, 2]) {
      const r = tda.diagramWasserstein(D, E, { order });
      const pairs = assertMatching(r, D, E, `H${k} q=${order}`);
      assert.ok(r.distance > 0, `H${k}: ${order}-Wasserstein distance should be positive`);
      assert.ok(r.distance < 1.0, `H${k}: ${order}-Wasserstein distance should be reasonable, got ${r.distance}`);
      // The distance is the cost of the matching it reports.
      const cost = pairs.reduce((s, [i, j]) => s + pairCost(D, E, i, j) ** order, 0) ** (1 / order);
      assert.ok(Math.abs(cost - r.distance) <= 1e-12 * Math.max(1, r.distance), `H${k} q=${order}: ${cost} vs ${r.distance}`);
      // internalP defaults to Infinity (the 0.2 metric).
      assert.strictEqual(tda.diagramWasserstein(D, E, { order, internalP: Infinity }).distance, r.distance);
    }
    // order Infinity is refused (finite orders only): the bottleneck distance
    // is diagramBottleneck. W_q decreases to it: bottleneck <= W_q <= N^(1/q)
    // bottleneck, N the number of matched pairs of the bottleneck matching.
    const n = tda.diagramBottleneck(D, E).matching.length / 2;
    for (const order of [1, 2, 4, 16, 64]) {
      const w = tda.diagramWasserstein(D, E, { order }).distance;
      assert.ok(w >= bottleneck * (1 - 1e-12), `H${k} q=${order}: W_q ${w} below the bottleneck ${bottleneck}`);
      assert.ok(w <= n ** (1 / order) * bottleneck * (1 + 1e-12), `H${k} q=${order}: W_q ${w} above N^(1/q) bottleneck`);
    }
  }
});

test('diagramWasserstein - the legacy golden on this fixture', () => {
  // The 0.2 all-dimension goldens were W_1 = 0.3 and W_2 = sqrt(0.03): per
  // dimension W_1 = 0.1 (H0) + 0.2 (H1), W_2^2 = 0.01 (H0) + 0.02 (H1), and
  // the same between the concatenated pairs (no cross-dimension match is
  // cheaper here).
  const w1 = DIMENSIONS.map((k) => tda.diagramWasserstein(DIAGRAM_A[k], DIAGRAM_B[k], { order: 1 }).distance);
  const w2 = DIMENSIONS.map((k) => tda.diagramWasserstein(DIAGRAM_A[k], DIAGRAM_B[k], { order: 2 }).distance);
  assert.ok(Math.abs(w1[0] - 0.1) < 1e-12, `H0 1-W should be 0.1, got ${w1[0]}`);
  assert.ok(Math.abs(w1[1] - 0.2) < 1e-12, `H1 1-W should be 0.2, got ${w1[1]}`);
  assert.ok(Math.abs(w2[0] - 0.1) < 1e-12, `H0 2-W should be 0.1, got ${w2[0]}`);
  assert.ok(Math.abs(w2[1] - Math.sqrt(0.02)) < 1e-12, `H1 2-W should be sqrt(0.02), got ${w2[1]}`);
  const distance1 = w1[0] + w1[1];
  const distance2 = Math.sqrt(w2[0] ** 2 + w2[1] ** 2);
  assert.ok(Math.abs(distance1 - 0.3) < 1e-12, `all-dimension 1-W should be 0.3, got ${distance1}`);
  assert.ok(Math.abs(distance2 - Math.sqrt(0.03)) < 1e-12, `all-dimension 2-W should be sqrt(0.03), got ${distance2}`);
  const pooled1 = tda.diagramWasserstein(DIAGRAM_A.flat(), DIAGRAM_B.flat(), { order: 1 }).distance;
  const pooled2 = tda.diagramWasserstein(DIAGRAM_A.flat(), DIAGRAM_B.flat(), { order: 2 }).distance;
  assert.ok(Math.abs(pooled1 - 0.3) < 1e-12, `concatenated 1-W should be 0.3, got ${pooled1}`);
  assert.ok(Math.abs(pooled2 - Math.sqrt(0.03)) < 1e-12, `concatenated 2-W should be sqrt(0.03), got ${pooled2}`);
});

test('diagramWasserstein is optimal on diagrams where a greedy matching is not', () => {
  // A greedy matching consumes the birth-3 point for the birth-4 bidder
  // first, forcing birth 0 -> birth 5 (W_1 = 6, W_2 = sqrt(26)). The optimal
  // plan matches 4 -> 5 and 0 -> 3.
  const diagram1 = [4, 100, 0, 100];
  const diagram2 = [3, 100, 5, 100];

  const w1 = tda.diagramWasserstein(diagram1, diagram2, { order: 1 });
  assert.strictEqual(w1.distance, 4);
  assert.deepStrictEqual(Array.from(w1.matching).sort((a, b) => a - b), [0, 0, 1, 1]);
  const pairs = assertMatching(w1, diagram1, diagram2, 'W1');
  assert.deepStrictEqual(pairs.sort((a, b) => a[0] - b[0]), [[0, 1], [1, 0]]);
  assert.ok(Math.abs(tda.diagramWasserstein(diagram1, diagram2, { order: 2 }).distance - Math.sqrt(10)) < 1e-12);

  // The bottleneck matching is the same: max(|4 - 5|, |0 - 3|) = 3.
  const bottleneck = tda.diagramBottleneck(diagram1, diagram2);
  assert.strictEqual(bottleneck.distance, 3);
  assertMatching(bottleneck, diagram1, diagram2, 'bottleneck');

  // Essential points are matched among their own kind; a count mismatch is Infinity, no matching.
  const essential = tda.diagramBottleneck([0, Infinity, 1, 2], []);
  assert.strictEqual(essential.distance, Infinity);
  assertMatching(essential, [0, Infinity, 1, 2], [], 'essential mismatch');
  assert.strictEqual(tda.diagramWasserstein([0, Infinity], [0.5, Infinity], { order: 1 }).distance, 0.5);
});

test('diagramWasserstein and diagramBottleneck refuse bad input with ot-wasm\'s messages', () => {
  const ok = [0, 1];
  const refuses = (fn, name, message) => assert.throws(fn, (e) => e.name === name && e.message === message, `${name}: ${message}`);

  // order: required, finite and >= 1.
  refuses(() => tda.diagramWasserstein(DIAGRAM_A[1], DIAGRAM_B[1], {}), 'TypeError', 'order must be a number, got undefined');
  refuses(() => tda.diagramWasserstein(DIAGRAM_A[1], DIAGRAM_B[1]), 'TypeError', 'order must be a number, got undefined');
  refuses(() => tda.diagramWasserstein(ok, ok, { order: 0.5 }), 'RangeError', 'order must be finite and ≥ 1, got 0.5');
  refuses(() => tda.diagramWasserstein(ok, ok, { order: 0 }), 'RangeError', 'order must be finite and ≥ 1, got 0');
  refuses(() => tda.diagramWasserstein(ok, ok, { order: Number.NaN }), 'RangeError', 'order must be finite and ≥ 1, got NaN');
  refuses(() => tda.diagramWasserstein(ok, ok, { order: Infinity }), 'RangeError', 'order must be finite and ≥ 1, got Infinity');
  // Dense costs over the budget: the package's size-limit refusal.
  const big = Float64Array.from({ length: 2 * 4100 }, (_, i) => (i % 2 ? (i - 1) / 2 + 1 : i / 2));
  assert.throws(() => tda.diagramWasserstein(big, big, { order: 2 }), (e) => {
    assert.ok(e instanceof RangeError && e.code === undefined, `${e.name}: ${e.message}`);
    assert.equal(e.message, 'input too large: diagramWasserstein needs 16818201 cost entries, above the limit of 16777216 '
      + '(about 4096 finite points per side); use fewer points or diagramBottleneck');
    return true;
  });
  // internalP: >= 1 or Infinity.
  refuses(() => tda.diagramWasserstein(ok, ok, { order: 2, internalP: 0.5 }), 'RangeError', 'internalP must be ≥ 1 or Infinity, got 0.5');
  // A diagram is [birth, death, ...]: an even length.
  for (const D of [[0, 1, 2], Float64Array.of(0, 1, 2)]) {
    refuses(() => tda.diagramWasserstein(D, ok, { order: 2 }), 'RangeError', 'D: expected length 2, got 3');
    refuses(() => tda.diagramBottleneck(D, ok), 'RangeError', 'D: expected length 2, got 3');
  }
  refuses(() => tda.diagramBottleneck(ok, [0]), 'RangeError', 'E: expected length 0, got 1');
  // Every point: birth <= death, no NaN, birth < +inf, death > -inf.
  const point = (which) => `${which}: diagram points need birth <= death, no NaN, birth < +inf and death > -inf`;
  for (const bad of [[1, 0], [Number.NaN, 1], [0, Number.NaN], [Infinity, Infinity], [-Infinity, -Infinity], [0, -Infinity]]) {
    refuses(() => tda.diagramWasserstein(ok, bad, { order: 2 }), 'RangeError', point('E'));
    refuses(() => tda.diagramBottleneck(ok, bad), 'RangeError', point('E'));
    refuses(() => tda.diagramWasserstein(bad, ok, { order: 2 }), 'RangeError', point('D'));
    refuses(() => tda.diagramBottleneck(bad, ok), 'RangeError', point('D'));
  }
  // D before E before the parameters.
  refuses(() => tda.diagramWasserstein([1, 0], [Number.NaN, 0], { order: 0.5, internalP: 0.5 }), 'RangeError', point('D'));
  refuses(() => tda.diagramWasserstein(ok, [Number.NaN, 0], { order: 0.5, internalP: 0.5 }), 'RangeError', point('E'));
  refuses(() => tda.diagramWasserstein(ok, ok, { order: 0.5, internalP: 0.5 }), 'RangeError', 'order must be finite and ≥ 1, got 0.5');
  // A diagram is a Float64Array or an array of numbers.
  refuses(() => tda.diagramBottleneck('x', ok), 'TypeError', 'D must be a Float64Array or an array of numbers, got string x');
  refuses(() => tda.diagramBottleneck({ pairs: [ok] }, ok), 'TypeError', 'D must be a Float64Array or an array of numbers, got an object');
  refuses(() => tda.diagramWasserstein(new Float32Array(2), ok, { order: 1 }), 'TypeError',
    'D must be a Float64Array or an array of numbers, got a Float32Array');
  refuses(() => tda.diagramWasserstein(ok, null, { order: 1 }), 'TypeError', 'E must be a Float64Array or an array of numbers, got null');
});

test('the distances return a value only when its powers are representable', () => {
  // One point against the diagonal: the distance is half its persistence at every order.
  assert.strictEqual(tda.diagramWasserstein([0, 0.01], [], { order: 1 }).distance, 0.005);
  assert.strictEqual(tda.diagramWasserstein([0, 0.01], [], { order: 2 }).distance, 0.005);
  // 0.005^200 and (5e-201)^2 underflow: refused, not 0, saying what happened and what to do.
  const underflow = { name: 'RangeError', message: 'the distances to the power order underflow: scale the diagrams up or lower order' };
  assert.throws(() => tda.diagramWasserstein([0, 0.01], [], { order: 200 }), underflow);
  assert.throws(() => tda.diagramWasserstein([0, 1e-200], [], { order: 2 }), underflow);
  assert.throws(() => tda.diagramWasserstein([0, 1e-200], [0, 2e-200], { order: 2 }), underflow);
  assert.strictEqual(tda.diagramWasserstein([0, 1e-200], [], { order: 1 }).distance, 5e-201);
  // Scaled up, the same diagrams are computed.
  assert.strictEqual(tda.diagramWasserstein([0, 1], [0, 2], { order: 2 }).distance, 1);
  // Two points whose squares are finite and whose sum is not: refused, not Infinity.
  const overflow = { name: 'RangeError', message: 'a distance to the power order overflows: scale the diagrams down or lower order' };
  assert.throws(() => tda.diagramWasserstein([0, 2.4e154, 0, 2.4e154], [], { order: 2 }), overflow);
  // A ground distance whose squares overflow is computed scaled, at every scale the same.
  assert.strictEqual(tda.diagramWasserstein([0, 2e200], [1e200, 3e200], { order: 1, internalP: 2 }).distance, Math.SQRT2 * 1e200);
  assert.strictEqual(tda.diagramWasserstein([0, 2], [1, 3], { order: 1, internalP: 2 }).distance, Math.SQRT2);
  // A point whose death − birth overflows is a finite distance from the diagonal.
  assert.ok(Number.isFinite(tda.diagramWasserstein([-1e308, 1e308], [], { order: 1 }).distance));
  // At order 1 there is no power: two such points sum past the largest double, refused with the order-1 text.
  assert.throws(() => tda.diagramWasserstein([-1e308, 1e308, -1e308, 1e308], [], { order: 1 }),
    { name: 'RangeError', message: 'a distance overflows: scale the diagrams down' });
  assert.strictEqual(tda.diagramWasserstein([-1, 1, -1, 1], [], { order: 1 }).distance, 2);
  // Equal diagrams are at distance 0 whatever their scale.
  assert.strictEqual(tda.diagramWasserstein([0, 1e-200], [0, 1e-200], { order: 2 }).distance, 0);
  // The bottleneck distance of a point whose death − birth overflows.
  assert.strictEqual(tda.diagramBottleneck([-1e308, 1e308], []).distance, 1e308);
  // Matched essential points 2e308 apart: a finite distance no double holds, refused, not Infinity.
  assert.throws(() => tda.diagramBottleneck([-1e308, Infinity], [1e308, Infinity]),
    { name: 'RangeError', message: 'a distance overflows: scale the diagrams down' });
});

test('the distances need the module loaded', async () => {
  tda.unload();
  try {
    const calls = [
      () => tda.diagramWasserstein([], [], { order: 2 }),
      () => tda.diagramBottleneck([], []),
    ];
    for (const call of calls) {
      assert.throws(call, { name: 'Error', message: '@topolab/tda is not loaded: await load() first' });
    }
  } finally {
    await tda.load();
  }
  assert.strictEqual(tda.diagramBottleneck([], []).distance, 0);
});
