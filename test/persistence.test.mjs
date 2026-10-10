/**
 * Test Suite for Persistent Homology
 *
 * Tests persistence() and what is read off its diagram (Betti numbers, the
 * essential classes, lifetimes, the pairs of one dimension) against the real
 * WASM module, and alphaPersistence against persistence() of alphaComplex().
 * The 0.2 helpers filterByLifetime, getPersistencePairsByDimension,
 * getEssentialPairs and createPersistenceDiagram are gone: a diagram is
 * grouped by dimension, and each of them is a line on `pairs[k]`.
 *
 * Uses the standard 5-point weighted alpha complex example from GUDHI docs.
 */

import { describe, test, before } from 'node:test';
import assert from 'node:assert';
import {
  load, unload, alphaComplex, alphaPersistence, persistence, bettiNumbers, flatten
} from '@topolab/tda-wasm';

// GUDHI official 5-point weighted alpha complex example
const FIVE_POINTS = {
  coords: Float64Array.of(
    1, -1, -1,
    -1, 1, -1,
    -1, -1, 1,
    1, 1, 1,
    2, 2, 2
  ),
  d: 3
};
const FIVE_WEIGHTS = Float64Array.of(4.0, 4.0, 4.0, 4.0, 1.0);

/** The pairs of a diagram as { dimension, birth, death } objects, dimension after dimension. */
const pairObjects = (diagram) => diagram.pairs.flatMap((p, dimension) => {
  const out = [];
  for (let i = 0; i < p.length; i += 2) out.push({ dimension, birth: p[i], death: p[i + 1] });
  return out;
});

/** The top simplex dimension of a complex. */
const topDimension = (c) => {
  let top = -1;
  for (let i = 0; i + 1 < c.offsets.length; i++) top = Math.max(top, c.offsets[i + 1] - c.offsets[i] - 1);
  return top;
};

describe('Persistent homology on alpha complex', () => {
  let complex;
  let diagram;
  let persistenceResult;

  before(async () => {
    await load();
    complex = alphaComplex(FIVE_POINTS, { weights: FIVE_WEIGHTS });
    // A diagram: pairs[k] = [birth, death, …] for H_k.
    diagram = persistence(complex);
    const pairs = pairObjects(diagram);
    persistenceResult = { pairs, essentialCount: pairs.filter(p => p.death === Infinity).length };
  });

  test('persistence - should return persistence pairs', () => {
    assert.ok(Array.isArray(diagram.pairs), 'pairs should be an array of Float64Arrays');
    assert.strictEqual(diagram.pairs.length, topDimension(complex) + 1, 'one array per dimension 0 to the top one');
    let total = 0;
    for (const p of diagram.pairs) {
      assert.ok(p instanceof Float64Array, 'each dimension\'s pairs should be a Float64Array');
      assert.strictEqual(p.length % 2, 0, '[birth, death] per pair');
      total += p.length / 2;
    }
    assert.strictEqual(total, persistenceResult.pairs.length);
    assert.strictEqual(diagram.scale, 'squaredRadius', 'the scale of the complex');
    assert.strictEqual(diagram.coeff, 2, 'Z/2 by default');
    assert.ok(persistenceResult.pairs.length > 0, 'should have at least one pair');

    // Each pair should have dimension, birth, death
    for (const pair of persistenceResult.pairs) {
      assert.ok(typeof pair.dimension === 'number', 'dimension should be a number');
      assert.ok(typeof pair.birth === 'number', 'birth should be a number');
      assert.ok(typeof pair.death === 'number', 'death should be a number');
      assert.ok(pair.dimension >= 0, 'dimension should be non-negative');
      assert.ok(pair.death >= pair.birth || pair.death === Infinity,
        `death (${pair.death}) should be >= birth (${pair.birth})`);
    }
  });

  test('persistence - 5 point example matches GUDHI', () => {
    // The 5-point example has 5 vertices with birth=-4.0
    // 4 components merge (die) at -2.0, 1 survives
    const h0Pairs = persistenceResult.pairs.filter(p => p.dimension === 0);
    assert.ok(h0Pairs.length >= 4, `Should have at least 4 H0 pairs, got ${h0Pairs.length}`);

    // At least one essential H0 feature (the connected component that never dies)
    const essentialH0 = h0Pairs.filter(p => p.death === Infinity);
    assert.ok(essentialH0.length >= 1, 'Should have at least 1 essential H0 feature');

    // All H0 births should be -4.0 (vertices have filtration -4.0)
    for (const pair of h0Pairs) {
      assert.ok(Math.abs(pair.birth - (-4.0)) < 1e-6,
        `H0 birth should be -4.0, got ${pair.birth}`);
    }

    // Finite H0 pairs should die at -2.0
    const finiteH0 = h0Pairs.filter(p => p.death !== Infinity);
    for (const pair of finiteH0) {
      assert.ok(Math.abs(pair.death - (-2.0)) < 1e-6,
        `H0 death should be -2.0, got ${pair.death}`);
    }
  });

  test('persistence - empty complex gives an empty diagram', () => {
    // 0.2 refused it ("empty complex"); 0.3 returns a diagram without a dimension
    const empty = persistence({ vertices: new Int32Array(0), offsets: Uint32Array.of(0), filtrations: new Float64Array(0) });
    assert.deepStrictEqual(empty, { pairs: [], scale: 'value', coeff: 2 });
  });

  test('persistence - module not loaded throws', async () => {
    unload();
    try {
      assert.throws(
        () => persistence(flatten([{ vertices: [0], filtration: 0 }])),
        { name: 'Error', message: '@topolab/tda-wasm is not loaded: await load() first' }
      );
    } finally {
      await load();
    }
  });

  test('bettiNumbers - should compute at filtration value', () => {
    // At filtration -2.0: all vertices (filt=-4) and edges (filt=-2) included
    // The 4 tetrahedron vertices merge into 1 component
    const betti_minus2 = bettiNumbers(persistence(complex, { coeff: 2 }), -2.0);
    assert.ok(betti_minus2 instanceof Uint32Array, 'betti should be a Uint32Array');
    assert.strictEqual(betti_minus2[0], 1, 'β₀ at filtration -2.0 should be 1');

    // At filtration 0: same as -2.0 (still 1 connected component)
    const betti_0 = bettiNumbers(persistence(complex, { coeff: 2 }), 0.0);
    assert.strictEqual(betti_0[0], 1, 'β₀ at filtration 0 should be 1');

    // At very low filtration (-5.0): nothing included yet. The Betti numbers
    // are read off the diagram, one entry per dimension of the diagram, so an
    // empty subcomplex has all of them 0 (0.2 returned an empty array).
    const betti_minus5 = bettiNumbers(persistence(complex, { coeff: 2 }), -5.0);
    assert.ok(betti_minus5 instanceof Uint32Array, 'betti should be a Uint32Array');
    assert.strictEqual(betti_minus5.length, diagram.pairs.length, 'one entry per dimension of the diagram');
    assert.ok(betti_minus5.every((b) => b === 0), 'an empty subcomplex has no homology');
  });

  test('the essential classes are the pairs with death Infinity', () => {
    const essential = persistenceResult.pairs.filter(p => p.death === Infinity);
    assert.ok(essential.length >= 1, 'Should have at least 1 essential feature');
    let flatEssential = 0;
    for (const p of diagram.pairs) for (let i = 1; i < p.length; i += 2) if (p[i] === Infinity) flatEssential++;
    assert.strictEqual(essential.length, flatEssential,
      'Essential count should match the diagram arrays');

    // All essential pairs should have death = Infinity
    for (const pair of essential) {
      assert.strictEqual(pair.death, Infinity, 'Essential pair death should be Infinity');
    }
  });

  test('filtering by lifetime keeps the long-lived features', () => {
    // All pairs
    const allPairs = persistenceResult.pairs;

    // Filter by min lifetime 0 -> should keep all finite pairs
    const zeroLifetime = allPairs.filter(p =>
      p.death === Infinity || (p.death - p.birth) >= 0
    );
    assert.strictEqual(zeroLifetime.length, allPairs.length,
      'min_lifetime=0 should keep all pairs');

    // Filter by large lifetime -> should keep only essential features
    const largeLifetime = allPairs.filter(p =>
      p.death === Infinity || (p.death - p.birth) >= 1000
    );
    assert.ok(largeLifetime.length <= persistenceResult.essentialCount + 1,
      'Large lifetime filter should mostly keep essential features');
  });

  test('pairs[k] holds the pairs of dimension k', () => {
    const h0 = persistenceResult.pairs.filter(p => p.dimension === 0);
    const h1 = persistenceResult.pairs.filter(p => p.dimension === 1);

    assert.ok(h0.length > 0, 'Should have H0 pairs');
    assert.strictEqual(h0.length, diagram.pairs[0].length / 2);
    assert.strictEqual(h1.length, (diagram.pairs[1]?.length ?? 0) / 2);

    // All filtered pairs should have correct dimension
    for (const pair of h0) {
      assert.strictEqual(pair.dimension, 0, 'H0 pair dimension should be 0');
    }
    for (const pair of h1) {
      assert.strictEqual(pair.dimension, 1, 'H1 pair dimension should be 1');
    }

    // Total should equal original
    const allDimensions = new Set(persistenceResult.pairs.map(p => p.dimension));
    let totalByDim = 0;
    for (const dim of allDimensions) {
      totalByDim += persistenceResult.pairs.filter(p => p.dimension === dim).length;
    }
    assert.strictEqual(totalByDim, persistenceResult.pairs.length,
      'Sum of per-dimension pairs should equal total');
  });
});

describe('Alpha complex persistence in one call', () => {
  before(async () => {
    await load();
  });

  test('alphaPersistence with the complex - complete pipeline', () => {
    const result = alphaPersistence(FIVE_POINTS, { weights: FIVE_WEIGHTS, coeff: 2, complex: true });
    const pairs = pairObjects(result);

    assert.ok(result.complex, 'Should return complex');
    assert.ok(result.pairs, 'Should return persistence');

    assert.strictEqual(new Set(result.complex.vertices).size, 5, 'Should have 5 vertices');
    assert.ok(pairs.length > 0, 'Should have persistence pairs');
    assert.ok(result.pairs.every((p) => p instanceof Float64Array));
    assert.strictEqual(result.pairs.length, 4, 'homology up to dimension 3');
    assert.strictEqual(result.scale, 'squaredRadius');
    assert.strictEqual(result.coeff, 2);
    assert.ok(pairs.some((p) => p.death === Infinity), 'an essential class');
  });

  test('alphaPersistence - the diagram is persistence() of alphaComplex(), dimension by dimension', () => {
    const result = alphaPersistence(FIVE_POINTS, { weights: FIVE_WEIGHTS });
    const twoCall = persistence(alphaComplex(FIVE_POINTS, { weights: FIVE_WEIGHTS }));
    assert.strictEqual('complex' in result, false, 'no complex unless asked for');

    // the same pairs in every dimension, in the same order, bit for bit
    // (persistence() stops at the complex's top dimension)
    for (let k = 0; k < result.pairs.length; k++) {
      assert.deepStrictEqual(result.pairs[k], twoCall.pairs[k] ?? new Float64Array(0), `H${k}`);
    }

    // Essential pairs should match
    const persistencePairs = pairObjects(result);
    assert.strictEqual(
      pairObjects(twoCall).filter(p => p.death === Infinity).length,
      persistencePairs.filter(p => p.death === Infinity).length
    );

    // the dimensions cover all pairs
    let total = 0;
    for (const p of result.pairs) total += p.length / 2;
    assert.strictEqual(total, persistencePairs.length);
  });
});
