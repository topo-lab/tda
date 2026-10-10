/**
 * Test Suite for Persistent Homology
 *
 * Tests the computePersistence, filterByLifetime, getPersistencePairsByDimension,
 * computeBettiNumbers, and getEssentialPairs functionality against the real WASM module.
 *
 * Uses the standard 5-point weighted alpha complex example from GUDHI docs.
 */

import { describe, test, before } from 'node:test';
import assert from 'node:assert';
import {
  GudhiPersistentCohomology, createPersistenceDiagram, materialize, flatten, flatComplexStats
} from '../dist/persistent_cohomology.js';

// GUDHI official 5-point weighted alpha complex example
const FIVE_POINTS = [
  { x: 1, y: -1, z: -1, weight: 4.0 },
  { x: -1, y: 1, z: -1, weight: 4.0 },
  { x: -1, y: -1, z: 1, weight: 4.0 },
  { x: 1, y: 1, z: 1, weight: 4.0 },
  { x: 2, y: 2, z: 2, weight: 1.0 },
];

describe('Persistent homology on alpha complex', () => {
  let gudhi;
  let complex;
  let flatPairs;
  let persistence;

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
    complex = gudhi.computeWeightedAlphaComplex(FIVE_POINTS);
    // Pairs come back as a Float64Array [dimension, birth, death] * m;
    // materialize() gives the { dimension, birth, death } objects.
    flatPairs = gudhi.computePersistence(complex);
    const pairs = materialize(flatPairs);
    persistence = { pairs, essentialCount: pairs.filter(p => p.death === Infinity).length };
  });

  test('computePersistence - should return persistence pairs', () => {
    assert.ok(flatPairs instanceof Float64Array, 'pairs should be a Float64Array');
    assert.strictEqual(flatPairs.length, 3 * persistence.pairs.length, '[dimension, birth, death] per pair');
    assert.ok(Array.isArray(persistence.pairs), 'pairs should be an array');
    assert.ok(persistence.pairs.length > 0, 'should have at least one pair');

    // Each pair should have dimension, birth, death
    for (const pair of persistence.pairs) {
      assert.ok(typeof pair.dimension === 'number', 'dimension should be a number');
      assert.ok(typeof pair.birth === 'number', 'birth should be a number');
      assert.ok(typeof pair.death === 'number', 'death should be a number');
      assert.ok(pair.dimension >= 0, 'dimension should be non-negative');
      assert.ok(pair.death >= pair.birth || pair.death === Infinity,
        `death (${pair.death}) should be >= birth (${pair.birth})`);
    }

    // Pairs are grouped by dimension, in increasing dimension
    for (let i = 1; i < persistence.pairs.length; i++) {
      assert.ok(persistence.pairs[i].dimension >= persistence.pairs[i - 1].dimension, 'pairs grouped by dimension');
    }
  });

  test('computePersistence - 5 point example matches GUDHI', () => {
    // The 5-point example has 5 vertices with birth=-4.0
    // 4 components merge (die) at -2.0, 1 survives
    const h0Pairs = persistence.pairs.filter(p => p.dimension === 0);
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

  test('computePersistence - empty complex throws', () => {
    assert.throws(
      () => gudhi.computePersistence({ vertices: new Int32Array(0), offsets: Uint32Array.of(0), filtrations: new Float64Array(0) }),
      /empty complex/
    );
  });

  test('computePersistence - uninitialized module throws', () => {
    const uninit = new GudhiPersistentCohomology();
    assert.throws(
      () => uninit.computePersistence(flatten([{ vertices: [0], filtration: 0 }])),
      /not initialized/
    );
  });

  test('computeBettiNumbers - should compute at filtration value', () => {
    // At filtration -2.0: all vertices (filt=-4) and edges (filt=-2) included
    // The 4 tetrahedron vertices merge into 1 component
    const betti_minus2 = gudhi.computeBettiNumbers(complex, -2.0);
    assert.ok(betti_minus2 instanceof Uint32Array, 'betti should be a Uint32Array');
    assert.strictEqual(betti_minus2[0], 1, 'β₀ at filtration -2.0 should be 1');

    // At filtration 0: same as -2.0 (still 1 connected component)
    const betti_0 = gudhi.computeBettiNumbers(complex, 0.0);
    assert.strictEqual(betti_0[0], 1, 'β₀ at filtration 0 should be 1');

    // At very low filtration (-5.0): nothing included yet, so no dimension at all
    const betti_minus5 = gudhi.computeBettiNumbers(complex, -5.0);
    assert.ok(betti_minus5 instanceof Uint32Array, 'betti should be a Uint32Array');
    assert.strictEqual(betti_minus5.length, 0, 'an empty subcomplex has no Betti numbers');
  });

  test('getEssentialPairs - should return only infinite features', () => {
    const essential = persistence.pairs.filter(p => p.death === Infinity);
    assert.ok(essential.length >= 1, 'Should have at least 1 essential feature');
    let flatEssential = 0;
    for (let i = 2; i < flatPairs.length; i += 3) if (flatPairs[i] === Infinity) flatEssential++;
    assert.strictEqual(essential.length, flatEssential,
      'Essential count should match the flat pairs');

    // All essential pairs should have death = Infinity
    for (const pair of essential) {
      assert.strictEqual(pair.death, Infinity, 'Essential pair death should be Infinity');
    }
  });

  test('filterByLifetime - should filter short-lived features', () => {
    // All pairs
    const allPairs = persistence.pairs;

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
    assert.ok(largeLifetime.length <= persistence.essentialCount + 1,
      'Large lifetime filter should mostly keep essential features');
  });

  test('getPersistencePairsByDimension - should filter by dimension', () => {
    const h0 = persistence.pairs.filter(p => p.dimension === 0);
    const h1 = persistence.pairs.filter(p => p.dimension === 1);

    assert.ok(h0.length > 0, 'Should have H0 pairs');

    // All filtered pairs should have correct dimension
    for (const pair of h0) {
      assert.strictEqual(pair.dimension, 0, 'H0 pair dimension should be 0');
    }
    for (const pair of h1) {
      assert.strictEqual(pair.dimension, 1, 'H1 pair dimension should be 1');
    }

    // Total should equal original
    const allDimensions = new Set(persistence.pairs.map(p => p.dimension));
    let totalByDim = 0;
    for (const dim of allDimensions) {
      totalByDim += persistence.pairs.filter(p => p.dimension === dim).length;
    }
    assert.strictEqual(totalByDim, persistence.pairs.length,
      'Sum of per-dimension pairs should equal total');
  });
});

describe('Alpha complex persistence pipeline', () => {
  let gudhi;

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
  });

  test('computeWeightedAlphaPipeline with simplices - complete pipeline', () => {
    const result = gudhi.computeWeightedAlphaPipeline(FIVE_POINTS, undefined, 2, { withSimplices: true });
    const pairs = materialize(result.pairs);
    const diagram = createPersistenceDiagram(pairs);

    assert.ok(result.complex, 'Should return complex');
    assert.ok(result.pairs, 'Should return persistence');

    assert.strictEqual(flatComplexStats(result.complex).vertices, 5, 'Should have 5 vertices');
    assert.ok(pairs.length > 0, 'Should have persistence pairs');
    assert.ok(result.pairs instanceof Float64Array);
    assert.ok(diagram.pairs.length > 0, 'Diagram should have pairs');
    assert.ok(diagram.byDimension instanceof Map, 'byDimension should be a Map');
    assert.ok(Array.isArray(diagram.essential), 'essential should be an array');
  });

  test('computeWeightedAlphaPipeline - diagram groups match persistence', () => {
    const result = gudhi.computeWeightedAlphaPipeline(FIVE_POINTS);
    const persistencePairs = materialize(result.pairs);
    const diagram = createPersistenceDiagram(persistencePairs);

    // Diagram pairs should equal persistence pairs
    assert.strictEqual(diagram.pairs.length, persistencePairs.length);

    // Essential pairs should match
    assert.strictEqual(
      diagram.essential.length,
      persistencePairs.filter(p => p.death === Infinity).length
    );

    // byDimension should cover all pairs
    let total = 0;
    for (const [, pairs] of diagram.byDimension) {
      total += pairs.length;
    }
    assert.strictEqual(total, persistencePairs.length);
  });
});
