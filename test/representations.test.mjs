/**
 * Test Suite for Persistence Representations
 *
 * Tests Betti curves and persistence landscapes for functional
 * representations of persistence diagrams
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

// Test data: Simple 2D triangle
const TRIANGLE_POINTS = [
  0, 0,      // Point 0
  2, 0,      // Point 1
  1, Math.sqrt(3)  // Point 2 (equilateral triangle)
];

test('computeBettiCurve - basic functionality', async (t) => {
  console.log('\n' + '='.repeat(70));
  console.log('Betti Curve Test - Basic Functionality');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Compute Rips complex
  const complex = gudhi.computeRipsComplex(TRIANGLE_POINTS, 2, 3.0, 2);
  console.log('Simplices:', complex.simplices.length);

  // Define filtration values to sample
  const filtrationValues = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0];

  // Compute Betti curve
  const bettiCurve = gudhi.computeBettiCurve(complex.simplices, filtrationValues);

  console.log('\n' + '-'.repeat(70));
  console.log('Betti Curve Results:');
  console.log('-'.repeat(70));
  console.log('Filtration | β₀ | β₁ | β₂');
  console.log('-'.repeat(70));

  for (let i = 0; i < filtrationValues.length; i++) {
    const filt = filtrationValues[i].toFixed(1).padStart(10);
    const betti = bettiCurve[i];
    const b0 = (betti[0] || 0).toString().padStart(3);
    const b1 = (betti[1] || 0).toString().padStart(3);
    const b2 = (betti[2] || 0).toString().padStart(3);
    console.log(`${filt} | ${b0} | ${b1} | ${b2}`);
  }

  console.log('='.repeat(70) + '\n');

  // Assertions
  assert.ok(bettiCurve.length === filtrationValues.length,
    'Should return one Betti vector per filtration value');

  // At filtration 0, should have 3 components (no edges yet)
  assert.ok(bettiCurve[0][0] >= 0, 'β₀ should be non-negative');

  // As filtration increases, components should merge (β₀ decreases)
  // and loops may appear (β₁ may increase then decrease)
  for (const betti of bettiCurve) {
    for (const b of betti) {
      assert.ok(b >= 0, 'All Betti numbers should be non-negative');
    }
  }

  gudhi.dispose();
});

test('computeBettiCurve - empty complex validation', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  assert.throws(
    () => gudhi.computeBettiCurve([], [0.0, 1.0]),
    /empty simplicial complex/,
    'Should reject empty complex'
  );

  gudhi.dispose();
});

test('computeBettiCurve - empty filtration values validation', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const complex = gudhi.computeRipsComplex(TRIANGLE_POINTS, 2, 2.0, 2);

  assert.throws(
    () => gudhi.computeBettiCurve(complex.simplices, []),
    /at least one filtration value/,
    'Should reject empty filtration values'
  );

  gudhi.dispose();
});

test('computePersistenceLandscape - basic functionality', async (t) => {
  console.log('\n' + '='.repeat(70));
  console.log('Persistence Landscape Test - Basic Functionality');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Compute Rips complex and persistence
  const complex = gudhi.computeRipsComplex(TRIANGLE_POINTS, 2, 3.0, 2);
  const persistence = gudhi.computePersistence(complex.simplices, 2);

  console.log('\nPersistence pairs:', persistence.pairs.length);
  console.log('\nFirst few persistence pairs:');
  for (let i = 0; i < Math.min(5, persistence.pairs.length); i++) {
    const p = persistence.pairs[i];
    console.log(`  H${p.dimension}: [${p.birth.toFixed(4)}, ${p.death === Infinity ? '∞' : p.death.toFixed(4)})`);
  }

  // Define evaluation points
  const evaluationPoints = [];
  for (let x = 0.0; x <= 3.0; x += 0.1) {
    evaluationPoints.push(x);
  }

  // Compute first landscape (k=1, largest values)
  const landscape1 = gudhi.computePersistenceLandscape(
    persistence.pairs,
    1,
    evaluationPoints
  );

  console.log('\n' + '-'.repeat(70));
  console.log('Persistence Landscape (k=1):');
  console.log('-'.repeat(70));
  console.log('First 10 values:');
  for (let i = 0; i < Math.min(10, evaluationPoints.length); i++) {
    const x = evaluationPoints[i].toFixed(1).padStart(6);
    const lambda = landscape1[i].toFixed(6).padStart(10);
    console.log(`  λ₁(${x}) = ${lambda}`);
  }

  // Compute second landscape (k=2)
  const landscape2 = gudhi.computePersistenceLandscape(
    persistence.pairs,
    2,
    evaluationPoints
  );

  console.log('\nMax landscape values:');
  console.log(`  max λ₁(x) = ${Math.max(...landscape1).toFixed(6)}`);
  console.log(`  max λ₂(x) = ${Math.max(...landscape2).toFixed(6)}`);

  console.log('='.repeat(70) + '\n');

  // Assertions
  assert.strictEqual(landscape1.length, evaluationPoints.length,
    'Should return one value per evaluation point');

  assert.strictEqual(landscape2.length, evaluationPoints.length,
    'Second landscape should have same length');

  // All landscape values should be non-negative
  for (const val of landscape1) {
    assert.ok(val >= 0, 'Landscape values should be non-negative');
  }

  // First landscape should be >= second landscape (by definition)
  for (let i = 0; i < landscape1.length; i++) {
    assert.ok(landscape1[i] >= landscape2[i] - 1e-10,
      'λ₁(x) should be >= λ₂(x)');
  }

  gudhi.dispose();
});

test('computePersistenceLandscape - no finite features', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Only essential features (death = Infinity)
  const pairs = [
    { dimension: 0, birth: 0.0, death: Infinity },
    { dimension: 1, birth: 1.0, death: Infinity }
  ];

  const evaluationPoints = [0.0, 0.5, 1.0, 1.5, 2.0];
  const landscape = gudhi.computePersistenceLandscape(pairs, 1, evaluationPoints);

  // With only infinite features, landscape should be zero everywhere
  for (const val of landscape) {
    assert.strictEqual(val, 0.0, 'Landscape should be 0 with only essential features');
  }

  gudhi.dispose();
});

test('computePersistenceLandscape - level validation', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const pairs = [
    { dimension: 0, birth: 0.0, death: 1.0 }
  ];

  assert.throws(
    () => gudhi.computePersistenceLandscape(pairs, 0, [0.5]),
    /level must be at least 1/,
    'Should reject level < 1'
  );

  assert.throws(
    () => gudhi.computePersistenceLandscape(pairs, -1, [0.5]),
    /level must be at least 1/,
    'Should reject negative level'
  );

  gudhi.dispose();
});

test('computePersistenceLandscape - empty evaluation points validation', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const pairs = [
    { dimension: 0, birth: 0.0, death: 1.0 }
  ];

  assert.throws(
    () => gudhi.computePersistenceLandscape(pairs, 1, []),
    /at least one evaluation point/,
    'Should reject empty evaluation points'
  );

  gudhi.dispose();
});

test('computePersistenceLandscape - known example', async (t) => {
  console.log('\n' + '='.repeat(70));
  console.log('Persistence Landscape - Known Example');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Known example: single interval [1, 3]
  // Landscape should be a tent function peaking at 2.0 with value 1.0
  const pairs = [
    { dimension: 1, birth: 1.0, death: 3.0 }
  ];

  const evaluationPoints = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5];
  const landscape = gudhi.computePersistenceLandscape(pairs, 1, evaluationPoints);

  console.log('\n' + '-'.repeat(70));
  console.log('Single Interval [1.0, 3.0]:');
  console.log('-'.repeat(70));
  console.log('  x   | λ₁(x) | Expected');
  console.log('-'.repeat(70));

  const expected = [0.0, 0.0, 0.0, 0.5, 1.0, 0.5, 0.0, 0.0];

  for (let i = 0; i < evaluationPoints.length; i++) {
    const x = evaluationPoints[i].toFixed(1).padStart(5);
    const lambda = landscape[i].toFixed(3).padStart(7);
    const exp = expected[i].toFixed(3).padStart(9);
    console.log(`${x} | ${lambda} | ${exp}`);

    // Check against expected values (with small tolerance)
    assert.ok(Math.abs(landscape[i] - expected[i]) < 1e-10,
      `λ₁(${evaluationPoints[i]}) should be ${expected[i]}, got ${landscape[i]}`);
  }

  console.log('='.repeat(70) + '\n');

  gudhi.dispose();
});

test('Betti curve + Persistence landscape - integrated workflow', async (t) => {
  console.log('\n' + '='.repeat(70));
  console.log('Integrated Workflow - Betti Curve + Persistence Landscape');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // 1. Build complex
  const complex = gudhi.computeRipsComplex(TRIANGLE_POINTS, 2, 3.0, 2);
  console.log('\nStep 1: Complex built with', complex.simplices.length, 'simplices');

  // 2. Compute persistence
  const persistence = gudhi.computePersistence(complex.simplices, 2);
  console.log('Step 2: Persistence computed with', persistence.pairs.length, 'pairs');

  // 3. Compute Betti curve
  const filtrationValues = [0.0, 1.0, 2.0, 3.0];
  const bettiCurve = gudhi.computeBettiCurve(complex.simplices, filtrationValues);
  console.log('Step 3: Betti curve computed at', filtrationValues.length, 'filtration values');

  // 4. Compute persistence landscapes
  const evaluationPoints = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0];
  const landscape1 = gudhi.computePersistenceLandscape(persistence.pairs, 1, evaluationPoints);
  const landscape2 = gudhi.computePersistenceLandscape(persistence.pairs, 2, evaluationPoints);
  console.log('Step 4: Landscapes computed at', evaluationPoints.length, 'evaluation points');

  console.log('\n' + '-'.repeat(70));
  console.log('Summary Statistics:');
  console.log('-'.repeat(70));
  console.log('Betti curve:');
  console.log(`  Max β₀: ${Math.max(...bettiCurve.map(b => b[0] || 0))}`);
  console.log(`  Max β₁: ${Math.max(...bettiCurve.map(b => b[1] || 0))}`);
  console.log('Landscapes:');
  console.log(`  Max λ₁(x): ${Math.max(...landscape1).toFixed(4)}`);
  console.log(`  Max λ₂(x): ${Math.max(...landscape2).toFixed(4)}`);
  console.log('='.repeat(70) + '\n');

  // Verify all data structures are valid
  assert.ok(bettiCurve.length > 0, 'Betti curve should be non-empty');
  assert.ok(landscape1.length > 0, 'Landscape 1 should be non-empty');
  assert.ok(landscape2.length > 0, 'Landscape 2 should be non-empty');

  gudhi.dispose();
});
