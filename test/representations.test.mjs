/**
 * Test Suite for Persistence Representations
 *
 * Tests Betti curves, persistence landscapes and persistence images, the
 * functional representations of persistence diagrams. In 0.3 each is read
 * off a diagram: bettiCurve(diagram, grid) takes the whole diagram (one curve
 * per dimension); persistenceLandscape and persistenceImage take one
 * dimension's pairs, D.pairs[k] = [birth, death, …].
 */

import { test } from 'node:test';
import assert from 'node:assert';
import {
  load,
  ripsComplex,
  persistence,
  bettiCurve,
  persistenceLandscape,
  persistenceImage,
} from '@topolab/tda-wasm';

await load();

/** One Betti vector per grid value, from bettiCurve's one curve per dimension. */
function bettiRows(curves, count) {
  return Array.from({ length: count }, (_, i) => curves.map((curve) => curve[i]));
}

/** `[birth, death, …]` as `{ birth, death }` objects. */
function pairList(flat) {
  const out = [];
  for (let i = 0; i < flat.length; i += 2) out.push({ birth: flat[i], death: flat[i + 1] });
  return out;
}

const EMPTY_COMPLEX = { vertices: new Int32Array(0), offsets: Uint32Array.of(0), filtrations: new Float64Array(0) };

// Test data: Simple 2D triangle
const TRIANGLE_POINTS = {
  coords: Float64Array.of(
    0, 0,      // Point 0
    2, 0,      // Point 1
    1, Math.sqrt(3)  // Point 2 (equilateral triangle)
  ),
  d: 2,
};

/** The Rips complex of the triangle (0.2: computeRipsComplex(points, 2, maxEdgeLength, 2)). */
const triangleComplex = (maxEdgeLength) => ripsComplex(TRIANGLE_POINTS, { maxEdgeLength, maxSimplexDim: 2 });

/**
 * The H0 pairs of the triangle's diagram over Z/2. 0.2's landscape and image
 * pooled every dimension; 0.3 takes one dimension's pairs. Here H1 and H2 are
 * empty (all three edges and the triangle enter at the same value), so H0 is
 * the whole diagram.
 */
function triangleH0() {
  const diagram = persistence(triangleComplex(3.0), { coeff: 2 });
  assert.strictEqual(diagram.pairs.length, 3);
  assert.strictEqual(diagram.pairs[1].length + diagram.pairs[2].length, 0, 'H1 and H2 are empty');
  return diagram.pairs[0];
}

test('bettiCurve - basic functionality', (t) => {
  console.log('\n' + '='.repeat(70));
  console.log('Betti Curve Test - Basic Functionality');
  console.log('='.repeat(70));

  // Compute Rips complex
  const complex = triangleComplex(3.0);
  console.log('Simplices:', complex.filtrations.length);

  // Define filtration values to sample
  const filtrationValues = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0];

  // Compute Betti curve: one Uint32Array per dimension (0..2 here)
  const curves = bettiCurve(persistence(complex, { coeff: 2 }), filtrationValues);
  assert.strictEqual(curves.length, 3, 'one curve per dimension 0..2');
  for (const curve of curves) assert.ok(curve instanceof Uint32Array && curve.length === filtrationValues.length);
  const bettiTable = bettiRows(curves, filtrationValues.length);

  console.log('\n' + '-'.repeat(70));
  console.log('Betti Curve Results:');
  console.log('-'.repeat(70));
  console.log('Filtration | β₀ | β₁ | β₂');
  console.log('-'.repeat(70));

  for (let i = 0; i < filtrationValues.length; i++) {
    const filt = filtrationValues[i].toFixed(1).padStart(10);
    const betti = bettiTable[i];
    const b0 = (betti[0] || 0).toString().padStart(3);
    const b1 = (betti[1] || 0).toString().padStart(3);
    const b2 = (betti[2] || 0).toString().padStart(3);
    console.log(`${filt} | ${b0} | ${b1} | ${b2}`);
  }

  console.log('='.repeat(70) + '\n');

  // Assertions
  assert.ok(bettiTable.length === filtrationValues.length,
    'Should return one Betti vector per filtration value');

  // At filtration 0, should have 3 components (no edges yet)
  assert.ok(bettiTable[0][0] >= 0, 'β₀ should be non-negative');

  // As filtration increases, components should merge (β₀ decreases)
  // and loops may appear (β₁ may increase then decrease)
  for (const betti of bettiTable) {
    for (const b of betti) {
      assert.ok(b >= 0, 'All Betti numbers should be non-negative');
    }
  }
  // Three components until the edges enter at 2, then one; no loop survives.
  assert.deepStrictEqual(bettiTable.map((b) => Array.from(b)), [
    [3, 0, 0], [3, 0, 0], [3, 0, 0], [3, 0, 0], [1, 0, 0], [1, 0, 0], [1, 0, 0],
  ]);
});

test('bettiCurve - the empty complex has an empty diagram and no curves', () => {
  // 0.2's computeBettiCurve refused an empty complex ("empty simplicial
  // complex"); in 0.3 the empty complex has the empty diagram (no dimension),
  // whose Betti curves are no curves.
  const diagram = persistence(EMPTY_COMPLEX);
  assert.deepStrictEqual(diagram.pairs, []);
  assert.deepStrictEqual(bettiCurve(diagram, [0.0, 1.0]), []);
});

test('bettiCurve - an empty grid gives one empty curve per dimension', () => {
  // 0.2 refused an empty grid ("at least one filtration value"); 0.3 samples
  // the curves on the grid as given.
  const diagram = persistence(triangleComplex(2.0), { coeff: 2 });
  const curves = bettiCurve(diagram, []);
  assert.strictEqual(curves.length, diagram.pairs.length);
  for (const curve of curves) assert.ok(curve instanceof Uint32Array && curve.length === 0);
});

test('persistenceLandscape - basic functionality', (t) => {
  console.log('\n' + '='.repeat(70));
  console.log('Persistence Landscape Test - Basic Functionality');
  console.log('='.repeat(70));

  // Compute Rips complex and persistence
  const pairs = triangleH0();
  const list = pairList(pairs);

  console.log('\nPersistence pairs (H0):', list.length);
  console.log('\nFirst few persistence pairs:');
  for (let i = 0; i < Math.min(5, list.length); i++) {
    const p = list[i];
    console.log(`  H0: [${p.birth.toFixed(4)}, ${p.death === Infinity ? '∞' : p.death.toFixed(4)})`);
  }

  // Define evaluation points
  const evaluationPoints = [];
  for (let x = 0.0; x <= 3.0; x += 0.1) {
    evaluationPoints.push(x);
  }

  // Compute the first two landscapes (k=1, largest values; k=2)
  const layers = persistenceLandscape(pairs, { grid: evaluationPoints, layers: 2 });
  assert.strictEqual(layers.length, 2, 'one array per layer');
  const [landscape1, landscape2] = layers;
  assert.ok(landscape1 instanceof Float64Array && landscape2 instanceof Float64Array);
  // Layer 1 alone is the first layer of the two.
  assert.deepStrictEqual(persistenceLandscape(pairs, { grid: evaluationPoints }), [landscape1]);

  console.log('\n' + '-'.repeat(70));
  console.log('Persistence Landscape (k=1):');
  console.log('-'.repeat(70));
  console.log('First 10 values:');
  for (let i = 0; i < Math.min(10, evaluationPoints.length); i++) {
    const x = evaluationPoints[i].toFixed(1).padStart(6);
    const lambda = landscape1[i].toFixed(6).padStart(10);
    console.log(`  λ₁(${x}) = ${lambda}`);
  }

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
});

test('persistenceLandscape - no finite features', (t) => {
  // Only essential features (death = Infinity)
  const pairs = Float64Array.of(
    0.0, Infinity,
    1.0, Infinity
  );

  const evaluationPoints = [0.0, 0.5, 1.0, 1.5, 2.0];
  const [landscape] = persistenceLandscape(pairs, { grid: evaluationPoints });

  // With only infinite features, landscape should be zero everywhere
  assert.strictEqual(landscape.length, evaluationPoints.length);
  for (const val of landscape) {
    assert.ok(Object.is(val, 0), 'Landscape should be +0 with only essential features');
  }
});

test('persistenceLandscape - layers validation', (t) => {
  const pairs = [0.0, 1.0];

  assert.throws(
    () => persistenceLandscape(pairs, { grid: [0.5], layers: 0 }),
    { name: 'RangeError', message: 'layers must be an integer from 1 to 2147483647, got 0' },
    'Should reject layers < 1'
  );

  assert.throws(
    () => persistenceLandscape(pairs, { grid: [0.5], layers: -1 }),
    { name: 'RangeError', message: 'layers must be an integer from 1 to 2147483647, got -1' },
    'Should reject negative layers'
  );
});

test('persistenceLandscape - an empty grid gives empty layers', (t) => {
  // 0.2 refused an empty grid ("at least one evaluation point"); 0.3
  // evaluates on the grid as given.
  const pairs = [0.0, 1.0];
  assert.deepStrictEqual(persistenceLandscape(pairs, { grid: [] }), [new Float64Array(0)]);
  assert.deepStrictEqual(persistenceLandscape(pairs, { grid: [], layers: 2 }), [new Float64Array(0), new Float64Array(0)]);
  // A missing grid is still refused.
  assert.throws(
    () => persistenceLandscape(pairs, {}),
    { name: 'TypeError', message: 'grid must be a Float64Array or an array of numbers, got undefined' }
  );
});

test('persistenceLandscape - known example', (t) => {
  console.log('\n' + '='.repeat(70));
  console.log('Persistence Landscape - Known Example');
  console.log('='.repeat(70));

  // Known example: single interval [1, 3]
  // Landscape should be a tent function peaking at 2.0 with value 1.0
  const pairs = [1.0, 3.0];

  const evaluationPoints = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5];
  const [landscape] = persistenceLandscape(pairs, { grid: evaluationPoints });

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
});

test('Betti curve + Persistence landscape - integrated workflow', (t) => {
  console.log('\n' + '='.repeat(70));
  console.log('Integrated Workflow - Betti Curve + Persistence Landscape');
  console.log('='.repeat(70));

  // 1. Build complex
  const complex = triangleComplex(3.0);
  console.log('\nStep 1: Complex built with', complex.filtrations.length, 'simplices');

  // 2. Compute persistence
  const diagram = persistence(complex, { coeff: 2 });
  const count = diagram.pairs.reduce((n, p) => n + p.length / 2, 0);
  console.log('Step 2: Persistence computed with', count, 'pairs');

  // 3. Compute Betti curve
  const filtrationValues = [0.0, 1.0, 2.0, 3.0];
  const bettiTable = bettiRows(bettiCurve(diagram, filtrationValues), filtrationValues.length);
  console.log('Step 3: Betti curve computed at', filtrationValues.length, 'filtration values');

  // 4. Compute persistence landscapes (of H0, the only non-empty dimension)
  const evaluationPoints = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0];
  const [landscape1, landscape2] = persistenceLandscape(diagram.pairs[0], { grid: evaluationPoints, layers: 2 });
  console.log('Step 4: Landscapes computed at', evaluationPoints.length, 'evaluation points');

  console.log('\n' + '-'.repeat(70));
  console.log('Summary Statistics:');
  console.log('-'.repeat(70));
  console.log('Betti curve:');
  console.log(`  Max β₀: ${Math.max(...bettiTable.map(b => b[0] || 0))}`);
  console.log(`  Max β₁: ${Math.max(...bettiTable.map(b => b[1] || 0))}`);
  console.log('Landscapes:');
  console.log(`  Max λ₁(x): ${Math.max(...landscape1).toFixed(4)}`);
  console.log(`  Max λ₂(x): ${Math.max(...landscape2).toFixed(4)}`);
  console.log('='.repeat(70) + '\n');

  // Verify all data structures are valid
  assert.ok(bettiTable.length > 0, 'Betti curve should be non-empty');
  assert.ok(landscape1.length > 0, 'Landscape 1 should be non-empty');
  assert.ok(landscape2.length > 0, 'Landscape 2 should be non-empty');
});

test('persistenceImage - basic functionality', (t) => {
  console.log('\n' + '='.repeat(70));
  console.log('Persistence Image Test - Basic Functionality');
  console.log('='.repeat(70));

  // Compute Rips complex and persistence
  const pairs = triangleH0();

  console.log('\nPersistence pairs (H0):', pairs.length / 2);

  // Compute persistence image with auto bounds
  const result = persistenceImage(pairs, {
    resolution: 20, // 20x20 resolution
    bounds: 'auto', // automatic bounds
    sigma: 0.1,
  });

  console.log('\n' + '-'.repeat(70));
  console.log('Persistence Image Results:');
  console.log('-'.repeat(70));
  console.log('Image shape (rows x columns):', result.shape[0], 'x', result.shape[1]);
  console.log('Total pixels:', result.values.length);
  console.log('Bounds:');
  console.log('  Birth:  [' + result.bounds.birthMin.toFixed(4) + ', ' + result.bounds.birthMax.toFixed(4) + ']');
  console.log('  Pers:   [' + result.bounds.persMin.toFixed(4) + ', ' + result.bounds.persMax.toFixed(4) + ']');
  console.log('Image statistics:');
  console.log('  Min value:', Math.min(...result.values).toFixed(6));
  console.log('  Max value:', Math.max(...result.values).toFixed(6));
  console.log('  Mean value:', (result.values.reduce((a, b) => a + b, 0) / result.values.length).toFixed(6));
  console.log('='.repeat(70) + '\n');

  // Assertions
  assert.ok(result.values instanceof Float64Array);
  assert.deepStrictEqual(result.shape, [20, 20], 'shape should be [20, 20]');
  assert.strictEqual(result.values.length, 400, 'Should have 400 pixels (20x20)');

  // All values should be non-negative
  for (const val of result.values) {
    assert.ok(val >= 0, 'All pixel values should be non-negative');
  }

  // Max value should be > 0 (at least some signal)
  assert.ok(Math.max(...result.values) > 0, 'Image should have some non-zero values');

  // bounds 'auto' is the default.
  assert.deepStrictEqual(persistenceImage(pairs, { resolution: 20, sigma: 0.1 }), result);
});

test('persistenceImage - custom bounds and resolution', (t) => {
  const pairs = triangleH0();

  // Compute with custom bounds and non-square resolution: [rows, columns]
  // (0.2's [width, height] = [15, 25] is 25 rows of 15 columns).
  const result = persistenceImage(pairs, {
    resolution: [25, 15], // 25 rows (persistence) x 15 columns (birth)
    bounds: { birthMin: -1.0, birthMax: 3.0, persMin: 0.0, persMax: 3.0 },
    sigma: 0.2, // larger sigma
    weightPower: 1.5 // higher weight power
  });

  assert.deepStrictEqual(result.shape, [25, 15], 'shape should be [rows, columns] = [25, 15]');
  assert.strictEqual(result.values.length, 375, 'Should have 375 pixels (25x15)');
  assert.strictEqual(result.bounds.birthMin, -1.0, 'Birth min should be -1.0');
  assert.strictEqual(result.bounds.birthMax, 3.0, 'Birth max should be 3.0');
  assert.strictEqual(result.bounds.persMin, 0.0, 'Pers min should be 0.0');
  assert.strictEqual(result.bounds.persMax, 3.0, 'Pers max should be 3.0');

  // Row-major, rows along persistence and columns along birth: the brightest
  // pixel is the one holding the finite pairs (birth 0, persistence 2, twice),
  // row r covering persistence [r, r + 1)·3/25 and column c birth
  // -1 + [c, c + 1)·4/15.
  let argmax = 0;
  for (let i = 1; i < result.values.length; i++) if (result.values[i] > result.values[argmax]) argmax = i;
  const row = Math.floor(argmax / 15);
  const col = argmax % 15;
  assert.strictEqual(row, Math.floor(2 / (3 / 25)), 'peak row at persistence 2');
  assert.strictEqual(col, Math.floor(1 / (4 / 15)), 'peak column at birth 0');
});

test('persistenceImage - auto bounds cover varied and zero ranges', () => {
  // 0.2 pooled the pairs of every dimension; here they are one list.
  const varied = persistenceImage([
    -1, 1,
    2, 5,
  ], { resolution: 4, bounds: 'auto' });

  assert.ok(Math.abs(varied.bounds.birthMin - (-1.3)) < 1e-12);
  assert.ok(Math.abs(varied.bounds.birthMax - 2.3) < 1e-12);
  assert.ok(Math.abs(varied.bounds.persMax - 3.3) < 1e-12);

  const zeroRange = persistenceImage([
    0, 0,
  ], { resolution: 4, bounds: 'auto' });

  assert.deepStrictEqual(zeroRange.bounds, {
    birthMin: -0.5,
    birthMax: 0.5,
    persMin: 0,
    persMax: 1,
  });
});

test('persistenceImage - empty pairs need explicit bounds', (t) => {
  // 0.2 refused empty pairs ("empty persistence pairs"); 0.3 refuses only
  // the automatic bounds, which an empty diagram cannot define, and gives
  // the zero image on bounds given.
  assert.throws(
    () => persistenceImage([], { resolution: 20, bounds: 'auto' }),
    { name: 'RangeError', message: "bounds 'auto' needs a finite pair; give the bounds for a diagram without one" },
    'Should reject automatic bounds on empty pairs'
  );
  const zero = persistenceImage([], { resolution: 2, bounds: { birthMin: 0, birthMax: 1, persMin: 0, persMax: 1 } });
  assert.deepStrictEqual(Array.from(zero.values), [0, 0, 0, 0]);
});

test('persistenceImage - resolution validation', (t) => {
  const pairs = [0.0, 1.0];

  assert.throws(
    () => persistenceImage(pairs, { resolution: 0 }),
    { name: 'RangeError', message: 'resolution must be an integer from 1 to 2147483647, got 0' },
    'Should reject zero resolution'
  );

  assert.throws(
    () => persistenceImage(pairs, { resolution: -10 }),
    { name: 'RangeError', message: 'resolution must be an integer from 1 to 2147483647, got -10' },
    'Should reject negative resolution'
  );

  assert.throws(
    () => persistenceImage(pairs, { resolution: [0, 20] }),
    { name: 'RangeError', message: 'resolution[0] must be an integer from 1 to 2147483647, got 0' },
    'Should reject zero height (zero rows)'
  );

  assert.throws(
    () => persistenceImage(pairs, { resolution: [20, 0] }),
    { name: 'RangeError', message: 'resolution[1] must be an integer from 1 to 2147483647, got 0' },
    'Should reject zero width (zero columns)'
  );
});

test('persistenceImage - sigma validation', (t) => {
  const pairs = [0.0, 1.0];

  assert.throws(
    () => persistenceImage(pairs, { resolution: 20, sigma: 0 }),
    { name: 'RangeError', message: 'sigma must be positive, got 0' },
    'Should reject zero sigma'
  );

  assert.throws(
    () => persistenceImage(pairs, { resolution: 20, sigma: -0.1 }),
    { name: 'RangeError', message: 'sigma must be positive, got -0.1' },
    'Should reject negative sigma'
  );
});

test('persistenceImage - known single interval', (t) => {
  console.log('\n' + '='.repeat(70));
  console.log('Persistence Image - Known Single Interval');
  console.log('='.repeat(70));

  // Single interval [birth=1.0, death=3.0] → persistence=2.0
  const pairs = [1.0, 3.0];

  // Small resolution for easy inspection
  const result = persistenceImage(pairs, {
    resolution: 10, // 10x10
    bounds: { birthMin: 0.0, birthMax: 4.0, persMin: 0.0, persMax: 3.0 },
    sigma: 0.5,
    weightPower: 1.0 // linear weighting
  });
  const [rows, cols] = result.shape;

  console.log('\n' + '-'.repeat(70));
  console.log('Single Interval [1.0, 3.0] (persistence = 2.0):');
  console.log('-'.repeat(70));
  console.log('Image (10x10):');

  // Display image as ASCII art
  const maxVal = Math.max(...result.values);
  for (let iy = rows - 1; iy >= 0; iy--) {
    let row = '';
    for (let ix = 0; ix < cols; ix++) {
      const val = result.values[iy * cols + ix];
      const normalized = val / maxVal;
      if (normalized > 0.8) row += '█';
      else if (normalized > 0.6) row += '▓';
      else if (normalized > 0.4) row += '▒';
      else if (normalized > 0.2) row += '░';
      else row += ' ';
    }
    console.log('  ' + row);
  }

  console.log('\nMax value:', maxVal.toFixed(6));
  console.log('='.repeat(70) + '\n');

  // The peak should be around (birth=1.0, persistence=2.0)
  // With our bounds, that's at pixel position approximately (2.5, 6.67)
  // Let's just verify the image has a clear peak
  assert.ok(maxVal > 0, 'Image should have non-zero maximum');
  assert.strictEqual(result.values.length, 100, 'Should have 100 pixels');
});

test('Persistence representations - complete workflow', (t) => {
  console.log('\n' + '='.repeat(70));
  console.log('Complete Persistence Representations Workflow');
  console.log('='.repeat(70));

  // 1. Build complex
  const complex = triangleComplex(3.0);
  console.log('\nStep 1: Built complex with', complex.filtrations.length, 'simplices');

  // 2. Compute persistence
  const diagram = persistence(complex, { coeff: 2 });
  const count = diagram.pairs.reduce((n, p) => n + p.length / 2, 0);
  console.log('Step 2: Computed', count, 'persistence pairs');

  // 3. Compute Betti curve
  const bettiTable = bettiRows(bettiCurve(diagram, [0.0, 1.0, 2.0, 3.0]), 4);
  console.log('Step 3: Computed Betti curve at 4 filtration values');

  // 4. Compute persistence landscapes (of H0, the only non-empty dimension)
  const evalPoints = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0];
  const [landscape1, landscape2] = persistenceLandscape(diagram.pairs[0], { grid: evalPoints, layers: 2 });
  console.log('Step 4: Computed landscapes at', evalPoints.length, 'evaluation points');

  // 5. Compute persistence image
  const image = persistenceImage(diagram.pairs[0], { resolution: 20, bounds: 'auto', sigma: 0.1 });
  console.log('Step 5: Computed persistence image (20x20)');

  console.log('\n' + '-'.repeat(70));
  console.log('Summary:');
  console.log('-'.repeat(70));
  console.log('Betti curve: ' + bettiTable.length + ' time points');
  console.log('Landscapes: ' + landscape1.length + ' evaluation points');
  console.log('Image: ' + image.shape[0] + 'x' + image.shape[1] + ' = ' + image.values.length + ' pixels');
  console.log('  Max intensity: ' + Math.max(...image.values).toFixed(4));
  console.log('='.repeat(70) + '\n');

  // Verify all representations are valid
  assert.ok(bettiTable.length > 0, 'Betti curve should be non-empty');
  assert.ok(landscape1.length > 0, 'Landscape 1 should be non-empty');
  assert.ok(landscape2.length > 0, 'Landscape 2 should be non-empty');
  assert.ok(image.values.length > 0, 'Image should be non-empty');
});
