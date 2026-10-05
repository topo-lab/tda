/**
 * GUDHI WASM Čech Complex Test
 *
 * Tests Čech complex computation using minimal enclosing ball (MEB) radius.
 * Čech complex is the nerve of balls centered at points with MEB-based filtration.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

test('computeCechComplex - 2D triangle example', async () => {
  console.log('\n' + '='.repeat(70));
  console.log('Čech Complex Test - 2D Triangle');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Three points forming an equilateral triangle
  // Distance between any two points is 2
  const points = [
    0, 0,      // Point 0
    2, 0,      // Point 1
    1, Math.sqrt(3)  // Point 2 (forms equilateral triangle)
  ];

  const dimension = 2;
  const max_radius = 2.0;  // Should capture all edges
  const max_simplex_dimension = 2;

  console.log('\nInput: 3 points in 2D forming equilateral triangle');
  console.log('Max radius: ' + max_radius);
  console.log('Max simplex dimension: ' + max_simplex_dimension);

  const result = gudhi.computeCechComplex(
    points,
    dimension,
    max_radius,
    max_simplex_dimension
  );

  console.log('\n' + '-'.repeat(70));
  console.log('Results:');
  console.log('-'.repeat(70));
  console.log('Total simplices:', materialize(result).length);

  // Count by dimension
  const counts = { 0: 0, 1: 0, 2: 0 };

  for (const s of materialize(result)) {
    const dim = s.vertices.length - 1;
    if (dim in counts) counts[dim]++;
  }

  console.log('0-simplices (vertices):', counts[0]);
  console.log('1-simplices (edges):', counts[1]);
  console.log('2-simplices (triangles):', counts[2]);

  console.log('\nAll simplices:');
  for (const s of materialize(result)) {
    const vertStr = s.vertices.join(' ').padEnd(10);
    console.log(`  (${vertStr}) -> [${s.filtration.toFixed(6)}]`);
  }

  console.log('='.repeat(70) + '\n');

  // Assertions
  assert.ok(materialize(result).length >= 3, 'Should have at least 3 vertices');
  assert.strictEqual(counts[0], 3, 'Should have 3 vertices');

  // With max_radius = 2.0, should have edges (distance = 2)
  assert.ok(counts[1] > 0, 'Should have edges with radius 2.0');

  gudhi.dispose();
});

test('computeCechComplex - 3D tetrahedron', async () => {
  console.log('\n' + '='.repeat(70));
  console.log('Čech Complex Test - 3D Regular Tetrahedron');
  console.log('='.repeat(70));

  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Four points forming a regular tetrahedron with edge length 1
  const points = [
    0, 0, 0,                           // Point 0
    1, 0, 0,                           // Point 1
    0.5, Math.sqrt(3)/2, 0,            // Point 2
    0.5, Math.sqrt(3)/6, Math.sqrt(2/3)  // Point 3 (apex)
  ];

  const dimension = 3;
  const max_radius = 1.0;  // Edges have length 1
  const max_simplex_dimension = 3;

  console.log('\nInput: 4 points in 3D forming regular tetrahedron');
  console.log('Edge length: 1.0');
  console.log('Max radius: ' + max_radius);
  console.log('Max simplex dimension: ' + max_simplex_dimension);

  const result = gudhi.computeCechComplex(
    points,
    dimension,
    max_radius,
    max_simplex_dimension
  );

  console.log('\n' + '-'.repeat(70));
  console.log('Results:');
  console.log('-'.repeat(70));
  console.log('Total simplices:', materialize(result).length);

  // Count by dimension
  const counts = { 0: 0, 1: 0, 2: 0, 3: 0 };

  for (const s of materialize(result)) {
    const dim = s.vertices.length - 1;
    if (dim in counts) counts[dim]++;
  }

  console.log('0-simplices (vertices):', counts[0]);
  console.log('1-simplices (edges):', counts[1]);
  console.log('2-simplices (triangles):', counts[2]);
  console.log('3-simplices (tetrahedra):', counts[3]);

  console.log('\nFirst 10 simplices:');
  for (let i = 0; i < Math.min(10, materialize(result).length); i++) {
    const s = materialize(result)[i];
    const vertStr = s.vertices.join(' ').padEnd(12);
    console.log(`  (${vertStr}) -> [${s.filtration.toFixed(6)}]`);
  }

  console.log('='.repeat(70) + '\n');

  // Assertions
  assert.strictEqual(counts[0], 4, 'Should have 4 vertices');
  assert.strictEqual(counts[1], 6, 'Should have 6 edges (complete graph K4)');

  // For a tetrahedron with max_radius = 1.0, should have triangles
  assert.ok(counts[2] > 0, 'Should have triangular faces');

  gudhi.dispose();
});

test('computeCechComplex - dimension validation', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 1, 1];

  // Should throw for invalid dimension
  assert.throws(
    () => gudhi.computeCechComplex(points, 0, 1.0, 2),
    /Dimension must be positive/,
    'Should reject dimension = 0'
  );

  assert.throws(
    () => gudhi.computeCechComplex(points, -1, 1.0, 2),
    /Dimension must be positive/,
    'Should reject negative dimension'
  );

  gudhi.dispose();
});

test('computeCechComplex - max radius validation', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 1, 1];
  assert.throws(
    () => gudhi.computeCechComplex(points, 2, 0, 2),
    /Max radius must be positive/,
    'Should reject a non-positive maximum radius'
  );

  gudhi.dispose();
});

test('computeCechComplex - points length validation', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Points length must be multiple of dimension
  const points = [0, 0, 1];  // Length 3, dimension 2 = invalid

  assert.throws(
    () => gudhi.computeCechComplex(points, 2, 1.0, 2),
    /Points.*length.*must be multiple of dimension/,
    'Should reject mismatched points/dimension'
  );

  gudhi.dispose();
});

test('computeCechComplex - minimum points validation', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Need at least 2 points
  const single_point = [0, 0];

  assert.throws(
    () => gudhi.computeCechComplex(single_point, 2, 1.0, 2),
    /Need at least 2 points/,
    'Should reject single point'
  );

  gudhi.dispose();
});
