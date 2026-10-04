/**
 * Test using GUDHI documentation example
 * Based on: https://gudhi.inria.fr/python/latest/rips_complex_user.html
 *
 * This matches the official GUDHI Python tutorial example
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

test('GUDHI documentation example - 7 points in 2D', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Example from GUDHI documentation:
  // 7 points in 2D
  const points2D = [
    0, 0,      // Point 0
    1, 0,      // Point 1
    0, 1,      // Point 2
    1, 1,      // Point 3
    2, 1,      // Point 4
    0, 2,      // Point 5
    1, 2       // Point 6
  ];

  console.log('Building Rips complex from 7 points in 2D...');
  console.log('Max edge length: 1.5');
  console.log('Max dimension: 2');

  const result = gudhi.computeRipsComplex(points2D, 2, 1.5, 2);

  console.log(`\nRips complex:  - Points: 7
  - Simplices: ${result.simplices.length}
  - Max dimension: ${result.dimension}
  - By dimension:`, result.dimensionCounts);

  // Validate basics
  assert.strictEqual(result.vertices, 7, 'Should have 7 vertices');
  assert.ok(result.simplices.length > 7, 'Should have more than just vertices');
  assert.ok(result.dimension >= 1, 'Should have at least edges');

  // Count edges
  const edges = result.simplices.filter(s => s.vertices.length === 2);
  console.log(`\nEdges (distance <= 1.5): ${edges.length}`);
  edges.slice(0, 5).forEach(e => {
    console.log(`  Edge [${e.vertices}]: filtration=${e.filtration.toFixed(3)}`);
  });

  assert.ok(edges.length > 0, 'Should have edges');

  // Compute persistence
  console.log('\nComputing persistent homology...');
  const persistence = gudhi.computePersistence(result.simplices);

  console.log(`Persistence pairs: ${persistence.pairs.length}`);
  console.log('By dimension:', persistence.pairsByDimension);

  // Group by dimension
  const h0 = persistence.pairs.filter(p => p.dimension === 0);
  const h1 = persistence.pairs.filter(p => p.dimension === 1);

  console.log(`\nH0 (connected components): ${h0.length} features`);
  h0.forEach((p, i) => {
    const life = p.death === Infinity ? 'Inf' : p.death.toFixed(3);
    console.log(`  ${i}: birth=${p.birth.toFixed(3)}, death=${life}`);
  });

  if (h1.length > 0) {
    console.log(`\nH1 (loops): ${h1.length} features`);
    h1.forEach((p, i) => {
      const life = p.death === Infinity ? 'Inf' : p.death.toFixed(3);
      console.log(`  ${i}: birth=${p.birth.toFixed(3)}, death=${life}`);
    });
  }

  assert.ok(h0.length > 0, 'Should have connected component features');

  gudhi.dispose();
});

test('GUDHI example - Circle point cloud (torus)', async (t) => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Points sampled from a circle in 2D (should have 1 persistent loop)
  const numPoints = 20;
  const points = [];
  for (let i = 0; i < numPoints; i++) {
    const angle = (2 * Math.PI * i) / numPoints;
    points.push(Math.cos(angle), Math.sin(angle));
  }

  console.log(`\nBuilding Rips complex from ${numPoints} points on a circle...`);

  // Use threshold = 0.65 to capture the loop
  // Distance between consecutive points: 2*sin(π/20) ≈ 0.31
  // Need larger threshold to complete the loop
  const result = gudhi.computeRipsPipeline(points, 2, 0.65, 2, 2, { withSimplices: true });

  console.log(`Simplices: ${result.complex.simplices.length}`);
  console.log(`Persistence pairs: ${result.persistence.pairs.length}`);

  // Should have 1 essential connected component and 1 loop
  const h0Essential = result.persistence.pairs.filter(p => p.dimension === 0 && p.death === Infinity);
  const h1Features = result.persistence.pairs.filter(p => p.dimension === 1);

  console.log(`Essential H0: ${h0Essential.length}`);
  console.log(`H1 features: ${h1Features.length}`);

  if (h1Features.length > 0) {
    const longestLoop = h1Features.reduce((max, p) => {
      const lifetime = p.death === Infinity ? Infinity : p.death - p.birth;
      const maxLifetime = max.death === Infinity ? Infinity : max.death - max.birth;
      return lifetime > maxLifetime ? p : max;
    });

    console.log(`Most persistent loop: birth=${longestLoop.birth.toFixed(3)}, death=${longestLoop.death === Infinity ? 'Inf' : longestLoop.death.toFixed(3)}`);
  }

  assert.strictEqual(h0Essential.length, 1, 'Circle should have 1 essential connected component');
  assert.ok(h1Features.length >= 1, 'Circle should have at least 1 loop feature');

  gudhi.dispose();
});
