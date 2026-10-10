/**
 * Test using GUDHI documentation example
 * Based on: https://gudhi.inria.fr/python/latest/rips_complex_user.html
 *
 * This matches the official GUDHI Python tutorial example. A standalone
 * script, not in the npm test glob: run it with `node test/gudhi_example_test.mjs`.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import * as tda from '@topolab/tda-wasm';

await tda.load();

/** A diagram as `{ dimension, birth, death }` objects, dimension after dimension. */
const pairObjects = (D) =>
  D.pairs.flatMap((p, dimension) => {
    const out = [];
    for (let i = 0; i < p.length; i += 2) out.push({ dimension, birth: p[i], death: p[i + 1] });
    return out;
  });

test('GUDHI documentation example - 7 points in 2D', () => {
  // Example from GUDHI documentation:
  // 7 points in 2D
  const points2D = tda.pointCloud([
    [0, 0],      // Point 0
    [1, 0],      // Point 1
    [0, 1],      // Point 2
    [1, 1],      // Point 3
    [2, 1],      // Point 4
    [0, 2],      // Point 5
    [1, 2]       // Point 6
  ]);

  console.log('Building Rips complex from 7 points in 2D...');
  console.log('Max edge length: 1.5');
  console.log('Max simplex dimension: 2');

  const complex = tda.ripsComplex(points2D, { maxEdgeLength: 1.5, maxSimplexDim: 2 });
  const simplices = tda.materialize(complex);
  const dimensionCounts = {};
  for (const s of simplices) dimensionCounts[s.vertices.length - 1] = (dimensionCounts[s.vertices.length - 1] ?? 0) + 1;
  const dimension = Math.max(...simplices.map((s) => s.vertices.length - 1));

  console.log(`\nRips complex:  - Points: 7
  - Simplices: ${simplices.length}
  - Max dimension: ${dimension}
  - By dimension:`, dimensionCounts);

  // Validate basics
  assert.strictEqual(dimensionCounts[0], 7, 'Should have 7 vertices');
  assert.ok(simplices.length > 7, 'Should have more than just vertices');
  assert.ok(dimension >= 1, 'Should have at least edges');

  // Count edges
  const edges = simplices.filter(s => s.vertices.length === 2);
  console.log(`\nEdges (distance <= 1.5): ${edges.length}`);
  edges.slice(0, 5).forEach(e => {
    console.log(`  Edge [${e.vertices}]: filtration=${e.filtration.toFixed(3)}`);
  });

  assert.ok(edges.length > 0, 'Should have edges');

  // Compute persistence
  console.log('\nComputing persistent homology...');
  const persistence = tda.persistence(complex);
  const pairs = pairObjects(persistence);

  console.log(`Persistence pairs: ${pairs.length}`);
  console.log('By dimension:', persistence.pairs.map((p) => p.length / 2));

  // Group by dimension
  const h0 = pairs.filter(p => p.dimension === 0);
  const h1 = pairs.filter(p => p.dimension === 1);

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
});

test('GUDHI example - Circle point cloud', () => {
  // Points sampled from a circle in 2D (should have 1 persistent loop)
  const numPoints = 20;
  const rows = [];
  for (let i = 0; i < numPoints; i++) {
    const angle = (2 * Math.PI * i) / numPoints;
    rows.push([Math.cos(angle), Math.sin(angle)]);
  }
  const points = tda.pointCloud(rows);

  console.log(`\nBuilding Rips complex from ${numPoints} points on a circle...`);

  // Use maxEdgeLength = 0.65 to capture the loop
  // Distance between consecutive points: 2*sin(π/20) ≈ 0.31
  // Need larger threshold to complete the loop
  const complex = tda.ripsComplex(points, { maxEdgeLength: 0.65, maxSimplexDim: 2 });
  const persistence = tda.ripsPersistence(points, { maxDim: 1, maxEdgeLength: 0.65 });
  const pairs = pairObjects(persistence);

  console.log(`Simplices: ${complex.filtrations.length}`);
  console.log(`Persistence pairs: ${pairs.length}`);

  // Should have 1 essential connected component and 1 loop
  const h0Essential = pairs.filter(p => p.dimension === 0 && p.death === Infinity);
  const h1Features = pairs.filter(p => p.dimension === 1);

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

  // The same diagram as the complex's persistence, in dimensions 0 and 1.
  const fromComplex = pairObjects(tda.persistence(complex)).filter((p) => p.dimension <= 1);
  const key = (list) => list.map((p) => `${p.dimension}:${p.birth}:${p.death}`).sort();
  assert.deepStrictEqual(key(pairs), key(fromComplex));
});
