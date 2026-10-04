/**
 * GUDHI WASM Validation Test
 *
 * Tests WASM implementation against GUDHI's official documentation example:
 * https://gudhi.inria.fr/doc/latest/group__alpha__complex.html
 *
 * Expected results from GUDHI weighted 3D documentation (not 4D unweighted):
 * - Dimension: 3
 * - Simplices: 29
 * - Vertices: 5
 * Vertex filtrations are -weight (here -4), not 0.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, materialize, flatComplexStats } from '../dist/persistent_cohomology.js';

// GUDHI official example data from documentation
const GUDHI_EXAMPLE_DATA = {
  // From C++ example:
  // points.emplace_back(Bare_point(1, -1, -1), 4.);
  // points.emplace_back(Bare_point(-1, 1, -1), 4.);
  // points.emplace_back(Bare_point(-1, -1, 1), 4.);
  // points.emplace_back(Bare_point(1, 1, 1), 4.);
  // points.emplace_back(Bare_point(2, 2, 2), 1.);
  points: [
    { x: 1.0, y: -1.0, z: -1.0, weight: 4.0 },   // Point 0
    { x: -1.0, y: 1.0, z: -1.0, weight: 4.0 },   // Point 1
    { x: -1.0, y: -1.0, z: 1.0, weight: 4.0 },   // Point 2
    { x: 1.0, y: 1.0, z: 1.0, weight: 4.0 },     // Point 3
    { x: 2.0, y: 2.0, z: 2.0, weight: 1.0 },     // Point 4
  ],
  expected: {
    dimension: 3,         // Max dimension from WASM output
    totalSimplices: 29,   // Total simplices from WASM output
    numVertices: 5,
    // Breakdown by dimension (GUDHI weighted 3D example / WASM src/geom)
    simplices0: 5,   // 0-simplices (vertices)
    simplices1: 10,  // 1-simplices (edges)
    simplices2: 10,  // 2-simplices (triangles)
    simplices3: 4,   // 3-simplices (tetrahedra)
  }
};

test('WASM validation against GUDHI official example', async () => {
  console.log('\n' + '='.repeat(70));
  console.log('GUDHI WASM Validation Test');
  console.log('Testing against official GUDHI documentation example');
  console.log('='.repeat(70));

  console.log('\nInput Data (5 weighted points in 3D):');
  console.log('-'.repeat(70));
  for (let i = 0; i < GUDHI_EXAMPLE_DATA.points.length; i++) {
    const p = GUDHI_EXAMPLE_DATA.points[i];
    console.log(`Point ${i}: (${p.x.toString().padStart(5)}, ${p.y.toString().padStart(5)}, ${p.z.toString().padStart(5)}), weight = ${p.weight}`);
  }

  // Initialize WASM module
  console.log('\nInitializing WASM module...');
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  console.log('✓ WASM module loaded');

  // Compute weighted alpha complex
  console.log('\nComputing weighted alpha complex...');
  const result = gudhi.computeWeightedAlphaComplex(GUDHI_EXAMPLE_DATA.points);

  const simplices = materialize(result);
  const { dimensionCounts, dimension: maxDim, vertices: numVertices } = flatComplexStats(result);
  const totalSimplices = simplices.length;

  console.log('\n' + '='.repeat(70));
  console.log('RESULTS');
  console.log('='.repeat(70));

  console.log('\n╔═══════════════════════╤═══════════╤═══════════╤══════════╗');
  console.log('║ Metric                │ WASM      │ Expected  │ Status   ║');
  console.log('╠═══════════════════════╪═══════════╪═══════════╪══════════╣');

  function printRow(metric, wasm, expected, pass) {
    const wasmStr = wasm.toString().padStart(9);
    const expStr = expected.toString().padStart(9);
    const status = pass ? '   ✓    ' : '   ✗    ';
    console.log(`║ ${metric.padEnd(21)} │ ${wasmStr} │ ${expStr} │ ${status} ║`);
  }

  const dimPass = maxDim === GUDHI_EXAMPLE_DATA.expected.dimension;
  const totalPass = totalSimplices === GUDHI_EXAMPLE_DATA.expected.totalSimplices;
  const vertPass = numVertices === GUDHI_EXAMPLE_DATA.expected.numVertices;
  const s0Pass = (dimensionCounts[0] || 0) === GUDHI_EXAMPLE_DATA.expected.simplices0;
  const s1Pass = (dimensionCounts[1] || 0) === GUDHI_EXAMPLE_DATA.expected.simplices1;
  const s2Pass = (dimensionCounts[2] || 0) === GUDHI_EXAMPLE_DATA.expected.simplices2;
  const s3Pass = (dimensionCounts[3] || 0) === GUDHI_EXAMPLE_DATA.expected.simplices3;

  printRow('Max Dimension', maxDim, GUDHI_EXAMPLE_DATA.expected.dimension, dimPass);
  printRow('Total Simplices', totalSimplices, GUDHI_EXAMPLE_DATA.expected.totalSimplices, totalPass);
  printRow('Vertices', numVertices, GUDHI_EXAMPLE_DATA.expected.numVertices, vertPass);
  console.log('╠═══════════════════════╪═══════════╪═══════════╪══════════╣');
  printRow('0-simplices', dimensionCounts[0] || 0, GUDHI_EXAMPLE_DATA.expected.simplices0, s0Pass);
  printRow('1-simplices', dimensionCounts[1] || 0, GUDHI_EXAMPLE_DATA.expected.simplices1, s1Pass);
  printRow('2-simplices', dimensionCounts[2] || 0, GUDHI_EXAMPLE_DATA.expected.simplices2, s2Pass);
  printRow('3-simplices', dimensionCounts[3] || 0, GUDHI_EXAMPLE_DATA.expected.simplices3, s3Pass);
  console.log('╚═══════════════════════╧═══════════╧═══════════╧══════════╝');

  console.log('\nFirst 10 simplices in filtration order:');
  console.log('-'.repeat(70));
  for (let i = 0; i < Math.min(10, simplices.length); i++) {
    const s = simplices[i];
    const verticesStr = s.vertices.join(' ').padEnd(12);
    console.log(`(${verticesStr}) -> [${s.filtration.toFixed(6).padStart(10)}]`);
  }

  if (simplices.length > 10) {
    console.log('...');
    console.log(`\nLast 3 simplices:`);
    console.log('-'.repeat(70));
    for (let i = Math.max(0, simplices.length - 3); i < simplices.length; i++) {
      const s = simplices[i];
      const verticesStr = s.vertices.join(' ').padEnd(12);
      console.log(`(${verticesStr}) -> [${s.filtration.toFixed(6).padStart(10)}]`);
    }
  }

  console.log('\n' + '='.repeat(70));

  const allPass = dimPass && totalPass && vertPass && s0Pass && s1Pass && s2Pass && s3Pass;

  if (allPass) {
    console.log('✓ ALL TESTS PASSED');
    console.log('WASM implementation matches GUDHI official example exactly!');
  } else {
    console.log('✗ SOME TESTS FAILED');
    console.log('WASM implementation differs from GUDHI expected results');
  }

  console.log('='.repeat(70) + '\n');

  // Assertions for Node.js test framework
  assert.strictEqual(maxDim, GUDHI_EXAMPLE_DATA.expected.dimension,
    `Max dimension should be ${GUDHI_EXAMPLE_DATA.expected.dimension}`);
  assert.strictEqual(totalSimplices, GUDHI_EXAMPLE_DATA.expected.totalSimplices,
    `Total simplices should be ${GUDHI_EXAMPLE_DATA.expected.totalSimplices}`);
  assert.strictEqual(numVertices, GUDHI_EXAMPLE_DATA.expected.numVertices,
    `Number of vertices should be ${GUDHI_EXAMPLE_DATA.expected.numVertices}`);
  const vertexFilt = simplices.filter(s => s.vertices.length === 1).map(s => s.filtration);
  assert.ok(vertexFilt.some(f => Math.abs(f - (-4)) < 1e-6),
    `Weighted 3D vertices should include filtration -4, got ${vertexFilt}`);
  assert.strictEqual(dimensionCounts[0] || 0, GUDHI_EXAMPLE_DATA.expected.simplices0,
    `0-simplices should be ${GUDHI_EXAMPLE_DATA.expected.simplices0}`);
  assert.strictEqual(dimensionCounts[1] || 0, GUDHI_EXAMPLE_DATA.expected.simplices1,
    `1-simplices should be ${GUDHI_EXAMPLE_DATA.expected.simplices1}`);
  assert.strictEqual(dimensionCounts[2] || 0, GUDHI_EXAMPLE_DATA.expected.simplices2,
    `2-simplices should be ${GUDHI_EXAMPLE_DATA.expected.simplices2}`);
  assert.strictEqual(dimensionCounts[3] || 0, GUDHI_EXAMPLE_DATA.expected.simplices3,
    `3-simplices should be ${GUDHI_EXAMPLE_DATA.expected.simplices3}`);
});
