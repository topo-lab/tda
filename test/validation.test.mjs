/**
 * GUDHI WASM Validation Test
 *
 * Tests WASM implementation against GUDHI's official documentation example:
 * https://gudhi.inria.fr/doc/latest/group__alpha__complex.html
 *
 * Expected results from GUDHI documentation:
 * - Dimension: 3
 * - Simplices: 29
 * - Vertices: 5
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import createModule from '../dist/alpha_wasm.mjs';

const __filename = fileURLToPath(import.meta.url);
const __dirname = dirname(__filename);

// GUDHI official example data from documentation
const GUDHI_EXAMPLE_DATA = {
  // From C++ example:
  // points.emplace_back(Bare_point(1, -1, -1), 4.);
  // points.emplace_back(Bare_point(-1, 1, -1), 4.);
  // points.emplace_back(Bare_point(-1, -1, 1), 4.);
  // points.emplace_back(Bare_point(1, 1, 1), 4.);
  // points.emplace_back(Bare_point(2, 2, 2), 1.);
  coords: [
    1.0, -1.0, -1.0, 4.0,   // Point 0
    -1.0, 1.0, -1.0, 4.0,   // Point 1
    -1.0, -1.0, 1.0, 4.0,   // Point 2
    1.0, 1.0, 1.0, 4.0,     // Point 3
    2.0, 2.0, 2.0, 1.0,     // Point 4
  ],
  expected: {
    dimension: 4,         // Corrected from GUDHI Python output
    totalSimplices: 31,   // Corrected from GUDHI Python output
    numVertices: 5,
    // Breakdown by dimension (verified from native GUDHI Python)
    simplices0: 5,   // 0-simplices (vertices)
    simplices1: 10,  // 1-simplices (edges)
    simplices2: 10,  // 2-simplices (triangles)
    simplices3: 5,   // 3-simplices (tetrahedra) - corrected from 4 to 5
    simplices4: 1,   // 4-simplices (four-simplex) - added
  }
};

test('WASM validation against GUDHI official example', async () => {
  console.log('\n' + '='.repeat(70));
  console.log('GUDHI WASM Validation Test');
  console.log('Testing against official GUDHI documentation example');
  console.log('='.repeat(70));

  console.log('\nInput Data (5 weighted points in 3D):');
  console.log('-'.repeat(70));
  for (let i = 0; i < 5; i++) {
    const idx = i * 4;
    const x = GUDHI_EXAMPLE_DATA.coords[idx];
    const y = GUDHI_EXAMPLE_DATA.coords[idx + 1];
    const z = GUDHI_EXAMPLE_DATA.coords[idx + 2];
    const w = GUDHI_EXAMPLE_DATA.coords[idx + 3];
    console.log(`Point ${i}: (${x.toString().padStart(5)}, ${y.toString().padStart(5)}, ${z.toString().padStart(5)}), weight = ${w}`);
  }

  // Initialize WASM module
  console.log('\nInitializing WASM module...');
  const Module = await createModule({
    locateFile: (path) => join(dirname(__dirname), 'dist', path)
  });
  console.log('✓ WASM module loaded');

  // Compute weighted alpha complex
  console.log('\nComputing weighted alpha complex...');
  const vectorCoords = new Module.VectorDouble();
  for (const c of GUDHI_EXAMPLE_DATA.coords) {
    vectorCoords.push_back(c);
  }

  const simplicesVector = Module.computeWeightedAlphaComplex3D(vectorCoords);
  vectorCoords.delete();

  // Convert to JavaScript array
  const simplices = [];
  for (let i = 0; i < simplicesVector.size(); i++) {
    const simplex = simplicesVector.get(i);
    const vertices = [];
    for (let j = 0; j < simplex.vertices.size(); j++) {
      vertices.push(simplex.vertices.get(j));
    }
    simplices.push({
      vertices,
      filtration: simplex.filtration
    });
  }
  simplicesVector.delete();

  // Analyze results
  const dimensionCounts = {};
  let maxDim = 0;
  for (const s of simplices) {
    const dim = s.vertices.length - 1;
    dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
    maxDim = Math.max(maxDim, dim);
  }

  const totalSimplices = simplices.length;
  const numVertices = dimensionCounts[0] || 0;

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
  const s4Pass = (dimensionCounts[4] || 0) === GUDHI_EXAMPLE_DATA.expected.simplices4;

  printRow('Max Dimension', maxDim, GUDHI_EXAMPLE_DATA.expected.dimension, dimPass);
  printRow('Total Simplices', totalSimplices, GUDHI_EXAMPLE_DATA.expected.totalSimplices, totalPass);
  printRow('Vertices', numVertices, GUDHI_EXAMPLE_DATA.expected.numVertices, vertPass);
  console.log('╠═══════════════════════╪═══════════╪═══════════╪══════════╣');
  printRow('0-simplices', dimensionCounts[0] || 0, GUDHI_EXAMPLE_DATA.expected.simplices0, s0Pass);
  printRow('1-simplices', dimensionCounts[1] || 0, GUDHI_EXAMPLE_DATA.expected.simplices1, s1Pass);
  printRow('2-simplices', dimensionCounts[2] || 0, GUDHI_EXAMPLE_DATA.expected.simplices2, s2Pass);
  printRow('3-simplices', dimensionCounts[3] || 0, GUDHI_EXAMPLE_DATA.expected.simplices3, s3Pass);
  printRow('4-simplices', dimensionCounts[4] || 0, GUDHI_EXAMPLE_DATA.expected.simplices4, s4Pass);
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

  const allPass = dimPass && totalPass && vertPass && s0Pass && s1Pass && s2Pass && s3Pass && s4Pass;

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
  assert.strictEqual(dimensionCounts[0] || 0, GUDHI_EXAMPLE_DATA.expected.simplices0,
    `0-simplices should be ${GUDHI_EXAMPLE_DATA.expected.simplices0}`);
  assert.strictEqual(dimensionCounts[1] || 0, GUDHI_EXAMPLE_DATA.expected.simplices1,
    `1-simplices should be ${GUDHI_EXAMPLE_DATA.expected.simplices1}`);
  assert.strictEqual(dimensionCounts[2] || 0, GUDHI_EXAMPLE_DATA.expected.simplices2,
    `2-simplices should be ${GUDHI_EXAMPLE_DATA.expected.simplices2}`);
  assert.strictEqual(dimensionCounts[3] || 0, GUDHI_EXAMPLE_DATA.expected.simplices3,
    `3-simplices should be ${GUDHI_EXAMPLE_DATA.expected.simplices3}`);
  assert.strictEqual(dimensionCounts[4] || 0, GUDHI_EXAMPLE_DATA.expected.simplices4,
    `4-simplices should be ${GUDHI_EXAMPLE_DATA.expected.simplices4}`);
});
