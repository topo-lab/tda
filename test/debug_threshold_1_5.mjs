import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

const __filename = fileURLToPath(import.meta.url);
const __dirname = dirname(__filename);

const groundTruthPath = join(__dirname, 'ground_truth.json');
const groundTruthJSON = await readFile(groundTruthPath, 'utf-8');
const GROUND_TRUTH = JSON.parse(groundTruthJSON);

const RIPS_DATA = GROUND_TRUTH.rips_complex;
const SQUARE_POINTS_2D = RIPS_DATA.points.flat();
const DIMENSION = 3;

console.log('Testing threshold 1.5...\n');

const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

const result = gudhi.computeRipsComplex(SQUARE_POINTS_2D, DIMENSION, 1.5, 2);
const expected = RIPS_DATA.thresholds['1.5'];

console.log('Expected from Python GUDHI:');
console.log(`  - Total simplices: ${expected.num_simplices}`);
console.log(`  - Dimension: ${expected.dimension}`);
console.log(`  - Simplices in ground truth: ${expected.simplices.length}`);

console.log('\nActual from WASM:');
console.log(`  - Total simplices: ${result.simplices.length}`);
console.log(`  - Dimension: ${result.dimension}`);

// Count by dimension
const byDim = {};
result.simplices.forEach(s => {
  const dim = s.vertices.length - 1;
  byDim[dim] = (byDim[dim] || 0) + 1;
});

console.log(`  - By dimension:`, byDim);

console.log('\nExpected by dimension (from test):');
console.log(`  - Vertices (dim 0): 4`);
console.log(`  - Edges (dim 1): 6`);
console.log(`  - Triangles (dim 2): 8`);
console.log(`  - Total: 4 + 6 + 8 = 18`);

console.log('\nActual simplices:');
result.simplices.forEach((s, i) => {
  const dim = s.vertices.length - 1;
  console.log(`  ${i}: dim=${dim}, vertices=[${s.vertices}], filtration=${s.filtration.toFixed(6)}`);
});

console.log('\n\nGround truth simplices from Python:');
expected.simplices.forEach((s, i) => {
  const dim = s.vertices.length - 1;
  console.log(`  ${i}: dim=${dim}, vertices=[${s.vertices}], filtration=${s.filtration}`);
});

gudhi.dispose();
