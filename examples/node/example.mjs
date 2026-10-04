import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiAlphaComplex, coordinatesToPoints, materialize, flatComplexStats } from '../../dist/index.js';

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);

async function main() {
  try {
    console.log('Initializing tda-wasm weighted alpha complex wrapper...');

    // Initialize the wrapper
    const alphaComplex = new GudhiAlphaComplex();
    await alphaComplex.initialize({
      locateFile: (p) => path.resolve(__dirname, '../../dist', p)
    });

    console.log('✓ WASM module initialized\n');

    // Weighted points: [x, y, z, weight, ...]
    // Each point is 4 values: (x, y, z, weight)
    const coords = [
      1, -1, -1, 4.0,   // Point 0: (1, -1, -1) with weight 4.0
      -1, 1, -1, 4.0,   // Point 1: (-1, 1, -1) with weight 4.0
      -1, -1, 1, 4.0,   // Point 2: (-1, -1, 1) with weight 4.0
      1, 1, 1, 4.0,     // Point 3: (1, 1, 1) with weight 4.0
      2, 2, 2, 1.0,     // Point 4: (2, 2, 2) with weight 1.0
    ];

    console.log(`Computing alpha complex for ${coords.length / 4} points...`);

    // Convert coordinates to Point3D array and compute
    const points = coordinatesToPoints(coords);
    const result = alphaComplex.computeWeightedAlphaComplex(points);

    // The result is typed arrays: { vertices, offsets, filtrations }.
    const stats = flatComplexStats(result);
    console.log(`\n✓ Computed ${result.filtrations.length} simplices`);
    console.log(`✓ Found ${stats.vertices} vertices`);
    console.log(`✓ Maximum dimension: ${stats.dimension}\n`);

    console.log('Simplex count by dimension:');
    for (const [dim, count] of Object.entries(stats.dimensionCounts).sort()) {
      console.log(`  ${dim}-simplices: ${count}`);
    }

    console.log('\nFirst 5 simplices:');
    console.log(JSON.stringify(materialize(result).slice(0, 5), null, 2));

  } catch (err) {
    console.error('\n✗ Fatal error:', err.message);
    process.exit(1);
  }
}

main();


