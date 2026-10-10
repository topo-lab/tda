// The weighted alpha complex of five points, from Node.
// Run after the build: node examples/node/example.mjs (the package resolves its own name).
import { load, alphaComplex, pointCloud, materialize } from '@topolab/tda-wasm';

async function main() {
  try {
    console.log('Loading @topolab/tda-wasm...');

    // Without an argument, load() reads dist/tda.wasm next to the package's code.
    await load();

    console.log('✓ WASM module loaded\n');

    // Weighted points: one row (x, y, z) per point, and one weight (a squared radius) per point
    const rows = [
      [1, -1, -1], // Point 0, weight 4.0
      [-1, 1, -1], // Point 1, weight 4.0
      [-1, -1, 1], // Point 2, weight 4.0
      [1, 1, 1], //   Point 3, weight 4.0
      [2, 2, 2], //   Point 4, weight 1.0
    ];
    const weights = [4.0, 4.0, 4.0, 4.0, 1.0];

    console.log(`Computing alpha complex for ${rows.length} points...`);

    // pointCloud(rows) is { coords: Float64Array, d: 3 }.
    const complex = alphaComplex(pointCloud(rows), { weights });

    // The result is typed arrays: { vertices, offsets, filtrations, scale }.
    // Simplex i is vertices[offsets[i] .. offsets[i + 1]), so its dimension is the length minus one.
    const dimensionCounts = {};
    let top = -1;
    for (let i = 0; i < complex.filtrations.length; i++) {
      const dim = complex.offsets[i + 1] - complex.offsets[i] - 1;
      dimensionCounts[dim] = (dimensionCounts[dim] ?? 0) + 1;
      top = Math.max(top, dim);
    }
    console.log(`\n✓ Computed ${complex.filtrations.length} simplices`);
    console.log(`✓ Found ${dimensionCounts[0] ?? 0} vertices`);
    console.log(`✓ Maximum dimension: ${top}`);
    console.log(`✓ Values on the ${complex.scale} scale\n`);

    console.log('Simplex count by dimension:');
    for (const [dim, count] of Object.entries(dimensionCounts).sort(([a], [b]) => Number(a) - Number(b))) {
      console.log(`  ${dim}-simplices: ${count}`);
    }

    console.log('\nFirst 5 simplices:');
    console.log(JSON.stringify(materialize(complex).slice(0, 5), null, 2));
  } catch (err) {
    console.error('\n✗ Fatal error:', err.message);
    process.exit(1);
  }
}

main();
