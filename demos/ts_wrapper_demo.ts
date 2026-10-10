/**
 * TypeScript demo: @topolab/tda-wasm from TypeScript
 *
 * Loads the module, computes the weighted alpha complex of six points and
 * its persistence diagram, and shows the errors a bad argument throws. Types
 * come from dist/index.d.ts, so build the package first.
 *
 * Run with: npm run demo:ts
 */

import { load, alphaComplex, alphaPersistence, materialize, pointCloud } from '../dist/index.js';
import type { Complex, Diagram, PointCloud } from '../dist/index.js';

/** The number of simplices of each dimension, from the offsets of a complex. */
function dimensionCounts(complex: Complex): Map<number, number> {
  const counts = new Map<number, number>();
  for (let i = 0; i + 1 < complex.offsets.length; i++) {
    const dim = complex.offsets[i + 1]! - complex.offsets[i]! - 1;
    counts.set(dim, (counts.get(dim) ?? 0) + 1);
  }
  return counts;
}

/** The message of what `f` throws, with its class. */
function refusal(f: () => unknown): string {
  try {
    f();
  } catch (error) {
    return error instanceof Error ? `${error.name}: ${error.message}` : String(error);
  }
  throw new Error('expected the call to throw');
}

async function main() {
  console.log('=== @topolab/tda-wasm from TypeScript ===\n');

  // 1. Load the module once; without an argument, load() reads dist/tda.wasm.
  console.log('Loading the WebAssembly module...');
  await load();
  console.log('✓ WebAssembly module loaded');

  // 2. A point cloud { coords, d } and one weight per point (a squared radius)
  const points: PointCloud = pointCloud([
    [1, -1, -1],
    [-1, 1, -1],
    [-1, -1, 1],
    [1, 1, 1],
    [2, 2, 2],
    [0, 0, 0],
  ]);
  const weights = [4.0, 4.0, 4.0, 4.0, 1.0, 2.0];

  console.log(`\nComputing the alpha complex of ${points.coords.length / points.d} points...`);
  const startTime = performance.now();
  const complex = alphaComplex(points, { weights });
  const endTime = performance.now();

  const counts = dimensionCounts(complex);
  console.log(`✓ Computation completed in ${(endTime - startTime).toFixed(2)}ms`);
  console.log(`Found ${counts.get(0) ?? 0} vertices and ${complex.filtrations.length} simplices`);
  console.log(`Maximum dimension: ${Math.max(...counts.keys())}`);
  console.log(`Values on the ${complex.scale} scale`);

  console.log('\nDimension breakdown:');
  for (const [dim, count] of [...counts].sort(([a], [b]) => a - b)) {
    console.log(`  ${dim}-simplices: ${count}`);
  }

  console.log('\nFirst 5 simplices:');
  materialize(complex)
    .slice(0, 5)
    .forEach((simplex, i) => {
      console.log(`  ${i + 1}. Vertices: [${simplex.vertices.join(', ')}], filtration: ${simplex.filtration.toFixed(4)}`);
    });

  // 3. The persistence diagram of the same complex: pairs[k] = [birth, death, …] for H_k
  console.log('\n' + '='.repeat(50));
  console.log('Persistence diagram (alphaPersistence)');
  const diagram: Diagram = alphaPersistence(points, { weights });
  diagram.pairs.forEach((pairs, k) => {
    const intervals: string[] = [];
    for (let i = 0; i < pairs.length; i += 2) intervals.push(`[${pairs[i]!.toFixed(4)}, ${pairs[i + 1] === Infinity ? '∞' : pairs[i + 1]!.toFixed(4)})`);
    console.log(`  H${k}: ${intervals.length === 0 ? 'none' : intervals.join(' ')}`);
  });

  // 4. Input checks: a TypeError for a wrong type, a RangeError for a value out of range
  console.log('\n' + '='.repeat(50));
  console.log('Input checks');
  console.log(`✓ ${refusal(() => alphaComplex({ coords: Float64Array.of(1, 2, 3, 4), d: 3 }))}`);
  console.log(`✓ ${refusal(() => alphaComplex(points, { weights: [1, 2] }))}`);
  console.log(`✓ ${refusal(() => alphaComplex({ coords: [1, 2, 3] as unknown as Float64Array, d: 3 }))}`);

  console.log('\n=== Demo completed ===');
}

main().catch((error: unknown) => {
  console.error('✗ Demo failed:', error instanceof Error ? error.message : error);
  process.exit(1);
});
