/**
 * TypeScript Demo: GUDHI WASM Alpha Complex Wrapper
 *
 * This script demonstrates how to use the TypeScript wrapper
 * for the GUDHI WebAssembly alpha complex module.
 *
 * Run with: npm run demo:ts
 */

import {
  GudhiAlphaComplex,
  computeAlphaComplex,
  computeAlphaComplexFromCoords,
  Point3D,
  validateCoordinates
} from '../src/index.js';

async function main() {
  console.log('=== TypeScript GUDHI WASM Alpha Complex Demo ===\n');

  try {
    // Method 1: Using the class directly
    console.log('Method 1: Using GudhiAlphaComplex class directly');
    const alphaComplex = new GudhiAlphaComplex();

    // Initialize the WASM module
    console.log('Initializing WebAssembly module...');
    await alphaComplex.initialize({
      onRuntimeInitialized: () => {
        console.log('✓ WebAssembly module initialized');
      }
    });

    // Define sample points
    const points: Point3D[] = [
      { x: 1, y: -1, z: -1, weight: 4.0 },
      { x: -1, y: 1, z: -1, weight: 4.0 },
      { x: -1, y: -1, z: 1, weight: 4.0 },
      { x: 1, y: 1, z: 1, weight: 4.0 },
      { x: 2, y: 2, z: 2, weight: 1.0 },
      { x: 0, y: 0, z: 0, weight: 2.0 },
    ];

    console.log(`Computing alpha complex for ${points.length} points...`);

    // Compute alpha complex
    const startTime = performance.now();
    const result = alphaComplex.computeWeightedAlphaComplex(points);
    const endTime = performance.now();

    console.log(`✓ Computation completed in ${(endTime - startTime).toFixed(2)}ms`);
    console.log(`Found ${result.vertices} unique vertices and ${result.simplices.length} simplices`);
    console.log(`Maximum dimension: ${result.dimension}`);

    // Show dimension breakdown
    console.log('\nDimension breakdown:');
    Object.entries(result.dimensionCounts)
      .sort(([a], [b]) => Number(a) - Number(b))
      .forEach(([dim, count]) => {
        console.log(`  ${dim}-simplices: ${count}`);
      });

    // Show first few simplices
    console.log('\nFirst 5 simplices:');
    result.simplices.slice(0, 5).forEach((simplex, i) => {
      console.log(`  ${i + 1}. Vertices: [${simplex.vertices.join(', ')}], filtration: ${simplex.filtration.toFixed(4)}`);
    });

    // Method 2: Using convenience functions
    console.log('\n' + '='.repeat(50));
    console.log('Method 2: Using convenience functions');

    // Test validation
    console.log('\nTesting input validation...');
    try {
      validateCoordinates([1, 2, 3]); // Should fail - not multiple of 4
    } catch (error) {
      console.log(`✓ Validation caught expected error: ${error.message}`);
    }

    // Test successful validation
    const validCoords = [1, -1, -1, 4.0, -1, 1, -1, 4.0];
    validateCoordinates(validCoords);
    console.log('✓ Valid coordinates passed validation');

    // Use convenience function
    console.log('\nUsing computeAlphaComplexFromCoords convenience function...');
    const coordsResult = await computeAlphaComplexFromCoords(validCoords);
    console.log(`✓ Computed ${coordsResult.simplices.length} simplices from coordinates`);

    // Method 3: Using async convenience function with Point3D objects
    console.log('\n' + '='.repeat(50));
    console.log('Method 3: Using async convenience function');

    const asyncResult = await computeAlphaComplex(points);
    console.log(`✓ Async computation found ${asyncResult.vertices} vertices and ${asyncResult.simplices.length} simplices`);

    // Cleanup
    alphaComplex.dispose();

    console.log('\n=== Demo completed successfully! ===');

  } catch (error) {
    console.error('✗ Demo failed:', error.message);
    if (error.code) {
      console.error(`Error code: ${error.code}`);
    }
    process.exit(1);
  }
}

// Handle unhandled promise rejections
process.on('unhandledRejection', (reason, promise) => {
  console.error('Unhandled Rejection at:', promise, 'reason:', reason);
  process.exit(1);
});

// Run the demo
main().catch(error => {
  console.error('Fatal error:', error);
  process.exit(1);
});

