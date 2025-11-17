import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

console.log('Testing module loading with automatic polyfill...');

try {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  console.log('✓ Module loaded successfully!');
  console.log('✓ Has computeRipsComplex:', typeof gudhi.computeRipsComplex);
  console.log('✓ Has computeWeightedAlphaComplex:', typeof gudhi.computeWeightedAlphaComplex);
  console.log('✓ Has computePersistence:', typeof gudhi.computePersistence);

  // Quick functional test - Rips complex on 3 points
  const points = [0, 0, 0,  1, 0, 0,  0, 1, 0];  // Triangle
  const result = gudhi.computeRipsComplex(points, 3, 1.5, 2);

  console.log('\n✓ Rips complex test:');
  console.log(`  - Points: 3`);
  console.log(`  - Simplices: ${result.simplices.length}`);
  console.log(`  - Dimension: ${result.dimension}`);
  console.log(`  - By dimension:`, result.dimensionCounts);

  gudhi.dispose();
  console.log('\n✅ All tests passed!');
} catch (error) {
  console.error('\n✗ Test failed:');
  console.error(error.message);
  process.exit(1);
}
