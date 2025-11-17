import createModule from '../dist/persistent_cohomology.mjs';

console.log('Attempting to load WASM module...');
console.log('createModule type:', typeof createModule);
console.log('createModule:', createModule);

try {
  const module = await createModule();
  console.log('✓ Module loaded successfully!');
  console.log('Module type:', typeof module);
  console.log('Module keys:', Object.keys(module).slice(0, 20));
} catch (error) {
  console.error('✗ Module loading failed:');
  console.error(error);
  console.error('\nStack:');
  console.error(error.stack);
}
