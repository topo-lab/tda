import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';

// Polyfill for Emscripten
const __filename = fileURLToPath(import.meta.url);
const __dirname = dirname(__filename);
const require = createRequire(import.meta.url);

// Provide globals that Emscripten expects
globalThis.require = require;
globalThis.__filename = __filename;
globalThis.__dirname = __dirname;

// Now import the module
const createModuleFunc = await import('../dist/persistent_cohomology.mjs');
const createModule = createModuleFunc.default;

console.log('Attempting to load WASM module with polyfill...');

try {
  const module = await createModule({
    locateFile(path) {
      // Help Emscripten find the WASM file - return file:// URL for Node.js
      const filePath = join(__dirname, '../dist', path);
      return new URL(filePath, import.meta.url).href;
    }
  });
  console.log('✓ Module loaded successfully!');
  console.log('Module has computeRipsComplex:', typeof module.computeRipsComplex);
  console.log('Module has computeWeightedAlphaComplex3D:', typeof module.computeWeightedAlphaComplex3D);
  console.log('Module has computePersistence:', typeof module.computePersistence);
} catch (error) {
  console.error('✗ Module loading failed:');
  console.error(error.message);
}
