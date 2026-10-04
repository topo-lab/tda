/**
 * tda-wasm: WebAssembly Topological Data Analysis Toolkit
 *
 * Main entry point - re-exports from persistent_cohomology module
 * for backwards compatibility and convenience.
 */

// Re-export the main class and utilities
export {
  GudhiPersistentCohomology,
  getDefaultInstance
} from './persistent_cohomology.js';

// Re-export types
export * from './persistent_cohomology_types.js';
export * from './types.js';

// Mapper instrument (pure TypeScript, no WASM; also importable as 'tda-wasm/mapper')
export * from './mapper/index.js';

// Rust persistence core (separate wasm-bindgen module; also importable as
// 'tda-wasm/rust_core'): Rips and cubical persistence on typed arrays.
export {
  initRustCore,
  isRustCoreReady,
  rustCoreVersion,
  rustRipsPersistence,
  rustRipsPersistenceFromDistanceMatrix,
  rustCubicalPersistence2D,
  rustCubicalPersistence3D,
  flatPairsToPersistenceResult
} from './rust_core.js';
export type {
  RustCoreInput,
  RustRipsOptions,
  RustCubical2DOptions,
  RustCubical3DOptions,
  NumericArray
} from './rust_core.js';

// Legacy alias for backwards compatibility
export { GudhiPersistentCohomology as GudhiAlphaComplex } from './persistent_cohomology.js';
