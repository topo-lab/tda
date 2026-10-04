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
// Flat typed-array ABI: lazy object layer, flat persistence
// results, ComplexHandle, and the fused-call result/option types.
export * from './flat_abi.js';
export type {
  PipelineOptions,
  PipelineFlatResult,
  KFoldExtras,
  BoxExtras,
  VolumeOptimalCycleInput
} from './persistent_cohomology.js';

// Mapper instrument (pure TypeScript, no WASM; also importable as 'tda-wasm/mapper')
export * from './mapper/index.js';

// Legacy alias for backwards compatibility
export { GudhiPersistentCohomology as GudhiAlphaComplex } from './persistent_cohomology.js';
