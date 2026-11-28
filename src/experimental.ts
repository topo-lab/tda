/**
 * `@topolab/tda/experimental`: APIs that may change or go away in any
 * release, outside the plain-data contract of the root entry point.
 *
 * `prepareComplex` keeps a validated complex in the module's memory for
 * repeated persistence queries, and `augmentedArrangement` the augmented
 * arrangement of a two-parameter module for repeated barcodes along lines.
 * Unlike every root function, they return handles that own native memory:
 * dispose them (or `unload()`). They use the module the root's `load()`
 * loaded.
 *
 * @packageDocumentation
 */
export { prepareComplex } from './prepared.js';
export type { PreparedComplex } from './prepared.js';
export { augmentedArrangement } from './arrangement.js';
export type { AugmentedArrangement } from './arrangement.js';
