/**
 * `@topolab/tda-wasm/experimental`: APIs that may change or go away in any
 * release, outside the plain-data contract of the root entry point.
 *
 * `prepareComplex` keeps a validated complex in the module's memory for
 * repeated persistence queries. Unlike every root function, it returns a
 * handle that owns native memory: dispose it (or `unload()`). It uses the
 * module the root's `load()` loaded. See docs/PREPARED-COMPLEX-INVESTIGATION.md.
 *
 * @packageDocumentation
 */
export { prepareComplex } from './prepared.js';
export type { PreparedComplex } from './prepared.js';
