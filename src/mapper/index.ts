/**
 * Mapper instrument (MIT clean-room; Singh–Mémoli–Carlsson 2007).
 *
 * Pure TypeScript, no WASM, no link into src/geom: this directory can stand
 * alone. See src/mapper/README.md and docs/MAPPER_INSTRUMENT.md.
 */

export * from './types.js';
export { buildIntervalCover, lensRange, pullBack } from './cover.js';
export type { IntervalCover } from './cover.js';
export { evaluateLens } from './lens.js';
export type { EvaluatedLens } from './lens.js';
export { squaredDistance } from './distance.js';
export { thresholdComponents, makeClusterer } from './cluster.js';
export type { Clusterer, ClusterContext, ResolvedClusterer } from './cluster.js';
export { buildNerve } from './nerve.js';
export type { Nerve } from './nerve.js';
