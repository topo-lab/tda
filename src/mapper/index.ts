/**
 * `@topolab/tda-wasm/mapper`: the Mapper graph of a point cloud
 * (Singh–Mémoli–Carlsson 2007), as a `topolab.mapper.v1` record. The graph
 * is computed by the package's WebAssembly module (the Rust core), so
 * `await load()` first: `load` is exported here and from the package root,
 * and loads the same module. See src/mapper/README.md,
 * docs/MAPPER_INSTRUMENT.md and docs/MAPPER_RECORD.md.
 *
 * @packageDocumentation
 */

export { mapper } from './compute.js';
export { load } from '../load.js';
export { MAPPER_SCHEMA_ID } from './types.js';
export type {
  MapperSchemaId,
  MapperRecordV1,
  MapperLens,
  MapperCover,
  MapperCoverSet,
  MapperCluster,
  MapperNerveSummary,
  MapperNode,
  MapperEdge,
  MapperProvenance,
  MapperOptions,
  MapperFilterOptions,
  MapperCoordinateFilter,
  MapperUserFilter,
  MapperCoverOptions,
  MapperClusterOptions,
  MapperThresholdComponentsCluster,
  MapperProvenanceOptions
} from './types.js';
export type { PointCloud } from '../check.js';
