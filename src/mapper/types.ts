/**
 * Types for the Mapper instrument: the `topolab.mapper.v1` record (output)
 * and the options `computeMapper` accepts (input).
 *
 * Source of truth for record field meanings: docs/MAPPER_RECORD.md
 * Algorithm and scope: docs/MAPPER_INSTRUMENT.md
 */

export const MAPPER_SCHEMA_ID = 'topolab.mapper.v1' as const;

export type MapperSchemaId = typeof MAPPER_SCHEMA_ID;

// ---------------------------------------------------------------------------
// Record (output)
// ---------------------------------------------------------------------------

export interface MapperLens {
  method: string;
  dimension: number;
  params: Record<string, unknown>;
  /** Materialized lens values, length n (always emitted by computeMapper). */
  values?: number[] | null;
}

export interface MapperCoverSet {
  id: number;
  /** Per-axis [lo, hi]; closed intervals. */
  bounds: number[][];
}

export interface MapperCover {
  kind: 'cubical' | string;
  dimension: number;
  intervals: number | number[];
  overlap: number | number[];
  range: { min: number[]; max: number[] };
  sets?: MapperCoverSet[];
}

export interface MapperCluster {
  method: string;
  params: Record<string, unknown>;
}

export interface MapperNerveSummary {
  /** Largest simplex dimension emitted; MVP is 1 (graph). */
  dimension: number;
  nodeCount: number;
  edgeCount: number;
}

export interface MapperNode {
  id: number;
  coverSet: number;
  /** Sorted unique indices into the caller's point array. */
  members: number[];
  size: number;
}

export interface MapperEdge {
  source: number;
  target: number;
  /** |members(source) ∩ members(target)|; always emitted by computeMapper. */
  weight?: number;
}

export interface MapperProvenance {
  engine: string;
  instrument: 'mapper' | string;
  milestone: string;
  version?: string | null;
  gitDescribe?: string | null;
  notes?: string;
}

/** Canonical Mapper instrument record. */
export interface MapperRecordV1 {
  schema: MapperSchemaId;
  lens: MapperLens;
  cover: MapperCover;
  cluster: MapperCluster;
  nerve: MapperNerveSummary;
  nodes: MapperNode[];
  edges: MapperEdge[];
  provenance: MapperProvenance;
}

// ---------------------------------------------------------------------------
// Options (input to computeMapper)
// ---------------------------------------------------------------------------

/** Lens: one ambient coordinate, `f(x) = x[axis]`. */
export interface MapperCoordinateFilter {
  method: 'coordinate';
  /** Zero-based coordinate axis in [0, dimension). */
  axis: number;
}

/** Lens: caller-supplied per-point values (any scalar channel). */
export interface MapperUserFilter {
  method: 'user';
  /** One finite value per point, in point order; length n. */
  values: ArrayLike<number>;
  /**
   * Optional label copied into `lens.params.name` so the record says which
   * channel this was. Never used by the computation.
   */
  name?: string;
}

export type MapperFilterOptions = MapperCoordinateFilter | MapperUserFilter;

/** One-dimensional cubical cover of the lens range. */
export interface MapperCoverOptions {
  /** Number of closed intervals, a positive integer. */
  intervals: number;
  /**
   * Overlap fraction g in [0, 1): consecutive intervals overlap on a segment
   * of length g times the common interval length.
   */
  overlap: number;
}

/**
 * Connected components of the epsilon-neighbourhood graph on each pull-back
 * (equivalently single linkage cut at epsilon). Two points of one pull-back
 * are joined when their Euclidean distance is <= epsilon.
 */
export interface MapperThresholdComponentsCluster {
  method: 'threshold_components';
  /** Positive finite distance threshold, in the units of the point coordinates. */
  epsilon: number;
}

export type MapperClusterOptions = MapperThresholdComponentsCluster;

/** Provenance fields the engine cannot know by itself. */
export interface MapperProvenanceOptions {
  /** Package or application version to record; default null. */
  version?: string | null;
  /** Build id to record; never a local absolute path. Default null. */
  gitDescribe?: string | null;
}

export interface MapperOptions {
  filter: MapperFilterOptions;
  cover: MapperCoverOptions;
  cluster: MapperClusterOptions;
  provenance?: MapperProvenanceOptions;
}
