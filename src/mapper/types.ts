/**
 * Structural sketch for topolab.mapper.v1 (M0 — no compute, no validators).
 * Source of truth for field meanings: docs/MAPPER_RECORD.md
 * Product SPEC: docs/MAPPER_INSTRUMENT.md
 */

export const MAPPER_SCHEMA_ID = 'topolab.mapper.v1' as const;

export type MapperSchemaId = typeof MAPPER_SCHEMA_ID;

export interface MapperLens {
  method: string;
  dimension: number;
  params: Record<string, unknown>;
  /** Optional materialized lens values; length n when present (scalar MVP). */
  values?: number[] | null;
}

export interface MapperCoverSet {
  id: number;
  /** Per-axis [lo, hi]. */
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
  /** Optional |members(source) ∩ members(target)|. */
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
