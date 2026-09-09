/**
 * `computeMapper`: points + lens + cover + clusterer -> `topolab.mapper.v1`.
 *
 * Pipeline (Singh–Mémoli–Carlsson 2007, specialised to a scalar lens and a
 * one-dimensional cubical cover; see docs/MAPPER_INSTRUMENT.md):
 *   1. evaluate the lens f on every point;
 *   2. cover [min f, max f] by N closed intervals with overlap fraction g;
 *   3. pull each interval back to the points whose lens value it contains;
 *   4. cluster each pull-back with the named clusterer;
 *   5. take the nerve: one node per cluster, an edge per shared point;
 *   6. write the record.
 *
 * Everything is deterministic in the input, so the record is byte-identical
 * run to run (pinned in test/mapper_record.test.mjs).
 */

import { buildIntervalCover, lensRange, pullBack, validateCoverOptions } from './cover.js';
import { makeClusterer, type ClusterContext } from './cluster.js';
import { evaluateLens } from './lens.js';
import { buildNerve } from './nerve.js';
import {
  MAPPER_SCHEMA_ID,
  type MapperOptions,
  type MapperProvenance,
  type MapperRecordV1,
} from './types.js';

/** `provenance.engine` written by this module. */
export const MAPPER_ENGINE = 'tda-wasm';
/** `provenance.milestone` written by this module. */
export const MAPPER_MILESTONE = 'M2';
/** `provenance.notes` written by this module: the honesty line every record carries. */
export const MAPPER_NOTES =
  'Nerve (1-skeleton) of the clustered pull-back of a 1D interval cover. ' +
  'Depends on the lens, the cover and the clusterer; another cover is another picture. ' +
  'Not persistent homology.';

/**
 * Compute the Mapper nerve of a point cloud and emit a `topolab.mapper.v1`
 * record.
 *
 * @param points Flat coordinates, `dimension` per point
 * @param dimension Ambient dimension, a positive integer
 * @param options Lens (`filter`), cover (`intervals`, `overlap`), clusterer
 *        (`cluster`, which must name its method) and optional provenance
 *        strings the engine cannot know by itself
 * @throws on malformed input; the message names the offending argument
 */
export function computeMapper(
  points: ArrayLike<number>,
  dimension: number,
  options: MapperOptions
): MapperRecordV1 {
  if (!Number.isInteger(dimension) || dimension < 1) {
    throw new Error(`Dimension must be a positive integer, got ${dimension}`);
  }
  if (points === null || typeof points !== 'object' || typeof points.length !== 'number') {
    throw new Error('Points must be an array-like of numbers');
  }
  if (points.length % dimension !== 0) {
    throw new Error(
      `Points array length (${points.length}) must be multiple of dimension (${dimension})`
    );
  }
  const numPoints = points.length / dimension;
  if (numPoints < 2) {
    throw new Error(`Need at least 2 points for Mapper, got ${numPoints}`);
  }
  for (let i = 0; i < points.length; i++) {
    const v = points[i];
    if (typeof v !== 'number' || !Number.isFinite(v)) {
      throw new Error('All point coordinates must be finite numbers');
    }
  }
  if (options === null || typeof options !== 'object') {
    throw new Error('options must be an object with filter, cover and cluster');
  }
  if (options.cover === null || typeof options.cover !== 'object') {
    throw new Error('cover must be an object with intervals and overlap');
  }
  validateCoverOptions(options.cover.intervals, options.cover.overlap);
  const provenance = resolveProvenance(options);

  // 1. Lens.
  const lens = evaluateLens(points, dimension, numPoints, options.filter);
  // Clusterer parameters are checked before any O(n) work is done.
  const resolved = makeClusterer(options.cluster);

  // 2. Cover of the lens range.
  const { min, max } = lensRange(lens.values);
  if (!(max > min)) {
    throw new Error(
      `Lens values are all equal (${min}); Mapper needs a lens with a range to cover`
    );
  }
  const cover = buildIntervalCover(min, max, options.cover.intervals, options.cover.overlap);

  // 3. Pull-back, 4. clustering, 5. nerve.
  const members = pullBack(lens.values, cover);
  const context: ClusterContext = { points, dimension };
  const clustersBySet = members.map((m) => resolved.clusterer(m, context));
  const { nodes, edges } = buildNerve(clustersBySet, numPoints);

  // 6. Record, in the field order docs/MAPPER_RECORD.md shows.
  return {
    schema: MAPPER_SCHEMA_ID,
    lens: {
      method: lens.method,
      dimension: 1,
      params: lens.params,
      values: lens.values,
    },
    cover: {
      kind: 'cubical',
      dimension: 1,
      intervals: cover.intervals,
      overlap: cover.overlap,
      range: { min: [cover.min], max: [cover.max] },
      sets: cover.sets,
    },
    cluster: {
      method: resolved.method,
      params: resolved.params,
    },
    nerve: {
      dimension: 1,
      nodeCount: nodes.length,
      edgeCount: edges.length,
    },
    nodes,
    edges,
    provenance,
  };
}

function resolveProvenance(options: MapperOptions): MapperProvenance {
  const given = options.provenance;
  if (given !== undefined && (given === null || typeof given !== 'object')) {
    throw new Error('provenance must be an object when given');
  }
  const version = given?.version ?? null;
  if (version !== null && typeof version !== 'string') {
    throw new Error(`provenance.version must be a string or null, got ${String(version)}`);
  }
  const gitDescribe = given?.gitDescribe ?? null;
  if (gitDescribe !== null && typeof gitDescribe !== 'string') {
    throw new Error(`provenance.gitDescribe must be a string or null, got ${String(gitDescribe)}`);
  }
  // The record travels; a local checkout path must never ride along in it.
  if (gitDescribe !== null && (gitDescribe.startsWith('/') || /^[A-Za-z]:[\\/]/.test(gitDescribe))) {
    throw new Error('provenance.gitDescribe must be a build id, not a local absolute path');
  }
  return {
    engine: MAPPER_ENGINE,
    instrument: 'mapper',
    milestone: MAPPER_MILESTONE,
    version,
    gitDescribe,
    notes: MAPPER_NOTES,
  };
}
