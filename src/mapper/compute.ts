/**
 * `mapper`: a point cloud + lens + cover + clusterer -> `topolab.mapper.v1`.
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
 * Steps 2 to 5 run in the Rust core (rust/tda-core/src/mapper), one call;
 * this file checks the arguments, copies the lens values and assembles the
 * record from the arrays the call returns. Everything is deterministic in
 * the input, so the record is byte-identical run to run (pinned in
 * test/mapper_record.test.mjs).
 */

import { cloud } from '../check.js';
import type { PointCloud } from '../check.js';
import { call, module } from '../load.js';
import { validateCoverOptions } from './cover.js';
import { makeClusterer } from './cluster.js';
import { evaluateLens } from './lens.js';
import {
  MAPPER_SCHEMA_ID,
  type MapperCoverSet,
  type MapperEdge,
  type MapperNode,
  type MapperOptions,
  type MapperProvenance,
  type MapperRecordV1,
} from './types.js';

/** `provenance.engine` written by this module. */
export const MAPPER_ENGINE = '@topolab/tda-wasm';
/** `provenance.milestone` written by this module. */
export const MAPPER_MILESTONE = 'M2';
/** `provenance.notes` written by this module: the honesty line every record carries. */
export const MAPPER_NOTES =
  'Nerve (1-skeleton) of the clustered pull-back of a 1D interval cover. ' +
  'Depends on the lens, the cover and the clusterer; another cover is another picture. ' +
  'Not persistent homology.';

/**
 * The Mapper graph of a point cloud as a `topolab.mapper.v1` record
 * (docs/MAPPER_RECORD.md): the nerve (1-skeleton) of the clustered pull-back
 * of a one-dimensional interval cover of a scalar lens. Computed by the Rust
 * core, so the module must be loaded first (`await load()`, exported from
 * this entry point and from the package root).
 *
 * @param points The point cloud, at least 2 points, finite coordinates.
 * @param options The lens (`filter`), the cover (`intervals`, `overlap`),
 *        the clusterer (`cluster`, which must name its method) and optional
 *        provenance strings the engine cannot know by itself.
 * @throws TypeError or RangeError naming the offending argument; Error when
 *         the module is not loaded.
 */
export function mapper(points: PointCloud, options: MapperOptions): MapperRecordV1 {
  module();
  const numPoints = cloud(points, 'points');
  const { coords, d: dimension } = points;
  if (numPoints < 2) {
    throw new RangeError(`points must hold at least 2 points, got ${numPoints}`);
  }
  for (let i = 0; i < coords.length; i++) {
    if (!Number.isFinite(coords[i])) throw new RangeError(`points.coords[${i}] must be finite, got ${coords[i]}`);
  }
  if (options === null || typeof options !== 'object') {
    throw new TypeError('options must be an object with filter, cover and cluster');
  }
  if (options.cover === null || typeof options.cover !== 'object') {
    throw new TypeError('cover must be an object with intervals and overlap');
  }
  const { intervals, overlap } = options.cover;
  validateCoverOptions(intervals, overlap);
  const provenance = resolveProvenance(options);

  // 1. Lens.
  const lens = evaluateLens(coords, dimension, numPoints, options.filter);
  // Clusterer parameters are checked before any O(n) work is done.
  const resolved = makeClusterer(options.cluster);

  // 2.-5. Cover, pull-back, clustering, nerve: one call, one array back
  // (layout: the mapperFlat binding, rust/tda-wasm/src/api.rs).
  const out: Float64Array = call((m) =>
    m.mapperFlat(coords, dimension, Float64Array.from(lens.values), intervals, overlap, resolved.epsilon)
  );
  const min = out[0]!;
  const max = out[1]!;
  if (!(max > min)) {
    throw new RangeError(
      `filter: the lens values are all equal (${min}); Mapper needs a lens with a range to cover`
    );
  }
  let at = 2;
  const next = (): number => out[at++]!;
  const N = next();
  const sets: MapperCoverSet[] = [];
  for (let i = 0; i < N; i++) sets.push({ id: i, bounds: [[out[at + i]!, out[at + N + i]!]] });
  at += 2 * N;
  const M = next();
  const coverSet = out.subarray(at, (at += M));
  const offsets = out.subarray(at, (at += M + 1));
  const members = out.subarray(at, (at += offsets[M]!));
  const nodes: MapperNode[] = [];
  for (let id = 0; id < M; id++) {
    const list = Array.from(members.subarray(offsets[id]!, offsets[id + 1]!));
    nodes.push({ id, coverSet: coverSet[id]!, members: list, size: list.length });
  }
  const E = next();
  const edges: MapperEdge[] = [];
  for (let e = 0; e < E; e++) edges.push({ source: out[at + e]!, target: out[at + E + e]!, weight: out[at + 2 * E + e]! });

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
      intervals,
      overlap,
      range: { min: [min], max: [max] },
      sets,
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
    throw new TypeError('provenance must be an object when given');
  }
  const version = given?.version ?? null;
  if (version !== null && typeof version !== 'string') {
    throw new TypeError(`provenance.version must be a string or null, got ${String(version)}`);
  }
  const gitDescribe = given?.gitDescribe ?? null;
  if (gitDescribe !== null && typeof gitDescribe !== 'string') {
    throw new TypeError(`provenance.gitDescribe must be a string or null, got ${String(gitDescribe)}`);
  }
  // The record travels; a local checkout path must never ride along in it.
  if (gitDescribe !== null && (gitDescribe.startsWith('/') || /^[A-Za-z]:[\\/]/.test(gitDescribe))) {
    throw new RangeError('provenance.gitDescribe must be a build id, not a local absolute path');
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
