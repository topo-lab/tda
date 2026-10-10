/**
 * Clustering step of the Mapper pipeline.
 *
 * The clusterer is a named, replaceable step: the choice is a modelling
 * decision the instrument exposes, and the record's `cluster.method` must
 * name what ran (docs/MAPPER_INSTRUMENT.md, "No silent clusterer swap").
 * Adding a method means adding a case to `makeClusterer` and a member to
 * `MapperClusterOptions`; nothing else in the pipeline changes.
 */

import { squaredDistance } from './distance.js';
import type { MapperClusterOptions } from './types.js';

export interface ClusterContext {
  points: ArrayLike<number>;
  dimension: number;
}

/**
 * Partition one pull-back into clusters.
 *
 * Contract: `members` is ascending; the result lists clusters ordered by
 * their smallest member, each cluster ascending; every member appears in
 * exactly one cluster. An empty pull-back yields no clusters.
 */
export type Clusterer = (members: readonly number[], context: ClusterContext) => number[][];

/** A resolved clusterer plus the `cluster` block it will be recorded as. */
export interface ResolvedClusterer {
  method: string;
  params: Record<string, unknown>;
  clusterer: Clusterer;
}

/**
 * Connected components of the epsilon-neighbourhood graph on the pull-back:
 * vertices are the members, an edge joins two members at Euclidean distance
 * <= epsilon (inclusive), clusters are the components. This is single linkage
 * cut at epsilon. O(m²) distances per pull-back of m points, union-find.
 */
export function thresholdComponents(epsilon: number): Clusterer {
  const eps2 = epsilon * epsilon;
  return (members, { points, dimension }) => {
    const m = members.length;
    if (m === 0) return [];

    // Union-find over positions 0..m-1 (not point indices), path halving.
    const parent = new Int32Array(m);
    for (let i = 0; i < m; i++) parent[i] = i;
    const find = (x: number): number => {
      while (parent[x] !== x) {
        parent[x] = parent[parent[x]!]!;
        x = parent[x]!;
      }
      return x;
    };

    for (let a = 0; a < m; a++) {
      const pa = members[a]!;
      for (let b = a + 1; b < m; b++) {
        if (squaredDistance(points, dimension, pa, members[b]!) <= eps2) {
          const ra = find(a);
          const rb = find(b);
          // Attach the larger root under the smaller so roots stay minimal;
          // not required for correctness, only for the ordering below to be
          // obvious.
          if (ra < rb) parent[rb] = ra; else if (rb < ra) parent[ra] = rb;
        }
      }
    }

    // Group by root. Iterating positions ascending means each cluster is
    // created on its smallest member and receives members in ascending order.
    const clusterOfRoot = new Int32Array(m).fill(-1);
    const clusters: number[][] = [];
    for (let a = 0; a < m; a++) {
      const r = find(a);
      let c = clusterOfRoot[r]!;
      if (c < 0) {
        c = clusters.length;
        clusterOfRoot[r] = c;
        clusters.push([]);
      }
      clusters[c]!.push(members[a]!);
    }
    return clusters;
  };
}

/**
 * Resolve the clusterer named in the options and validate its parameters.
 * The returned `method` and `params` are copied verbatim into the record.
 */
export function makeClusterer(options: MapperClusterOptions): ResolvedClusterer {
  if (options === null || typeof options !== 'object') {
    throw new TypeError('cluster must be an object with a method field');
  }
  switch (options.method) {
    case 'threshold_components': {
      const epsilon = options.epsilon;
      if (typeof epsilon !== 'number') throw new TypeError(`cluster.epsilon must be a number, got ${typeof epsilon}`);
      if (!Number.isFinite(epsilon) || epsilon <= 0) {
        throw new RangeError(`cluster.epsilon must be a positive finite number, got ${epsilon}`);
      }
      return {
        method: 'threshold_components',
        params: { epsilon },
        clusterer: thresholdComponents(epsilon),
      };
    }
    default: {
      const method = (options as { method?: unknown }).method;
      throw new RangeError(
        `cluster.method must be "threshold_components", got ${JSON.stringify(method)}`
      );
    }
  }
}
