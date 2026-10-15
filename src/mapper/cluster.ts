/**
 * Clustering step of the Mapper pipeline: the options.
 *
 * The clusterer is a named, replaceable step: the choice is a modelling
 * decision the instrument exposes, and the record's `cluster.method` must
 * name what ran (docs/MAPPER_INSTRUMENT.md, "No silent clusterer swap").
 * `threshold_components` (the connected components of the graph joining two
 * members of a pull-back at Euclidean distance <= epsilon, inclusive: single
 * linkage cut at epsilon) runs in the Rust core, rust/tda-core/src/mapper.
 * Adding a method means adding a case here, a member to
 * `MapperClusterOptions` and the method to the Rust core.
 */

import type { MapperClusterOptions } from './types.js';

/** A checked clusterer: the `cluster` block it is recorded as, and its threshold. */
export interface ResolvedClusterer {
  method: string;
  params: Record<string, unknown>;
  epsilon: number;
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
      return { method: 'threshold_components', params: { epsilon }, epsilon };
    }
    default: {
      const method = (options as { method?: unknown }).method;
      throw new RangeError(
        `cluster.method must be "threshold_components", got ${JSON.stringify(method)}`
      );
    }
  }
}
