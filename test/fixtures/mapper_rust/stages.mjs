// The stages of the Mapper pipeline, observed through the public `mapper`
// (since 2026-10-15 the stages run inside one Rust call and are not exported
// one by one). Used by test/mapper_cover.test.mjs and
// test/mapper_nerve.test.mjs, whose expected values are stated by hand.
import { mapper } from '@topolab/tda-wasm/mapper';

const options = (values, intervals, overlap, epsilon) => ({
  filter: { method: 'user', values: Array.from(values) },
  cover: { intervals, overlap },
  cluster: { method: 'threshold_components', epsilon },
});

/** The cover of [min, max]: the record of two points with lens values min and max. */
export function buildIntervalCover(min, max, intervals, overlap) {
  const r = mapper({ coords: new Float64Array(2), d: 1 }, options([min, max], intervals, overlap, 1));
  return { min: r.cover.range.min[0], max: r.cover.range.max[0], sets: r.cover.sets };
}

/**
 * The pull-back of `values` (inside [min, max]) along the cover of [min,
 * max]: the lens is [min, max, ...values] and every point sits at the origin,
 * so each non-empty cover set is one cluster, whose members are its pull-back.
 */
export function pullBack(values, min, max, intervals, overlap) {
  const r = mapper({ coords: new Float64Array(values.length + 2), d: 1 }, options([min, max, ...values], intervals, overlap, 1));
  const members = Array.from({ length: intervals }, () => []);
  for (const node of r.nodes) members[node.coverSet] = node.members.filter((p) => p >= 2).map((p) => p - 2);
  return members;
}

/** The lens range: the record's cover range for the lens `values`. */
export function lensRange(values) {
  const r = mapper({ coords: new Float64Array(values.length), d: 1 }, options(values, 1, 0, 1));
  return { min: r.cover.range.min[0], max: r.cover.range.max[0] };
}

/**
 * threshold_components on the listed members (ascending) of `points`: the
 * members as a cloud of their own under one interval, so the nodes are the
 * clusters. Fewer than two members are answered here (mapper needs two).
 */
export function thresholdComponents(epsilon) {
  return (members, { points, dimension }) => {
    if (members.length < 2) return members.length === 0 ? [] : [members.slice()];
    const coords = new Float64Array(members.length * dimension);
    members.forEach((p, i) => {
      for (let k = 0; k < dimension; k++) coords[i * dimension + k] = points[p * dimension + k];
    });
    const r = mapper({ coords, d: dimension }, options(members.map((_, i) => i), 1, 0, epsilon));
    return r.nodes.map((node) => node.members.map((i) => members[i]));
  };
}

/** The whole pipeline on a user lens: the cover, the clusters of each set, the nodes and edges. */
export function nerveOf(points, dimension, values, intervals, overlap, epsilon) {
  const r = mapper({ coords: Float64Array.from(points), d: dimension }, options(values, intervals, overlap, epsilon));
  const clustersBySet = Array.from({ length: intervals }, () => []);
  for (const node of r.nodes) clustersBySet[node.coverSet].push(node.members);
  return { cover: { sets: r.cover.sets }, clustersBySet, nodes: r.nodes, edges: r.edges };
}
