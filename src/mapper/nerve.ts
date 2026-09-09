/**
 * The nerve (1-skeleton) of the clustered pull-back cover.
 *
 * One node per cluster; an edge between two nodes when their clusters share a
 * point. Node ids and edge order are deterministic functions of the input so
 * two runs on the same input are byte-identical.
 */

import type { MapperEdge, MapperNode } from './types.js';

export interface Nerve {
  nodes: MapperNode[];
  edges: MapperEdge[];
}

/**
 * @param clustersBySet `clustersBySet[i]` is the list of clusters of cover
 *        set `i`, each an ascending array of point indices (the clusterer
 *        contract). Cover sets with no clusters contribute no node.
 * @param numPoints number of points, for the inverted index
 *
 * Node ids: cover sets in ascending id, clusters in the order the clusterer
 * returned them (ascending smallest member); ids are assigned 0, 1, 2, … in
 * that walk. Edges: `source < target`, sorted by (source, target); `weight`
 * is the number of shared points.
 *
 * Clusters of one cover set partition its pull-back, so an edge always joins
 * two different cover sets.
 */
export function buildNerve(clustersBySet: readonly (readonly (readonly number[])[])[], numPoints: number): Nerve {
  const nodes: MapperNode[] = [];
  // Inverted index: nodes containing each point, in ascending node id
  // (guaranteed because nodes are created in id order).
  const nodesOfPoint: number[][] = new Array(numPoints);
  for (let p = 0; p < numPoints; p++) nodesOfPoint[p] = [];

  for (let setId = 0; setId < clustersBySet.length; setId++) {
    for (const cluster of clustersBySet[setId]!) {
      const id = nodes.length;
      const members = cluster.slice();
      nodes.push({ id, coverSet: setId, members, size: members.length });
      for (const p of members) nodesOfPoint[p]!.push(id);
    }
  }

  // Count shared points per unordered node pair. Key a*M + b with a < b
  // sorts numerically in (source, target) order.
  const M = nodes.length;
  const counts = new Map<number, number>();
  for (let p = 0; p < numPoints; p++) {
    const list = nodesOfPoint[p]!;
    for (let x = 0; x < list.length; x++) {
      for (let y = x + 1; y < list.length; y++) {
        const key = list[x]! * M + list[y]!;
        counts.set(key, (counts.get(key) ?? 0) + 1);
      }
    }
  }
  const keys = Array.from(counts.keys()).sort((a, b) => a - b);
  const edges: MapperEdge[] = keys.map((key) => ({
    source: Math.floor(key / M),
    target: key % M,
    weight: counts.get(key)!,
  }));

  return { nodes, edges };
}
