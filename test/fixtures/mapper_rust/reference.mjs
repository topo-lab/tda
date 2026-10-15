// The TypeScript Mapper pipeline as it stood before its Rust port (src/mapper
// at c1dc2de7: cover.ts, cluster.ts, distance.ts, nerve.ts and the record
// assembly of compute.ts), with the types stripped and nothing else changed.
// A TEST ORACLE, NOT PART OF THE PACKAGE: test/mapper_differential.test.mjs
// compares the shipped mapper() with it on random inputs. It takes options
// the shipped function has already accepted (no argument checks here).

/** Smallest and largest lens value. */
export function lensRange(values) {
  let min = Infinity;
  let max = -Infinity;
  for (let i = 0; i < values.length; i++) {
    const v = values[i];
    if (v < min) min = v;
    if (v > max) max = v;
  }
  return { min, max };
}

/** N closed intervals over [min, max] (cover.ts buildIntervalCover). */
export function buildIntervalCover(min, max, intervals, overlap) {
  const N = intervals;
  const g = overlap;
  const L = max - min;
  const length = L / (1 + (N - 1) * (1 - g));
  const step = length * (1 - g);
  const overlapLength = g * length;
  const lows = new Float64Array(N);
  for (let i = 0; i < N; i++) lows[i] = i === 0 ? min : min + i * step;
  const sets = new Array(N);
  for (let i = 0; i < N; i++) {
    const lo = lows[i];
    const hi = i === N - 1 ? max : lows[i + 1] + overlapLength;
    sets[i] = { id: i, bounds: [[lo, hi]] };
  }
  return { min, max, intervals: N, overlap: g, length, step, sets };
}

/** The points of each cover set, ascending (cover.ts pullBack). */
export function pullBack(values, cover) {
  const N = cover.sets.length;
  const lows = new Float64Array(N);
  const highs = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    const b = cover.sets[i].bounds[0];
    lows[i] = b[0];
    highs[i] = b[1];
  }
  const members = [];
  for (let i = 0; i < N; i++) members.push([]);
  for (let p = 0; p < values.length; p++) {
    const v = values[p];
    for (let i = 0; i < N; i++) {
      if (v >= lows[i] && v <= highs[i]) members[i].push(p);
    }
  }
  return members;
}

/** distance.ts squaredDistance. */
export function squaredDistance(points, dimension, i, j) {
  const a = i * dimension;
  const b = j * dimension;
  let acc = 0;
  for (let k = 0; k < dimension; k++) {
    const d = points[a + k] - points[b + k];
    acc += d * d;
  }
  return acc;
}

/** cluster.ts thresholdComponents. */
export function thresholdComponents(epsilon) {
  const eps2 = epsilon * epsilon;
  return (members, { points, dimension }) => {
    const m = members.length;
    if (m === 0) return [];
    const parent = new Int32Array(m);
    for (let i = 0; i < m; i++) parent[i] = i;
    const find = (x) => {
      while (parent[x] !== x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
      }
      return x;
    };
    for (let a = 0; a < m; a++) {
      const pa = members[a];
      for (let b = a + 1; b < m; b++) {
        if (squaredDistance(points, dimension, pa, members[b]) <= eps2) {
          const ra = find(a);
          const rb = find(b);
          if (ra < rb) parent[rb] = ra; else if (rb < ra) parent[ra] = rb;
        }
      }
    }
    const clusterOfRoot = new Int32Array(m).fill(-1);
    const clusters = [];
    for (let a = 0; a < m; a++) {
      const r = find(a);
      let c = clusterOfRoot[r];
      if (c < 0) {
        c = clusters.length;
        clusterOfRoot[r] = c;
        clusters.push([]);
      }
      clusters[c].push(members[a]);
    }
    return clusters;
  };
}

/** nerve.ts buildNerve. */
export function buildNerve(clustersBySet, numPoints) {
  const nodes = [];
  const nodesOfPoint = new Array(numPoints);
  for (let p = 0; p < numPoints; p++) nodesOfPoint[p] = [];
  for (let setId = 0; setId < clustersBySet.length; setId++) {
    for (const cluster of clustersBySet[setId]) {
      const id = nodes.length;
      const members = cluster.slice();
      nodes.push({ id, coverSet: setId, members, size: members.length });
      for (const p of members) nodesOfPoint[p].push(id);
    }
  }
  const M = nodes.length;
  const counts = new Map();
  for (let p = 0; p < numPoints; p++) {
    const list = nodesOfPoint[p];
    for (let x = 0; x < list.length; x++) {
      for (let y = x + 1; y < list.length; y++) {
        const key = list[x] * M + list[y];
        counts.set(key, (counts.get(key) ?? 0) + 1);
      }
    }
  }
  const keys = Array.from(counts.keys()).sort((a, b) => a - b);
  const edges = keys.map((key) => ({ source: Math.floor(key / M), target: key % M, weight: counts.get(key) }));
  return { nodes, edges };
}

/**
 * The record compute.ts built, for accepted arguments: `lens` is the
 * `{ method, params, values }` the lens step gave, `provenance` the resolved
 * block. Throws the constant-lens RangeError as compute.ts did.
 */
export function referenceRecord(points, options, lens, provenance) {
  const { coords, d: dimension } = points;
  const numPoints = coords.length / dimension;
  const { min, max } = lensRange(lens.values);
  if (!(max > min)) {
    throw new RangeError(`filter: the lens values are all equal (${min}); Mapper needs a lens with a range to cover`);
  }
  const cover = buildIntervalCover(min, max, options.cover.intervals, options.cover.overlap);
  const members = pullBack(lens.values, cover);
  const clusterer = thresholdComponents(options.cluster.epsilon);
  const clustersBySet = members.map((m) => clusterer(m, { points: coords, dimension }));
  const { nodes, edges } = buildNerve(clustersBySet, numPoints);
  return {
    schema: 'topolab.mapper.v1',
    lens: { method: lens.method, dimension: 1, params: lens.params, values: lens.values },
    cover: {
      kind: 'cubical',
      dimension: 1,
      intervals: cover.intervals,
      overlap: cover.overlap,
      range: { min: [cover.min], max: [cover.max] },
      sets: cover.sets,
    },
    cluster: { method: 'threshold_components', params: { epsilon: options.cluster.epsilon } },
    nerve: { dimension: 1, nodeCount: nodes.length, edgeCount: edges.length },
    nodes,
    edges,
    provenance,
  };
}
