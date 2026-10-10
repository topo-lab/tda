/**
 * Mapper M1: clustering inside a pull-back and the nerve, on hand-built toys
 * whose answer is known by inspection and stated in each test.
 *
 * The pipeline steps are internal to @topolab/tda-wasm/mapper (its public
 * entry is `mapper`); these unit tests import them from the built internal
 * modules.
 *
 * The toys are the oracle. No other Mapper implementation is consulted.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { buildIntervalCover, pullBack, lensRange } from '../dist/mapper/cover.js';
import { thresholdComponents, makeClusterer } from '../dist/mapper/cluster.js';
import { buildNerve } from '../dist/mapper/nerve.js';

/** Run the M1 pipeline by hand: lens values in, nerve out. */
function nerveOf(points, dimension, values, intervals, overlap, epsilon) {
  const { min, max } = lensRange(values);
  const cover = buildIntervalCover(min, max, intervals, overlap);
  const members = pullBack(values, cover);
  const cluster = thresholdComponents(epsilon);
  const clustersBySet = members.map((m) => cluster(m, { points, dimension }));
  const n = points.length / dimension;
  return { cover, clustersBySet, ...buildNerve(clustersBySet, n) };
}

/** Connected components of the nerve, as arrays of node ids. */
function components(nodes, edges) {
  const parent = nodes.map((_, i) => i);
  const find = (x) => { while (parent[x] !== x) { parent[x] = parent[parent[x]]; x = parent[x]; } return x; };
  for (const e of edges) { const a = find(e.source), b = find(e.target); if (a !== b) parent[Math.max(a, b)] = Math.min(a, b); }
  const groups = new Map();
  nodes.forEach((_, i) => { const r = find(i); if (!groups.has(r)) groups.set(r, []); groups.get(r).push(i); });
  return Array.from(groups.values());
}

function degrees(nodes, edges) {
  const deg = new Array(nodes.length).fill(0);
  for (const e of edges) { deg[e.source]++; deg[e.target]++; }
  return deg;
}

function assertNerveInvariants(nodes, edges, n) {
  nodes.forEach((node, i) => {
    assert.strictEqual(node.id, i, 'node ids are 0..k-1 in order');
    assert.strictEqual(node.size, node.members.length);
    for (let j = 1; j < node.members.length; j++) {
      assert.ok(node.members[j - 1] < node.members[j], 'members sorted and unique');
    }
    for (const p of node.members) assert.ok(p >= 0 && p < n);
  });
  for (let i = 0; i < edges.length; i++) {
    const e = edges[i];
    assert.ok(e.source < e.target, 'source < target');
    assert.ok(e.weight >= 1, 'an edge records at least one shared point');
    if (i > 0) {
      const prev = edges[i - 1];
      assert.ok(prev.source < e.source || (prev.source === e.source && prev.target < e.target), 'edges sorted');
    }
    const shared = nodes[e.source].members.filter((p) => nodes[e.target].members.includes(p));
    assert.strictEqual(e.weight, shared.length, 'weight is the intersection size');
    assert.notStrictEqual(nodes[e.source].coverSet, nodes[e.target].coverSet, 'edges join different cover sets');
  }
}

test('threshold clusterer - components of the epsilon graph, ordered by smallest member, threshold inclusive', () => {
  // 1D points at 0, 1, 2 | 5, 6 | 9 (gaps of 3 and 3), epsilon 1: three clusters.
  const points = [0, 1, 2, 5, 6, 9];
  const cluster = thresholdComponents(1);
  const ctx = { points, dimension: 1 };
  assert.deepStrictEqual(cluster([0, 1, 2, 3, 4, 5], ctx), [[0, 1, 2], [3, 4], [5]]);
  // Threshold is inclusive: distance exactly 1 joins.
  assert.deepStrictEqual(thresholdComponents(0.999)([0, 1, 2, 3, 4, 5], ctx), [[0], [1], [2], [3], [4], [5]]);
  // Only the listed members are clustered, and the cluster order follows the smallest member.
  assert.deepStrictEqual(cluster([1, 3, 5], ctx), [[1], [3], [5]]);
  assert.deepStrictEqual(cluster([4, 3], ctx).length, 1, 'contract takes ascending members; still one component');
  assert.deepStrictEqual(cluster([], ctx), []);
  // 2D: (0,0),(0,0.5),(3,0) with epsilon 0.6 -> {0,1},{2}.
  assert.deepStrictEqual(thresholdComponents(0.6)([0, 1, 2], { points: [0, 0, 0, 0.5, 3, 0], dimension: 2 }), [[0, 1], [2]]);
});

test('makeClusterer - names what ran and validates epsilon', () => {
  const r = makeClusterer({ method: 'threshold_components', epsilon: 0.25 });
  assert.strictEqual(r.method, 'threshold_components');
  assert.deepStrictEqual(r.params, { epsilon: 0.25 });
  assert.strictEqual(typeof r.clusterer, 'function');
  const range = (message) => ({ name: 'RangeError', message });
  const type = (message) => ({ name: 'TypeError', message });
  assert.throws(() => makeClusterer({ method: 'threshold_components', epsilon: 0 }), range(/^cluster\.epsilon must be a positive finite number, got 0$/));
  assert.throws(() => makeClusterer({ method: 'threshold_components', epsilon: Infinity }), range(/^cluster\.epsilon must be a positive finite number, got Infinity$/));
  assert.throws(() => makeClusterer({ method: 'threshold_components', epsilon: NaN }), range(/^cluster\.epsilon must be a positive finite number, got NaN$/));
  assert.throws(() => makeClusterer({ method: 'threshold_components' }), type(/^cluster\.epsilon must be a number, got undefined$/));
  assert.throws(() => makeClusterer({ method: 'kmeans', k: 3 }), range(/^cluster\.method must be "threshold_components", got "kmeans"$/));
  assert.throws(() => makeClusterer(null), type(/^cluster must be an object with a method field$/));
});

test('nerve - points on a line with the coordinate lens give a path', () => {
  // 101 points at x = 0, 0.1, …, 10; lens x; N = 5, g = 0.3; epsilon 0.15.
  // Every pull-back is a run of consecutive points (spacing 0.1 < epsilon),
  // so each interval is one cluster; consecutive intervals overlap on a
  // segment of length 0.3·ℓ = 0.3·10/3.8 ≈ 0.79 > 0.1, so they share points.
  // Expected: 5 nodes in interval order, 4 edges 0-1, 1-2, 2-3, 3-4.
  const points = [];
  for (let i = 0; i <= 100; i++) points.push(i / 10);
  const values = points.slice();
  const { nodes, edges } = nerveOf(points, 1, values, 5, 0.3, 0.15);
  assertNerveInvariants(nodes, edges, 101);
  assert.strictEqual(nodes.length, 5);
  assert.deepStrictEqual(nodes.map((n) => n.coverSet), [0, 1, 2, 3, 4]);
  assert.deepStrictEqual(edges.map((e) => [e.source, e.target]), [[0, 1], [1, 2], [2, 3], [3, 4]]);
  // The union of node members is every point, and each overlap holds several.
  const covered = new Set(nodes.flatMap((n) => n.members));
  assert.strictEqual(covered.size, 101);
  for (const e of edges) assert.ok(e.weight >= 7, `overlap of length 0.79 holds at least 7 points, got ${e.weight}`);
});

test('nerve - points on a circle with the height lens give a cycle (the canonical Mapper picture)', () => {
  // 64 points evenly spaced on the unit circle; lens y; N = 6, g = 0.3;
  // epsilon 0.2 (chord between neighbours 2 sin(π/64) ≈ 0.098).
  // ℓ = 2 / (1 + 5·0.7) = 0.444, s = 0.311. The bottom interval [-1, -0.556]
  // holds one arc through (0,-1): one cluster (the bottom cap). Each of the 4
  // middle intervals cuts the circle in two arcs, left and right, separated
  // in x by at least 2·sqrt(1 - 0.689²) ≈ 1.45 > epsilon: two clusters. The
  // top interval is one cap. Nodes: 1 + 4·2 + 1 = 10. Consecutive intervals
  // share points on each side, so the graph is bottom cap – left arcs – top
  // cap – right arcs – back: one cycle with 10 nodes and 10 edges.
  const n = 64;
  const points = [];
  for (let i = 0; i < n; i++) {
    const a = (2 * Math.PI * i) / n;
    points.push(Math.cos(a), Math.sin(a));
  }
  const values = [];
  for (let i = 0; i < n; i++) values.push(points[2 * i + 1]);
  const { nodes, edges } = nerveOf(points, 2, values, 6, 0.3, 0.2);
  assertNerveInvariants(nodes, edges, n);

  assert.strictEqual(nodes.length, 10, 'bottom cap + 4 pairs of arcs + top cap');
  assert.strictEqual(edges.length, 10, 'a cycle has as many edges as nodes');
  assert.deepStrictEqual(nodes.map((v) => v.coverSet), [0, 1, 1, 2, 2, 3, 3, 4, 4, 5]);
  assert.deepStrictEqual(degrees(nodes, edges), new Array(10).fill(2), 'every node has degree 2');
  assert.strictEqual(components(nodes, edges).length, 1, 'connected');
  // Connected, |E| = |V|, all degrees 2: a single simple cycle.

  // The two clusters of a middle interval are the left and right arcs.
  for (const setId of [1, 2, 3, 4]) {
    const [a, b] = nodes.filter((v) => v.coverSet === setId);
    const meanX = (v) => v.members.reduce((s, p) => s + points[2 * p], 0) / v.size;
    assert.ok(meanX(a) * meanX(b) < 0, `interval ${setId}: one arc on each side of x = 0`);
  }
});

test('nerve - two well-separated clusters give two components', () => {
  // 3x3 grids of spacing 0.1 around (0,0) and (10,0); lens x; N = 4, g = 0.2;
  // epsilon 0.15. The left grid has x in [-0.1, 0.1], the right in
  // [9.9, 10.1]; ℓ = 10.2 / (1 + 3·0.8) = 3, so interval 0 = [-0.1, 2.9] holds
  // the whole left grid, interval 3 = [7.1, 10.1] the whole right grid, and
  // intervals 1, 2 are empty. Expected: exactly 2 nodes, no edges, and the
  // empty cover sets are still listed in the cover.
  const points = [];
  for (const cx of [0, 10]) {
    for (let i = -1; i <= 1; i++) for (let j = -1; j <= 1; j++) points.push(cx + 0.1 * i, 0.1 * j);
  }
  const values = [];
  for (let p = 0; p < 18; p++) values.push(points[2 * p]);
  const { cover, clustersBySet, nodes, edges } = nerveOf(points, 2, values, 4, 0.2, 0.15);
  assertNerveInvariants(nodes, edges, 18);
  assert.strictEqual(cover.sets.length, 4);
  assert.deepStrictEqual(clustersBySet.map((c) => c.length), [1, 0, 0, 1]);
  assert.strictEqual(nodes.length, 2);
  assert.deepStrictEqual(nodes.map((v) => v.coverSet), [0, 3]);
  assert.deepStrictEqual(nodes[0].members, [0, 1, 2, 3, 4, 5, 6, 7, 8]);
  assert.deepStrictEqual(nodes[1].members, [9, 10, 11, 12, 13, 14, 15, 16, 17]);
  assert.deepStrictEqual(edges, []);
  assert.strictEqual(components(nodes, edges).length, 2);

  // Same two grids seen through the y lens with N = 2, g = 0.5: the grid rows
  // are y = -0.1, 0, 0.1, the intervals are [-0.1, 0.033] and [-0.033, 0.1],
  // so both grids fall in both intervals (two clusters per interval, one per
  // grid) and the middle row y = 0 lies in the overlap, joining the two
  // clusters of each grid. Expected: 4 nodes, 2 edges, 2 components, each
  // component one grid.
  const yValues = [];
  for (let p = 0; p < 18; p++) yValues.push(points[2 * p + 1]);
  const viaY = nerveOf(points, 2, yValues, 2, 0.5, 0.15);
  assertNerveInvariants(viaY.nodes, viaY.edges, 18);
  assert.strictEqual(viaY.nodes.length, 4, 'two clusters in each of two intervals');
  assert.deepStrictEqual(viaY.edges.map((e) => [e.source, e.target, e.weight]), [[0, 2, 3], [1, 3, 3]]);
  const comps = components(viaY.nodes, viaY.edges);
  assert.strictEqual(comps.length, 2);
  for (const comp of comps) {
    const pts = new Set(comp.flatMap((id) => viaY.nodes[id].members));
    const xs = Array.from(pts).map((p) => points[2 * p]);
    assert.ok(xs.every((x) => x < 5) || xs.every((x) => x > 5), 'a component never mixes the two grids');
  }
});

test('nerve - a point in the overlap joins its two clusters; without it they stay apart', () => {
  // Points at x = 0, 1, 2; N = 2, g = 0.5 on [0, 2]: intervals [0, 4/3] and
  // [2/3, 2]. Point 1 is in both. epsilon 1.5 joins 0-1 and 1-2 within each
  // pull-back. Expected: nodes {0,1} and {1,2}, one edge of weight 1.
  const shared = nerveOf([0, 1, 2], 1, [0, 1, 2], 2, 0.5, 1.5);
  assertNerveInvariants(shared.nodes, shared.edges, 3);
  assert.deepStrictEqual(shared.nodes.map((v) => v.members), [[0, 1], [1, 2]]);
  assert.deepStrictEqual(shared.edges, [{ source: 0, target: 1, weight: 1 }]);

  // Same cover with points at x = 0, 0.4, 1.6, 2: nothing lands in the
  // overlap [2/3, 4/3], so the two clusters share no point and there is no
  // edge, even though the intervals themselves overlap.
  const apart = nerveOf([0, 0.4, 1.6, 2], 1, [0, 0.4, 1.6, 2], 2, 0.5, 1.5);
  assertNerveInvariants(apart.nodes, apart.edges, 4);
  assert.deepStrictEqual(apart.nodes.map((v) => v.members), [[0, 1], [2, 3]]);
  assert.deepStrictEqual(apart.edges, []);

  // g = 0 with a point exactly on the shared endpoint: closed intervals, so
  // the point is in both and the clusters are joined.
  const boundary = nerveOf([0, 1, 2], 1, [0, 1, 2], 2, 0, 1.5);
  assert.deepStrictEqual(boundary.cover.sets.map((s) => s.bounds[0]), [[0, 1], [1, 2]]);
  assert.deepStrictEqual(boundary.nodes.map((v) => v.members), [[0, 1], [1, 2]]);
  assert.deepStrictEqual(boundary.edges, [{ source: 0, target: 1, weight: 1 }]);
});

test('nerve - edge weight counts every shared point, and higher overlap reaches non-adjacent intervals', () => {
  // 21 points at x = 0, 0.5, …, 10; N = 3, g = 0.6: ℓ = 10 / 1.8 = 5.56,
  // s = 2.22, so interval 0 = [0, 5.56] and interval 2 = [4.44, 10] overlap
  // too (g > 0.5). epsilon 0.6 joins neighbours. Expected: a triangle 0-1,
  // 0-2, 1-2, with weights equal to the point counts of the pairwise
  // overlaps (0/1: [2.22, 5.56] holds 2.5..5.5 = 7 points; 0/2: [4.44, 5.56]
  // holds 4.5, 5.0, 5.5 = 3; 1/2: [4.44, 7.78] holds 4.5..7.5 = 7).
  const points = [];
  for (let i = 0; i <= 20; i++) points.push(i / 2);
  const { nodes, edges } = nerveOf(points, 1, points.slice(), 3, 0.6, 0.6);
  assertNerveInvariants(nodes, edges, 21);
  assert.strictEqual(nodes.length, 3);
  assert.deepStrictEqual(edges, [
    { source: 0, target: 1, weight: 7 },
    { source: 0, target: 2, weight: 3 },
    { source: 1, target: 2, weight: 7 },
  ]);
});

test('nerve - byte-identical on repeated runs', () => {
  const rnd = (() => { let s = 7; return () => { s = (s * 1103515245 + 12345) & 0x7fffffff; return s / 0x7fffffff; }; })();
  const points = [];
  for (let i = 0; i < 300; i++) points.push(rnd(), rnd(), rnd());
  const values = [];
  for (let p = 0; p < 300; p++) values.push(points[3 * p + 2]);
  const a = nerveOf(points, 3, values, 7, 0.35, 0.2);
  const b = nerveOf(points, 3, values, 7, 0.35, 0.2);
  assert.strictEqual(JSON.stringify({ nodes: a.nodes, edges: a.edges }), JSON.stringify({ nodes: b.nodes, edges: b.edges }));
  assertNerveInvariants(a.nodes, a.edges, 300);
});

test('nerve - empty cover sets produce no node and ids stay contiguous', () => {
  const { nodes, edges } = buildNerve([[[0, 1]], [], [[2]], [[1, 3], [4]]], 5);
  assert.deepStrictEqual(nodes.map((v) => [v.id, v.coverSet, v.members]), [
    [0, 0, [0, 1]],
    [1, 2, [2]],
    [2, 3, [1, 3]],
    [3, 3, [4]],
  ]);
  assert.deepStrictEqual(edges, [{ source: 0, target: 2, weight: 1 }]);
});
