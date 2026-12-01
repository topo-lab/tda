/**
 * Integration test of the interval approximation figure (LadderApproximationExample.tsx): its own computation
 * (computeLadderApproximation) through @topolab/tda/ladder, checked against independent computations: each row
 * of the connected persistence diagram against the Rips diagram of that row's cloud read in columns, the
 * dimension at each vertex against the Betti numbers of that Rips complex, and the rank of an H0 map against
 * the components of the upper complex that meet the kept points (union–find on the edges).
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as tda from "@topolab/tda";
import * as ladder from "@topolab/tda/ladder";
import {
  KEEP_STEPS,
  LA_POINTS,
  N_MAX,
  N_MIN,
  computeLadderApproximation,
  edgeLengths,
  intervalCount,
  keepEvery,
  type Vertex,
} from "../../src/tda-docs/examples/ladder-approximation-example.ts";

await Promise.all([tda.load(), ladder.load()]);

/** The cloud of row 1 (kept points) or row 2 (all points). */
const cloudOf = (row: number, step: number) => LA_POINTS.filter((_, i) => row === 2 || keepEvery(step)[i]);

/** Column of a value: the first i (1-based) with ℓ_i >= v, or n + 1 past the last. */
const columnOf = (ls: number[], v: number) => {
  const i = ls.findIndex((l) => l >= v);
  return i === -1 ? ls.length + 1 : i + 1;
};

/** A row's persistence diagram in columns, with exclusive deaths, as sorted "birth,death×multiplicity" strings. */
function rowDiagram(row: number, step: number, n: number, dim: number): string[] {
  const ls = edgeLengths(n);
  const d = tda.ripsPersistence(tda.pointCloud(cloudOf(row, step)), { maxDim: 1 });
  const count = new Map<string, number>();
  const flat = d.pairs[dim] ?? new Float64Array();
  for (let i = 0; i < flat.length; i += 2) {
    const b = columnOf(ls, flat[i]!);
    const e = flat[i + 1] === Infinity ? n + 1 : columnOf(ls, flat[i + 1]!);
    if (b >= e) continue;
    count.set(`${b},${e}`, (count.get(`${b},${e}`) ?? 0) + 1);
  }
  return [...count].map(([k, m]) => `${k}×${m}`).sort();
}

const points = (ps: { birth: number; death: number; multiplicity: number }[]) =>
  ps.map((p) => `${p.birth},${p.death}×${p.multiplicity}`).sort();

/** Components of the Rips graph of all points at length ℓ that contain a kept point (rank of H0 of row 1 → row 2). */
function keptComponents(step: number, len: number, kept: boolean): number {
  const pts = kept ? cloudOf(1, step) : LA_POINTS;
  const parent = pts.map((_, i) => i);
  const find = (i: number): number => (parent[i] === i ? i : (parent[i] = find(parent[i]!)));
  for (let i = 0; i < LA_POINTS.length; i++)
    for (let j = i + 1; j < LA_POINTS.length; j++) {
      const [a, b] = [LA_POINTS[i]!, LA_POINTS[j]!];
      if (Math.hypot(a[0] - b[0], a[1] - b[1]) <= len && !kept) parent[find(i)] = find(j);
    }
  if (kept) {
    // Row 1 → row 1 is the kept points' own graph.
    for (let i = 0; i < pts.length; i++)
      for (let j = i + 1; j < pts.length; j++) {
        const [a, b] = [pts[i]!, pts[j]!];
        if (Math.hypot(a[0] - b[0], a[1] - b[1]) <= len) parent[find(i)] = find(j);
      }
    return new Set(pts.map((_, i) => find(i))).size;
  }
  return new Set(
    LA_POINTS.map((_, i) => i)
      .filter((i) => keepEvery(step)[i])
      .map(find),
  ).size;
}

test("every row of the connected persistence diagram is that row's Rips diagram in columns", () => {
  for (let n = N_MIN; n <= N_MAX; n++)
    for (const step of KEEP_STEPS)
      for (const dim of [0, 1]) {
        const r = computeLadderApproximation(tda, ladder, n, step, dim, [[1, 1]]);
        assert.equal(r.intervals, intervalCount(n));
        assert.deepEqual(points(r.upper), rowDiagram(2, step, n, dim), `upper n=${n} step=${step} H${dim}`);
        assert.deepEqual(points(r.lower), rowDiagram(1, step, n, dim), `lower n=${n} step=${step} H${dim}`);
        assert.equal(r.hasNegative, false);
      }
});

test("the dimension at each vertex is the Betti number of that row's Rips complex at the column's length", () => {
  for (const n of [2, 5, 8])
    for (const step of KEEP_STEPS)
      for (const dim of [0, 1]) {
        const r = computeLadderApproximation(tda, ladder, n, step, dim, [[1, 1]]);
        for (const row of [1, 2]) {
          const d = tda.ripsPersistence(tda.pointCloud(cloudOf(row, step)), { maxDim: 1 });
          edgeLengths(n).forEach((l, c) => {
            assert.equal(
              r.dims[row - 1]![c],
              tda.bettiNumbers(d, l)[dim],
              `n=${n} step=${step} H${dim} [${c + 1}, ${row}]`,
            );
          });
        }
      }
});

test("courseRank of an H0 map counts the components of the target that meet the image", () => {
  for (const step of KEEP_STEPS) {
    const ls = edgeLengths(5);
    for (let c1 = 1; c1 <= 5; c1++)
      for (let c2 = c1; c2 <= 5; c2++) {
        const up: Vertex[] = [
          [c1, 1],
          [c2, 2],
        ];
        const r = computeLadderApproximation(tda, ladder, 5, step, 0, up);
        assert.equal(r.rank, keptComponents(step, ls[c2 - 1]!, false), `step=${step} [${c1},1] → [${c2},2]`);
        if (c1 === c2) continue; // a course repeats no vertex
        const low = computeLadderApproximation(tda, ladder, 5, step, 0, [
          [c1, 1],
          [c2, 1],
        ]);
        assert.equal(low.rank, keptComponents(step, ls[c2 - 1]!, true), `step=${step} [${c1},1] → [${c2},1]`);
      }
  }
});

test("the default view: the kept loop at column 3 maps onto the loop of all points at column 4", () => {
  const r = computeLadderApproximation(tda, ladder, 5, 2, 1, [
    [3, 1],
    [4, 2],
  ]);
  assert.equal(r.rank, 1);
  assert.deepEqual(r.dims, [
    [0, 0, 1, 1, 0],
    [0, 1, 1, 1, 0],
  ]);
  assert.deepEqual(r.upper, [{ birth: 2, death: 5, multiplicity: 1 }]);
  assert.deepEqual(r.lower, [{ birth: 3, death: 5, multiplicity: 1 }]);
  assert.deepEqual(r.couplings, [
    { upper: { birth: 2, death: 5 }, lower: { birth: 3, death: 5 }, multiplicity: 1 },
  ]);
  assert.equal(r.intervals, 100);
  assert.equal(r.nonZero, 1);
  // Every fourth point kept: the kept loop is created at column 5, after the loop of all points is filled.
  const late = computeLadderApproximation(tda, ladder, 5, 4, 1, [[5, 1]]);
  assert.deepEqual(late.lower, [{ birth: 5, death: 6, multiplicity: 1 }]);
  assert.deepEqual(late.couplings, []);
  assert.equal(late.rank, 1);
});
