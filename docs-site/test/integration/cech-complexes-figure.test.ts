/**
 * Integration test of the Čech and Delaunay–Čech figure (CechComplexesExample.tsx): its own computation
 * (computeCechComplexes) through @topolab/tda, checked against an independent full Čech complex (every vertex set
 * of up to four points whose smallest enclosing circle has radius <= maxRadius) and against the Delaunay–Čech
 * property that its H1 pairs equal the Čech ones.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as tda from "@topolab/tda";
import {
  CC_POINTS,
  DEFAULT_RADIUS,
  DEFAULT_SIMPLEX_DIM,
  computeCechComplexes,
} from "../../src/tda-docs/examples/cech-complexes-example.ts";

await tda.load();

type P = readonly [number, number];
const d2 = (a: P, b: P) => (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2;

/** Radius of the smallest circle enclosing `pts` (2 to 4 planar points), by trying every pair and triple. */
function mebRadius(pts: P[]): number {
  let best = Infinity;
  const inside = (c: P, r2: number) => pts.every((p) => d2(p, c) <= r2 * (1 + 1e-12) + 1e-15);
  for (let i = 0; i < pts.length; i++)
    for (let j = i + 1; j < pts.length; j++) {
      const c: P = [(pts[i]![0] + pts[j]![0]) / 2, (pts[i]![1] + pts[j]![1]) / 2];
      const r2 = d2(c, pts[i]!);
      if (inside(c, r2)) best = Math.min(best, Math.sqrt(r2));
      for (let k = j + 1; k < pts.length; k++) {
        const [a, b, e] = [pts[i]!, pts[j]!, pts[k]!];
        const det = 2 * ((b[0] - a[0]) * (e[1] - a[1]) - (e[0] - a[0]) * (b[1] - a[1]));
        if (Math.abs(det) < 1e-14) continue;
        const bb = d2(b, [0, 0]) - d2(a, [0, 0]);
        const ee = d2(e, [0, 0]) - d2(a, [0, 0]);
        const cc: P = [
          (bb * (e[1] - a[1]) - ee * (b[1] - a[1])) / det,
          ((b[0] - a[0]) * ee - (e[0] - a[0]) * bb) / det,
        ];
        const rr = d2(cc, a);
        if (inside(cc, rr)) best = Math.min(best, Math.sqrt(rr));
      }
    }
  return best;
}

function bruteCounts(maxRadius: number, maxSimplexDim: number): number[] {
  const n = CC_POINTS.length;
  const counts = [n];
  let level: number[][] = CC_POINTS.map((_, i) => [i]);
  for (let k = 1; k <= maxSimplexDim; k++) {
    const next: number[][] = [];
    for (const s of level)
      for (let v = s[s.length - 1]! + 1; v < n; v++) {
        const t = [...s, v];
        if (mebRadius(t.map((i) => CC_POINTS[i]!)) <= maxRadius) next.push(t);
      }
    if (next.length === 0) break;
    counts.push(next.length);
    level = next;
  }
  return counts;
}

const h1 = (pairs: { dim: number; birth: number; death: number }[]) =>
  pairs
    .filter((p) => p.dim === 1)
    .map((p) => [p.birth, p.death])
    .sort((a, b) => a[0]! - b[0]!);

test("cechComplex counts equal the independent full Čech complex at every radius on the slider's grid", () => {
  for (const r of [0.3, 0.45, 0.55, 0.6, 0.75, 0.9, 1.2])
    for (const dim of [1, 2, 3]) {
      const got = computeCechComplexes(tda, "cech", r, dim).counts.cech;
      assert.deepEqual(got, bruteCounts(r, dim), `r=${r} maxSimplexDim=${dim}`);
    }
});

test("the default view: 12 vertices, 35 edges, 34 triangles against 19 edges and 7 triangles", () => {
  const res = computeCechComplexes(tda, "cech", DEFAULT_RADIUS, DEFAULT_SIMPLEX_DIM);
  assert.deepEqual(res.counts.cech, [12, 35, 34]);
  assert.deepEqual(res.counts.delaunayCech, [12, 19, 7]);
  assert.equal(res.cells[2]!.length, 34);
  const dc = computeCechComplexes(tda, "delaunayCech", DEFAULT_RADIUS, DEFAULT_SIMPLEX_DIM);
  assert.equal(dc.cells[2]!.length, 7);
  assert.equal(dc.cells[1]!.length, 19);
});

test("at maxRadius 1.2 the full complex has every edge and triangle, the Delaunay–Čech complex one triangulation", () => {
  const res = computeCechComplexes(tda, "cech", 1.2, 3);
  assert.deepEqual(res.counts.cech, [12, 66, 220, 495]);
  assert.deepEqual(res.counts.delaunayCech, [12, 21, 10]);
  // Euler's formula of a triangulated disc: V − E + F = 1.
  assert.equal(12 - 21 + 10, 1);
});

test("with maxSimplexDim at least 2 the H1 pairs of both complexes are equal at every radius", () => {
  for (let i = 5; i <= 120; i += 5)
    for (const dim of [2, 3]) {
      const r = i / 100;
      assert.deepEqual(
        h1(computeCechComplexes(tda, "cech", r, dim).pairs),
        h1(computeCechComplexes(tda, "delaunayCech", r, dim).pairs),
        `r=${r} dim=${dim}`,
      );
    }
});

test("the loop: created at 0.301, destroyed at 0.990 once no cutoff truncates it; with maxSimplexDim 1 nothing is destroyed", () => {
  const full = h1(computeCechComplexes(tda, "delaunayCech", 1.2, 2).pairs);
  assert.equal(full.length, 1);
  assert.equal(full[0]![0]!.toFixed(3), "0.301");
  assert.equal(full[0]![1]!.toFixed(3), "0.990");
  const cut = h1(computeCechComplexes(tda, "delaunayCech", DEFAULT_RADIUS, 2).pairs);
  assert.deepEqual(
    cut.map((p) => p[1]),
    [Infinity],
  );
  const flat = h1(computeCechComplexes(tda, "cech", 1.2, 1).pairs);
  assert.equal(flat.length, 66 - 12 + 1);
  assert.ok(flat.every((p) => p[1] === Infinity));
});
