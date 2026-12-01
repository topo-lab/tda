/**
 * Integration test of the wing complex figure on normals (WingNormalsExample.tsx): its own computation
 * (computeWingNormals) through @topolab/tda, its edges checked against an independent intersection test of the two
 * wing polygons just below and above each edge's value, the flag property of the complex, and the numbers its caption
 * states.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as tda from "@topolab/tda";
import {
  DEFAULT_EPS,
  DEFAULT_NORMALS,
  NORMALS_CHOICES,
  SPINE_RATIO,
  THETA,
  WN_POINTS,
  computeWingNormals,
  normalsOption,
  wingPolygon,
  type NormalsChoice,
} from "../../src/tda-docs/examples/wing-normals-example.ts";
import { longest, diagramPairs } from "../../src/tda-docs/examples/live-figure.ts";

await tda.load();

type V = [number, number];
const cross = (o: V, a: V, b: V) => (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0]);
function segmentsCross(p: V, q: V, r: V, s: V): boolean {
  const d1 = cross(r, s, p);
  const d2 = cross(r, s, q);
  const d3 = cross(p, q, r);
  const d4 = cross(p, q, s);
  if (d1 === 0 && d2 === 0 && d3 === 0 && d4 === 0) {
    // Collinear: the segments meet when their projections on the line overlap.
    const ax = Math.abs(q[0] - p[0]) >= Math.abs(q[1] - p[1]) ? 0 : 1;
    const [a0, a1] = [Math.min(p[ax], q[ax]), Math.max(p[ax], q[ax])];
    const [b0, b1] = [Math.min(r[ax], s[ax]), Math.max(r[ax], s[ax])];
    return a0 <= b1 && b0 <= a1;
  }
  return d1 * d2 <= 0 && d3 * d4 <= 0;
}
function inside(pt: V, poly: V[]): boolean {
  let c = false;
  for (let i = 0, j = poly.length - 1; i < poly.length; j = i++) {
    const [a, b] = [poly[i]!, poly[j]!];
    if (a[1] > pt[1] !== b[1] > pt[1] && pt[0] < ((b[0] - a[0]) * (pt[1] - a[1])) / (b[1] - a[1]) + a[0])
      c = !c;
  }
  return c;
}
/** Whether two simple polygons (closed sets) meet. */
function meet(a: V[], b: V[]): boolean {
  for (let i = 0; i < a.length; i++)
    for (let j = 0; j < b.length; j++)
      if (segmentsCross(a[i]!, a[(i + 1) % a.length]!, b[j]!, b[(j + 1) % b.length]!)) return true;
  return inside(a[0]!, b) || inside(b[0]!, a);
}

const key = (vs: number[]) => vs.join("-");

test("an edge enters when the two wings first meet: apart just below its value, meeting just above", () => {
  for (const choice of NORMALS_CHOICES.map((c) => c.value)) {
    const res = computeWingNormals(tda, choice, 1.3);
    for (const e of res.cells[1] ?? []) {
      const [u, v] = e.vertices as [number, number];
      const at = (eps: number) =>
        meet(wingPolygon(u, res.wings[u]!.outline, eps), wingPolygon(v, res.wings[v]!.outline, eps));
      assert.ok(at(e.value * (1 + 1e-9)), `${String(choice)} ${u}-${v} apart above ${e.value}`);
      assert.ok(!at(e.value * (1 - 1e-6)), `${String(choice)} ${u}-${v} meeting below ${e.value}`);
    }
  }
});

test("the complex is the flag complex of its edges, each triangle at its longest edge's value", () => {
  for (const choice of NORMALS_CHOICES.map((c) => c.value)) {
    const res = computeWingNormals(tda, choice, 0.8);
    const edge = new Map((res.cells[1] ?? []).map((c) => [key(c.vertices), c.value]));
    const tris = new Map((res.cells[2] ?? []).map((c) => [key(c.vertices), c.value]));
    const n = WN_POINTS.length;
    for (let a = 0; a < n; a++)
      for (let b = a + 1; b < n; b++)
        for (let c = b + 1; c < n; c++) {
          const es = [key([a, b]), key([a, c]), key([b, c])];
          const has = es.every((k) => edge.has(k));
          assert.equal(tris.has(key([a, b, c])), has);
          if (has) assert.equal(tris.get(key([a, b, c])), Math.max(...es.map((k) => edge.get(k)!)));
        }
  }
});

test("caption: normals into the curve at 5, 6, 7 for k = 4 and 6, at 6 for k = 10, none supplied outward", () => {
  const inward = (c: NormalsChoice) => computeWingNormals(tda, c, DEFAULT_EPS).inward;
  assert.deepEqual(inward(4), [5, 6, 7]);
  assert.deepEqual(inward(6), [5, 6, 7]);
  assert.deepEqual(inward(10), [6]);
  assert.deepEqual(inward("outward"), []);
  assert.deepEqual(
    [...new Set(computeWingNormals(tda, "outward", DEFAULT_EPS).wings.map((w) => w.source))],
    ["supplied"],
  );
});

test("caption: the loop is filled at ε = 1.190 with k = 6 and at 0.953 with the outward normals", () => {
  const death = (c: NormalsChoice) => {
    const complex = tda.wingComplex(tda.pointCloud(WN_POINTS), {
      q: SPINE_RATIO,
      theta: THETA,
      normals: normalsOption(c),
      maxSimplexDim: 2,
    });
    const D = tda.wingPersistence(tda.pointCloud(WN_POINTS), {
      q: SPINE_RATIO,
      theta: THETA,
      normals: normalsOption(c),
      maxSimplexDim: 2,
    });
    assert.deepEqual(
      tda.persistence(complex).pairs.map((p) => Array.from(p)),
      D.pairs.map((p) => Array.from(p)),
    );
    return longest(diagramPairs(D.pairs, 1), 1)[0]!.death;
  };
  assert.equal(death(6).toFixed(3), "1.190");
  assert.equal(death("outward").toFixed(3), "0.953");
  // One loop is open at the default ε with the default normals.
  assert.equal(computeWingNormals(tda, DEFAULT_NORMALS, DEFAULT_EPS).loops, 1);
});

test("the estimated normals fed back as supplied normals reproduce the complex bit for bit", () => {
  const res = computeWingNormals(tda, 6, 1.3);
  const normals = res.wings.flatMap((w) => w.normal);
  const back = tda.wingComplex(tda.pointCloud(WN_POINTS), {
    q: SPINE_RATIO,
    theta: THETA,
    normals,
    maxEpsilon: 1.3,
    maxSimplexDim: 2,
  });
  const est = tda.wingComplex(tda.pointCloud(WN_POINTS), {
    q: SPINE_RATIO,
    theta: THETA,
    normals: 6,
    maxEpsilon: 1.3,
    maxSimplexDim: 2,
  });
  assert.deepEqual(Array.from(back.filtrations), Array.from(est.filtrations));
  assert.deepEqual(Array.from(back.vertices), Array.from(est.vertices));
});
