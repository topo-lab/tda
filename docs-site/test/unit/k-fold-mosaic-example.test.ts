/**
 * Unit tests of the k-fold cover complex figure's helpers (src/tda-docs/examples/k-fold-mosaic-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DEFAULT_K,
  DEFAULT_T,
  KFOLD_POINTS,
  K_CHOICES,
  OUTLIER_INDEX,
  T_MAX,
  T_MIN,
  T_STEP,
  countsText,
  defaultVertex,
  meanXY,
  nearestVertex,
  type KFoldMosaicResult,
} from "../../src/tda-docs/examples/k-fold-mosaic-example.ts";

test("controls hold their defaults", () => {
  assert.ok((K_CHOICES as readonly number[]).includes(DEFAULT_K));
  assert.ok(T_MIN > 0 && T_MIN < DEFAULT_T && DEFAULT_T < T_MAX && T_STEP > 0);
});

test("meanXY is the mean of the chosen points in the plane", () => {
  assert.deepEqual(meanXY([0]), [KFOLD_POINTS[0]![0], KFOLD_POINTS[0]![1]]);
  const [x, y] = meanXY([0, 9]);
  assert.ok(Math.abs(x - (KFOLD_POINTS[0]![0] + KFOLD_POINTS[9]![0]) / 2) < 1e-15);
  assert.ok(Math.abs(y - (KFOLD_POINTS[0]![1] + KFOLD_POINTS[9]![1]) / 2) < 1e-15);
});

const fake = (mosaicVertices: number[][], present: number[]): KFoldMosaicResult => ({
  cells: [present.map((v) => ({ vertices: [v], value: 0 }))],
  counts: [present.length, 0, 0, 0],
  mosaicVertices,
  positions: mosaicVertices.map((s) => meanXY(s)),
  octahedra: 0,
});

test("defaultVertex prefers a present vertex holding the interior point, then the first present one", () => {
  const m = [
    [0, 1],
    [1, 2],
    [2, OUTLIER_INDEX],
    [3, OUTLIER_INDEX],
  ];
  assert.equal(defaultVertex(fake(m, [0, 1, 3])), 3);
  assert.equal(defaultVertex(fake(m, [1, 0])), 1);
  assert.equal(defaultVertex(fake(m, [])), null);
});

test("nearestVertex picks the closest present vertex", () => {
  const m = [[0], [9], [OUTLIER_INDEX]];
  const r = fake(m, [0, 1]);
  assert.equal(nearestVertex(r, 0.9, 0), 0);
  assert.equal(nearestVertex(r, -0.9, 0), 1);
  assert.equal(nearestVertex(r, 0, 0) !== 2, true);
  assert.equal(nearestVertex(fake(m, []), 0, 0), null);
});

test("countsText uses singular and plural", () => {
  assert.equal(countsText([38, 88, 58, 8]), "38 vertices, 88 edges, 58 triangles, 8 tetrahedra");
  assert.equal(countsText([1, 1, 1, 1]), "1 vertex, 1 edge, 1 triangle, 1 tetrahedron");
});
