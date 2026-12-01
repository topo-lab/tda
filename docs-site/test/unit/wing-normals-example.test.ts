/**
 * Unit tests of the wing complex figure on normals (src/tda-docs/examples/wing-normals-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DEFAULT_EPS,
  DEFAULT_NORMALS,
  EPS_MAX,
  EPS_MIN,
  EPS_STEP,
  NORMALS_CHOICES,
  OUTWARD_NORMALS,
  THETA,
  WN_POINTS,
  normalsOption,
  wingPolygon,
} from "../../src/tda-docs/examples/wing-normals-example.ts";
import { sampleBean } from "../../src/tda-docs/examples/wing-example.ts";

test("the points are the guide figure's; θ is 60°", () => {
  assert.deepEqual(WN_POINTS, sampleBean());
  assert.equal(THETA, Math.PI / 3);
  assert.ok(EPS_MIN > 0 && EPS_MIN < DEFAULT_EPS && DEFAULT_EPS < EPS_MAX && EPS_STEP > 0);
  assert.ok(NORMALS_CHOICES.some((c) => c.value === DEFAULT_NORMALS));
});

test("OUTWARD_NORMALS are unit, orthogonal to the curve and point away from the centroid of the points", () => {
  assert.equal(OUTWARD_NORMALS.length, 2 * WN_POINTS.length);
  const cx = WN_POINTS.reduce((s, p) => s + p[0], 0) / WN_POINTS.length;
  const cy = WN_POINTS.reduce((s, p) => s + p[1], 0) / WN_POINTS.length;
  for (let i = 0; i < WN_POINTS.length; i++) {
    const [nx, ny] = [OUTWARD_NORMALS[2 * i]!, OUTWARD_NORMALS[2 * i + 1]!];
    assert.ok(Math.abs(Math.hypot(nx, ny) - 1) < 2e-6);
    const t = (2 * Math.PI * i) / WN_POINTS.length;
    const [dx, dy] = [-1.7 * Math.sin(t), 0.95 * Math.cos(t) - 0.9 * Math.sin(2 * t)];
    assert.ok(Math.abs(nx * dx + ny * dy) < 1e-5);
    // Away from the centroid wherever the curve is convex (all but the dimple at points 5 to 7).
    if (i < 5 || i > 7)
      assert.ok(nx * (WN_POINTS[i]![0] - cx) + ny * (WN_POINTS[i]![1] - cy) > 0, `point ${i}`);
  }
});

test("normalsOption passes a neighbour count through and supplies a copy of the outward normals", () => {
  assert.equal(normalsOption(6), 6);
  const n = normalsOption("outward") as number[];
  assert.deepEqual(n, [...OUTWARD_NORMALS]);
  assert.notEqual(n, OUTWARD_NORMALS);
});

test("wingPolygon places the outline at point + ε · offset", () => {
  const poly = wingPolygon(
    0,
    [
      [1, 0],
      [0, 2],
    ],
    0.5,
  );
  assert.deepEqual(poly, [
    [WN_POINTS[0]![0] + 0.5, WN_POINTS[0]![1]],
    [WN_POINTS[0]![0], WN_POINTS[0]![1] + 1],
  ]);
});
