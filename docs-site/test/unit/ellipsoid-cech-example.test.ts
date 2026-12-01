/**
 * Unit tests of the ellipsoidal Čech figure's data and helpers (src/tda-docs/examples/ellipsoid-cech-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  AXES_CHOICES,
  DEFAULT_AXES,
  DEFAULT_MIN_PERSISTENCE,
  DEFAULT_RADIUS,
  DIAGRAM_MAX,
  EC_POINTS,
  MIN_PERSISTENCE_CHOICES,
  NEIGHBORS,
  PERSISTENCE_MAX_RADIUS,
  RADIUS_MAX,
  RADIUS_MIN,
  RADIUS_STEP,
  edgeTriangleText,
} from "../../src/tda-docs/examples/ellipsoid-cech-example.ts";

test("the guide's twelve points: on the ellipse x²/4 + y² = 1, 5 decimals, the first at (2, 0)", () => {
  assert.equal(EC_POINTS.length, 12);
  assert.deepEqual(EC_POINTS[0], [2, 0]);
  for (const [x, y] of EC_POINTS) {
    assert.equal(Math.round(x * 1e5) / 1e5, x);
    assert.equal(Math.round(y * 1e5) / 1e5, y);
    assert.ok(Math.abs((x * x) / 4 + y * y - 1) < 1e-4);
  }
  assert.equal(new Set(EC_POINTS.map((p) => p.join(","))).size, 12);
});

test("the options are the guide's and the controls hold their defaults", () => {
  assert.equal(NEIGHBORS, 4);
  assert.equal(PERSISTENCE_MAX_RADIUS, 3);
  assert.ok(RADIUS_MIN > 0 && RADIUS_MIN < DEFAULT_RADIUS && DEFAULT_RADIUS < RADIUS_MAX && RADIUS_STEP > 0);
  assert.ok(PERSISTENCE_MAX_RADIUS <= DIAGRAM_MAX);
  assert.ok((AXES_CHOICES as readonly number[]).includes(DEFAULT_AXES));
  assert.ok((MIN_PERSISTENCE_CHOICES as readonly number[]).includes(DEFAULT_MIN_PERSISTENCE));
});

test("edgeTriangleText counts dimensions 1 and 2, singular and plural", () => {
  const cell = { vertices: [0], value: 0 };
  assert.equal(edgeTriangleText([[cell], [cell, cell], [cell]]), "2 edges, 1 triangle");
  assert.equal(edgeTriangleText([[cell], [cell], [cell, cell]]), "1 edge, 2 triangles");
  assert.equal(edgeTriangleText([[cell]]), "0 edges, 0 triangles");
});
