/**
 * Unit tests of the Čech and Delaunay–Čech figure's data and helpers (src/tda-docs/examples/cech-complexes-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  BUILDERS,
  CC_POINTS,
  DEFAULT_RADIUS,
  DEFAULT_SIMPLEX_DIM,
  DIAGRAM_MAX,
  RADIUS_MAX,
  RADIUS_MIN,
  RADIUS_STEP,
  SIMPLEX_DIMS,
  countsText,
  total,
} from "../../src/tda-docs/examples/cech-complexes-example.ts";

test("twelve distinct 3-decimal points near the unit circle, in angular order", () => {
  assert.equal(CC_POINTS.length, 12);
  const seen = new Set<string>();
  let last = -Infinity;
  for (const [x, y] of CC_POINTS) {
    assert.equal(Math.round(x * 1000) / 1000, x);
    assert.equal(Math.round(y * 1000) / 1000, y);
    const r = Math.hypot(x, y);
    assert.ok(r > 0.93 && r < 1.07, `radius ${r}`);
    const a = Math.atan2(y, x) < -1e-9 ? Math.atan2(y, x) + 2 * Math.PI : Math.atan2(y, x);
    assert.ok(a > last);
    last = a;
    seen.add(`${x},${y}`);
  }
  assert.equal(seen.size, 12);
});

test("the controls' ranges hold their defaults; both builders are offered", () => {
  assert.ok(RADIUS_MIN > 0 && RADIUS_MIN < DEFAULT_RADIUS && DEFAULT_RADIUS < RADIUS_MAX);
  assert.ok(RADIUS_STEP > 0 && RADIUS_MAX <= DIAGRAM_MAX);
  assert.ok((SIMPLEX_DIMS as readonly number[]).includes(DEFAULT_SIMPLEX_DIM));
  assert.deepEqual(
    BUILDERS.map((b) => b.label),
    ["cechComplex", "delaunayCechComplex"],
  );
});

test("countsText names each dimension and total sums the counts", () => {
  assert.equal(countsText([12, 21, 10]), "12 vertices, 21 edges, 10 triangles");
  assert.equal(countsText([1, 0, 0, 2]), "1 vertices, 0 edges, 0 triangles, 2 tetrahedra");
  assert.equal(countsText([1, 1, 1, 1, 1]), "1 vertices, 1 edges, 1 triangles, 1 tetrahedra, 1 4-simplices");
  assert.equal(total([12, 21, 10]), 43);
  assert.equal(total([]), 0);
});
