/**
 * Unit tests of the degree-Rips figure's data and helpers (src/tda-docs/examples/degree-rips-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DEFAULT_DEGREE,
  DEFAULT_K,
  DEFAULT_R,
  DEGREES,
  DR_POINTS,
  K_MAX,
  K_MIN,
  PLANE,
  R_MAX,
  R_MIN,
  R_STEP,
  complexAt,
  components,
} from "../../src/tda-docs/examples/degree-rips-example.ts";

test("twenty distinct 3-decimal points: sixteen near the unit circle, then four outliers", () => {
  assert.equal(DR_POINTS.length, 20);
  const seen = new Set(DR_POINTS.map(([x, y]) => `${x},${y}`));
  assert.equal(seen.size, 20);
  DR_POINTS.forEach(([x, y], i) => {
    assert.equal(Math.round(x * 1000) / 1000, x);
    assert.equal(Math.round(y * 1000) / 1000, y);
    const r = Math.hypot(x, y);
    if (i < 16) assert.ok(r > 0.93 && r < 1.07, `point ${i} radius ${r}`);
    else assert.ok(r < 0.5 || r > 1.9, `outlier ${i} radius ${r}`);
  });
});

test("the controls hold their defaults and the plane holds the controls' range", () => {
  assert.ok(K_MIN <= DEFAULT_K && DEFAULT_K <= K_MAX);
  assert.ok(R_MIN <= DEFAULT_R && DEFAULT_R <= R_MAX && R_STEP > 0);
  assert.ok((DEGREES as readonly number[]).includes(DEFAULT_DEGREE));
  assert.ok(PLANE.x0 < -K_MAX && PLANE.x1 > 0 && PLANE.y1 === R_MAX);
});

test("complexAt: every point at k = 0, none at k = 1 below every distance, edges only among kept points", () => {
  const all = complexAt(DR_POINTS, 0, 0);
  assert.equal(all.active.filter(Boolean).length, 20);
  assert.equal(all.edges.length, 0);
  assert.equal(complexAt(DR_POINTS, 1, 0.01).active.filter(Boolean).length, 0);
  const at = complexAt(DR_POINTS, 2, 0.75);
  for (const [i, j] of at.edges) {
    assert.ok(at.active[i] && at.active[j] && i < j);
    assert.ok(Math.hypot(DR_POINTS[i]![0] - DR_POINTS[j]![0], DR_POINTS[i]![1] - DR_POINTS[j]![1]) <= 0.75);
  }
  const square: [number, number][] = [
    [0, 0],
    [1, 0],
    [0, 1],
    [5, 5],
  ];
  const s = complexAt(square, 1, 1);
  assert.deepEqual(s.active, [true, true, true, false]);
  assert.deepEqual(s.edges, [
    [0, 1],
    [0, 2],
  ]);
});

test("components counts the connected components of the kept points", () => {
  assert.equal(components([true, true, true], []), 3);
  assert.equal(components([true, true, true], [[0, 1]]), 2);
  assert.equal(
    components(
      [true, true, false, true],
      [
        [0, 1],
        [1, 3],
        [0, 3],
      ],
    ),
    1,
  );
  assert.equal(components([false, false], []), 0);
});
