/**
 * Unit tests of the moving-points vineyard figure's data and helpers (src/tda-docs/examples/vineyard-moving-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  BUILDERS,
  DEFAULT_STRETCH,
  MV_POINTS,
  STRETCH_MAX,
  STRETCH_MIN,
  STRETCH_STEP,
  longestEdges,
  stretched,
} from "../../src/tda-docs/examples/vineyard-moving-example.ts";

test("eight distinct 3-decimal points near the unit circle", () => {
  assert.equal(MV_POINTS.length, 8);
  assert.equal(new Set(MV_POINTS.map((p) => p.join(","))).size, 8);
  for (const [x, y] of MV_POINTS) {
    assert.equal(Math.round(x * 1000) / 1000, x);
    assert.ok(Math.abs(Math.hypot(x, y) - 1) < 0.01);
  }
});

test("the stretch slider holds its default; both functions are offered", () => {
  assert.ok(STRETCH_MIN < DEFAULT_STRETCH && DEFAULT_STRETCH <= STRETCH_MAX && STRETCH_STEP > 0);
  assert.deepEqual(
    BUILDERS.map((b) => b.label),
    ["ripsVineyard", "vineyard"],
  );
});

test("stretched scales x only, rounded to 3 decimals", () => {
  const s = stretched(2.5);
  assert.equal(s.length, 8);
  s.forEach(([x, y], i) => {
    assert.equal(y, MV_POINTS[i]![1]);
    assert.equal(x, Math.round(2.5 * MV_POINTS[i]![0] * 1000) / 1000);
  });
  assert.deepEqual(
    stretched(1),
    MV_POINTS.map((p) => [...p]),
  );
});

test("longestEdges values a vertex at 0, an edge at its length and a triangle at its longest edge", () => {
  const complex = {
    vertices: [0, 1, 2, 0, 1, 0, 2, 1, 2, 0, 1, 2],
    offsets: [0, 1, 2, 3, 5, 7, 9, 12],
    filtrations: [0, 0, 0, 0, 0, 0, 0],
  };
  const cloud = [
    [0, 0],
    [3, 0],
    [0, 4],
  ];
  assert.deepEqual(longestEdges(complex, cloud), [0, 0, 0, 3, 4, 5, 5]);
});
