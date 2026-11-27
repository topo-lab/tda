/**
 * Unit tests of the Coupled alpha (2D) figure's pure helpers (src/tda-docs/examples/coupled-alpha-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  BARCODE_TICKS,
  COMPLEX_BOUNDS,
  COUPLED_POINTS,
  DEFAULT_COLORS,
  DEFAULT_T,
  POINT_LABEL_OFFSETS,
  T_MAX,
  activeSimplices,
  barsOf,
  coupledRows,
  fmt3,
  keepH0H1,
  linScale,
  toggleColor,
  type Bar,
  type SimplexEntry,
} from "../../src/tda-docs/examples/coupled-alpha-example.ts";

test("constants: documented 9-point cloud, default colouring, viewport bounds and barcode ticks", () => {
  assert.equal(COUPLED_POINTS.length, 9);
  assert.equal(DEFAULT_COLORS.length, 9);
  assert.equal(POINT_LABEL_OFFSETS.length, 9);
  assert.ok(DEFAULT_T > 0 && DEFAULT_T < T_MAX);

  // Only point 5 is deleted (colour 1) by default.
  DEFAULT_COLORS.forEach((c, idx) => {
    assert.equal(c, idx === 5 ? 1 : 0);
  });

  // All points are distinct and strictly inside the complex panel bounds.
  const seen = new Set<string>();
  for (const [x, y] of COUPLED_POINTS) {
    assert.ok(x > COMPLEX_BOUNDS.xMin && x < COMPLEX_BOUNDS.xMax);
    assert.ok(y > COMPLEX_BOUNDS.yMin && y < COMPLEX_BOUNDS.yMax);
    const key = `${x},${y}`;
    assert.ok(!seen.has(key), `duplicate point ${key}`);
    seen.add(key);
  }

  // Barcode ticks are round (multiples of 0.15), strictly increasing, and span [0, T_MAX].
  assert.equal(BARCODE_TICKS[0], 0);
  assert.equal(BARCODE_TICKS[BARCODE_TICKS.length - 1], T_MAX);
  for (let i = 0; i < BARCODE_TICKS.length; i++) {
    const v = BARCODE_TICKS[i]!;
    assert.ok(Math.abs(Math.round(v / 0.15) * 0.15 - v) < 1e-12, `tick ${v} is a round multiple of 0.15`);
    if (i > 0) assert.ok(v > BARCODE_TICKS[i - 1]!);
  }
});

test("coupledRows: returns fresh mutable 2D rows matching COUPLED_POINTS", () => {
  const rows = coupledRows();
  assert.equal(rows.length, COUPLED_POINTS.length);
  for (let i = 0; i < COUPLED_POINTS.length; i++) {
    assert.deepEqual(rows[i], [...COUPLED_POINTS[i]!]);
  }
  rows[0]![0] = 42;
  assert.equal(COUPLED_POINTS[0]![0], -0.12);
  assert.equal(coupledRows()[0]![0], -0.12);
});

test("linScale: maps domain endpoints to panel endpoints for complex and barcode scales", () => {
  const sx = linScale(COMPLEX_BOUNDS.xMin, COMPLEX_BOUNDS.xMax, 12, 348);
  assert.equal(sx(COMPLEX_BOUNDS.xMin), 12);
  assert.equal(sx(COMPLEX_BOUNDS.xMax), 348);
  assert.ok(Math.abs(sx((COMPLEX_BOUNDS.xMin + COMPLEX_BOUNDS.xMax) / 2) - 180) < 1e-12);

  const sy = linScale(COMPLEX_BOUNDS.yMin, COMPLEX_BOUNDS.yMax, 248, 12);
  assert.equal(sy(COMPLEX_BOUNDS.yMin), 248);
  assert.equal(sy(COMPLEX_BOUNDS.yMax), 12);
  assert.ok(Math.abs(sy(0) - 130) < 1e-12);

  const bx = linScale(0, T_MAX, 30, 346);
  assert.equal(bx(0), 30);
  assert.equal(bx(T_MAX), 346);
});

test("barsOf: converts flat arrays per dimension, sorts longest first, handles empty and edge inputs", () => {
  assert.deepEqual(barsOf([]), []);
  assert.deepEqual(barsOf([[], []]), []);

  const out = barsOf([
    new Float64Array([0, 0.15, 0, Infinity, 0, 0.3, 999]),
    [0.2, 0.25, 0.1, 0.5, 0.3, 0.3],
    [0.4, 0.6],
  ]);
  assert.deepEqual(out, [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: 0.3 },
    { dim: 0, birth: 0, death: 0.15 },
    { dim: 1, birth: 0.1, death: 0.5 },
    { dim: 1, birth: 0.2, death: 0.25 },
    { dim: 1, birth: 0.3, death: 0.3 },
    { dim: 2, birth: 0.4, death: 0.6 },
  ]);

  // Equal-persistence ties do not drop or reorder across dims.
  const tied = barsOf([[0.1, 0.3, 0.2, 0.4]]);
  assert.equal(tied.length, 2);
});

test("keepH0H1: retains H0 then H1 in order and drops higher dimensions", () => {
  assert.deepEqual(keepH0H1([]), []);
  const bars: Bar[] = [
    { dim: 1, birth: 0.2, death: 0.5 },
    { dim: 0, birth: 0, death: Infinity },
    { dim: 2, birth: 0.4, death: Infinity },
    { dim: 0, birth: 0, death: 0.1 },
    { dim: 1, birth: 0.1, death: 0.2 },
  ];
  assert.deepEqual(keepH0H1(bars), [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: 0.1 },
    { dim: 1, birth: 0.2, death: 0.5 },
    { dim: 1, birth: 0.1, death: 0.2 },
  ]);
});

test("activeSimplices: filters by filtration <= t + 1e-12 and partitions survivor vs mixed edges/triangles", () => {
  assert.deepEqual(activeSimplices([], DEFAULT_T), {
    active: [],
    activeSurvCount: 0,
    mixedTris: [],
    survTris: [],
    mixedEdges: [],
    survEdges: [],
  });

  const simplices: SimplexEntry[] = [
    { vertices: [0], filtration: 0, survivorOnly: true },
    { vertices: [5], filtration: 0, survivorOnly: false },
    { vertices: [0, 1], filtration: 0.2, survivorOnly: true },
    { vertices: [0, 5], filtration: 0.2 + 5e-13, survivorOnly: false },
    { vertices: [0, 1, 2], filtration: 0.35, survivorOnly: true },
    { vertices: [0, 1, 5], filtration: 0.35 + 1e-6, survivorOnly: false },
    { vertices: [1, 2, 5], filtration: 0.6, survivorOnly: false },
  ];

  // Slider minimum t = 0: only the two vertices are active.
  const at0 = activeSimplices(simplices, 0);
  assert.equal(at0.active.length, 2);
  assert.equal(at0.activeSurvCount, 1);
  assert.equal(at0.survEdges.length, 0);
  assert.equal(at0.mixedEdges.length, 0);

  // Boundary with 1e-12 tolerance at t = 0.2: includes both exact 0.2 and 0.2 + 5e-13.
  const at02 = activeSimplices(simplices, 0.2);
  assert.equal(at02.active.length, 4);
  assert.equal(at02.activeSurvCount, 2);
  assert.equal(at02.survEdges.length, 1);
  assert.equal(at02.mixedEdges.length, 1);

  // At t = 0.35: excludes 0.35 + 1e-6.
  const at035 = activeSimplices(simplices, 0.35);
  assert.equal(at035.survTris.length, 1);
  assert.equal(at035.mixedTris.length, 0);
  assert.equal(at035.active.length, 5);

  // Slider maximum t = T_MAX: all 7 simplices active.
  const atMax = activeSimplices(simplices, T_MAX);
  assert.equal(atMax.active.length, 7);
  assert.equal(atMax.activeSurvCount, 3);
  assert.equal(atMax.survTris.length, 1);
  assert.equal(atMax.mixedTris.length, 2);
});

test("toggleColor: flips one entry without mutating input, double toggle restores, out-of-range is a no-op", () => {
  const flipped5 = toggleColor(DEFAULT_COLORS, 5);
  assert.deepEqual(flipped5, [0, 0, 0, 0, 0, 0, 0, 0, 0]);
  assert.equal(DEFAULT_COLORS[5], 1, "does not mutate input");
  assert.deepEqual(toggleColor(flipped5, 5), [...DEFAULT_COLORS]);

  const flipped0 = toggleColor(DEFAULT_COLORS, 0);
  assert.equal(flipped0[0], 1);
  assert.equal(flipped0[5], 1);

  assert.deepEqual(toggleColor([], 0), []);
  assert.deepEqual(toggleColor([0], 0), [1]);
  assert.deepEqual(toggleColor(DEFAULT_COLORS, -1), [...DEFAULT_COLORS]);
  assert.deepEqual(toggleColor(DEFAULT_COLORS, 99), [...DEFAULT_COLORS]);
});

test("fmt3: formats finite numbers, zero, negative zero and Infinity", () => {
  assert.equal(fmt3(0), "0.000");
  assert.equal(fmt3(-0), "0.000");
  assert.equal(fmt3(Infinity), "∞");
  assert.equal(fmt3(0.35), "0.350");
  assert.equal(fmt3(0.5215596), "0.522");
  assert.equal(fmt3(-0.0004), "-0.000");
});
