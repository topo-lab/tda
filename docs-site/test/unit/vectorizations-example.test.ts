/**
 * Unit tests of the Vectorizations figure's pure helpers
 * (src/tda-docs/examples/vectorizations-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DEFAULT_RESOLUTION,
  DEFAULT_SIGMA,
  DOMAIN_MAX,
  DOMAIN_MIN,
  GRID_STEPS,
  H,
  HIT_RADIUS_SVG,
  IMAGE_BOUNDS,
  INITIAL_POINTS,
  LANDSCAPE_LAYERS,
  LANDSCAPE_Y_MAX,
  LANDSCAPE_Y_TICKS,
  MAX_RESOLUTION,
  MAX_SIGMA,
  MIN_RESOLUTION,
  MIN_SIGMA,
  PAD,
  TICKS,
  W,
  arrayMax,
  bettiAreaPath,
  clampPoint,
  clonePoints,
  diagX,
  diagY,
  evaluationGrid,
  findNearestPoint,
  flattenDiagram,
  formatFixed,
  invDiagX,
  invDiagY,
  polylinePath,
  scale,
  stepPath,
  type DiagramPoint,
} from "../../src/tda-docs/examples/vectorizations-example.ts";

test("constants: initial points, slider bounds, image bounds, and axis ticks satisfy invariants", () => {
  assert.equal(INITIAL_POINTS.length, 4);
  for (const p of INITIAL_POINTS) {
    assert.ok(p.birth >= DOMAIN_MIN && p.birth < p.death && p.death <= DOMAIN_MAX);
  }
  assert.equal(LANDSCAPE_LAYERS, 3);
  assert.ok(MIN_SIGMA < DEFAULT_SIGMA && DEFAULT_SIGMA < MAX_SIGMA);
  assert.ok(MIN_RESOLUTION < DEFAULT_RESOLUTION && DEFAULT_RESOLUTION < MAX_RESOLUTION);
  assert.equal((MAX_RESOLUTION - MIN_RESOLUTION) % 2, 0);

  assert.deepEqual(IMAGE_BOUNDS, {
    birthMin: DOMAIN_MIN,
    birthMax: DOMAIN_MAX,
    persMin: DOMAIN_MIN,
    persMax: DOMAIN_MAX,
  });

  // Domain ticks are round integers covering [DOMAIN_MIN, DOMAIN_MAX].
  assert.equal(TICKS[0], DOMAIN_MIN);
  assert.equal(TICKS[TICKS.length - 1], DOMAIN_MAX);
  for (let i = 0; i < TICKS.length; i++) {
    assert.equal(TICKS[i], Math.round(TICKS[i]!));
    if (i > 0) assert.ok(TICKS[i]! > TICKS[i - 1]!);
  }

  // Landscape y-ticks cover [0, LANDSCAPE_Y_MAX] in uniform round steps of 0.5.
  assert.equal(LANDSCAPE_Y_TICKS[0], 0);
  assert.equal(LANDSCAPE_Y_TICKS[LANDSCAPE_Y_TICKS.length - 1], LANDSCAPE_Y_MAX);
  for (let i = 1; i < LANDSCAPE_Y_TICKS.length; i++) {
    assert.ok(Math.abs(LANDSCAPE_Y_TICKS[i]! - LANDSCAPE_Y_TICKS[i - 1]! - 0.5) < 1e-12);
  }
});

test("clonePoints: deep-copies point arrays including empty and single-point cases", () => {
  assert.deepEqual(clonePoints([]), []);
  assert.deepEqual(clonePoints([{ birth: 0.5, death: 1.5 }]), [{ birth: 0.5, death: 1.5 }]);

  const copy = clonePoints(INITIAL_POINTS);
  assert.deepEqual(copy, [...INITIAL_POINTS]);
  assert.notEqual(copy, INITIAL_POINTS);
  copy[0]!.death = 99;
  assert.equal(INITIAL_POINTS[0]!.death, 3.7);
});

test("evaluationGrid: returns GRID_STEPS + 1 uniform points covering [DOMAIN_MIN, DOMAIN_MAX]", () => {
  const g1 = evaluationGrid();
  const g2 = evaluationGrid();
  assert.deepEqual(g1, g2);
  assert.equal(g1.length, GRID_STEPS + 1);
  assert.equal(g1[0], DOMAIN_MIN);
  assert.equal(g1[g1.length - 1], DOMAIN_MAX);
  const step = (DOMAIN_MAX - DOMAIN_MIN) / GRID_STEPS;
  for (let i = 1; i < g1.length; i++) {
    assert.ok(g1[i]! > g1[i - 1]!);
    assert.ok(Math.abs(g1[i]! - g1[i - 1]! - step) < 1e-12);
  }
});

test("flattenDiagram: interleaves birth and death coordinates", () => {
  assert.deepEqual(flattenDiagram([]), []);
  assert.deepEqual(flattenDiagram([{ birth: 1.2, death: 2.8 }]), [1.2, 2.8]);
  assert.deepEqual(flattenDiagram([{ birth: 2, death: 2 }]), [2, 2]);
  assert.deepEqual(flattenDiagram(INITIAL_POINTS), [0.3, 3.7, 0.9, 3.1, 1.5, 2.7, 2.2, 3.6]);
});

test("clampPoint: rounds to two decimals and enforces DOMAIN_MIN <= birth <= death <= DOMAIN_MAX", () => {
  assert.deepEqual(clampPoint(0.345, 3.674), { birth: 0.35, death: 3.67 });
  assert.deepEqual(clampPoint(-2, -1), { birth: DOMAIN_MIN, death: DOMAIN_MIN });
  assert.deepEqual(clampPoint(6, 7), { birth: DOMAIN_MAX, death: DOMAIN_MAX });
  assert.deepEqual(clampPoint(DOMAIN_MIN, DOMAIN_MIN), { birth: 0, death: 0 });
  assert.deepEqual(clampPoint(DOMAIN_MIN, DOMAIN_MAX), { birth: 0, death: 4 });
  assert.deepEqual(clampPoint(DOMAIN_MAX, DOMAIN_MAX), { birth: 4, death: 4 });
  assert.deepEqual(clampPoint(3.0, 1.0), { birth: 3.0, death: 3.0 });
  // Rounding near diagonal preserves birth <= death.
  const near = clampPoint(1.006, 1.002);
  assert.deepEqual(near, { birth: 1.01, death: 1.01 });
  assert.ok(near.birth <= near.death);
});

test("polylinePath: builds SVG M/L path for empty, single-point, and multi-point inputs", () => {
  const id = (x: number) => x;
  assert.equal(polylinePath([], [], id, id), "");
  assert.equal(polylinePath([1.25], [2.5], id, id), "M1.3,2.5");
  assert.equal(
    polylinePath(
      [0, 1, 2],
      Float64Array.from([0, 1.5, 0]),
      (x) => x * 10,
      (y) => 100 - y * 20,
    ),
    "M0.0,100.0L10.0,70.0L20.0,100.0",
  );
});

test("stepPath: builds piecewise-constant SVG M/H/V path for empty, single-point, and multi-point inputs", () => {
  const id = (x: number) => x;
  assert.equal(stepPath([], [], id, id), "");
  assert.equal(stepPath([0], [2], id, id), "M0.0,2.0");
  assert.equal(
    stepPath(
      [0, 1, 2],
      Uint32Array.from([0, 2, 1]),
      (x) => x * 10,
      (y) => 100 - y * 10,
    ),
    "M0.0,100.0H10.0V80.0H20.0V90.0",
  );
});

test("bettiAreaPath: returns empty string for empty grid and closes stepPath along baseline y = 0", () => {
  const sx = scale(DOMAIN_MIN, DOMAIN_MAX, 0, 40);
  const sy = scale(0, 4, 40, 0);
  assert.equal(bettiAreaPath([], [], sx, sy), "");
  const grid = [0, 2, 4];
  const vals = [1, 2, 0];
  const expectedLine = stepPath(grid, vals, sx, sy);
  assert.equal(bettiAreaPath(grid, vals, sx, sy), `${expectedLine}L40.0,40.0L0.0,40.0Z`);
});

test("arrayMax: returns maximum value or 0 for empty/non-positive arrays", () => {
  assert.equal(arrayMax([]), 0);
  assert.equal(arrayMax([0, 0, 0]), 0);
  assert.equal(arrayMax([-3, -1]), 0);
  assert.equal(arrayMax([2.5]), 2.5);
  assert.equal(arrayMax(Float64Array.from([0.5, 1.7, 1.7, 0.2])), 1.7);
  assert.equal(arrayMax(Uint32Array.from([0, 3, 4, 4, 1])), 4);
});

test("formatFixed: formats numbers with default 3 digits and custom precision", () => {
  assert.equal(formatFixed(0), "0.000");
  assert.equal(formatFixed(1.7), "1.700");
  assert.equal(formatFixed(3.3174), "3.317");
  assert.equal(formatFixed(0.35, 2), "0.35");
  assert.equal(formatFixed(4, 0), "4");
});

test("scale, diagX, diagY, invDiagX, invDiagY: map domain ends to panel ends and round-trip", () => {
  const s = scale(0, 10, 20, 120);
  assert.equal(s(0), 20);
  assert.equal(s(5), 70);
  assert.equal(s(10), 120);

  const rev = scale(0, 2, 200, 100);
  assert.equal(rev(0), 200);
  assert.equal(rev(1), 150);
  assert.equal(rev(2), 100);

  assert.equal(diagX(DOMAIN_MIN), PAD.l);
  assert.equal(diagX(DOMAIN_MAX), W - PAD.r);
  assert.equal(diagY(DOMAIN_MIN), H - PAD.b);
  assert.equal(diagY(DOMAIN_MAX), PAD.t);

  for (const v of [DOMAIN_MIN, 0.3, 1.5, 2.75, DOMAIN_MAX]) {
    assert.ok(Math.abs(invDiagX(diagX(v)) - v) < 1e-12);
    assert.ok(Math.abs(invDiagY(diagY(v)) - v) < 1e-12);
  }
  assert.ok(Math.abs(diagX(invDiagX(120)) - 120) < 1e-12);
  assert.ok(Math.abs(diagY(invDiagY(120)) - 120) < 1e-12);
});

test("findNearestPoint: hits inside or on HIT_RADIUS_SVG, misses outside, handles empty and ties", () => {
  assert.equal(findNearestPoint([], 100, 100), null);

  INITIAL_POINTS.forEach((p, idx) => {
    assert.equal(findNearestPoint(INITIAL_POINTS, diagX(p.birth), diagY(p.death)), idx);
  });

  const one: DiagramPoint[] = [{ birth: 2, death: 2 }];
  assert.equal(findNearestPoint(one, diagX(2) + HIT_RADIUS_SVG, diagY(2)), 0);
  assert.equal(findNearestPoint(one, diagX(2) + HIT_RADIUS_SVG + 0.01, diagY(2)), null);

  // Exact tie between coincident points returns the later index (rendered on top, checked with <=).
  const dup: DiagramPoint[] = [
    { birth: 1, death: 3 },
    { birth: 1, death: 3 },
  ];
  assert.equal(findNearestPoint(dup, diagX(1), diagY(3)), 1);
});
