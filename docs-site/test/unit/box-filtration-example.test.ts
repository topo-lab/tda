/**
 * Unit tests of the Box filtration figure's pure helpers (src/tda-docs/examples/box-filtration-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DEFAULT_GROWTH,
  DEFAULT_POINTS,
  DEFAULT_STEP,
  DEFAULT_STEP_SIZE,
  DRAG_LIMIT,
  WORLD_MAX,
  WORLD_MIN,
  activeSimplicesAt,
  clampPoint,
  defaultPoints,
  extractBoxPairs,
  fmtBoxNum,
  gridTicks,
  groupBoxPairs,
  isBoxPairActive,
  scale,
  stepValue,
  type BoxPair,
} from "../../src/tda-docs/examples/box-filtration-example.ts";

test("defaultPoints: 12 deterministic points on the unit circle, returned as fresh copies", () => {
  const a = defaultPoints();
  const b = defaultPoints();
  assert.equal(a.length, 12);
  assert.deepEqual(a, DEFAULT_POINTS);
  assert.deepEqual(a, b);

  // Mutating a returned copy must not affect DEFAULT_POINTS or subsequent calls.
  a[0]![0] = 99;
  assert.equal(b[0]![0], 1);
  assert.equal(DEFAULT_POINTS[0]![0], 1);

  for (const [x, y] of b) {
    assert.ok(Math.abs(Math.hypot(x, y) - 1) < 1e-3, `(${x}, ${y}) lies on unit circle`);
    assert.ok(Math.abs(x) <= DRAG_LIMIT && Math.abs(y) <= DRAG_LIMIT);
    assert.ok(x >= WORLD_MIN && x <= WORLD_MAX && y >= WORLD_MIN && y <= WORLD_MAX);
  }
});

test("clampPoint: clamps to [-DRAG_LIMIT, DRAG_LIMIT] and rounds to 3 decimal places", () => {
  assert.deepEqual(clampPoint(0.1234, -0.5678), [0.123, -0.568]);
  assert.deepEqual(clampPoint(DRAG_LIMIT, -DRAG_LIMIT), [DRAG_LIMIT, -DRAG_LIMIT]);
  assert.deepEqual(clampPoint(5, -5), [DRAG_LIMIT, -DRAG_LIMIT]);
  assert.deepEqual(clampPoint(0, 0), [0, 0]);
  assert.deepEqual(clampPoint(1.2504, -1.2504), [DRAG_LIMIT, -DRAG_LIMIT]);
});

test("stepValue: exact IEEE double product step * stepSize", () => {
  assert.equal(stepValue(0, DEFAULT_STEP_SIZE), 0);
  assert.equal(stepValue(DEFAULT_STEP, DEFAULT_STEP_SIZE), 9 * 0.1);
  assert.equal(stepValue(14, DEFAULT_STEP_SIZE), 14 * 0.1);
  assert.equal(stepValue(19, DEFAULT_STEP_SIZE), 19 * 0.1);
  assert.equal(stepValue(4, 0.25), 1);
});

test("extractBoxPairs: sorts by descending persistence then ascending birth and death, per dimension", () => {
  assert.deepEqual(extractBoxPairs([]), []);
  assert.deepEqual(extractBoxPairs([[], []]), []);

  // Single pair, trailing odd entry ignored, dim >= 2 ignored.
  assert.deepEqual(extractBoxPairs([[0, 0.9, 999], [], [0, 1.5]]), [{ dim: 0, birth: 0, death: 0.9 }]);

  const pairs = extractBoxPairs([
    Float64Array.of(0.1, 0.5, 0, Infinity, 0, 0.4, 0, 0.9, 0.1, 0.5),
    Float64Array.of(0.9, 1.4, 0.3, 0.9),
  ]);
  assert.deepEqual(pairs, [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: 0.9 }, // persistence 0.9
    { dim: 0, birth: 0, death: 0.4 }, // persistence 0.4, birth 0
    { dim: 0, birth: 0.1, death: 0.5 }, // persistence 0.4, birth 0.1
    { dim: 0, birth: 0.1, death: 0.5 },
    { dim: 1, birth: 0.3, death: 0.9 }, // persistence 0.6
    { dim: 1, birth: 0.9, death: 1.4 }, // persistence 0.5
  ]);
});

test("groupBoxPairs: groups identical pairs to 6 decimals, preserves Infinity, separates dims", () => {
  assert.deepEqual(groupBoxPairs([]), []);

  const single: BoxPair[] = [{ dim: 0, birth: 0, death: Infinity }];
  assert.deepEqual(groupBoxPairs(single), [{ dim: 0, birth: 0, death: Infinity, count: 1 }]);

  const input: BoxPair[] = [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: 0.9 },
    { dim: 0, birth: 0, death: 0.9 + 1e-8 }, // same to 6 decimals
    { dim: 1, birth: 0, death: 0.9 },
  ];
  assert.deepEqual(groupBoxPairs(input), [
    { dim: 0, birth: 0, death: Infinity, count: 2 },
    { dim: 0, birth: 0, death: 0.9, count: 2 },
    { dim: 1, birth: 0, death: 0.9, count: 1 },
  ]);
});

test("isBoxPairActive: half-open [birth, death) with floating-point tolerance and Infinity", () => {
  const loop: BoxPair = { dim: 1, birth: 0.9, death: 14 * 0.1 };
  assert.equal(isBoxPairActive(loop, 0), false);
  assert.equal(isBoxPairActive(loop, 0.8), false);
  assert.equal(isBoxPairActive(loop, 0.9), true, "active at birth");
  assert.equal(isBoxPairActive(loop, 0.9 - 5e-13), true, "active within 1e-12 tolerance below birth");
  assert.equal(isBoxPairActive(loop, 0.9 - 1e-9), false);
  assert.equal(isBoxPairActive(loop, 1.3), true);
  assert.equal(isBoxPairActive(loop, 14 * 0.1 - 1e-9), true);
  assert.equal(isBoxPairActive(loop, 14 * 0.1 - 5e-13), false, "inactive within 1e-12 tolerance of death");
  assert.equal(isBoxPairActive(loop, 14 * 0.1), false, "inactive at exact death");
  assert.equal(isBoxPairActive(loop, 1.9), false);

  const essential: BoxPair = { dim: 0, birth: 0, death: Infinity };
  assert.equal(isBoxPairActive(essential, 0), true);
  assert.equal(isBoxPairActive(essential, 1.9), true);
  assert.equal(isBoxPairActive(essential, 1e6), true);
});

test("activeSimplicesAt: filters edges and triangles up to step * stepSize, skipping vertices and 3-simplices", () => {
  // Empty complex.
  const empty = {
    vertices: new Int32Array([]),
    offsets: new Uint32Array([0]),
    filtrations: new Float64Array([]),
    stepSize: DEFAULT_STEP_SIZE,
  };
  assert.deepEqual(activeSimplicesAt(empty, 0), { edges: [], triangles: [] });

  // Complex with: 3 vertices at 0, edge [0,1] at 0.3, edge [1,2] at 0.9, triangle [0,1,2] at 1.4, tet [0,1,2,3] at 1.4, edge [0,2] at 1.5.
  const complex = {
    vertices: new Int32Array([0, 1, 2, 0, 1, 1, 2, 0, 1, 2, 0, 1, 2, 3, 0, 2]),
    offsets: new Uint32Array([0, 1, 2, 3, 5, 7, 10, 14, 16]),
    filtrations: new Float64Array([0, 0, 0, 3 * 0.1, 9 * 0.1, 14 * 0.1, 14 * 0.1, 15 * 0.1]),
    stepSize: DEFAULT_STEP_SIZE,
  };

  assert.deepEqual(activeSimplicesAt(complex, 0), { edges: [], triangles: [] });
  assert.deepEqual(activeSimplicesAt(complex, 2), { edges: [], triangles: [] });
  assert.deepEqual(activeSimplicesAt(complex, 3), { edges: [[0, 1]], triangles: [] });
  assert.deepEqual(activeSimplicesAt(complex, 9), {
    edges: [
      [0, 1],
      [1, 2],
    ],
    triangles: [],
  });
  // At step 14 (14 * 0.1 = 1.4000000000000001): triangle included, 4-vertex tet ignored, step 15 edge excluded.
  assert.deepEqual(activeSimplicesAt(complex, 14), {
    edges: [
      [0, 1],
      [1, 2],
    ],
    triangles: [[0, 1, 2]],
  });
  assert.deepEqual(activeSimplicesAt(complex, 19), {
    edges: [
      [0, 1],
      [1, 2],
      [0, 2],
    ],
    triangles: [[0, 1, 2]],
  });
});

test("fmtBoxNum: formats Infinity, near-zero/-zero, IEEE 754 step multiples, and decimals", () => {
  assert.equal(fmtBoxNum(Infinity), "∞");
  assert.equal(fmtBoxNum(0), "0");
  assert.equal(fmtBoxNum(-0), "0");
  assert.equal(fmtBoxNum(1e-13), "0");
  assert.equal(fmtBoxNum(-1e-13), "0");
  assert.equal(fmtBoxNum(14 * 0.1), "1.4");
  assert.equal(fmtBoxNum(3 * 0.1), "0.3");
  assert.equal(fmtBoxNum(19 * 0.1), "1.9");
  assert.equal(fmtBoxNum(1.2344), "1.234");
  assert.equal(fmtBoxNum(1.2346), "1.235");
  assert.equal(fmtBoxNum(-0.5), "-0.5");
});

test("gridTicks: round multiples of stepSize covering [0, numSteps * stepSize] across all stride regimes", () => {
  assert.deepEqual(gridTicks(0, 0.1), [0]);
  assert.deepEqual(gridTicks(1, 0.1), [0, 0.1]);

  // numSteps <= 10 -> stride 2
  const t10 = gridTicks(10, 0.1);
  assert.deepEqual(t10.map(fmtBoxNum), ["0", "0.2", "0.4", "0.6", "0.8", "1"]);

  // 11 <= numSteps <= 20 -> stride 4; at 19 remainder is 3 >= 0.45*4 so 1.9 is included.
  const t19 = gridTicks(19, 0.1);
  assert.deepEqual(t19.map(fmtBoxNum), ["0", "0.4", "0.8", "1.2", "1.6", "1.9"]);

  // At 17 remainder is 1 < 0.45*4 (= 1.8) so 1.7 is omitted to avoid colliding with 1.6.
  const t17 = gridTicks(17, 0.1);
  assert.deepEqual(t17.map(fmtBoxNum), ["0", "0.4", "0.8", "1.2", "1.6"]);

  // numSteps > 20 -> stride = ceil(numSteps / 5); at 25 stride = 5.
  const t25 = gridTicks(25, 0.1);
  assert.deepEqual(t25.map(fmtBoxNum), ["0", "0.5", "1", "1.5", "2", "2.5"]);

  // Invariant: strictly increasing, starts at 0, every tick is an integer multiple of stepSize.
  for (const n of [1, 5, 10, 11, 17, 19, 20, 25, 33]) {
    const ticks = gridTicks(n, DEFAULT_STEP_SIZE);
    assert.equal(ticks[0], 0);
    for (let i = 1; i < ticks.length; i++) {
      assert.ok(ticks[i]! > ticks[i - 1]!);
    }
    for (const v of ticks) {
      const k = Math.round(v / DEFAULT_STEP_SIZE);
      assert.ok(Math.abs(v - k * DEFAULT_STEP_SIZE) < 1e-12, `tick ${v} is a multiple of stepSize`);
    }
  }
});

test("scale: maps plane and diagram domain endpoints to panel endpoints and inverts accurately", () => {
  const sx = scale(WORLD_MIN, WORLD_MAX, 1, 319);
  const sy = scale(WORLD_MIN, WORLD_MAX, 319, 1);
  const invX = scale(1, 319, WORLD_MIN, WORLD_MAX);
  const invY = scale(319, 1, WORLD_MIN, WORLD_MAX);

  assert.equal(sx(WORLD_MIN), 1);
  assert.equal(sx(WORLD_MAX), 319);
  assert.equal(sx(0), 160);
  assert.equal(sy(WORLD_MIN), 319);
  assert.equal(sy(WORLD_MAX), 1);
  assert.equal(sy(0), 160);

  for (const [px, py] of DEFAULT_POINTS) {
    assert.ok(Math.abs(invX(sx(px)) - px) < 1e-12);
    assert.ok(Math.abs(invY(sy(py)) - py) < 1e-12);
  }

  // Diagram scales for default numSteps = 19, growth = 0.5.
  const maxVal = stepValue(19, DEFAULT_STEP_SIZE);
  const dx = scale(0, maxVal, 40, 324);
  const dy = scale(0, maxVal * 1.15, 262, 26);
  assert.equal(dx(0), 40);
  assert.equal(dx(maxVal), 324);
  assert.equal(dy(0), 262);
  assert.equal(dy(maxVal * 1.15), 26);
  assert.equal(DEFAULT_GROWTH, 0.5);
});
