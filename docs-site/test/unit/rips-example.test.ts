/**
 * Unit tests of the Rips complex figure's pure helpers (src/tda-docs/examples/rips-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DOMAIN_HALF,
  DRAG_LIMIT,
  INITIAL_POINTS,
  INITIAL_SCALE,
  POINT_COUNT,
  barsOf,
  clampCoord,
  extractSimplices,
  fmt,
  fmtTick,
  initialPoints,
  longestH1PairIndex,
  niceTicks,
  round3,
  sampleNoisyCircle,
  scaleMaxFor,
  type Bar,
} from "../../src/tda-docs/examples/rips-example.ts";

test("constants and initialPoints: documented size, bounds, precision, and fresh copies", () => {
  assert.equal(POINT_COUNT, 20);
  assert.equal(INITIAL_POINTS.length, POINT_COUNT);
  assert.ok(INITIAL_SCALE > 0 && INITIAL_SCALE < DOMAIN_HALF);
  assert.ok(DRAG_LIMIT < DOMAIN_HALF);

  const a = initialPoints();
  const b = initialPoints();
  assert.equal(a.length, POINT_COUNT);
  assert.deepEqual(a, b);
  assert.notEqual(a, b);

  // Mutating the returned copy does not affect INITIAL_POINTS or subsequent copies.
  a[0]![0] = 99;
  assert.notEqual(INITIAL_POINTS[0]![0], 99);
  assert.notEqual(b[0]![0], 99);

  for (const [x, y] of INITIAL_POINTS) {
    assert.ok(Math.abs(x) <= DRAG_LIMIT, `x=${x} within DRAG_LIMIT`);
    assert.ok(Math.abs(y) <= DRAG_LIMIT, `y=${y} within DRAG_LIMIT`);
    assert.equal(round3(x), x);
    assert.equal(round3(y), y);
  }
});

test("sampleNoisyCircle: deterministic per seed, bounded in [-1.25, 1.25]^2, rounded to 3 decimals", () => {
  const s8a = sampleNoisyCircle(8);
  const s8b = sampleNoisyCircle(8);
  const s9 = sampleNoisyCircle(9);

  assert.equal(s8a.length, POINT_COUNT);
  assert.deepEqual(s8a, s8b);
  assert.notDeepEqual(s8a, s9);

  for (const seed of [0, 1, 8, 42, -7, 0xffffffff]) {
    const pts = sampleNoisyCircle(seed);
    assert.equal(pts.length, POINT_COUNT);
    for (const [x, y] of pts) {
      assert.ok(x >= -1.25 && x <= 1.25, `x=${x} in [-1.25, 1.25]`);
      assert.ok(y >= -1.25 && y <= 1.25, `y=${y} in [-1.25, 1.25]`);
      assert.equal(round3(x), x);
      assert.equal(round3(y), y);
      assert.ok(!Object.is(x, -0));
      assert.ok(!Object.is(y, -0));
    }
  }

  // Seed 0 normalizes to state 1 in the LCG.
  assert.deepEqual(sampleNoisyCircle(0), sampleNoisyCircle(1));

  // Edge counts: empty and single point.
  assert.deepEqual(sampleNoisyCircle(8, 0), []);
  const one = sampleNoisyCircle(8, 1);
  assert.equal(one.length, 1);
  assert.ok(Math.hypot(one[0]![0], one[0]![1]) >= 0.8 && Math.hypot(one[0]![0], one[0]![1]) <= 1.2);
});

test("round3: rounds to three decimal places and turns -0 into +0", () => {
  assert.equal(round3(1.2344), 1.234);
  assert.equal(round3(1.2346), 1.235);
  assert.equal(round3(-1.2346), -1.235);
  assert.equal(round3(0), 0);
  assert.ok(Object.is(round3(-0), 0));
  assert.ok(Object.is(round3(-0.0001), 0));
});

test("clampCoord: clamps to [-DRAG_LIMIT, DRAG_LIMIT] and rounds to 3 decimals", () => {
  assert.equal(clampCoord(0.1234), 0.123);
  assert.equal(clampCoord(-0.9876), -0.988);
  assert.equal(clampCoord(DRAG_LIMIT), DRAG_LIMIT);
  assert.equal(clampCoord(-DRAG_LIMIT), -DRAG_LIMIT);
  assert.equal(clampCoord(10), DRAG_LIMIT);
  assert.equal(clampCoord(-10), -DRAG_LIMIT);
  assert.ok(Object.is(clampCoord(-0.0001), 0));
});

test("extractSimplices: extracts 1-simplices and 2-simplices from CSR arrays, ignoring vertices and higher dims", () => {
  // Empty complex.
  assert.deepEqual(extractSimplices({ vertices: [], offsets: [0], filtrations: [] }), {
    edges: [],
    triangles: [],
  });

  // Vertices only (single point).
  assert.deepEqual(extractSimplices({ vertices: [0], offsets: [0, 1], filtrations: [0] }), {
    edges: [],
    triangles: [],
  });

  // Mixed: 3 vertices, 2 edges, 1 triangle, 1 tetrahedron (ignored).
  const complex = {
    vertices: Uint32Array.of(0, 1, 2, 0, 1, 1, 2, 0, 1, 2, 0, 1, 2, 3),
    offsets: Uint32Array.of(0, 1, 2, 3, 5, 7, 10, 14),
    filtrations: Float64Array.of(0, 0, 0, 0.5, 0.8, 0.9, 1.1),
  };
  assert.deepEqual(extractSimplices(complex), {
    edges: [
      { u: 0, v: 1, filtration: 0.5 },
      { u: 1, v: 2, filtration: 0.8 },
    ],
    triangles: [{ a: 0, b: 1, c: 2, filtration: 0.9 }],
  });
});

test("barsOf: sorts longest first per dimension, preserves pairIndex, handles ties and essential bars", () => {
  assert.deepEqual(barsOf([]), []);
  assert.deepEqual(barsOf([[], []]), []);

  // Single essential bar + finite bars, ties in persistence and birth, plus trailing unpaired value ignored.
  const bars = barsOf([
    Float64Array.of(0, 0.4, 0, Infinity, 0, 0.8, 0.1, 0.5, 0, 0.4),
    Float64Array.of(0.5, 0.7, 0.2, 1.4, 0.3, Infinity, 0.1, Infinity, 99),
  ]);

  assert.deepEqual(
    bars.filter((b) => b.dim === 0),
    [
      { dim: 0, pairIndex: 1, birth: 0, death: Infinity },
      { dim: 0, pairIndex: 2, birth: 0, death: 0.8 },
      // Persistence 0.4 tied across pairIndex 0 (birth 0), 4 (birth 0), and 3 (birth 0.1).
      { dim: 0, pairIndex: 0, birth: 0, death: 0.4 },
      { dim: 0, pairIndex: 4, birth: 0, death: 0.4 },
      { dim: 0, pairIndex: 3, birth: 0.1, death: 0.5 },
    ],
  );

  assert.deepEqual(
    bars.filter((b) => b.dim === 1),
    [
      // Two essential bars break ties by smaller birth.
      { dim: 1, pairIndex: 3, birth: 0.1, death: Infinity },
      { dim: 1, pairIndex: 2, birth: 0.3, death: Infinity },
      { dim: 1, pairIndex: 1, birth: 0.2, death: 1.4 },
      { dim: 1, pairIndex: 0, birth: 0.5, death: 0.7 },
    ],
  );
});

test("longestH1PairIndex: returns pairIndex of first H1 bar or null when H1 is empty", () => {
  assert.equal(longestH1PairIndex([]), null);
  assert.equal(longestH1PairIndex([{ dim: 0, pairIndex: 0, birth: 0, death: Infinity }]), null);

  const sorted = barsOf([
    [0, Infinity],
    [0.4, 0.6, 0.2, 1.5, 0.5, 0.8],
  ]);
  assert.equal(longestH1PairIndex(sorted), 1);
});

test("scaleMaxFor: minimum 2, snaps up by 0.2 past 1.15x max finite death, ignores Infinity", () => {
  assert.equal(scaleMaxFor([]), 2);
  assert.equal(scaleMaxFor([{ dim: 0, pairIndex: 0, birth: 0, death: Infinity }]), 2);
  assert.equal(scaleMaxFor([{ dim: 0, pairIndex: 0, birth: 0, death: 0 }]), 2);

  // Max finite death 1.609 -> 1.609 * 1.15 = 1.85035 <= 2, clamped to 2.
  const initialBars: Bar[] = [
    { dim: 0, pairIndex: 0, birth: 0, death: Infinity },
    { dim: 1, pairIndex: 0, birth: 0.576, death: 1.609 },
  ];
  assert.equal(scaleMaxFor(initialBars), 2);

  // Max finite death 2.5 -> 2.5 * 1.15 = 2.875 -> ceil(2.875 * 5) / 5 = 3.0.
  assert.equal(scaleMaxFor([{ dim: 1, pairIndex: 0, birth: 0.5, death: 2.5 }]), 3);
  // Max finite death 1.8 -> 1.8 * 1.15 = 2.07 -> ceil(2.07 * 5) / 5 = 2.2.
  assert.equal(scaleMaxFor([{ dim: 1, pairIndex: 0, birth: 0.2, death: 1.8 }]), 2.2);
});

test("niceTicks: round 1/2/5*10^k steps covering [0, max] and safe on edge inputs", () => {
  assert.deepEqual(niceTicks(0), [0]);
  assert.deepEqual(niceTicks(-5), [0]);
  assert.deepEqual(niceTicks(Number.NaN), [0]);
  assert.deepEqual(niceTicks(Number.POSITIVE_INFINITY), [0]);

  assert.deepEqual(niceTicks(2), [0, 0.5, 1, 1.5, 2]);
  assert.deepEqual(niceTicks(0.9), [0, 0.2, 0.4, 0.6, 0.8]);
  assert.deepEqual(niceTicks(4), [0, 1, 2, 3, 4]);
  assert.deepEqual(niceTicks(3.5), [0, 1, 2, 3]);

  // Invariants across a variety of scales.
  for (const max of [0.007, 0.35, 1, 2, 2.2, 3, 10, 37]) {
    const ticks = niceTicks(max);
    assert.equal(ticks[0], 0);
    assert.ok(ticks.length >= 2, `at least 2 ticks for max=${max}`);
    const step = ticks[1]! - ticks[0]!;
    const mantissa = step / 10 ** Math.floor(Math.log10(step));
    assert.ok(
      [1, 2, 5, 10].some((m) => Math.abs(mantissa - m) < 1e-9),
      `step ${step} has round mantissa ${mantissa}`,
    );
    for (let i = 1; i < ticks.length; i++) {
      assert.ok(ticks[i]! > ticks[i - 1]!, "strictly increasing");
      assert.ok(Math.abs(ticks[i]! - ticks[i - 1]! - step) < 1e-9, "evenly spaced");
    }
    assert.ok(ticks[ticks.length - 1]! <= max * (1 + 1e-9), "does not overshoot max");
    assert.ok(ticks[ticks.length - 1]! + step > max * (1 - 1e-9), "covers up to one step below max");
  }
});

test("fmt and fmtTick: handle decimals, -0, and Infinity", () => {
  assert.equal(fmt(Infinity), "∞");
  assert.equal(fmt(0), "0.000");
  assert.equal(fmt(-0), "0.000");
  assert.equal(fmt(0.57639), "0.576");
  assert.equal(fmt(0.57639, 4), "0.5764");
  assert.equal(fmt(-1.2, 2), "-1.20");

  assert.equal(fmtTick(0), "0");
  assert.equal(fmtTick(-0), "0");
  assert.equal(fmtTick(0.5), "0.5");
  assert.equal(fmtTick(1.0), "1");
  assert.equal(fmtTick(1.5), "1.5");
  assert.equal(fmtTick(0.25), "0.25");
});
