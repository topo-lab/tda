/**
 * Unit tests of the two-parameter persistence figure's pure helpers
 * (src/tda-docs/examples/two-parameter-example.ts). Each test names the ways the helper could be wrong:
 * the input not the same in every engine, a cell of the Hilbert function drawn twice or not at all, a line
 * clipped to the wrong part of the plane, bars drawn on top of each other, a complex with the wrong points
 * or edges, a RIVET preset that is not what its label says.
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  ANGLE_MAX,
  ANGLE_MIN,
  ANGLE_STEP,
  BIN_CHOICES,
  DEFAULT_BINS,
  DEFAULT_DEGREE,
  DEFAULT_K,
  DEFAULT_LINE,
  DEFAULT_N,
  EDGE_CAP,
  KEY_STEP,
  KEY_STEP_LARGE,
  K_MAX,
  K_MIN,
  MAX_LANES,
  N_MAX,
  N_MIN,
  N_STEP,
  POINT_SETS,
  RIVET_PRESETS,
  angleToward,
  barcodeRange,
  barsOf,
  clampToView,
  clipLine,
  cloudView,
  codensityRank,
  complexAt,
  dimensionAt,
  fmt,
  gradeGroups,
  heatRects,
  lanes,
  lineLiteral,
  makePoints,
  moduleView,
  niceTicks,
  nudgePoint,
  pointAt,
  rectsPath,
  type View,
} from "../../src/tda-docs/examples/two-parameter-example.ts";

const KINDS = POINT_SETS.map((s) => s.id);

test("makePoints: the same rounded coordinates on every call, inside the drawing, outliers every sixth point", () => {
  assert.deepEqual(KINDS, ["circle", "two", "eight", "blob"]);
  for (const kind of KINDS) {
    for (const n of [N_MIN, DEFAULT_N, N_MAX]) {
      const c = makePoints(kind, n);
      assert.ok(c instanceof Float64Array);
      assert.equal(c.length, 2 * n);
      assert.deepEqual(c, makePoints(kind, n), `${kind} ${n}: deterministic`);
      for (const v of c) {
        // Three decimals: Math.cos and Math.sin may differ in the last bit between engines.
        assert.equal(Math.round(v * 1000) / 1000, v);
        assert.ok(Math.abs(v) <= 1.5 + 1e-12, `${kind}: ${v} outside [-1.5, 1.5]`);
      }
    }
  }
  // A smaller cloud is the start of a larger one only where the generator is drawn in the same order:
  // every kind draws per point, so the first 50 points of 200 are the 50 points.
  for (const kind of KINDS) {
    assert.deepEqual(makePoints(kind, 200).subarray(0, 100), makePoints(kind, 50));
  }
  // The circle: points away from the outliers lie near the unit circle (radius 1 ± 0.08, rounding included).
  const c = makePoints("circle", 120);
  for (let i = 0; i < 120; i++) {
    if (i % 6 === 0) continue;
    const r = Math.hypot(c[2 * i]!, c[2 * i + 1]!);
    assert.ok(r > 0.91 && r < 1.09, `circle point ${i} at radius ${r}`);
  }
  // The four kinds differ.
  const sets = KINDS.map((k) => Array.from(makePoints(k, 60)).join(","));
  assert.equal(new Set(sets).size, 4);
});

test("codensityRank: a permutation of 1/n … n/n, smallest in the dense part, ties broken by index", () => {
  for (const kind of KINDS) {
    const c = makePoints(kind, 100);
    const v = codensityRank(c, DEFAULT_K);
    assert.equal(v.length, 100);
    assert.deepEqual(
      Array.from(v).sort((a, b) => a - b),
      Array.from({ length: 100 }, (_, i) => (i + 1) / 100),
    );
  }
  // Four points packed together and one far away: the far one is the sparsest.
  const c = Float64Array.of(0, 0, 0.1, 0, 0, 0.1, 0.1, 0.1, 5, 5);
  const v = codensityRank(c, 2);
  assert.equal(v[4], 1);
  // Equal k-th neighbour distances (the four corners of a square) rank by index.
  assert.deepEqual(Array.from(v.subarray(0, 4)), [0.2, 0.4, 0.6, 0.8]);
  // k at least the number of points is the farthest point; k = 0 would be the point itself.
  const far = codensityRank(c, 99);
  assert.equal(far.length, 5);
  assert.equal(far[4], 1);
  assert.throws(() => codensityRank(c, 0), RangeError);
});

test("slider bounds and defaults: on their grids, the defaults inside them", () => {
  assert.ok(N_MIN < DEFAULT_N && DEFAULT_N < N_MAX);
  assert.equal((DEFAULT_N - N_MIN) % N_STEP, 0);
  assert.equal((N_MAX - N_MIN) % N_STEP, 0);
  assert.ok(K_MIN >= 1 && K_MIN < DEFAULT_K && DEFAULT_K <= K_MAX);
  assert.ok((BIN_CHOICES as readonly number[]).includes(DEFAULT_BINS));
  assert.equal(BIN_CHOICES[0], 0);
  assert.ok([0, 1].includes(DEFAULT_DEGREE));
  assert.ok(DEFAULT_LINE.angle >= ANGLE_MIN && DEFAULT_LINE.angle <= ANGLE_MAX);
  assert.equal(DEFAULT_LINE.angle % ANGLE_STEP, 0);
  assert.ok(KEY_STEP > 0 && KEY_STEP_LARGE > KEY_STEP);
  assert.ok(EDGE_CAP > 0 && MAX_LANES > 0);
});

test("niceTicks and cloudView: round ticks inside the range; the distance axis reaches past every grade", () => {
  assert.deepEqual(niceTicks(0, 1, 4), [0, 0.25, 0.5, 0.75, 1]);
  assert.deepEqual(niceTicks(0, 2, 4), [0, 0.5, 1, 1.5, 2]);
  assert.deepEqual(niceTicks(-1, 0, 4), [-1, -0.75, -0.5, -0.25, 0]);
  for (const t of niceTicks(0.13, 1.91, 5)) assert.ok(t >= 0.13 && t <= 1.91);
  assert.deepEqual(niceTicks(0, 0.3, 3), [0, 0.1, 0.2, 0.3]); // no 0.30000000000000004
  assert.deepEqual(niceTicks(1, 1, 4), [1]);

  const v = cloudView(Float64Array.of(0.1, 0.5, 1.823));
  assert.equal(v.x0, 0);
  assert.equal(v.x1, 1);
  assert.equal(v.y0, 0);
  assert.equal(v.y1, 2);
  assert.ok(cloudView(Float64Array.of(0.2, 0.71)).y1 >= 0.71 * 1.05);
  // A module with no grade at all still gets a plane.
  const empty = cloudView(new Float64Array(0));
  assert.ok(empty.y1 > 0);
});

test("moduleView: every grade inside, with room past the last one, for any signs", () => {
  const v = moduleView(Float64Array.of(-1, -0.25, 0), Float64Array.of(0, 2));
  assert.ok(v.x0 < -1 && v.x1 > 0 && v.y0 < 0 && v.y1 > 2);
  const one = moduleView(Float64Array.of(3), Float64Array.of(3));
  assert.ok(one.x0 < 3 && one.x1 > 3 && one.y0 < 3 && one.y1 > 3);
  const none = moduleView(new Float64Array(0), new Float64Array(0));
  assert.ok(none.x1 > none.x0 && none.y1 > none.y0);
});

/** Area covered by rectangles, cell by cell of a fine sampling: each sample in at most one rectangle. */
function coverage(rects: [number, number, number, number][], x: number, y: number): number {
  return rects.filter(([x0, y0, x1, y1]) => x >= x0 && x < x1 && y >= y0 && y < y1).length;
}

test("heatRects: every point of the plane where the module is not zero is drawn once, with its dimension", () => {
  const xs = Float64Array.of(0.2, 0.5, 0.7);
  const ys = Float64Array.of(0.1, 0.4);
  // hilbert[iy * xs.length + ix]
  const hilbert = Uint32Array.of(1, 1, 2, 0, 1, 1);
  const view: View = { x0: 0, x1: 1, y0: 0, y1: 1 };
  const groups = heatRects(xs, ys, hilbert, view);
  assert.deepEqual(
    groups.map((g) => g.value),
    [1, 2],
  );
  // The two cells of value 1 in the first row are one run.
  assert.deepEqual(groups[0]!.rects[0], [0.2, 0.1, 0.7, 0.4]);
  // The last column and row reach the edge of the view.
  assert.deepEqual(groups[1]!.rects, [[0.7, 0.1, 1, 0.4]]);
  assert.deepEqual(groups[0]!.rects[1], [0.5, 0.4, 1, 1]);
  for (let x = 0.005; x < 1; x += 0.01) {
    for (let y = 0.005; y < 1; y += 0.01) {
      const want = dimensionAt(xs, ys, hilbert, x, y);
      const drawn = groups.filter((g) => coverage(g.rects, x, y) > 0);
      assert.ok(drawn.length <= 1, `(${x}, ${y}) drawn twice`);
      if (want === 0) assert.equal(drawn.length, 0, `(${x}, ${y}) is zero but drawn`);
      else {
        assert.equal(drawn.length, 1, `(${x}, ${y}) not drawn`);
        assert.equal(drawn[0]!.value, want);
        assert.equal(coverage(drawn[0]!.rects, x, y), 1);
      }
    }
  }
  // Clipped to the view: a grid that starts left of it and ends above it.
  const clipped = heatRects(Float64Array.of(-1), Float64Array.of(0.5), Uint32Array.of(3), view);
  assert.deepEqual(clipped, [{ value: 3, rects: [[0, 0.5, 1, 1]] }]);
  // Nothing in view, nothing drawn.
  assert.deepEqual(heatRects(Float64Array.of(2), Float64Array.of(0), Uint32Array.of(1), view), []);
  assert.deepEqual(heatRects(new Float64Array(0), new Float64Array(0), new Uint32Array(0), view), []);
});

test("rectsPath: one closed subpath per rectangle, in the given scales", () => {
  const d = rectsPath(
    [
      [0, 0, 1, 1],
      [1, 0, 2, 1],
    ],
    (x) => 10 * x,
    (y) => 100 - 10 * y,
  );
  assert.equal(d, "M0.0,100.0H10.0V90.0H0.0ZM10.0,100.0H20.0V90.0H10.0Z");
  assert.equal(
    rectsPath(
      [],
      (x) => x,
      (y) => y,
    ),
    "",
  );
});

test("dimensionAt: zero below the first grade on either axis, the grid point below otherwise", () => {
  const xs = Float64Array.of(0.2, 0.5);
  const ys = Float64Array.of(0.1, 0.4);
  const hilbert = Uint32Array.of(1, 2, 3, 4);
  assert.equal(dimensionAt(xs, ys, hilbert, 0.1, 0.3), 0);
  assert.equal(dimensionAt(xs, ys, hilbert, 0.3, 0.05), 0);
  assert.equal(dimensionAt(xs, ys, hilbert, 0.2, 0.1), 1);
  assert.equal(dimensionAt(xs, ys, hilbert, 0.49, 0.39), 1);
  assert.equal(dimensionAt(xs, ys, hilbert, 0.5, 0.39), 2);
  assert.equal(dimensionAt(xs, ys, hilbert, 0.2, 0.4), 3);
  assert.equal(dimensionAt(xs, ys, hilbert, 9, 9), 4);
  assert.equal(dimensionAt(new Float64Array(0), ys, new Uint32Array(0), 1, 1), 0);
});

test("clipLine and pointAt: the part of the line inside the view, in the line's parameter", () => {
  const view: View = { x0: 0, x1: 1, y0: 0, y1: 2 };
  // Vertical through (0.5, 0.5): from r = 0 to r = 2.
  assert.deepEqual(clipLine([0.5, 0.5], [0, 1], view), [-0.5, 1.5]);
  // Horizontal through (0.25, 1).
  assert.deepEqual(clipLine([0.25, 1], [1, 0], view), [-0.25, 0.75]);
  // Diagonal through the origin: leaves through the right edge at (1, 1).
  const s = Math.SQRT1_2;
  const [t0, t1] = clipLine([0, 0], [s, s], view)!;
  assert.ok(Math.abs(t0) < 1e-12);
  assert.ok(Math.abs(t1 - Math.SQRT2) < 1e-12);
  assert.deepEqual(
    pointAt([0, 0], [s, s], t1).map((v) => Math.round(v * 1e12) / 1e12),
    [1, 1],
  );
  // A line that misses the view.
  assert.equal(clipLine([2, 0], [0, 1], view), null);
  assert.equal(clipLine([0, 3], [1, 0], view), null);
  // A line that only touches a corner is a single point, not a segment.
  const touch = clipLine([1, -1], [s, s], view);
  assert.ok(touch === null || Math.abs(touch[1] - touch[0]) < 1e-12);
});

test("barsOf and barcodeRange: pairs as bars; the axis covers the visible line and every finite end", () => {
  assert.deepEqual(barsOf(Float64Array.of(0.1, 0.4, 0.2, Infinity)), [
    { birth: 0.1, death: 0.4 },
    { birth: 0.2, death: Infinity },
  ]);
  assert.deepEqual(barsOf(new Float64Array(0)), []);
  assert.deepEqual(barcodeRange([], [0, 1]), [0, 1]);
  assert.deepEqual(barcodeRange([{ birth: -0.5, death: 3 }], [0, 1]), [-0.5, 3]);
  assert.deepEqual(barcodeRange([{ birth: 0.5, death: Infinity }], [0, 1]), [0, 1]);
  assert.deepEqual(barcodeRange([{ birth: 0.5, death: Infinity }], null), [0.5, 1.5]);
});

test("lanes: longest bars nearest the line, no two overlapping bars in one lane, the rest counted", () => {
  const bars = [
    { birth: 0, death: 1 },
    { birth: 0.5, death: 2 },
    { birth: 1.2, death: 1.3 },
    { birth: 0.1, death: Infinity },
  ];
  const { placed, hidden } = lanes(bars, [0, 3], 0.05, 4);
  assert.equal(hidden, 0);
  // Longest first: the infinite bar (clipped to the axis at 3), then [0.5, 2), then [0, 1).
  assert.deepEqual(
    placed.map((p) => [p.index, p.lane]),
    [
      [3, 0],
      [1, 1],
      [0, 2],
      [2, 2],
    ],
  );
  for (const a of placed) {
    for (const b of placed) {
      if (a === b || a.lane !== b.lane) continue;
      const [a0, a1] = [a.from, a.to];
      const [b0, b1] = [b.from, b.to];
      assert.ok(
        a1 + 0.05 <= b0 || b1 + 0.05 <= a0,
        `bars ${a.index} and ${b.index} overlap in lane ${a.lane}`,
      );
    }
  }
  const few = lanes(bars, [0, 3], 0.05, 1);
  assert.equal(few.placed.length, 1);
  assert.equal(few.hidden, 3);
  // A bar wholly outside the axis is not drawn and not counted as hidden.
  assert.deepEqual(lanes([{ birth: 5, death: 6 }], [0, 3], 0.05, 4), { placed: [], hidden: 0 });
});

test("complexAt: the points with value at most a, the edges among them of length at most r", () => {
  const coords = Float64Array.of(0, 0, 1, 0, 0, 1, 3, 3);
  const values = Float64Array.of(0.25, 0.5, 0.75, 1);
  const k = complexAt(coords, values, 0.5, 1);
  assert.deepEqual(Array.from(k.admitted), [1, 1, 0, 0]);
  assert.equal(k.points, 2);
  assert.equal(k.edgeCount, 1);
  assert.deepEqual(Array.from(k.edges!), [0, 1]);
  // At distance exactly 1 the edge is there; below it, not.
  assert.equal(complexAt(coords, values, 0.5, 0.999).edgeCount, 0);
  // Every point and the edges of length at most √2.
  const all = complexAt(coords, values, 1, Math.SQRT2);
  assert.equal(all.points, 4);
  assert.deepEqual(Array.from(all.edges!), [0, 1, 0, 2, 1, 2]);
  // Above the cap the edges are counted but not listed.
  const many = complexAt(makePoints("blob", N_MAX), codensityRank(makePoints("blob", N_MAX), 8), 1, 3);
  assert.equal(many.edgeCount, (N_MAX * (N_MAX - 1)) / 2);
  assert.equal(many.edges, null);
  assert.ok(many.edgeCount > EDGE_CAP);
});

test("angleToward, clampToView and nudgePoint: lines of non-negative slope, points inside the plane", () => {
  const view: View = { x0: 0, x1: 1, y0: 0, y1: 2 };
  assert.equal(angleToward([0, 0], [1, 1]), 45);
  assert.equal(angleToward([0, 0], [0, 1]), 90);
  assert.equal(angleToward([0, 0], [1, 0]), 0);
  // The other half of the line: the same line.
  assert.equal(angleToward([1, 1], [0, 0]), 45);
  // Up and left, or down and right: the nearest line of non-negative slope.
  assert.equal(angleToward([0, 0], [-1, 1]), 90);
  assert.equal(angleToward([0, 0], [1, -1]), 0);
  assert.equal(angleToward([0, 0], [1, Math.sqrt(3)]), 60);
  assert.equal(angleToward([0, 0], [0, 0]), null);
  assert.ok(Number.isInteger(angleToward([0, 0], [0.3, 0.7])!));

  assert.deepEqual(clampToView([-1, 5], view), [0, 2]);
  assert.deepEqual(clampToView([0.12345, 0.98765], view), [0.123, 0.988]);

  assert.deepEqual(nudgePoint([0.5, 0.5], "ArrowRight", false, view), [0.51, 0.5]);
  assert.deepEqual(nudgePoint([0.5, 0.5], "ArrowLeft", true, view), [0.45, 0.5]);
  assert.deepEqual(nudgePoint([0.5, 0.5], "ArrowUp", false, view), [0.5, 0.51]);
  assert.deepEqual(nudgePoint([0.5, 0.5], "ArrowDown", true, view), [0.5, 0.45]);
  assert.deepEqual(nudgePoint([0, 0], "ArrowDown", false, view), [0, 0]);
  assert.equal(nudgePoint([0.5, 0.5], "Enter", false, view), null);
  // 0.1 + 0.2 is printed as 0.3.
  assert.deepEqual(nudgePoint([0.29, 0.2], "ArrowRight", false, view), [0.3, 0.2]);
});

test("gradeGroups: grades with their multiplicity, by y then x", () => {
  assert.deepEqual(gradeGroups(Float64Array.of(1, 0, 0, 1, 1, 0, 0, 0)), [
    { x: 0, y: 0, count: 1 },
    { x: 1, y: 0, count: 2 },
    { x: 0, y: 1, count: 1 },
  ]);
  assert.deepEqual(gradeGroups(new Float64Array(0)), []);
});

test("fmt and lineLiteral: three decimals, ∞, no -0; the call a reader can copy", () => {
  assert.equal(fmt(1 / 3), "0.333");
  assert.equal(fmt(Infinity), "∞");
  assert.equal(fmt(-0), "0.000");
  assert.equal(fmt(-1e-9), "0.000");
  assert.equal(fmt(2.5, 1), "2.5");
  assert.equal(lineLiteral({ point: [0.6, 0.25], angle: 60 }), "{ point: [0.6, 0.25], angle: 60 }");
});

test("RIVET presets: distinct, with the kind of file their label says, and a degree", () => {
  const ids = RIVET_PRESETS.map((p) => p.id);
  assert.equal(new Set(ids).size, ids.length);
  assert.ok(RIVET_PRESETS.length >= 2);
  for (const p of RIVET_PRESETS) {
    assert.ok(p.label.length > 0 && p.text.trim().length > 0);
    assert.ok(p.degree === 0 || p.degree === 1);
    assert.ok(!p.text.includes("\t"), `${p.id}: tabs`);
  }
  const points = RIVET_PRESETS.find((p) => p.id === "points")!;
  assert.match(points.text, /^--datatype points$/m);
  assert.match(points.text, /^--function balldensity\[\]$/m);
  const firep = RIVET_PRESETS.find((p) => p.id === "firep")!;
  assert.match(firep.text, /^--datatype firep$/m);
  const bifiltration = RIVET_PRESETS.find((p) => p.id === "bifiltration")!;
  assert.match(bifiltration.text, /^--datatype bifiltration$/m);
});
