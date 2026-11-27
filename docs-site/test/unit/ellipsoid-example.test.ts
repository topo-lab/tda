/**
 * Unit tests of the Ellipsoid complexes figure's pure helpers
 * (src/tda-docs/examples/ellipsoid-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  AXES_STEP,
  DEFAULT_AXES,
  DEFAULT_SCALE,
  DH,
  DIAGRAM_TICKS,
  DPAD,
  DW,
  ELLIPSE_A,
  ELLIPSE_B,
  GH,
  GW,
  MAX_AXES,
  MIN_AXES,
  POINTS_COUNT,
  SCALE_MAX,
  SCALE_STEP,
  WORLD,
  WORLD_SCALE,
  edgesPath,
  ellipsoidSvgAngleDeg,
  extractPairs,
  extractSimplices,
  fmt,
  linear,
  longestFinite,
  sampleEllipse,
  sxWorld,
  syWorld,
  trianglesPath,
  type DiagramPair,
  type Edge,
  type Triangle,
} from "../../src/tda-docs/examples/ellipsoid-example.ts";

test("sampleEllipse: deterministic 20-point ellipse rounded to 3 decimals within world bounds", () => {
  const pts = sampleEllipse();
  assert.equal(pts.length, POINTS_COUNT);
  assert.deepEqual(pts, sampleEllipse());

  // Cardinal points of (2 cos t, 0.7 sin t) (JS round(-1e-16) may yield -0, numerically 0)
  assert.ok(pts[0]![0] === ELLIPSE_A && pts[0]![1] === 0);
  assert.ok(pts[5]![0] === 0 && pts[5]![1] === ELLIPSE_B);
  assert.ok(pts[10]![0] === -ELLIPSE_A && pts[10]![1] === 0);
  assert.ok(pts[15]![0] === 0 && pts[15]![1] === -ELLIPSE_B);

  for (let i = 0; i < pts.length; i++) {
    const [x, y] = pts[i]!;
    assert.equal(Math.round(x * 1000) / 1000, x);
    assert.equal(Math.round(y * 1000) / 1000, y);
    assert.ok(Math.abs(x) <= ELLIPSE_A);
    assert.ok(Math.abs(y) <= ELLIPSE_B);
    assert.ok(x > WORLD.xMin && x < WORLD.xMax);
    assert.ok(y > WORLD.yMin && y < WORLD.yMax);

    // Lies on the ellipse (x/a)^2 + (y/b)^2 = 1 within 3-decimal rounding error
    const r2 = (x / ELLIPSE_A) ** 2 + (y / ELLIPSE_B) ** 2;
    assert.ok(Math.abs(r2 - 1) < 0.003, `point ${i} off ellipse: r2 = ${r2}`);

    // Antipodal symmetry
    const [ox, oy] = pts[(i + POINTS_COUNT / 2) % POINTS_COUNT]!;
    assert.ok(Math.abs(x + ox) < 1e-12);
    assert.ok(Math.abs(y + oy) < 1e-12);
  }
});

test("world and diagram scales: endpoints, y-inversion, isotropy, ticks and slider bounds", () => {
  // World-to-SVG geometry projection
  assert.equal(sxWorld(WORLD.xMin), 0);
  assert.equal(sxWorld(WORLD.xMax), GW);
  assert.equal(sxWorld(0), GW / 2);

  assert.equal(syWorld(WORLD.yMax), 0);
  assert.equal(syWorld(WORLD.yMin), GH);
  assert.equal(syWorld(0), GH / 2);

  // Isotropic scaling: 60 px per world unit in both axes
  assert.equal(WORLD_SCALE, 60);
  assert.ok(Math.abs(sxWorld(1) - sxWorld(0) - WORLD_SCALE) < 1e-12);
  assert.ok(Math.abs(syWorld(0) - syWorld(1) - WORLD_SCALE) < 1e-12);

  // Diagram linear scales
  const dx = linear(0, SCALE_MAX, DPAD.l, DW - DPAD.r);
  assert.equal(dx(0), DPAD.l);
  assert.equal(dx(SCALE_MAX), DW - DPAD.r);
  assert.ok(Math.abs(dx(SCALE_MAX / 2) - (DPAD.l + DW - DPAD.r) / 2) < 1e-12);

  const inf = SCALE_MAX * 1.12;
  const dy = linear(0, inf, DH - DPAD.b, DPAD.t);
  assert.equal(dy(0), DH - DPAD.b);
  assert.equal(dy(inf), DPAD.t);
  assert.ok(Math.abs(dy(inf / 2) - (DH - DPAD.b + DPAD.t) / 2) < 1e-12);

  // Diagram ticks: round integers, strictly increasing, covering [0, SCALE_MAX]
  assert.equal(DIAGRAM_TICKS[0], 0);
  assert.ok(DIAGRAM_TICKS[DIAGRAM_TICKS.length - 1]! <= SCALE_MAX);
  assert.ok(SCALE_MAX - DIAGRAM_TICKS[DIAGRAM_TICKS.length - 1]! < 1);
  for (let i = 0; i < DIAGRAM_TICKS.length; i++) {
    const tick = DIAGRAM_TICKS[i]!;
    assert.equal(Math.round(tick), tick);
    if (i > 0) assert.ok(tick > DIAGRAM_TICKS[i - 1]!);
  }

  // Slider defaults sit within slider bounds and on step grids
  assert.ok(DEFAULT_SCALE >= 0 && DEFAULT_SCALE <= SCALE_MAX);
  assert.ok(Math.abs(DEFAULT_SCALE / SCALE_STEP - Math.round(DEFAULT_SCALE / SCALE_STEP)) < 1e-9);
  assert.ok(DEFAULT_AXES >= MIN_AXES && DEFAULT_AXES <= MAX_AXES);
  assert.ok(
    Math.abs((DEFAULT_AXES - MIN_AXES) / AXES_STEP - Math.round((DEFAULT_AXES - MIN_AXES) / AXES_STEP)) <
      1e-9,
  );
});

test("extractSimplices: splits edges and triangles, ignores vertices and higher simplices", () => {
  // Empty complex
  assert.deepEqual(extractSimplices({ vertices: [], offsets: [0], filtrations: [] }), {
    edges: [],
    triangles: [],
  });

  // Single vertex
  assert.deepEqual(extractSimplices({ vertices: [0], offsets: [0, 1], filtrations: [0] }), {
    edges: [],
    triangles: [],
  });

  // Mixed 0-, 1-, 2-, and 3-simplices using typed arrays
  const complex = {
    vertices: new Uint32Array([0, 1, 2, 3, 0, 1, 1, 2, 0, 1, 2, 0, 1, 2, 3]),
    offsets: new Uint32Array([0, 1, 2, 3, 4, 6, 8, 11, 15]),
    filtrations: new Float64Array([0, 0, 0, 0, 0.5, 0.8, 1.1, 1.5]),
  };
  assert.deepEqual(extractSimplices(complex), {
    edges: [
      { u: 0, v: 1, f: 0.5 },
      { u: 1, v: 2, f: 0.8 },
    ],
    triangles: [{ a: 0, b: 1, c: 2, f: 1.1 }],
  });
});

test("extractPairs: flattens H0 and H1 longest first, handles Infinity, ties, empty and higher dims", () => {
  assert.deepEqual(extractPairs([]), []);
  assert.deepEqual(extractPairs([[], []]), []);

  // Single-element odd trailing entry is ignored
  assert.deepEqual(extractPairs([[0.1]]), []);

  // Sorts descending by persistence within each dimension, ignores dim >= 2, keeps Infinity first
  const res = extractPairs([
    new Float64Array([0, 0.4, 0, Infinity, 0, 1.2, 0, 0.4]),
    new Float64Array([0.5, 0.9, 0.2, 1.8, 0.3, 0.3]),
    new Float64Array([1.0, 2.0]),
  ]);
  assert.deepEqual(res, [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: 1.2 },
    { dim: 0, birth: 0, death: 0.4 },
    { dim: 0, birth: 0, death: 0.4 },
    { dim: 1, birth: 0.2, death: 1.8 },
    { dim: 1, birth: 0.5, death: 0.9 },
    { dim: 1, birth: 0.3, death: 0.3 },
  ]);

  // Multiple infinite pairs do not break sort order
  const twoInf = extractPairs([[0, 0.5, 0, Infinity, 0.1, Infinity]]);
  assert.equal(twoInf.length, 3);
  assert.equal(twoInf[0]!.death, Infinity);
  assert.equal(twoInf[1]!.death, Infinity);
  assert.equal(twoInf[2]!.death, 0.5);
});

test("longestFinite: selects longest finite pair in dim, handles empty, infinite-only, zero-length and ties", () => {
  assert.equal(longestFinite([], 1), null);
  assert.equal(longestFinite([{ dim: 0, birth: 0, death: Infinity }], 0), null);
  assert.equal(longestFinite([{ dim: 0, birth: 0, death: 2 }], 1), null);

  // Zero-length finite pair is still returned when no longer finite pair exists
  assert.deepEqual(longestFinite([{ dim: 1, birth: 0.5, death: 0.5 }], 1), {
    dim: 1,
    birth: 0.5,
    death: 0.5,
  });

  // Ignores infinite pairs and other dimensions; breaks ties by keeping the first
  const pairs: DiagramPair[] = [
    { dim: 1, birth: 0.1, death: Infinity },
    { dim: 0, birth: 0, death: 10 },
    { dim: 1, birth: 0.2, death: 1.2 },
    { dim: 1, birth: 0.5, death: 1.5 },
    { dim: 1, birth: 0.3, death: 0.8 },
  ];
  assert.deepEqual(longestFinite(pairs, 1), { dim: 1, birth: 0.2, death: 1.2 });
});

test("ellipsoidSvgAngleDeg: converts y-up frame0 vectors to SVG rotation degrees", () => {
  assert.ok(ellipsoidSvgAngleDeg([1, 0]) === 0);
  assert.equal(ellipsoidSvgAngleDeg([0, 1]), -90);
  assert.equal(ellipsoidSvgAngleDeg([0, -1]), 90);
  assert.equal(Math.abs(ellipsoidSvgAngleDeg([-1, 0])), 180);

  assert.ok(Math.abs(ellipsoidSvgAngleDeg([1, 1]) - -45) < 1e-12);
  assert.ok(Math.abs(ellipsoidSvgAngleDeg([1, -1]) - 45) < 1e-12);
  assert.ok(Math.abs(ellipsoidSvgAngleDeg([-1, 1]) - -135) < 1e-12);
  assert.ok(Math.abs(ellipsoidSvgAngleDeg([-1, -1]) - 135) < 1e-12);

  // Positive scaling leaves the angle unchanged
  assert.ok(Math.abs(ellipsoidSvgAngleDeg([3, 4]) - ellipsoidSvgAngleDeg([0.6, 0.8])) < 1e-12);
});

test("fmt: formats finite numbers, Infinity, -0 and custom decimal counts", () => {
  assert.equal(fmt(Infinity), "∞");
  assert.equal(fmt(0), "0.000");
  assert.equal(fmt(-0), "0.000");
  assert.equal(fmt(-0, 2), "0.00");
  assert.equal(fmt(0, 0), "0");
  assert.equal(fmt(1.23456), "1.235");
  assert.equal(fmt(1.23456, 2), "1.23");
  assert.equal(fmt(-2.5, 1), "-2.5");
});

test("edgesPath: filters by f <= scale including boundary equality and formats SVG commands", () => {
  const pts: [number, number][] = [
    [0, 0],
    [1, 0],
    [0, 1],
  ];
  const edges: Edge[] = [
    { u: 0, v: 1, f: 0 },
    { u: 1, v: 2, f: 1.0 },
    { u: 0, v: 2, f: SCALE_MAX },
  ];
  const id = (v: number) => v * 10;

  assert.equal(edgesPath([], pts, SCALE_MAX, id, id), "");
  assert.equal(edgesPath(edges, pts, -0.1, id, id), "");
  assert.equal(edgesPath(edges, pts, 0, id, id), "M0.0,0.0L10.0,0.0");
  assert.equal(edgesPath(edges, pts, 1.0, id, id), "M0.0,0.0L10.0,0.0M10.0,0.0L0.0,10.0");
  assert.equal(
    edgesPath(edges, pts, SCALE_MAX, id, id),
    "M0.0,0.0L10.0,0.0M10.0,0.0L0.0,10.0M0.0,0.0L0.0,10.0",
  );
});

test("trianglesPath: filters by f <= scale including boundary equality and formats closed paths", () => {
  const pts: [number, number][] = [
    [0, 0],
    [1, 0],
    [0, 1],
    [1, 1],
  ];
  const tris: Triangle[] = [
    { a: 0, b: 1, c: 2, f: 0.5 },
    { a: 1, b: 2, c: 3, f: SCALE_MAX },
  ];
  const id = (v: number) => v * 10;

  assert.equal(trianglesPath([], pts, SCALE_MAX, id, id), "");
  assert.equal(trianglesPath(tris, pts, 0, id, id), "");
  assert.equal(trianglesPath(tris, pts, 0.499, id, id), "");
  assert.equal(trianglesPath(tris, pts, 0.5, id, id), "M0.0,0.0L10.0,0.0L0.0,10.0Z");
  assert.equal(
    trianglesPath(tris, pts, SCALE_MAX, id, id),
    "M0.0,0.0L10.0,0.0L0.0,10.0ZM10.0,0.0L0.0,10.0L10.0,10.0Z",
  );
});
