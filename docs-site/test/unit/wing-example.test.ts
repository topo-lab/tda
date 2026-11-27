/**
 * Unit tests of the Wing complex figure's pure helpers
 * (src/tda-docs/examples/wing-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DEFAULT_EPS,
  DEFAULT_THETA_DEG,
  DIAGRAM_TICKS,
  EPS_MAX,
  EPS_STEP,
  H,
  MAX_THETA_DEG,
  MIN_THETA_DEG,
  NORMAL_TICK_LEN,
  PAD,
  POINTS_COUNT,
  SPINE_RATIO,
  THETA_STEP_DEG,
  W,
  WORLD_SCALE,
  WORLD_Y_MID,
  countSimplicesAt,
  curvatureSummary,
  degToRad,
  edgesPath,
  extractPairs,
  extractSimplices,
  fmt,
  linear,
  longestFinite,
  sampleBean,
  sxWorld,
  syWorld,
  trianglesPath,
  wingPolygonPoints,
  type DiagramPair,
  type Edge,
  type Simplices2D,
  type Triangle,
  type WingRecord,
} from "../../src/tda-docs/examples/wing-example.ts";

test("sampleBean: deterministic 24-point symmetric non-convex bean rounded to 3 decimals inside SVG", () => {
  const pts = sampleBean();
  assert.equal(pts.length, POINTS_COUNT);
  assert.deepEqual(pts, sampleBean());

  // Cardinal points of (1.7 cos t, 0.95 sin t + 0.45 cos 2t)
  assert.ok(pts[0]![0] === 1.7 && pts[0]![1] === 0.45);
  assert.ok(pts[6]![0] === 0 && pts[6]![1] === 0.5);
  assert.ok(pts[12]![0] === -1.7 && pts[12]![1] === 0.45);
  assert.ok(pts[18]![0] === 0 && pts[18]![1] === -1.4);

  // Non-convex top dimple: y(pi/2) = 0.5 is strictly below adjacent upper lobes
  assert.ok(pts[6]![1] < pts[4]![1] && pts[6]![1] < pts[8]![1]);

  for (let i = 0; i < pts.length; i++) {
    const [x, y] = pts[i]!;
    assert.equal(Math.round(x * 1000) / 1000, x);
    assert.equal(Math.round(y * 1000) / 1000, y);

    // Every point projects comfortably inside the geometry SVG viewport
    const px = sxWorld(x);
    const py = syWorld(y);
    assert.ok(px > 20 && px < W - 20, `point ${i} x out of bounds: ${px}`);
    assert.ok(py > 20 && py < H - 20, `point ${i} y out of bounds: ${py}`);

    // Left-right mirror symmetry across the y-axis: t <-> pi - t
    const mirror = pts[(12 - i + POINTS_COUNT) % POINTS_COUNT]!;
    assert.ok(Math.abs(x + mirror[0]) < 1e-12);
    assert.ok(Math.abs(y - mirror[1]) < 1e-12);
  }
});

test("degToRad: converts degree slider values and boundary angles to radians", () => {
  assert.equal(degToRad(0), 0);
  assert.ok(Math.abs(degToRad(60) - Math.PI / 3) < 1e-15);
  assert.ok(Math.abs(degToRad(90) - Math.PI / 2) < 1e-15);
  assert.ok(Math.abs(degToRad(180) - Math.PI) < 1e-15);
  assert.ok(Math.abs(degToRad(-45) + Math.PI / 4) < 1e-15);
  assert.ok(degToRad(MIN_THETA_DEG) > 0 && degToRad(MAX_THETA_DEG) <= Math.PI / 2);
});

test("world and diagram scales: endpoints, isotropy, ticks and slider bounds", () => {
  assert.equal(sxWorld(0), W / 2);
  assert.equal(syWorld(WORLD_Y_MID), H / 2);
  assert.ok(Math.abs(sxWorld(1) - sxWorld(0) - WORLD_SCALE) < 1e-12);
  assert.ok(Math.abs(syWorld(0) - syWorld(1) - WORLD_SCALE) < 1e-12);
  assert.ok(NORMAL_TICK_LEN > 0 && SPINE_RATIO > 0 && SPINE_RATIO < 1);

  const dx = linear(0, EPS_MAX, PAD.l, W - PAD.r);
  assert.equal(dx(0), PAD.l);
  assert.equal(dx(EPS_MAX), W - PAD.r);
  assert.ok(Math.abs(dx(EPS_MAX / 2) - (PAD.l + W - PAD.r) / 2) < 1e-12);

  const inf = EPS_MAX * 1.12;
  const dy = linear(0, inf, H - PAD.b, PAD.t);
  assert.equal(dy(0), H - PAD.b);
  assert.equal(dy(inf), PAD.t);
  assert.ok(Math.abs(dy(inf / 2) - (H - PAD.b + PAD.t) / 2) < 1e-12);

  // Diagram ticks: evenly spaced round multiples of 0.4 spanning [0, EPS_MAX]
  assert.equal(DIAGRAM_TICKS[0], 0);
  assert.equal(DIAGRAM_TICKS[DIAGRAM_TICKS.length - 1], EPS_MAX);
  for (let i = 1; i < DIAGRAM_TICKS.length; i++) {
    assert.ok(Math.abs(DIAGRAM_TICKS[i]! - DIAGRAM_TICKS[i - 1]! - 0.4) < 1e-12);
  }

  // Slider defaults sit within bounds and on step grids
  assert.ok(DEFAULT_EPS >= 0 && DEFAULT_EPS <= EPS_MAX);
  assert.ok(Math.abs(DEFAULT_EPS / EPS_STEP - Math.round(DEFAULT_EPS / EPS_STEP)) < 1e-9);
  assert.ok(DEFAULT_THETA_DEG >= MIN_THETA_DEG && DEFAULT_THETA_DEG <= MAX_THETA_DEG);
  assert.equal((DEFAULT_THETA_DEG - MIN_THETA_DEG) % THETA_STEP_DEG, 0);
  assert.equal((MAX_THETA_DEG - MIN_THETA_DEG) % THETA_STEP_DEG, 0);
});

test("extractSimplices: splits edges and triangles, ignores vertices and higher simplices", () => {
  assert.deepEqual(extractSimplices({ vertices: [], offsets: [0], filtrations: [] }), {
    edges: [],
    triangles: [],
  });
  assert.deepEqual(extractSimplices({ vertices: [0], offsets: [0, 1], filtrations: [0] }), {
    edges: [],
    triangles: [],
  });

  const complex = {
    vertices: new Uint32Array([0, 1, 2, 0, 1, 1, 2, 0, 1, 2, 0, 1, 2, 3]),
    offsets: new Uint32Array([0, 1, 2, 3, 5, 7, 10, 14]),
    filtrations: new Float64Array([0, 0, 0, 0.25, 0.5, 0.75, 1.0]),
  };
  assert.deepEqual(extractSimplices(complex), {
    edges: [
      { u: 0, v: 1, f: 0.25 },
      { u: 1, v: 2, f: 0.5 },
    ],
    triangles: [{ a: 0, b: 1, c: 2, f: 0.75 }],
  });
});

test("extractPairs: flattens H0 and H1 longest first, handles Infinity, ties, empty and higher dims", () => {
  assert.deepEqual(extractPairs([]), []);
  assert.deepEqual(extractPairs([[], []]), []);
  assert.deepEqual(extractPairs([[0.2]]), []);

  const res = extractPairs([
    new Float64Array([0, 0.3, 0, Infinity, 0, 0.9, 0, 0.3]),
    new Float64Array([0.4, 0.7, 0.2, 1.2, 0.5, 0.5]),
    new Float64Array([0.1, 0.8]),
  ]);
  assert.deepEqual(res, [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: 0.9 },
    { dim: 0, birth: 0, death: 0.3 },
    { dim: 0, birth: 0, death: 0.3 },
    { dim: 1, birth: 0.2, death: 1.2 },
    { dim: 1, birth: 0.4, death: 0.7 },
    { dim: 1, birth: 0.5, death: 0.5 },
  ]);

  const twoInf = extractPairs([[0, 0.2, 0, Infinity, 0.1, Infinity]]);
  assert.equal(twoInf[0]!.death, Infinity);
  assert.equal(twoInf[1]!.death, Infinity);
  assert.equal(twoInf[2]!.death, 0.2);
});

test("longestFinite: selects longest finite pair in dim, handles empty, infinite-only, zero-length and ties", () => {
  assert.equal(longestFinite([], 1), null);
  assert.equal(longestFinite([{ dim: 0, birth: 0, death: Infinity }], 0), null);
  assert.equal(longestFinite([{ dim: 0, birth: 0, death: 1 }], 1), null);
  assert.deepEqual(longestFinite([{ dim: 1, birth: 0.4, death: 0.4 }], 1), {
    dim: 1,
    birth: 0.4,
    death: 0.4,
  });

  const pairs: DiagramPair[] = [
    { dim: 1, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: 5 },
    { dim: 1, birth: 0.1, death: 0.6 },
    { dim: 1, birth: 0.3, death: 0.8 },
  ];
  assert.deepEqual(longestFinite(pairs, 1), { dim: 1, birth: 0.1, death: 0.6 });
});

test("curvatureSummary: aggregates normal sources and finite curvature radius bounds", () => {
  assert.deepEqual(curvatureSummary([]), { minRadius: Infinity, maxRadius: 0, sources: {} });

  const makeWing = (normalSource: string, curvatureRadius: number): WingRecord => ({
    point: [0, 0],
    normal: [1, 0],
    normalSource,
    curvatureRadius,
    neighborhoodScale: 0.5,
    outline: [],
  });

  // Single finite wing
  assert.deepEqual(curvatureSummary([makeWing("osculating", 1.25)]), {
    minRadius: 1.25,
    maxRadius: 1.25,
    sources: { osculating: 1 },
  });

  // Infinite-only radii (e.g. supplied or singular tangent fallback)
  assert.deepEqual(curvatureSummary([makeWing("supplied", Infinity), makeWing("tangent", Infinity)]), {
    minRadius: Infinity,
    maxRadius: 0,
    sources: { supplied: 1, tangent: 1 },
  });

  // Mixed finite and infinite radii across multiple sources
  assert.deepEqual(
    curvatureSummary([
      makeWing("osculating", 2.5),
      makeWing("osculating", 0.5),
      makeWing("tangent", Infinity),
      makeWing("osculating", 4.2),
    ]),
    {
      minRadius: 0.5,
      maxRadius: 4.2,
      sources: { osculating: 3, tangent: 1 },
    },
  );
});

test("wingPolygonPoints: scales outline offsets by eps around wing.point and formats SVG points", () => {
  const wing: WingRecord = {
    point: [1, 2],
    normal: [0, 1],
    normalSource: "osculating",
    curvatureRadius: 1,
    neighborhoodScale: 0.5,
    outline: [
      [0, 1],
      [1, 0],
      [0, -1],
    ],
  };
  const sx = (x: number) => x * 10;
  const sy = (y: number) => y * 10;

  assert.equal(wingPolygonPoints({ ...wing, outline: [] }, 1, sx, sy), "");
  // At eps = 0 all vertices collapse to wing.point
  assert.equal(wingPolygonPoints(wing, 0, sx, sy), "10.0,20.0 10.0,20.0 10.0,20.0");
  // At eps = 0.5
  assert.equal(wingPolygonPoints(wing, 0.5, sx, sy), "10.0,25.0 15.0,20.0 10.0,15.0");
  // At eps = EPS_MAX
  assert.equal(wingPolygonPoints(wing, EPS_MAX, sx, sy), "10.0,36.0 26.0,20.0 10.0,4.0");
});

test("edgesPath and trianglesPath: filter by f <= eps including exact boundary and format paths", () => {
  const pts: [number, number][] = [
    [0, 0],
    [1, 0],
    [0, 1],
    [1, 1],
  ];
  const edges: Edge[] = [
    { u: 0, v: 1, f: 0 },
    { u: 1, v: 2, f: 0.4 },
    { u: 0, v: 2, f: EPS_MAX },
  ];
  const tris: Triangle[] = [
    { a: 0, b: 1, c: 2, f: 0.4 },
    { a: 1, b: 2, c: 3, f: EPS_MAX },
  ];
  const id = (v: number) => v * 10;

  assert.equal(edgesPath([], pts, EPS_MAX, id, id), "");
  assert.equal(edgesPath(edges, pts, 0, id, id), "M0.0,0.0L10.0,0.0");
  assert.equal(edgesPath(edges, pts, 0.4, id, id), "M0.0,0.0L10.0,0.0M10.0,0.0L0.0,10.0");
  assert.equal(
    edgesPath(edges, pts, EPS_MAX, id, id),
    "M0.0,0.0L10.0,0.0M10.0,0.0L0.0,10.0M0.0,0.0L0.0,10.0",
  );

  assert.equal(trianglesPath([], pts, EPS_MAX, id, id), "");
  assert.equal(trianglesPath(tris, pts, 0, id, id), "");
  assert.equal(trianglesPath(tris, pts, 0.399, id, id), "");
  assert.equal(trianglesPath(tris, pts, 0.4, id, id), "M0.0,0.0L10.0,0.0L0.0,10.0Z");
  assert.equal(
    trianglesPath(tris, pts, EPS_MAX, id, id),
    "M0.0,0.0L10.0,0.0L0.0,10.0ZM10.0,0.0L0.0,10.0L10.0,10.0Z",
  );
});

test("countSimplicesAt: counts edges and triangles with f <= eps, including boundary equality", () => {
  const empty: Simplices2D = { edges: [], triangles: [] };
  assert.deepEqual(countSimplicesAt(empty, EPS_MAX), { edges: 0, triangles: 0 });

  const simplices: Simplices2D = {
    edges: [
      { u: 0, v: 1, f: 0.1 },
      { u: 1, v: 2, f: 0.4 },
      { u: 0, v: 2, f: 1.0 },
    ],
    triangles: [
      { a: 0, b: 1, c: 2, f: 1.0 },
      { a: 0, b: 1, c: 3, f: 1.6 },
    ],
  };
  assert.deepEqual(countSimplicesAt(simplices, 0), { edges: 0, triangles: 0 });
  assert.deepEqual(countSimplicesAt(simplices, 0.4), { edges: 2, triangles: 0 });
  assert.deepEqual(countSimplicesAt(simplices, 0.999), { edges: 2, triangles: 0 });
  assert.deepEqual(countSimplicesAt(simplices, 1.0), { edges: 3, triangles: 1 });
  assert.deepEqual(countSimplicesAt(simplices, EPS_MAX), { edges: 3, triangles: 2 });
});

test("fmt: formats finite numbers, Infinity, -0 and custom decimal precision", () => {
  assert.equal(fmt(Infinity), "∞");
  assert.equal(fmt(0), "0.000");
  assert.equal(fmt(-0), "0.000");
  assert.equal(fmt(-0, 2), "0.00");
  assert.equal(fmt(1.04719755, 3), "1.047");
  assert.equal(fmt(0.5034, 2), "0.50");
  assert.equal(fmt(-1.4, 2), "-1.40");
});
