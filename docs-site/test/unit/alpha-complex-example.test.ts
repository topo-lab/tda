/**
 * Unit tests of the Alpha complex figure's pure helpers (src/tda-docs/examples/alpha-complex-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  ALPHA_POINTS,
  COMPLEX_H,
  COMPLEX_PAD,
  COMPLEX_SCALE,
  COMPLEX_W,
  DEFAULT_T,
  DEFAULT_W,
  T_MAX,
  WEIGHTED_INDEX,
  W_MAX,
  alphaRows,
  countSimplicesAt,
  diagramAxis,
  extractAlphaSimplices,
  extractDiagramPairs,
  fmt,
  fmtTick,
  pairStatus,
  projectComplexPoint,
  scale,
  weightsFor,
} from "../../src/tda-docs/examples/alpha-complex-example.ts";

test("constants and ALPHA_POINTS: 14 distinct planar points in bounds with valid slider defaults", () => {
  assert.equal(ALPHA_POINTS.length, 14);
  assert.ok(WEIGHTED_INDEX >= 0 && WEIGHTED_INDEX < ALPHA_POINTS.length);
  assert.ok(DEFAULT_W >= 0 && DEFAULT_W <= W_MAX);
  assert.ok(DEFAULT_T >= -DEFAULT_W && DEFAULT_T <= T_MAX);

  const seen = new Set<string>();
  for (const [x, y, z] of ALPHA_POINTS) {
    assert.ok(Number.isFinite(x) && Number.isFinite(y));
    assert.equal(z, 0, "planar points must lie on z = 0");
    assert.ok(Math.abs(x) <= 1.15 && Math.abs(y) <= 1.15);
    const key = `${x},${y}`;
    assert.ok(!seen.has(key), `duplicate point ${key}`);
    seen.add(key);
  }
});

test("alphaRows: returns a fresh mutable copy matching ALPHA_POINTS", () => {
  const a = alphaRows();
  const b = alphaRows();
  assert.equal(a.length, ALPHA_POINTS.length);
  assert.deepEqual(
    a,
    ALPHA_POINTS.map((p) => [p[0], p[1], p[2]]),
  );
  a[0]![0] = 999;
  assert.notEqual(b[0]![0], 999);
  assert.notEqual(ALPHA_POINTS[0]![0], 999);
});

test("weightsFor: places w on WEIGHTED_INDEX and 0 everywhere else across slider extremes", () => {
  for (const w of [DEFAULT_W, 0.25, W_MAX]) {
    const ws = weightsFor(w);
    assert.equal(ws.length, ALPHA_POINTS.length);
    ws.forEach((v, i) => {
      assert.equal(v, i === WEIGHTED_INDEX ? w : 0);
    });
  }
});

test("extractAlphaSimplices: extracts vertices, edges, triangles, and hidden points from CSR", () => {
  // 4 points: point 2 hidden, point 3 weighted with negative birth, plus one edge and one triangle.
  const csr = {
    vertices: [0, 1, 3, 0, 1, 0, 1, 3],
    offsets: [0, 1, 2, 3, 5, 8],
    filtrations: [0, 0, -0.4, 0.1, 0.25],
  };
  const out = extractAlphaSimplices(csr, 4);
  assert.equal(out.simplexCount, 5);
  assert.deepEqual(out.vertexBirth, [0, 0, null, -0.4]);
  assert.deepEqual(out.hidden, [2]);
  assert.deepEqual(out.edges, [{ u: 0, v: 1, filtration: 0.1 }]);
  assert.deepEqual(out.triangles, [{ u: 0, v: 1, w: 3, filtration: 0.25 }]);
});

test("extractAlphaSimplices: handles empty input, single point, and higher-dim simplices", () => {
  const empty = extractAlphaSimplices({ vertices: [], offsets: [0], filtrations: [] }, 0);
  assert.deepEqual(empty, { vertexBirth: [], hidden: [], edges: [], triangles: [], simplexCount: 0 });

  const allHidden = extractAlphaSimplices({ vertices: [], offsets: [0], filtrations: [] }, 2);
  assert.deepEqual(allHidden.vertexBirth, [null, null]);
  assert.deepEqual(allHidden.hidden, [0, 1]);

  const single = extractAlphaSimplices({ vertices: [0], offsets: [0, 1], filtrations: [-0.2] }, 1);
  assert.deepEqual(single.vertexBirth, [-0.2]);
  assert.deepEqual(single.hidden, []);
  assert.equal(single.simplexCount, 1);

  // A 3-simplex (length 4) is counted in simplexCount but omitted from edges/triangles.
  const withTet = extractAlphaSimplices({ vertices: [0, 1, 2, 3], offsets: [0, 4], filtrations: [0.5] }, 4);
  assert.equal(withTet.simplexCount, 1);
  assert.deepEqual(withTet.edges, []);
  assert.deepEqual(withTet.triangles, []);
  assert.deepEqual(withTet.hidden, [0, 1, 2, 3]);
});

test("extractDiagramPairs: groups by dimension and sorts descending by persistence with Infinity first", () => {
  const out = extractDiagramPairs([
    [0, 0.1, -0.4, Infinity, 0, 0.3],
    [0.1, 0.2, 0.08, 0.52, 0.2, 0.2],
  ]);
  assert.deepEqual(out, [
    { dim: 0, birth: -0.4, death: Infinity },
    { dim: 0, birth: 0, death: 0.3 },
    { dim: 0, birth: 0, death: 0.1 },
    { dim: 1, birth: 0.08, death: 0.52 },
    { dim: 1, birth: 0.1, death: 0.2 },
    { dim: 1, birth: 0.2, death: 0.2 },
  ]);
});

test("extractDiagramPairs: handles empty arrays, single pair, ties, and trailing odd element", () => {
  assert.deepEqual(extractDiagramPairs([]), []);
  assert.deepEqual(extractDiagramPairs([[], []]), []);
  assert.deepEqual(extractDiagramPairs([[0.1, 0.5]]), [{ dim: 0, birth: 0.1, death: 0.5 }]);
  // Persistence ties preserve all pairs cleanly.
  const tied = extractDiagramPairs([[0, 0.2, 0.1, 0.3]]);
  assert.equal(tied.length, 2);
  // Odd trailing element is ignored.
  assert.deepEqual(extractDiagramPairs([[0, 0.5, 0.9]]), [{ dim: 0, birth: 0, death: 0.5 }]);
});

test("countSimplicesAt: inclusive at filtration boundary, ignores hidden vertices, handles extremes", () => {
  const snap = {
    vertexBirth: [-0.4, 0, null, 0.05],
    edges: [
      { u: 0, v: 1, filtration: 0.1 },
      { u: 1, v: 3, filtration: 0.25 },
    ],
    triangles: [{ u: 0, v: 1, w: 3, filtration: 0.4 }],
  };
  assert.deepEqual(countSimplicesAt(snap, -0.5), { vertices: 0, edges: 0, triangles: 0 });
  assert.deepEqual(countSimplicesAt(snap, -0.4), { vertices: 1, edges: 0, triangles: 0 });
  assert.deepEqual(countSimplicesAt(snap, 0), { vertices: 2, edges: 0, triangles: 0 });
  assert.deepEqual(countSimplicesAt(snap, 0.1 - 1e-9), { vertices: 3, edges: 0, triangles: 0 });
  assert.deepEqual(countSimplicesAt(snap, 0.1), { vertices: 3, edges: 1, triangles: 0 });
  assert.deepEqual(countSimplicesAt(snap, 0.4), { vertices: 3, edges: 2, triangles: 1 });
  assert.deepEqual(countSimplicesAt(snap, Infinity), { vertices: 3, edges: 2, triangles: 1 });

  const empty = { vertexBirth: [], edges: [], triangles: [] };
  assert.deepEqual(countSimplicesAt(empty, 0.25), { vertices: 0, edges: 0, triangles: 0 });
});

test("diagramAxis: covers [-w, max(T_MAX, maxFiniteDeath)] with round ascending ticks including 0", () => {
  const cases: [number, number][] = [
    [0, 0],
    [0, 0.5209],
    [0, 0.95],
    [0.1, 0.48],
    [0.3, 0.39],
    [0.4, 0.35],
    [0.7, 0.25],
    [W_MAX, 1.2],
  ];
  for (const [w, maxD] of cases) {
    const { lo, hi, ticks } = diagramAxis(w, maxD);
    assert.ok(lo <= -w + 1e-12, `lo (${lo}) should be <= -w (${-w})`);
    assert.ok(hi >= T_MAX - 1e-12, `hi (${hi}) should be >= T_MAX`);
    assert.ok(hi >= maxD - 1e-12, `hi (${hi}) should be >= maxD (${maxD})`);
    assert.ok(ticks.length >= 3, `expected at least 3 ticks for w=${w}, maxD=${maxD}`);
    if (lo < 0 && hi > 0) assert.ok(ticks.includes(0), `expected 0 tick for [${lo}, ${hi}]`);
    for (let i = 0; i < ticks.length; i++) {
      const tk = ticks[i]!;
      assert.ok(!Object.is(tk, -0), "ticks must never contain -0");
      assert.ok(tk >= lo - 1e-9 && tk <= hi + 1e-9, `tick ${tk} outside [${lo}, ${hi}]`);
      assert.equal(Math.round(tk * 100) / 100, tk, `tick ${tk} not rounded to 2 decimals`);
      if (i > 0) assert.ok(tk > ticks[i - 1]!, "ticks must be strictly ascending");
    }
  }

  // Exact unweighted default case.
  assert.deepEqual(diagramAxis(0, 0.5209), { lo: 0, hi: 0.6, ticks: [0, 0.2, 0.4, 0.6] });
  // Negative zero weight behaves identically to zero weight.
  assert.deepEqual(diagramAxis(-0, 0.5), diagramAxis(0, 0.5));
});

test("scale: maps domain endpoints to range endpoints and preserves linearity", () => {
  const sx = scale(-0.7, 0.6, 42, 306);
  assert.equal(sx(-0.7), 42);
  assert.equal(sx(0.6), 306);
  assert.ok(Math.abs(sx(-0.05) - 174) < 1e-12);

  // Inverted range (SVG y-axis).
  const sy = scale(0, 1, 226, 22);
  assert.equal(sy(0), 226);
  assert.equal(sy(1), 22);
  assert.equal(sy(0.5), 124);
});

test("projectComplexPoint: centers origin, flips y-axis, preserves scale, and fits all ALPHA_POINTS in frame", () => {
  assert.deepEqual(projectComplexPoint([0, 0, 0]), [COMPLEX_W / 2, COMPLEX_H / 2]);
  const [x1, y1] = projectComplexPoint([1, 0]);
  const [x2, y2] = projectComplexPoint([0, 1]);
  assert.ok(Math.abs(x1 - COMPLEX_W / 2 - COMPLEX_SCALE) < 1e-12);
  assert.equal(y1, COMPLEX_H / 2);
  assert.equal(x2, COMPLEX_W / 2);
  assert.ok(Math.abs(COMPLEX_H / 2 - y2 - COMPLEX_SCALE) < 1e-12);

  for (const p of ALPHA_POINTS) {
    const [cx, cy] = projectComplexPoint(p);
    assert.ok(cx > COMPLEX_PAD && cx < COMPLEX_W - COMPLEX_PAD, `point x=${cx} out of frame`);
    assert.ok(cy > COMPLEX_PAD && cy < COMPLEX_H - COMPLEX_PAD, `point y=${cy} out of frame`);
  }
});

test("pairStatus: classifies pending, active, and destroyed across boundaries, Infinity, and zero-persistence", () => {
  const finite = { dim: 1, birth: 0.1, death: 0.5 };
  assert.equal(pairStatus(finite, 0.0999), "pending");
  assert.equal(pairStatus(finite, 0.1), "active");
  assert.equal(pairStatus(finite, 0.25), "active");
  assert.equal(pairStatus(finite, 0.5), "destroyed");
  assert.equal(pairStatus(finite, 0.6), "destroyed");

  const essential = { dim: 0, birth: -0.4, death: Infinity };
  assert.equal(pairStatus(essential, -0.5), "pending");
  assert.equal(pairStatus(essential, -0.4), "active");
  assert.equal(pairStatus(essential, 100), "active");

  const zeroPers = { dim: 1, birth: 0.2, death: 0.2 };
  assert.equal(pairStatus(zeroPers, 0.19), "pending");
  assert.equal(pairStatus(zeroPers, 0.2), "destroyed");
});

test("fmt and fmtTick: handle Infinity, -0, tiny negatives, rounding, and trailing zeroes", () => {
  assert.equal(fmt(Infinity), "∞");
  assert.equal(fmt(Infinity, 4), "∞");
  assert.equal(fmt(-0), "0.000");
  assert.equal(fmt(-0, 4), "0.0000");
  assert.equal(fmt(-1e-6, 3), "0.000");
  assert.equal(fmt(-0.4, 2), "-0.40");
  assert.equal(fmt(0.082525, 4), "0.0825");
  assert.equal(fmt(0.520901, 4), "0.5209");

  assert.equal(fmtTick(0), "0");
  assert.equal(fmtTick(-0), "0");
  assert.equal(fmtTick(-1e-12), "0");
  assert.equal(fmtTick(0.2), "0.2");
  assert.equal(fmtTick(-0.4), "-0.4");
  assert.equal(fmtTick(0.25), "0.25");
});
