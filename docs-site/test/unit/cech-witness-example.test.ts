/**
 * Unit tests of the Čech and witness figure's pure helpers (src/tda-docs/examples/cech-witness-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  CECH_DIAGRAM_MAX,
  CECH_PREVIEW_RADIUS,
  CW_POINTS,
  DEFAULT_LANDMARKS,
  DEFAULT_RELAXATION,
  GEOM_H,
  GEOM_PAD,
  GEOM_W,
  LANDMARKS_MAX,
  LANDMARKS_MIN,
  RELAXATION_MAX,
  RELAXATION_MIN,
  RELAXATION_STEP,
  WITNESS_DIAGRAM_MAX,
  cwRows,
  extractComplex2D,
  extractPairs,
  farthestPointLandmarks,
  fmt,
  fmtTick,
  groupOverlapping,
  projectPoint,
  scale,
  selectRowsForTable,
} from "../../src/tda-docs/examples/cech-witness-example.ts";

test("constants and CW_POINTS: 40 distinct 3-decimal planar points on two rings with valid slider bounds", () => {
  assert.equal(CW_POINTS.length, 40);
  assert.ok(DEFAULT_LANDMARKS >= LANDMARKS_MIN && DEFAULT_LANDMARKS <= LANDMARKS_MAX);
  assert.ok(LANDMARKS_MAX <= CW_POINTS.length);
  assert.ok(DEFAULT_RELAXATION >= RELAXATION_MIN && DEFAULT_RELAXATION <= RELAXATION_MAX);
  assert.ok(RELAXATION_STEP > 0);
  assert.ok(CECH_PREVIEW_RADIUS > 0 && CECH_PREVIEW_RADIUS < CECH_DIAGRAM_MAX);
  assert.ok(RELAXATION_MAX <= WITNESS_DIAGRAM_MAX);

  const seen = new Set<string>();
  CW_POINTS.forEach(([x, y], i) => {
    assert.ok(Number.isFinite(x) && Number.isFinite(y));
    assert.equal(Math.round(x * 1000) / 1000, x, `point ${i} x not rounded to 3 decimals`);
    assert.equal(Math.round(y * 1000) / 1000, y, `point ${i} y not rounded to 3 decimals`);
    const key = `${x},${y}`;
    assert.ok(!seen.has(key), `duplicate point ${key}`);
    seen.add(key);

    if (i < 24) {
      // First 24 points form the larger left ring around (-0.68, 0), radius ~0.94.
      const r = Math.hypot(x - -0.68, y);
      assert.ok(r > 0.8 && r < 1.1, `left-ring point ${i} radius ${r} out of expected range`);
    } else {
      // Last 16 points form the smaller right ring around (0.88, 0.06), radius ~0.52.
      const r = Math.hypot(x - 0.88, y - 0.06);
      assert.ok(r > 0.45 && r < 0.6, `right-ring point ${i} radius ${r} out of expected range`);
    }
  });
});

test("cwRows: returns a fresh mutable copy of CW_POINTS", () => {
  const a = cwRows();
  const b = cwRows();
  assert.equal(a.length, CW_POINTS.length);
  assert.deepEqual(
    a,
    CW_POINTS.map((p) => [p[0], p[1]]),
  );
  a[0]![0] = 42;
  assert.notEqual(b[0]![0], 42);
  assert.notEqual(CW_POINTS[0]![0], 42);
});

test("farthestPointLandmarks: handles empty, zero/negative count, single point, clamping, and exact ties", () => {
  assert.deepEqual(farthestPointLandmarks([], 5), []);
  assert.deepEqual(farthestPointLandmarks(CW_POINTS, 0), []);
  assert.deepEqual(farthestPointLandmarks(CW_POINTS, -3), []);
  assert.deepEqual(farthestPointLandmarks([[1, 2]], 1), [0]);
  assert.deepEqual(farthestPointLandmarks([[1, 2]], 10), [0]);

  // Exact ties break to the smallest point index: points 1, 2, 3 are all distance 1 from point 0.
  const cross: [number, number][] = [
    [0, 0],
    [1, 0],
    [-1, 0],
    [0, 1],
  ];
  // Step 0 -> 0; Step 1 -> 1 (smallest index among distance-1 ties);
  // Step 2 -> 2 (dist2 to {0,1} is min(1,4)=1, tied with 3 whose min(1,2)=1 -> smallest index 2); Step 3 -> 3.
  assert.deepEqual(farthestPointLandmarks(cross, 4), [0, 1, 2, 3]);
  assert.deepEqual(farthestPointLandmarks(cross, 10), [0, 1, 2, 3]);
});

test("farthestPointLandmarks: deterministic, nested prefix property, and greedy optimality on CW_POINTS", () => {
  const full = farthestPointLandmarks(CW_POINTS, LANDMARKS_MAX);
  assert.equal(full.length, LANDMARKS_MAX);
  assert.equal(full[0], 0);
  assert.equal(new Set(full).size, LANDMARKS_MAX, "landmarks must be distinct");

  // Determinism and prefix invariance across slider extremes and default.
  for (const k of [LANDMARKS_MIN, DEFAULT_LANDMARKS, LANDMARKS_MAX]) {
    assert.deepEqual(farthestPointLandmarks(CW_POINTS, k), full.slice(0, k));
  }

  // Greedy optimality: each chosen landmark maximizes min squared distance to previously selected landmarks.
  const d2 = (a: readonly [number, number], b: readonly [number, number]) =>
    (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2;
  for (let step = 1; step < full.length; step++) {
    const prev = full.slice(0, step);
    const chosen = full[step]!;
    const chosenMin = Math.min(...prev.map((j) => d2(CW_POINTS[chosen]!, CW_POINTS[j]!)));
    for (let i = 0; i < CW_POINTS.length; i++) {
      if (prev.includes(i)) continue;
      const candMin = Math.min(...prev.map((j) => d2(CW_POINTS[i]!, CW_POINTS[j]!)));
      assert.ok(candMin <= chosenMin + 1e-12, `step ${step}: point ${i} beats chosen ${chosen}`);
    }
  }
});

test("extractComplex2D: extracts edges and triangles, ignores vertices and tetrahedra, handles empty/single", () => {
  assert.deepEqual(extractComplex2D({ vertices: [], offsets: [0], filtrations: [] }), {
    edges: [],
    triangles: [],
    simplexCount: 0,
  });

  assert.deepEqual(extractComplex2D({ vertices: [0], offsets: [0, 1], filtrations: [0] }), {
    edges: [],
    triangles: [],
    simplexCount: 1,
  });

  const csr = {
    vertices: [0, 1, 0, 1, 0, 1, 2, 0, 1, 2, 3],
    offsets: [0, 1, 2, 4, 7, 11],
    filtrations: [0, 0, 0.2, 0.5, 0.9],
  };
  const out = extractComplex2D(csr);
  assert.equal(out.simplexCount, 5);
  assert.deepEqual(out.edges, [{ u: 0, v: 1, filtration: 0.2 }]);
  assert.deepEqual(out.triangles, [{ u: 0, v: 1, w: 2, filtration: 0.5 }]);
});

test("extractPairs: respects maxDim, sorts descending by persistence with Infinity first, handles edge cases", () => {
  const raw = [
    [0, 0.1, 0, Infinity, 0, 0.4],
    [0.1, 0.5, 0, Infinity, 0.2, 0.2],
    [0.3, Infinity], // H2 truncation class
  ];
  assert.deepEqual(extractPairs(raw), [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: 0.4 },
    { dim: 0, birth: 0, death: 0.1 },
    { dim: 1, birth: 0, death: Infinity },
    { dim: 1, birth: 0.1, death: 0.5 },
    { dim: 1, birth: 0.2, death: 0.2 },
  ]);

  assert.equal(extractPairs(raw, 2).filter((p) => p.dim === 2).length, 1);
  assert.equal(
    extractPairs(raw, 0).every((p) => p.dim === 0),
    true,
  );
  assert.deepEqual(extractPairs([]), []);
  assert.deepEqual(extractPairs([[], []]), []);
  // Odd trailing element is ignored.
  assert.deepEqual(extractPairs([[0, 0.5, 0.9]]), [{ dim: 0, birth: 0, death: 0.5 }]);
  // Ties keep both pairs.
  assert.equal(extractPairs([[0, 0.3, 0.1, 0.4]]).length, 2);
});

test("scale: maps domain endpoints to range endpoints for both Čech and witness diagram scales", () => {
  const sxCech = scale(0, CECH_DIAGRAM_MAX, 38, 324);
  assert.equal(sxCech(0), 38);
  assert.equal(sxCech(CECH_DIAGRAM_MAX), 324);
  assert.equal(sxCech(0.5), 181);

  const syWitness = scale(0, WITNESS_DIAGRAM_MAX * 1.13, 196, 22);
  assert.equal(syWitness(0), 196);
  assert.equal(syWitness(WITNESS_DIAGRAM_MAX * 1.13), 22);
});

test("projectPoint: preserves uniform aspect ratio, flips y-axis, and fits all CW_POINTS inside frame", () => {
  const [cx, cy] = projectPoint([-0.1, -0.02]); // midpoint of [-1.72, 1.52] x [-1.06, 1.02]
  assert.ok(Math.abs(cx - GEOM_W / 2) < 1e-12);
  assert.ok(Math.abs(cy - GEOM_H / 2) < 1e-12);

  const [px, py] = projectPoint([0.9, -0.02]);
  const [qx, qy] = projectPoint([-0.1, 0.98]);
  assert.ok(Math.abs(px - cx - (cy - qy)) < 1e-12, "x and y scale must be identical");
  assert.equal(py, cy);
  assert.equal(qx, cx);

  for (const p of CW_POINTS) {
    const [x, y] = projectPoint(p);
    assert.ok(x >= GEOM_PAD && x <= GEOM_W - GEOM_PAD, `projected x=${x} outside padded frame`);
    assert.ok(y >= GEOM_PAD && y <= GEOM_H - GEOM_PAD, `projected y=${y} outside padded frame`);
  }
});

test("groupOverlapping: stacks identical pixel-bucket pairs per dimension and keeps H0/H1 separate", () => {
  assert.deepEqual(groupOverlapping([]), []);

  const grouped = groupOverlapping([
    { dim: 0, birth: -0, death: Infinity },
    { dim: 1, birth: 0, death: Infinity },
    { dim: 1, birth: 0, death: Infinity },
    { dim: 1, birth: 0.1001, death: 0.4394 },
    { dim: 1, birth: 0.1004, death: 0.4391 },
    { dim: 1, birth: 0.2, death: 0.5 },
  ]);
  assert.equal(grouped.length, 4);
  assert.deepEqual(
    grouped.map((g) => [g.dim, g.death === Infinity ? "inf" : g.death.toFixed(3), g.count]),
    [
      [0, "inf", 1],
      [1, "inf", 2],
      [1, "0.439", 2],
      [1, "0.500", 1],
    ],
  );
});

test("selectRowsForTable: keeps all H1 pairs first, then at most maxH0 H0 pairs", () => {
  const pairs = [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: 0.3 },
    { dim: 0, birth: 0, death: 0.2 },
    { dim: 1, birth: 0.1, death: 0.9 },
    { dim: 1, birth: 0.1, death: 0.5 },
  ];
  assert.deepEqual(selectRowsForTable(pairs, 2), [
    { dim: 1, birth: 0.1, death: 0.9 },
    { dim: 1, birth: 0.1, death: 0.5 },
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: 0.3 },
  ]);
  assert.equal(selectRowsForTable(pairs, 0).length, 2);
  assert.equal(selectRowsForTable(pairs, 100).length, 5);
  assert.deepEqual(selectRowsForTable([], 5), []);
});

test("fmt and fmtTick: handle Infinity, -0, tiny negatives, rounding, and trailing zeroes", () => {
  assert.equal(fmt(Infinity), "∞");
  assert.equal(fmt(Infinity, 4), "∞");
  assert.equal(fmt(-0), "0.000");
  assert.equal(fmt(-1e-7, 3), "0.000");
  assert.equal(fmt(0.901264, 3), "0.901");
  assert.equal(fmt(0.901264, 4), "0.9013");
  assert.equal(fmt(0.3, 2), "0.30");

  assert.equal(fmtTick(0), "0");
  assert.equal(fmtTick(-0), "0");
  assert.equal(fmtTick(1e-12), "0");
  assert.equal(fmtTick(0.25), "0.25");
  assert.equal(fmtTick(0.5), "0.5");
  assert.equal(fmtTick(1.0), "1");
});
