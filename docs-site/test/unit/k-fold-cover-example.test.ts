/**
 * Unit tests of the k-fold cover figure's pure helpers (src/tda-docs/examples/k-fold-cover-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DEFAULT_K,
  DEFAULT_T,
  DIAGRAM_INF,
  DIAGRAM_TICKS,
  GRID_N,
  KFOLD_POINTS,
  K_VALUES,
  OUTLIER_INDEX,
  SLICE_BOUND,
  T_MAX,
  fmt3,
  kFoldRows,
  kthSquaredDistanceGrid,
  linScale,
  pairsOf,
  sublevelContourPath,
} from "../../src/tda-docs/examples/k-fold-cover-example.ts";

/** Parses every `M...Z` closed loop of a contour path into lists of `[x, y]` vertices. */
function parseClosedLoops(path: string): [number, number][][] {
  if (path === "") return [];
  const loops: [number, number][][] = [];
  const matches = path.matchAll(/M([^Z]+)Z/g);
  let consumed = 0;
  for (const m of matches) {
    consumed += m[0].length;
    const pts = m[1]!.split("L").map((pair) => {
      const [xs, ys] = pair.split(",");
      return [Number(xs), Number(ys)] as [number, number];
    });
    loops.push(pts);
  }
  assert.equal(consumed, path.length, "path consists exclusively of M...Z closed loops");
  return loops;
}

test("constants: documented geometry, full 3D affine rank, slider bounds and diagram ticks", () => {
  assert.equal(KFOLD_POINTS.length, 19);
  assert.equal(OUTLIER_INDEX, 18);
  assert.deepEqual([...K_VALUES], [1, 2, 3, 4]);
  assert.ok(K_VALUES.includes(DEFAULT_K));
  assert.ok(DEFAULT_T > 0 && DEFAULT_T < T_MAX);
  assert.ok(DIAGRAM_INF > T_MAX);

  // 18 ring points lie near the unit circle; the interior outlier lies near the origin; all have small |z|.
  for (let i = 0; i < KFOLD_POINTS.length; i++) {
    const [x, y, z] = KFOLD_POINTS[i]!;
    const r = Math.hypot(x, y);
    assert.ok(Math.abs(x) < SLICE_BOUND && Math.abs(y) < SLICE_BOUND);
    assert.ok(Math.abs(z) <= 0.006, `point ${i} |z| <= 0.006`);
    if (i === OUTLIER_INDEX) {
      assert.ok(r < 0.2, "outlier lies near the origin");
    } else {
      assert.ok(r > 0.9 && r < 1.1, `ring point ${i} near unit circle (r = ${r})`);
    }
  }

  // Full 3D affine rank: points 0, 1, 2, 3 have a non-zero signed tetrahedron volume.
  const [p0, p1, p2, p3] = KFOLD_POINTS;
  const ax = p1![0] - p0![0];
  const ay = p1![1] - p0![1];
  const az = p1![2] - p0![2];
  const bx = p2![0] - p0![0];
  const by = p2![1] - p0![1];
  const bz = p2![2] - p0![2];
  const cx = p3![0] - p0![0];
  const cy = p3![1] - p0![1];
  const cz = p3![2] - p0![2];
  const det = ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx);
  assert.ok(Math.abs(det) > 1e-6, "points are not coplanar");

  // Diagram ticks are round (quarter steps), strictly increasing, start at 0, and stay within [0, T_MAX].
  assert.equal(DIAGRAM_TICKS[0], 0);
  assert.ok(DIAGRAM_TICKS[DIAGRAM_TICKS.length - 1]! <= T_MAX);
  for (let i = 0; i < DIAGRAM_TICKS.length; i++) {
    const v = DIAGRAM_TICKS[i]!;
    assert.equal(Math.round(v * 4) / 4, v, `tick ${v} is a round multiple of 0.25`);
    if (i > 0) assert.ok(v > DIAGRAM_TICKS[i - 1]!);
  }
});

test("kFoldRows: returns fresh mutable 3D rows matching KFOLD_POINTS", () => {
  const rows1 = kFoldRows();
  assert.equal(rows1.length, KFOLD_POINTS.length);
  for (let i = 0; i < KFOLD_POINTS.length; i++) {
    assert.deepEqual(rows1[i], [...KFOLD_POINTS[i]!]);
  }
  rows1[0]![0] = 999;
  assert.equal(KFOLD_POINTS[0]![0], 1.0);
  assert.equal(kFoldRows()[0]![0], 1.0);
});

test("linScale: maps domain endpoints to range endpoints, including inverted ranges", () => {
  const sx = linScale(-SLICE_BOUND, SLICE_BOUND, 10, 250);
  assert.equal(sx(-SLICE_BOUND), 10);
  assert.equal(sx(SLICE_BOUND), 250);
  assert.equal(sx(0), 130);

  const sy = linScale(0, DIAGRAM_INF, 228, 22);
  assert.equal(sy(0), 228);
  assert.equal(sy(DIAGRAM_INF), 22);
  assert.ok(Math.abs(sy(DIAGRAM_INF / 2) - 125) < 1e-12);
});

test("pairsOf: groups by dim, sorts longest persistence first, handles empty and edge inputs", () => {
  assert.deepEqual(pairsOf([]), []);
  assert.deepEqual(pairsOf([[], []]), []);

  // Odd trailing element is ignored; infinite death sorts ahead of finite pairs.
  const out = pairsOf([
    new Float64Array([0, 0.2, 0, Infinity, 0.1, 0.5, 99]),
    [0.2, 0.3, 0.05, 0.8, 0.4, 0.4],
  ]);
  assert.deepEqual(out, [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0.1, death: 0.5 },
    { dim: 0, birth: 0, death: 0.2 },
    { dim: 1, birth: 0.05, death: 0.8 },
    { dim: 1, birth: 0.2, death: 0.3 },
    { dim: 1, birth: 0.4, death: 0.4 },
  ]);

  // Equal-persistence ties preserve deterministic ordering without throwing.
  const tied = pairsOf([[0.1, 0.4, 0.2, 0.5]]);
  assert.equal(tied.length, 2);
  assert.ok(Math.abs(tied[0]!.death - tied[0]!.birth - 0.3) < 1e-12);
  assert.ok(Math.abs(tied[1]!.death - tied[1]!.birth - 0.3) < 1e-12);
});

test("kthSquaredDistanceGrid: exact 3D k-th squared distance, sentinel border, ties, monotonicity and empty input", () => {
  // Single point: exact dx^2 + dy^2 + dz^2 at every interior sample, +Infinity on the 1-cell border.
  const single = kthSquaredDistanceGrid([[0, 0, 0.5]], 1, 5, 1);
  const stride = 7;
  assert.equal(single.length, stride * stride);
  for (let i = 0; i < stride; i++) {
    assert.equal(single[i], Infinity);
    assert.equal(single[(stride - 1) * stride + i], Infinity);
    assert.equal(single[i * stride], Infinity);
    assert.equal(single[i * stride + stride - 1], Infinity);
  }
  // Centre cell (ix=2, iy=2) is (x=0, y=0) -> dz^2 = 0.25; corner (ix=0, iy=0) is (-1, -1) -> 2.25.
  assert.ok(Math.abs(single[3 * stride + 3]! - 0.25) < 1e-12);
  assert.ok(Math.abs(single[1 * stride + 1]! - 2.25) < 1e-12);

  // Ties: two equidistant points (-1, 0, 0) and (1, 0, 0) give identical k=1 and k=2 at x = 0.
  const pts: readonly (readonly [number, number, number])[] = [
    [-1, 0, 0],
    [1, 0, 0],
    [0, 2, 0.5],
  ];
  for (const k of [1, 2, 3]) {
    const g = kthSquaredDistanceGrid(pts, k, 5, 1);
    for (let iy = 0; iy < 5; iy++) {
      const y = -1 + iy * 0.5;
      for (let ix = 0; ix < 5; ix++) {
        const x = -1 + ix * 0.5;
        const sorted = pts
          .map(([px, py, pz]) => (x - px) ** 2 + (y - py) ** 2 + pz ** 2)
          .sort((a, b) => a - b);
        assert.ok(Math.abs(g[(iy + 1) * stride + (ix + 1)]! - sorted[k - 1]!) < 1e-12);
      }
    }
  }
  // At (0, 0), k=1 and k=2 both equal 1.
  const tie1 = kthSquaredDistanceGrid(pts, 1, 5, 1)[3 * stride + 3]!;
  const tie2 = kthSquaredDistanceGrid(pts, 2, 5, 1)[3 * stride + 3]!;
  assert.equal(tie1, 1);
  assert.equal(tie2, 1);

  // Edge cases: empty input, k > points.length, k < 1 all yield an all-Infinity grid (no NaN).
  for (const g of [
    kthSquaredDistanceGrid([], 1, 4, 1),
    kthSquaredDistanceGrid([[0, 0, 0]], 2, 4, 1),
    kthSquaredDistanceGrid([[0, 0, 0]], 0, 4, 1),
  ]) {
    assert.equal(g.length, 6 * 6);
    for (const v of g) assert.equal(v, Infinity);
  }

  // Monotonicity in k on KFOLD_POINTS: d_1 <= d_2 <= d_3 <= d_4 everywhere.
  const grids = K_VALUES.map((k) => kthSquaredDistanceGrid(KFOLD_POINTS, k, 11, SLICE_BOUND));
  for (let i = 0; i < grids[0]!.length; i++) {
    for (let j = 1; j < grids.length; j++) {
      assert.ok(grids[j - 1]![i]! <= grids[j]![i]!);
    }
  }
});

test("sublevelContourPath: empty thresholds, circle geometry, saddle cells, all 16 masks and figure slice", () => {
  const sx = linScale(-1, 1, 0, 200);
  const sy = linScale(-1, 1, 200, 0);

  // Threshold <= 0 or NaN returns empty string; threshold below all grid values returns empty string.
  const g1 = kthSquaredDistanceGrid([[0, 0, 0]], 1, 21, 1);
  assert.equal(sublevelContourPath(g1, 0, sx, sy, 21, 1), "");
  assert.equal(sublevelContourPath(g1, -0.5, sx, sy, 21, 1), "");
  assert.equal(sublevelContourPath(g1, Number.NaN, sx, sy, 21, 1), "");
  const shifted = kthSquaredDistanceGrid([[0, 0, 1]], 1, 11, 1);
  assert.equal(sublevelContourPath(shifted, 0.5, sx, sy, 11, 1), "");

  // Single point at origin, squared radius t = 0.25 -> circle of world radius 0.5 (SVG radius 50 around (100, 100)).
  const circlePath = sublevelContourPath(g1, 0.25, sx, sy, 21, 1);
  const circleLoops = parseClosedLoops(circlePath);
  assert.equal(circleLoops.length, 1);
  assert.ok(circleLoops[0]!.length >= 16);
  for (const [cx, cy] of circleLoops[0]!) {
    const r = Math.hypot(cx - 100, cy - 100);
    assert.ok(Math.abs(r - 50) < 2.5, `contour vertex radius ${r} close to 50`);
  }

  // Every mask 1..14 including ambiguous saddle cells (masks 5 and 10, both avg <= t and avg > t) closes cleanly.
  const n = 2;
  const stride = n + 2;
  const synthGrid = (v0: number, v1: number, v2: number, v3: number) => {
    const g = new Float64Array(stride * stride).fill(Infinity);
    g[1 * stride + 1] = v0;
    g[1 * stride + 2] = v1;
    g[2 * stride + 2] = v2;
    g[2 * stride + 1] = v3;
    return g;
  };
  for (let mask = 1; mask <= 14; mask++) {
    const lo = 0.2;
    const hi = 0.9;
    const g = synthGrid(mask & 1 ? lo : hi, mask & 2 ? lo : hi, mask & 4 ? lo : hi, mask & 8 ? lo : hi);
    const p = sublevelContourPath(g, 0.5, sx, sy, n, 1);
    const loops = parseClosedLoops(p);
    assert.ok(loops.length >= 1, `mask ${mask} produces at least one closed loop`);
    for (const loop of loops) {
      for (const [px, py] of loop) assert.ok(Number.isFinite(px) && Number.isFinite(py));
    }
  }
  // Saddle cells with avg <= threshold (0.5) vs avg > threshold (0.5):
  for (const vals of [
    [0.1, 0.6, 0.1, 0.6], // mask 5, avg 0.35 <= 0.5 -> 1 merged loop
    [0.45, 0.9, 0.45, 0.9], // mask 5, avg 0.675 > 0.5 -> 2 separated loops
    [0.6, 0.1, 0.6, 0.1], // mask 10, avg 0.35 <= 0.5 -> 1 merged loop
    [0.9, 0.45, 0.9, 0.45], // mask 10, avg 0.675 > 0.5 -> 2 separated loops
  ] as const) {
    const g = synthGrid(vals[0], vals[1], vals[2], vals[3]);
    const loops = parseClosedLoops(sublevelContourPath(g, 0.5, sx, sy, n, 1));
    const avg = (vals[0] + vals[1] + vals[2] + vals[3]) / 4;
    assert.equal(loops.length, avg <= 0.5 ? 1 : 2);
  }

  // Real figure grid at slider extremes (0 and T_MAX) and DEFAULT_T for every k.
  const fsx = linScale(-SLICE_BOUND, SLICE_BOUND, 10, 250);
  const fsy = linScale(-SLICE_BOUND, SLICE_BOUND, 250, 10);
  for (const k of K_VALUES) {
    const grid = kthSquaredDistanceGrid(KFOLD_POINTS, k, GRID_N, SLICE_BOUND);
    assert.equal(sublevelContourPath(grid, 0, fsx, fsy), "");
    const atDefault = parseClosedLoops(sublevelContourPath(grid, DEFAULT_T, fsx, fsy));
    const atMax = parseClosedLoops(sublevelContourPath(grid, T_MAX, fsx, fsy));
    assert.ok(atDefault.length >= 1, `k=${k} has contour at DEFAULT_T`);
    assert.ok(atMax.length >= 1, `k=${k} has contour at T_MAX`);
    // At k = 2 and t = DEFAULT_T, the ring slice has an inner cavity, so at least 2 closed boundary loops.
    if (k === 2) assert.ok(atDefault.length >= 2, "k=2 at DEFAULT_T has outer and inner ring boundaries");
  }
});

test("fmt3: formats finite numbers, zero, negative zero and Infinity", () => {
  assert.equal(fmt3(0), "0.000");
  assert.equal(fmt3(-0), "0.000");
  assert.equal(fmt3(Infinity), "∞");
  assert.equal(fmt3(0.45), "0.450");
  assert.equal(fmt3(0.318737), "0.319");
  assert.equal(fmt3(-1.23456), "-1.235");
});
