/**
 * Integration test of the Ellipsoid complexes figure: builds its exact 20-point ellipse input via
 * ellipsoid-example.ts, runs @topolab/tda exactly as EllipsoidExample.tsx does, and checks every
 * displayed quantity against independent geometric and algebraic computations.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  bettiNumbers,
  ellipsoidRipsPersistence,
  ellipsoids,
  load,
  pointCloud,
  ripsComplex,
  ripsPersistence,
} from "@topolab/tda";
import {
  AXES_STEP,
  DEFAULT_AXES,
  DEFAULT_SCALE,
  MAX_AXES,
  MIN_AXES,
  NEIGHBORS,
  POINTS_COUNT,
  SCALE_MAX,
  extractPairs,
  extractSimplices,
  fmt,
  longestFinite,
  sampleEllipse,
  type DiagramPair,
  type Simplices2D,
} from "../../src/tda-docs/examples/ellipsoid-example.ts";

await load();

const POINTS = sampleEllipse();
const pc = pointCloud(POINTS);

const ripsC = ripsComplex(pc, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
const ripsD = ripsPersistence(pc, { maxDim: 1 });
const ripsSimplices = extractSimplices(ripsC);
const ripsPairs = extractPairs(ripsD.pairs);

/** Independent Euclidean distance between two 2D points. */
function dist2(a: readonly [number, number], b: readonly [number, number]): number {
  return Math.hypot(a[0] - b[0], a[1] - b[1]);
}

/** Independent local PCA dominant unit eigenvector from the k nearest neighbours (including self). */
function independentLocalPcaFrame0(
  pts: readonly [number, number][],
  index: number,
  k: number,
): [number, number] {
  const origin = pts[index]!;
  const nn = pts
    .map((p, i) => ({ i, d2: (p[0] - origin[0]) ** 2 + (p[1] - origin[1]) ** 2 }))
    .sort((a, b) => a.d2 - b.d2 || a.i - b.i)
    .slice(0, k)
    .map((x) => pts[x.i]!);

  const mx = nn.reduce((s, p) => s + p[0], 0) / k;
  const my = nn.reduce((s, p) => s + p[1], 0) / k;
  let cxx = 0;
  let cxy = 0;
  let cyy = 0;
  for (const [x, y] of nn) {
    const dx = x - mx;
    const dy = y - my;
    cxx += dx * dx;
    cxy += dx * dy;
    cyy += dy * dy;
  }
  // Top eigenvector of symmetric 2x2 matrix [[cxx, cxy], [cxy, cyy]]
  const trace = cxx + cyy;
  const diff = cxx - cyy;
  const disc = Math.hypot(diff, 2 * cxy);
  const lambdaMax = 0.5 * (trace + disc);
  let vx: number;
  let vy: number;
  if (Math.abs(cxy) > 1e-14) {
    vx = lambdaMax - cyy;
    vy = cxy;
  } else if (cxx >= cyy) {
    vx = 1;
    vy = 0;
  } else {
    vx = 0;
    vy = 1;
  }
  const norm = Math.hypot(vx, vy);
  return [vx / norm, vy / norm];
}

/**
 * Independent pairwise ellipsoid touch filtration `f = 2r` via convex duality.
 * For E_i(r) = { x : (x - c_i)^T A_i (x - c_i) <= r^2 } with A_i^{-1} = F_i^T diag(s_0^2, s_1^2) F_i,
 * the minimal touch radius squared is max_{t in (0, 1)} d^T (A_i^{-1}/t + A_j^{-1}/(1-t))^{-1} d,
 * where d = c_j - c_i. The dual objective is strictly concave on (0, 1).
 */
function independentTouchEdgeLength(
  ci: readonly [number, number],
  fi: readonly [readonly [number, number], readonly [number, number]],
  si: readonly [number, number],
  cj: readonly [number, number],
  fj: readonly [readonly [number, number], readonly [number, number]],
  sj: readonly [number, number],
): { f: number; xStar: [number, number] } {
  // Inverse quadratic form S = F^T diag(s0^2, s1^2) F (symmetric 2x2: [s00, s01, s11])
  const invMat = (
    f: readonly [readonly [number, number], readonly [number, number]],
    s: readonly [number, number],
  ): [number, number, number] => {
    const a0 = s[0] * s[0];
    const a1 = s[1] * s[1];
    return [
      a0 * f[0][0] * f[0][0] + a1 * f[1][0] * f[1][0],
      a0 * f[0][0] * f[0][1] + a1 * f[1][0] * f[1][1],
      a0 * f[0][1] * f[0][1] + a1 * f[1][1] * f[1][1],
    ];
  };
  const Si = invMat(fi, si);
  const Sj = invMat(fj, sj);
  const dx = cj[0] - ci[0];
  const dy = cj[1] - ci[1];

  // For any t in (0, 1), x(t) minimizes t*Q_i(x) + (1-t)*Q_j(x); by the envelope theorem,
  // g'(t) = Q_i(x(t)) - Q_j(x(t)), which is strictly decreasing from > 0 near 0 to < 0 near 1.
  const pointAt = (t: number): [number, number] => {
    const m00 = Si[0] / t + Sj[0] / (1 - t);
    const m01 = Si[1] / t + Sj[1] / (1 - t);
    const m11 = Si[2] / t + Sj[2] / (1 - t);
    const det = m00 * m11 - m01 * m01;
    const vx = (m11 * dx - m01 * dy) / det;
    const vy = (-m01 * dx + m00 * dy) / det;
    return [ci[0] + (Si[0] * vx + Si[1] * vy) / t, ci[1] + (Si[1] * vx + Si[2] * vy) / t];
  };

  let lo = 1e-12;
  let hi = 1 - 1e-12;
  for (let iter = 0; iter < 70; iter++) {
    const mid = 0.5 * (lo + hi);
    const xm = pointAt(mid);
    const ni = ellipsoidNorm(xm, ci, fi, si);
    const nj = ellipsoidNorm(xm, cj, fj, sj);
    if (ni > nj) lo = mid;
    else hi = mid;
  }
  const tStar = 0.5 * (lo + hi);
  const xStar = pointAt(tStar);
  const rExact = 0.5 * (ellipsoidNorm(xStar, ci, fi, si) + ellipsoidNorm(xStar, cj, fj, sj));
  return { f: 2 * rExact, xStar };
}

/** Ellipsoid quadratic norm ||x - c||_A at unit scale. */
function ellipsoidNorm(
  x: readonly [number, number],
  c: readonly [number, number],
  f: readonly [readonly [number, number], readonly [number, number]],
  s: readonly [number, number],
): number {
  const ux = x[0] - c[0];
  const uy = x[1] - c[1];
  const p0 = (f[0][0] * ux + f[0][1] * uy) / s[0];
  const p1 = (f[1][0] * ux + f[1][1] * uy) / s[1];
  return Math.hypot(p0, p1);
}

/** Independent Betti count directly from diagram pairs: count with birth <= t < death. */
function bettiFromPairs(pairs: readonly DiagramPair[], t: number): [number, number] {
  let b0 = 0;
  let b1 = 0;
  for (const p of pairs) {
    if (p.birth <= t && t < p.death) {
      if (p.dim === 0) b0++;
      else if (p.dim === 1) b1++;
    }
  }
  return [b0, b1];
}

/**
 * Independent simplicial homology Betti numbers (β0, β1) over Z/2 for the 2-skeleton at scale t:
 * - β0 via union-find over active edges;
 * - β1 = |E| - (|V| - β0) - rank_{Z/2}(∂_2), where ∂_2 maps each active triangle to its 3 boundary edges.
 */
function bettiFromComplexZ2(numVertices: number, simplices: Simplices2D, t: number): [number, number] {
  const parent = Array.from({ length: numVertices }, (_, i) => i);
  const find = (x: number): number => {
    while (parent[x] !== x) {
      parent[x] = parent[parent[x]!]!;
      x = parent[x]!;
    }
    return x;
  };
  let components = numVertices;
  const edgeIndex = new Map<string, number>();
  let edgeCount = 0;
  const key = (u: number, v: number) => (u < v ? `${u},${v}` : `${v},${u}`);

  for (const e of simplices.edges) {
    if (e.f > t) continue;
    edgeIndex.set(key(e.u, e.v), edgeCount++);
    const ru = find(e.u);
    const rv = find(e.v);
    if (ru !== rv) {
      parent[ru] = rv;
      components--;
    }
  }

  // GF(2) Gaussian elimination on boundary rows of active triangles using BigInt bitsets
  const basis = new Map<number, bigint>();
  for (const tri of simplices.triangles) {
    if (tri.f > t) continue;
    const e0 = edgeIndex.get(key(tri.a, tri.b));
    const e1 = edgeIndex.get(key(tri.a, tri.c));
    const e2 = edgeIndex.get(key(tri.b, tri.c));
    assert.ok(e0 !== undefined && e1 !== undefined && e2 !== undefined, "triangle missing boundary edge");
    let row = (1n << BigInt(e0)) ^ (1n << BigInt(e1)) ^ (1n << BigInt(e2));
    while (row !== 0n) {
      const pivot = row.toString(2).length - 1;
      const existing = basis.get(pivot);
      if (existing === undefined) {
        basis.set(pivot, row);
        break;
      }
      row ^= existing;
    }
  }

  const rankD1 = numVertices - components;
  const rankD2 = basis.size;
  const b1 = edgeCount - rankD1 - rankD2;
  return [components, b1];
}

test("Rips baseline: complete 2-skeleton with exact Euclidean edge lengths and flag triangle values", () => {
  const expectedEdges = (POINTS_COUNT * (POINTS_COUNT - 1)) / 2;
  const expectedTriangles = (POINTS_COUNT * (POINTS_COUNT - 1) * (POINTS_COUNT - 2)) / 6;
  assert.equal(ripsSimplices.edges.length, expectedEdges);
  assert.equal(ripsSimplices.triangles.length, expectedTriangles);
  assert.equal(ripsC.filtrations.length, POINTS_COUNT + expectedEdges + expectedTriangles);

  const edgeMap = new Map<string, number>();
  for (const e of ripsSimplices.edges) {
    const d = dist2(POINTS[e.u]!, POINTS[e.v]!);
    assert.ok(Math.abs(e.f - d) < 1e-12, `edge (${e.u}, ${e.v}): ${e.f} vs ${d}`);
    edgeMap.set(`${Math.min(e.u, e.v)},${Math.max(e.u, e.v)}`, e.f);
  }
  for (const t of ripsSimplices.triangles) {
    const dab = edgeMap.get(`${Math.min(t.a, t.b)},${Math.max(t.a, t.b)}`)!;
    const dac = edgeMap.get(`${Math.min(t.a, t.c)},${Math.max(t.a, t.c)}`)!;
    const dbc = edgeMap.get(`${Math.min(t.b, t.c)},${Math.max(t.b, t.c)}`)!;
    assert.ok(Math.abs(t.f - Math.max(dab, dac, dbc)) < 1e-12);
  }
});

test("fitted ellipsoids match independent 5-NN local PCA frames and semi-axes [1, 1/q]", () => {
  for (const q of [MIN_AXES, DEFAULT_AXES, MAX_AXES]) {
    const fitted = ellipsoids(pc, { neighbors: NEIGHBORS, axes: q });
    assert.equal(fitted.length, POINTS_COUNT);
    for (let i = 0; i < POINTS_COUNT; i++) {
      const el = fitted[i]!;
      assert.deepEqual(Array.from(el.center), POINTS[i]);
      assert.ok(Math.abs(el.semiAxes[0]! - 1) < 1e-12);
      assert.ok(Math.abs(el.semiAxes[1]! - 1 / q) < 1e-12);

      // Orthonormality of frame
      const f0: [number, number] = [el.frame[0]![0]!, el.frame[0]![1]!];
      const f1: [number, number] = [el.frame[1]![0]!, el.frame[1]![1]!];
      assert.ok(Math.abs(Math.hypot(f0[0], f0[1]) - 1) < 1e-12);
      assert.ok(Math.abs(Math.hypot(f1[0], f1[1]) - 1) < 1e-12);
      assert.ok(Math.abs(f0[0] * f1[0] + f0[1] * f1[1]) < 1e-12);

      // Dominant tangent vector matches independent local PCA up to sign
      const expected = independentLocalPcaFrame0(POINTS, i, NEIGHBORS);
      const cosAngle = Math.abs(f0[0] * expected[0] + f0[1] * expected[1]);
      assert.ok(Math.abs(cosAngle - 1) < 1e-10, `point ${i} q=${q}: |dot| = ${cosAngle}`);
    }
  }
});

test("ellipsoid Rips edges match independent convex-duality touch radius and triangles obey flag rule", () => {
  for (const q of [MIN_AXES, DEFAULT_AXES, MAX_AXES]) {
    const fitted = ellipsoids(pc, { neighbors: NEIGHBORS, axes: q });
    const er = ellipsoidRipsPersistence(pc, {
      neighbors: NEIGHBORS,
      axes: q,
      maxSimplexDim: 2,
      complex: true,
    });
    const simplices = extractSimplices(er.complex!);
    assert.equal(er.complex!.filtrations.length, 1350);
    assert.equal(simplices.edges.length, 190);
    assert.equal(simplices.triangles.length, 1140);

    const edgeMap = new Map<string, number>();
    for (const e of simplices.edges) {
      const ei = fitted[e.u]!;
      const ej = fitted[e.v]!;
      const ci: [number, number] = [ei.center[0]!, ei.center[1]!];
      const cj: [number, number] = [ej.center[0]!, ej.center[1]!];
      const fi: [[number, number], [number, number]] = [
        [ei.frame[0]![0]!, ei.frame[0]![1]!],
        [ei.frame[1]![0]!, ei.frame[1]![1]!],
      ];
      const fj: [[number, number], [number, number]] = [
        [ej.frame[0]![0]!, ej.frame[0]![1]!],
        [ej.frame[1]![0]!, ej.frame[1]![1]!],
      ];
      const si: [number, number] = [ei.semiAxes[0]!, ei.semiAxes[1]!];
      const sj: [number, number] = [ej.semiAxes[0]!, ej.semiAxes[1]!];

      const { f: expectedF, xStar } = independentTouchEdgeLength(ci, fi, si, cj, fj, sj);
      // The ellipsoid Rips pairwise solver certifies a 1e-6 relative tolerance on r* (f = 2 r*).
      const relErr = Math.abs(e.f - expectedF) / Math.max(expectedF, 1);
      assert.ok(relErr <= 1e-6, `q=${q} edge (${e.u},${e.v}): ${e.f} vs ${expectedF} (rel ${relErr})`);

      // Primal certificate: touching point x* lies on both ellipsoid boundaries at radius expectedF / 2
      const rExact = expectedF / 2;
      assert.ok(Math.abs(ellipsoidNorm(xStar, ci, fi, si) - rExact) < 1e-8);
      assert.ok(Math.abs(ellipsoidNorm(xStar, cj, fj, sj) - rExact) < 1e-8);

      edgeMap.set(`${Math.min(e.u, e.v)},${Math.max(e.u, e.v)}`, e.f);
    }

    for (const t of simplices.triangles) {
      const fab = edgeMap.get(`${Math.min(t.a, t.b)},${Math.max(t.a, t.b)}`)!;
      const fac = edgeMap.get(`${Math.min(t.a, t.c)},${Math.max(t.a, t.c)}`)!;
      const fbc = edgeMap.get(`${Math.min(t.b, t.c)},${Math.max(t.b, t.c)}`)!;
      assert.ok(Math.abs(t.f - Math.max(fab, fac, fbc)) < 1e-12);
    }
  }
});

test("Betti numbers match both diagram pair counts and independent Z/2 simplicial homology", () => {
  const scales = [0, 0.5, 1.0, DEFAULT_SCALE, 2.5, 3.5, SCALE_MAX];

  for (const t of scales) {
    const pkgRips = Array.from(bettiNumbers(ripsD, t));
    assert.deepEqual(pkgRips.slice(0, 2), bettiFromPairs(ripsPairs, t), `Rips pairs at t=${t}`);
    assert.deepEqual(
      pkgRips.slice(0, 2),
      bettiFromComplexZ2(POINTS_COUNT, ripsSimplices, t),
      `Rips Z/2 homology at t=${t}`,
    );
  }

  for (const q of [MIN_AXES, DEFAULT_AXES, MAX_AXES]) {
    const er = ellipsoidRipsPersistence(pc, {
      neighbors: NEIGHBORS,
      axes: q,
      maxSimplexDim: 2,
      complex: true,
    });
    const erPairs = extractPairs(er.pairs);
    const erSimplices = extractSimplices(er.complex!);
    for (const t of scales) {
      const pkg = Array.from(bettiNumbers(er, t));
      assert.deepEqual(pkg.slice(0, 2), bettiFromPairs(erPairs, t), `Ellipsoid q=${q} pairs at t=${t}`);
      assert.deepEqual(
        pkg.slice(0, 2),
        bettiFromComplexZ2(POINTS_COUNT, erSimplices, t),
        `Ellipsoid q=${q} Z/2 homology at t=${t}`,
      );
    }
  }
});

test("axes = 1 reproduces the isotropic Rips diagram pair for pair", () => {
  const er1 = ellipsoidRipsPersistence(pc, {
    neighbors: NEIGHBORS,
    axes: MIN_AXES,
    maxSimplexDim: 2,
    complex: true,
  });
  const er1Pairs = extractPairs(er1.pairs);
  assert.equal(er1Pairs.length, ripsPairs.length);
  for (let i = 0; i < ripsPairs.length; i++) {
    assert.equal(er1Pairs[i]!.dim, ripsPairs[i]!.dim);
    assert.ok(Math.abs(er1Pairs[i]!.birth - ripsPairs[i]!.birth) < 1e-10);
    if (ripsPairs[i]!.death === Infinity) {
      assert.equal(er1Pairs[i]!.death, Infinity);
    } else {
      assert.ok(Math.abs(er1Pairs[i]!.death - ripsPairs[i]!.death) < 1e-10);
    }
  }
});

test("the figure's story and displayed readouts across all slider states", () => {
  const ripsH1 = longestFinite(ripsPairs, 1);
  assert.ok(ripsH1 !== null);
  assert.equal(fmt(ripsH1.birth), "0.619");
  assert.equal(fmt(ripsH1.death), "1.499");
  assert.equal(fmt(ripsH1.death - ripsH1.birth), "0.880");

  assert.equal(ripsPairs.filter((p) => p.dim === 0).length, POINTS_COUNT);
  assert.equal(ripsPairs.filter((p) => p.dim === 1).length, 4);

  // Default state (axes = 2, scale = 1.6): Rips loop already dead, ellipsoid loop still alive
  const erDefault = ellipsoidRipsPersistence(pc, {
    neighbors: NEIGHBORS,
    axes: DEFAULT_AXES,
    maxSimplexDim: 2,
    complex: true,
  });
  const erDefaultPairs = extractPairs(erDefault.pairs);
  assert.equal(erDefaultPairs.filter((p) => p.dim === 0).length, POINTS_COUNT);
  assert.equal(erDefaultPairs.filter((p) => p.dim === 1).length, 1);
  const defaultH1 = longestFinite(erDefaultPairs, 1);
  assert.ok(defaultH1 !== null);
  assert.equal(fmt(defaultH1.birth), "0.620");
  assert.equal(fmt(defaultH1.death), "2.800");
  assert.equal(fmt(defaultH1.death - defaultH1.birth), "2.180");

  assert.ok(ripsH1.death < DEFAULT_SCALE, "Rips loop destroyed before default scale 1.6");
  assert.ok(
    defaultH1.birth <= DEFAULT_SCALE && DEFAULT_SCALE < defaultH1.death,
    "Ellipsoid loop alive at 1.6",
  );
  assert.ok(defaultH1.death - defaultH1.birth > ripsH1.death - ripsH1.birth);

  assert.deepEqual(Array.from(bettiNumbers(ripsD, DEFAULT_SCALE)).slice(0, 2), [1, 0]);
  assert.deepEqual(Array.from(bettiNumbers(erDefault, DEFAULT_SCALE)).slice(0, 2), [1, 1]);

  // Slider extremes at default axes: scale = 0 -> 20 components, scale = 1.0 -> both have loop, scale = 4.2 -> both dead
  assert.deepEqual(Array.from(bettiNumbers(ripsD, 0)).slice(0, 2), [20, 0]);
  assert.deepEqual(Array.from(bettiNumbers(erDefault, 0)).slice(0, 2), [20, 0]);
  assert.deepEqual(Array.from(bettiNumbers(ripsD, 1.0)).slice(0, 2), [1, 1]);
  assert.deepEqual(Array.from(bettiNumbers(erDefault, 1.0)).slice(0, 2), [1, 1]);
  assert.deepEqual(Array.from(bettiNumbers(ripsD, SCALE_MAX)).slice(0, 2), [1, 0]);
  assert.deepEqual(Array.from(bettiNumbers(erDefault, SCALE_MAX)).slice(0, 2), [1, 0]);

  // Across every step of the axes slider from 1 to 3, H1 death and persistence grow monotonically
  let prevDeath = -Infinity;
  let prevPers = -Infinity;
  const steps = Math.round((MAX_AXES - MIN_AXES) / AXES_STEP);
  for (let s = 0; s <= steps; s++) {
    const q = MIN_AXES + s * AXES_STEP;
    const er = ellipsoidRipsPersistence(pc, {
      neighbors: NEIGHBORS,
      axes: q,
      maxSimplexDim: 2,
      complex: true,
    });
    const h1 = longestFinite(extractPairs(er.pairs), 1);
    assert.ok(h1 !== null, `axes = ${q} has a finite H1 class`);
    assert.ok(h1.death > prevDeath, `H1 death increases at axes = ${q}`);
    assert.ok(h1.death - h1.birth > prevPers, `H1 persistence increases at axes = ${q}`);
    prevDeath = h1.death;
    prevPers = h1.death - h1.birth;
    if (q === MAX_AXES) {
      assert.equal(fmt(h1.birth), "0.620");
      assert.equal(fmt(h1.death), "3.947");
      assert.equal(fmt(h1.death - h1.birth), "3.327");
    }
  }
});
