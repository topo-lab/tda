/**
 * Integration test of the Wing complex figure: builds its exact 24-point non-convex bean input via
 * wing-example.ts, runs @topolab/tda exactly as WingExample.tsx does, and checks every displayed
 * quantity against independent geometric and algebraic computations.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { bettiNumbers, load, pointCloud, wingComplex, wingPersistence, wings } from "@topolab/tda";
import {
  DEFAULT_EPS,
  DEFAULT_THETA_DEG,
  EPS_MAX,
  MAX_THETA_DEG,
  MIN_THETA_DEG,
  NORMALS_K,
  POINTS_COUNT,
  SPINE_RATIO,
  countSimplicesAt,
  curvatureSummary,
  degToRad,
  extractPairs,
  extractSimplices,
  fmt,
  longestFinite,
  sampleBean,
  type DiagramPair,
  type Simplices2D,
} from "../../src/tda-docs/examples/wing-example.ts";

await load();

const POINTS = sampleBean();
const pc = pointCloud(POINTS);

type Pt = readonly [number, number];

/** Independent 3x3 linear solve by Gaussian elimination with partial pivoting. */
function solve3(A: number[][], b: number[]): [number, number, number] {
  const M = A.map((row, i) => [...row, b[i]!]);
  for (let col = 0; col < 3; col++) {
    let pivot = col;
    for (let r = col + 1; r < 3; r++) {
      if (Math.abs(M[r]![col]!) > Math.abs(M[pivot]![col]!)) pivot = r;
    }
    [M[col], M[pivot]] = [M[pivot]!, M[col]!];
    const div = M[col]![col]!;
    for (let j = col; j < 4; j++) M[col]![j]! /= div;
    for (let r = 0; r < 3; r++) {
      if (r === col) continue;
      const factor = M[r]![col]!;
      for (let j = col; j < 4; j++) M[r]![j]! -= factor * M[col]![j]!;
    }
  }
  return [M[0]![3]!, M[1]![3]!, M[2]![3]!];
}

/**
 * Independent Kåsa osculating-circle fit on a point's k nearest neighbours (excluding self) plus
 * the point itself, minimizing sum_i (2 cx x_i + 2 cy y_i + c - (x_i^2 + y_i^2))^2.
 */
function independentOsculatingFit(pts: readonly Pt[], index: number, k: number) {
  const p0 = pts[index]!;
  const others = pts
    .map((p, i) => ({ i, d2: (p[0] - p0[0]) ** 2 + (p[1] - p0[1]) ** 2 }))
    .filter((x) => x.i !== index)
    .sort((a, b) => a.d2 - b.d2 || a.i - b.i)
    .slice(0, k);

  const neighborhoodScale = others.reduce((s, x) => s + Math.sqrt(x.d2), 0) / k;
  const sample: Pt[] = [p0, ...others.map((x) => pts[x.i]!)];

  // Shift coordinates to p0 for numerical stability: fit 2 a u + 2 b v + c = u^2 + v^2
  const A = [
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
  ];
  const rhs = [0, 0, 0];
  for (const p of sample) {
    const u = p[0] - p0[0];
    const v = p[1] - p0[1];
    const r2 = u * u + v * v;
    const row = [2 * u, 2 * v, 1];
    for (let i = 0; i < 3; i++) {
      rhs[i]! += row[i]! * r2;
      for (let j = 0; j < 3; j++) A[i]![j]! += row[i]! * row[j]!;
    }
  }
  const [a, b, c] = solve3(A, rhs);
  const radius = Math.sqrt(a * a + b * b + c);
  // Outward unit normal from osculating centre (p0 + (a, b)) through p0 is -(a, b) / ||(a, b)||
  const distToCenter = Math.hypot(a, b);
  const normal: [number, number] = [-a / distToCenter, -b / distToCenter];
  return { radius, normal, neighborhoodScale };
}

/** 2D cross product (b - a) x (c - a). */
function orient(a: Pt, b: Pt, c: Pt): number {
  return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
}

function onSegment(a: Pt, b: Pt, p: Pt, eps = 1e-12): boolean {
  return (
    Math.abs(orient(a, b, p)) <= eps &&
    p[0] >= Math.min(a[0], b[0]) - eps &&
    p[0] <= Math.max(a[0], b[0]) + eps &&
    p[1] >= Math.min(a[1], b[1]) - eps &&
    p[1] <= Math.max(a[1], b[1]) + eps
  );
}

/** Closed-segment intersection predicate (including endpoint touches and collinear overlaps). */
function segmentsIntersect(a: Pt, b: Pt, c: Pt, d: Pt): boolean {
  const o1 = orient(a, b, c);
  const o2 = orient(a, b, d);
  const o3 = orient(c, d, a);
  const o4 = orient(c, d, b);
  if (((o1 > 0 && o2 < 0) || (o1 < 0 && o2 > 0)) && ((o3 > 0 && o4 < 0) || (o3 < 0 && o4 > 0))) {
    return true;
  }
  return onSegment(a, b, c) || onSegment(a, b, d) || onSegment(c, d, a) || onSegment(c, d, b);
}

/** Point-in-simple-polygon test (boundary inclusive, ray casting for interior). */
function pointInPolygon(p: Pt, poly: readonly Pt[]): boolean {
  let inside = false;
  const n = poly.length;
  for (let i = 0, j = n - 1; i < n; j = i++) {
    const a = poly[j]!;
    const b = poly[i]!;
    if (onSegment(a, b, p)) return true;
    const straddles = a[1] > p[1] !== b[1] > p[1];
    if (straddles) {
      const xCross = a[0] + ((p[1] - a[1]) * (b[0] - a[0])) / (b[1] - a[1]);
      if (p[0] < xCross) inside = !inside;
    }
  }
  return inside;
}

/** Independent simple-polygon intersection test (edge-edge intersection or containment). */
function polygonsIntersect(P: readonly Pt[], Q: readonly Pt[]): boolean {
  for (let i = 0; i < P.length; i++) {
    const a = P[i]!;
    const b = P[(i + 1) % P.length]!;
    for (let j = 0; j < Q.length; j++) {
      const c = Q[j]!;
      const d = Q[(j + 1) % Q.length]!;
      if (segmentsIntersect(a, b, c, d)) return true;
    }
  }
  for (const v of P) if (pointInPolygon(v, Q)) return true;
  for (const v of Q) if (pointInPolygon(v, P)) return true;
  return false;
}

/** Independent Betti count directly from diagram pairs: count with birth <= eps < death. */
function bettiFromPairs(pairs: readonly DiagramPair[], eps: number): [number, number] {
  let b0 = 0;
  let b1 = 0;
  for (const p of pairs) {
    if (p.birth <= eps && eps < p.death) {
      if (p.dim === 0) b0++;
      else if (p.dim === 1) b1++;
    }
  }
  return [b0, b1];
}

/** Independent Z/2 simplicial homology (β0, β1) of the 2-skeleton at scale eps. */
function bettiFromComplexZ2(numVertices: number, simplices: Simplices2D, eps: number): [number, number] {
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
    if (e.f > eps) continue;
    edgeIndex.set(key(e.u, e.v), edgeCount++);
    const ru = find(e.u);
    const rv = find(e.v);
    if (ru !== rv) {
      parent[ru] = rv;
      components--;
    }
  }

  const basis = new Map<number, bigint>();
  for (const tri of simplices.triangles) {
    if (tri.f > eps) continue;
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
  return [components, edgeCount - rankD1 - rankD2];
}

test("fitted wings match independent Kåsa osculating-circle normals, curvature radii, and hexagon geometry", () => {
  for (const deg of [MIN_THETA_DEG, 45, DEFAULT_THETA_DEG, MAX_THETA_DEG]) {
    const theta = degToRad(deg);
    const fitted = wings(pc, { q: SPINE_RATIO, theta, normals: NORMALS_K });
    assert.equal(fitted.length, POINTS_COUNT);

    for (let i = 0; i < POINTS_COUNT; i++) {
      const w = fitted[i]!;
      assert.deepEqual(Array.from(w.point), POINTS[i]);
      assert.equal(w.normalSource, "osculating");

      // Unit normal
      const nx = w.normal[0]!;
      const ny = w.normal[1]!;
      assert.ok(Math.abs(Math.hypot(nx, ny) - 1) < 1e-12);

      // Compare against independent Kåsa circle fit
      const ind = independentOsculatingFit(POINTS, i, NORMALS_K);
      assert.ok(
        Math.abs(w.neighborhoodScale - ind.neighborhoodScale) < 1e-12,
        `point ${i} neighborhoodScale`,
      );
      assert.ok(Math.abs(w.curvatureRadius - ind.radius) < 1e-10, `point ${i} curvatureRadius`);
      assert.ok(
        Math.abs(nx - ind.normal[0]) < 1e-10 && Math.abs(ny - ind.normal[1]) < 1e-10,
        `point ${i} normal`,
      );

      // Concave hexagon outline [A, B, C, D, C', B']: symmetric across normal axis, spine length 2*q
      assert.equal(w.outline.length, 6);
      const tx = -ny;
      const ty = nx;
      const proj = (v: readonly number[]) => ({
        along: v[0]! * nx + v[1]! * ny,
        perp: v[0]! * tx + v[1]! * ty,
      });
      const [A, B, C, D, Cp, Bp] = w.outline.map(proj);
      // Spine endpoints A and D lie on the normal axis with length 2*q
      assert.ok(Math.abs(A!.perp) < 1e-12 && Math.abs(D!.perp) < 1e-12);
      assert.ok(Math.abs(Math.abs(A!.along - D!.along) - 2 * SPINE_RATIO) < 1e-12);
      // Mirror symmetry across normal axis: B <-> B' and C <-> C'
      assert.ok(Math.abs(B!.along - Bp!.along) < 1e-12 && Math.abs(B!.perp + Bp!.perp) < 1e-12);
      assert.ok(Math.abs(C!.along - Cp!.along) < 1e-12 && Math.abs(C!.perp + Cp!.perp) < 1e-12);
    }

    // Story check: normals point outward on the convex lobes and flip across the upper indentation
    // Right convex lobe (1.7, 0.45): outward (+x, +y)
    assert.ok(fitted[0]!.normal[0]! > 0.5 && fitted[0]!.normal[1]! > 0);
    // Left convex lobe (-1.7, 0.45): outward (-x, +y)
    assert.ok(fitted[12]!.normal[0]! < -0.5 && fitted[12]!.normal[1]! > 0);
    // Bottom convex curve (0, -1.4): outward (0, -1)
    assert.ok(Math.abs(fitted[18]!.normal[0]!) < 1e-12 && fitted[18]!.normal[1]! < -0.99);
    // Top concave dimple (0, 0.5): curvature reverses, so normal flips downward (0, -1)
    assert.ok(Math.abs(fitted[6]!.normal[0]!) < 1e-12 && fitted[6]!.normal[1]! < -0.99);
  }
});

test("every wing edge filtration matches independent 2D polygon intersection and triangles obey flag rule", () => {
  for (const deg of [MIN_THETA_DEG, 45, DEFAULT_THETA_DEG, MAX_THETA_DEG]) {
    const theta = degToRad(deg);
    const fitted = wings(pc, { q: SPINE_RATIO, theta, normals: NORMALS_K });
    const wp = wingPersistence(pc, {
      q: SPINE_RATIO,
      theta,
      normals: NORMALS_K,
      maxSimplexDim: 2,
      complex: true,
    });
    const simplices = extractSimplices(wp.complex!);
    assert.equal(wp.complex!.filtrations.length, 2324);
    assert.equal(simplices.edges.length, 276);
    assert.equal(simplices.triangles.length, 2024);

    const wingPolyAt = (idx: number, eps: number): Pt[] => {
      const w = fitted[idx]!;
      return w.outline.map((v) => [w.point[0]! + eps * v[0]!, w.point[1]! + eps * v[1]!]);
    };

    const edgeMap = new Map<string, number>();
    for (const e of simplices.edges) {
      assert.ok(e.f > 0, `edge (${e.u},${e.v}) has positive birth`);
      const before = e.f * (1 - 1e-6);
      const after = e.f * (1 + 1e-6);
      assert.equal(
        polygonsIntersect(wingPolyAt(e.u, before), wingPolyAt(e.v, before)),
        false,
        `theta=${deg} edge (${e.u},${e.v}) must be disjoint at ${before}`,
      );
      assert.equal(
        polygonsIntersect(wingPolyAt(e.u, after), wingPolyAt(e.v, after)),
        true,
        `theta=${deg} edge (${e.u},${e.v}) must intersect at ${after}`,
      );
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

test("feeding estimated normals back into wingComplex reproduces the complex bit for bit", () => {
  const theta = degToRad(DEFAULT_THETA_DEG);
  const fitted = wings(pc, { q: SPINE_RATIO, theta, normals: NORMALS_K });
  const a = wingComplex(pc, { q: SPINE_RATIO, theta, normals: NORMALS_K, maxSimplexDim: 2 });
  const b = wingComplex(pc, {
    q: SPINE_RATIO,
    theta,
    normals: fitted.flatMap((w) => Array.from(w.normal)),
    maxSimplexDim: 2,
  });
  assert.equal(a.filtrations.length, b.filtrations.length);
  assert.ok(a.filtrations.every((f, i) => Object.is(f, b.filtrations[i])));
  assert.ok(a.vertices.every((v, i) => v === b.vertices[i]));
});

test("Betti numbers match both diagram pair counts and independent Z/2 simplicial homology", () => {
  const epsilons = [0, 0.2, DEFAULT_EPS, 0.8, 1.2, 1.4, EPS_MAX];

  for (const deg of [MIN_THETA_DEG, 45, DEFAULT_THETA_DEG, MAX_THETA_DEG]) {
    const theta = degToRad(deg);
    const wp = wingPersistence(pc, {
      q: SPINE_RATIO,
      theta,
      normals: NORMALS_K,
      maxSimplexDim: 2,
      complex: true,
    });
    const pairs = extractPairs(wp.pairs);
    const simplices = extractSimplices(wp.complex!);

    for (const eps of epsilons) {
      const pkg = Array.from(bettiNumbers(wp, eps));
      assert.deepEqual(pkg.slice(0, 2), bettiFromPairs(pairs, eps), `theta=${deg} pairs at eps=${eps}`);
      assert.deepEqual(
        pkg.slice(0, 2),
        bettiFromComplexZ2(POINTS_COUNT, simplices, eps),
        `theta=${deg} Z/2 homology at eps=${eps}`,
      );
    }
  }
});

test("the figure's story and displayed readouts across all slider states", () => {
  const runState = (deg: number) => {
    const theta = degToRad(deg);
    const fitted = wings(pc, { q: SPINE_RATIO, theta, normals: NORMALS_K }).map((w) => ({
      point: [w.point[0]!, w.point[1]!] as [number, number],
      normal: [w.normal[0]!, w.normal[1]!] as [number, number],
      normalSource: w.normalSource,
      curvatureRadius: w.curvatureRadius,
      neighborhoodScale: w.neighborhoodScale,
      outline: w.outline.map((v) => [v[0]!, v[1]!] as [number, number]),
    }));
    const wp = wingPersistence(pc, {
      q: SPINE_RATIO,
      theta,
      normals: NORMALS_K,
      maxSimplexDim: 2,
      complex: true,
    });
    const simplices = extractSimplices(wp.complex!);
    const pairs = extractPairs(wp.pairs);
    return {
      wings: fitted,
      wp,
      simplices,
      pairs,
      mainH1: longestFinite(pairs, 1),
      curvature: curvatureSummary(fitted),
    };
  };

  // Default state: theta = 60 deg, eps = 0.40
  const def = runState(DEFAULT_THETA_DEG);
  assert.ok(def.mainH1 !== null);
  assert.equal(def.pairs.filter((p) => p.dim === 0).length, POINTS_COUNT);
  assert.equal(def.pairs.filter((p) => p.dim === 1).length, 1);
  assert.equal(fmt(def.mainH1.birth), "0.279");
  assert.equal(fmt(def.mainH1.death), "1.190");
  assert.equal(fmt(def.mainH1.death - def.mainH1.birth), "0.910");
  assert.deepEqual(def.curvature.sources, { osculating: 24 });
  assert.equal(fmt(def.curvature.minRadius, 2), "0.50");
  assert.equal(fmt(def.curvature.maxRadius, 2), "4.32");

  // Story at default theta = 60 deg:
  // eps = 0 -> 24 isolated points; eps = 0.4 -> loop bridged; eps = 1.4 / 1.6 -> interior filled
  assert.deepEqual(countSimplicesAt(def.simplices, 0), { edges: 0, triangles: 0 });
  assert.deepEqual(Array.from(bettiNumbers(def.wp, 0)).slice(0, 2), [24, 0]);

  assert.deepEqual(countSimplicesAt(def.simplices, DEFAULT_EPS), { edges: 40, triangles: 24 });
  assert.deepEqual(Array.from(bettiNumbers(def.wp, DEFAULT_EPS)).slice(0, 2), [1, 1]);

  assert.deepEqual(countSimplicesAt(def.simplices, 1.4), { edges: 181, triangles: 612 });
  assert.deepEqual(Array.from(bettiNumbers(def.wp, 1.4)).slice(0, 2), [1, 0]);

  assert.deepEqual(Array.from(bettiNumbers(def.wp, EPS_MAX)).slice(0, 2), [1, 0]);

  // Wing angle slider positions: 35 (min), 45, 90 (max)
  const s35 = runState(MIN_THETA_DEG);
  assert.ok(s35.mainH1 !== null);
  assert.equal(fmt(s35.mainH1.birth), "0.717");
  assert.equal(fmt(s35.mainH1.death), "1.187");
  assert.equal(fmt(s35.mainH1.death - s35.mainH1.birth), "0.470");
  assert.deepEqual(countSimplicesAt(s35.simplices, DEFAULT_EPS), { edges: 38, triangles: 28 });
  assert.deepEqual(Array.from(bettiNumbers(s35.wp, DEFAULT_EPS)).slice(0, 2), [4, 0]);

  const s45 = runState(45);
  assert.ok(s45.mainH1 !== null);
  assert.equal(fmt(s45.mainH1.birth), "0.494");
  assert.equal(fmt(s45.mainH1.death), "1.267");
  assert.equal(fmt(s45.mainH1.death - s45.mainH1.birth), "0.772");
  assert.deepEqual(countSimplicesAt(s45.simplices, DEFAULT_EPS), { edges: 40, triangles: 28 });
  assert.deepEqual(Array.from(bettiNumbers(s45.wp, DEFAULT_EPS)).slice(0, 2), [2, 0]);

  const s90 = runState(MAX_THETA_DEG);
  assert.ok(s90.mainH1 !== null);
  assert.equal(fmt(s90.mainH1.birth), "0.252");
  assert.equal(fmt(s90.mainH1.death), "1.312");
  assert.equal(fmt(s90.mainH1.death - s90.mainH1.birth), "1.061");
  assert.deepEqual(countSimplicesAt(s90.simplices, DEFAULT_EPS), { edges: 40, triangles: 20 });
  assert.deepEqual(Array.from(bettiNumbers(s90.wp, DEFAULT_EPS)).slice(0, 2), [1, 1]);
});
