/**
 * Integration test of the Čech and witness guide figure (CechWitnessExample.tsx): its exact 40-point
 * two-loop input built with cech-witness-example.ts, run through @topolab/tda, and checked against
 * completely independent geometry (2D Delaunay triangulation + minimum enclosing balls, relaxed weak
 * witness definition on squared distances), independent Z/2 boundary-matrix persistence reduction, and
 * the Čech–Alpha homotopy theorem.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  load,
  pointCloud,
  cechPersistence,
  witnessComplex,
  persistence,
  alphaPersistence,
} from "@topolab/tda";
import {
  CECH_DIAGRAM_MAX,
  CECH_PREVIEW_RADIUS,
  CW_POINTS,
  DEFAULT_LANDMARKS,
  DEFAULT_RELAXATION,
  LANDMARKS_MAX,
  LANDMARKS_MIN,
  RELAXATION_MAX,
  RELAXATION_MIN,
  WITNESS_DIAGRAM_MAX,
  cwRows,
  extractComplex2D,
  extractPairs,
  farthestPointLandmarks,
  fmt,
  groupOverlapping,
  selectRowsForTable,
  type Pair,
} from "../../src/tda-docs/examples/cech-witness-example.ts";

await load();

// --- Independent 2D Delaunay–Čech complex ---

function dist2(a: readonly [number, number], b: readonly [number, number]): number {
  const dx = a[0] - b[0];
  const dy = a[1] - b[1];
  return dx * dx + dy * dy;
}

function circumcircle(
  a: readonly [number, number],
  b: readonly [number, number],
  c: readonly [number, number],
): { cx: number; cy: number; r2: number } | null {
  const [x1, y1] = a;
  const [x2, y2] = b;
  const [x3, y3] = c;
  const a1 = 2 * (x2 - x1);
  const b1 = 2 * (y2 - y1);
  const c1 = x2 * x2 + y2 * y2 - (x1 * x1 + y1 * y1);
  const a2 = 2 * (x3 - x1);
  const b2 = 2 * (y3 - y1);
  const c2 = x3 * x3 + y3 * y3 - (x1 * x1 + y1 * y1);
  const det = a1 * b2 - a2 * b1;
  if (Math.abs(det) < 1e-12) return null;
  const cx = (c1 * b2 - c2 * b1) / det;
  const cy = (a1 * c2 - a2 * c1) / det;
  return { cx, cy, r2: (cx - x1) ** 2 + (cy - y1) ** 2 };
}

/** Exact minimum enclosing ball radius of a 2D triangle: circumradius if acute/right, half longest side if obtuse. */
function mebTriangleRadius(
  a: readonly [number, number],
  b: readonly [number, number],
  c: readonly [number, number],
): number {
  const [s0, s1, s2] = [dist2(a, b), dist2(b, c), dist2(c, a)].sort((x, y) => x - y) as [
    number,
    number,
    number,
  ];
  if (s0 + s1 <= s2) return Math.sqrt(s2) / 2;
  return Math.sqrt(circumcircle(a, b, c)!.r2);
}

interface IndependentComplex2D {
  vertices: number[];
  edges: Map<string, number>;
  triangles: Map<string, number>;
}

function independentDelaunayCech(pts: readonly (readonly [number, number])[]): IndependentComplex2D {
  const n = pts.length;
  const triangles = new Map<string, number>();
  const edges = new Map<string, number>();

  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      for (let k = j + 1; k < n; k++) {
        const cc = circumcircle(pts[i]!, pts[j]!, pts[k]!);
        if (!cc) continue;
        let empty = true;
        for (let m = 0; m < n; m++) {
          if (m === i || m === j || m === k) continue;
          if (dist2([cc.cx, cc.cy], pts[m]!) <= cc.r2 + 1e-12) {
            empty = false;
            break;
          }
        }
        if (!empty) continue;
        triangles.set(`${i},${j},${k}`, mebTriangleRadius(pts[i]!, pts[j]!, pts[k]!));
        for (const [u, v] of [
          [i, j],
          [i, k],
          [j, k],
        ] as const) {
          const key = `${u},${v}`;
          if (!edges.has(key)) edges.set(key, Math.sqrt(dist2(pts[u]!, pts[v]!)) / 2);
        }
      }
    }
  }

  return { vertices: Array.from({ length: n }, () => 0), edges, triangles };
}

// --- Independent relaxed weak witness complex (Boissonnat–Guibas–Oudot / GUDHI definition) ---

function independentWitnessComplex(
  pts: readonly (readonly [number, number])[],
  landmarkCount: number,
  maxSquaredRelaxation: number,
): IndependentComplex2D {
  const lmIds = farthestPointLandmarks(pts, landmarkCount);
  const d2 = pts.map((w) => lmIds.map((id) => dist2(w, pts[id]!)));

  const rawWitnessValue = (simplex: readonly number[]): number => {
    let best = Infinity;
    for (let wi = 0; wi < pts.length; wi++) {
      const row = d2[wi]!;
      let maxIn = -Infinity;
      let minOut = Infinity;
      for (let j = 0; j < landmarkCount; j++) {
        if (simplex.includes(j)) {
          if (row[j]! > maxIn) maxIn = row[j]!;
        } else if (row[j]! < minOut) {
          minOut = row[j]!;
        }
      }
      const need = Math.max(0, maxIn - minOut);
      if (need < best) best = need;
    }
    return best;
  };

  const vertices = Array.from({ length: landmarkCount }, (_, i) => rawWitnessValue([i]));
  const edges = new Map<string, number>();
  for (let i = 0; i < landmarkCount; i++) {
    for (let j = i + 1; j < landmarkCount; j++) {
      const f = Math.max(rawWitnessValue([i, j]), vertices[i]!, vertices[j]!);
      if (f <= maxSquaredRelaxation) edges.set(`${i},${j}`, f);
    }
  }
  const triangles = new Map<string, number>();
  for (let i = 0; i < landmarkCount; i++) {
    for (let j = i + 1; j < landmarkCount; j++) {
      const eij = edges.get(`${i},${j}`);
      if (eij === undefined) continue;
      for (let k = j + 1; k < landmarkCount; k++) {
        const eik = edges.get(`${i},${k}`);
        const ejk = edges.get(`${j},${k}`);
        if (eik === undefined || ejk === undefined) continue;
        const f = Math.max(rawWitnessValue([i, j, k]), eij, eik, ejk);
        if (f <= maxSquaredRelaxation) triangles.set(`${i},${j},${k}`, f);
      }
    }
  }
  return { vertices, edges, triangles };
}

// --- Independent Z/2 persistent homology reduction (up to H1) ---

function xorSorted(a: number[], b: number[]): number[] {
  const out: number[] = [];
  let i = 0;
  let j = 0;
  while (i < a.length && j < b.length) {
    if (a[i]! < b[j]!) out.push(a[i++]!);
    else if (b[j]! < a[i]!) out.push(b[j++]!);
    else {
      i++;
      j++;
    }
  }
  while (i < a.length) out.push(a[i++]!);
  while (j < b.length) out.push(b[j++]!);
  return out;
}

function independentPersistenceZ2(complex: IndependentComplex2D, maxDim = 1): Pair[] {
  const simplices: { verts: number[]; key: string; dim: number; f: number }[] = [];
  complex.vertices.forEach((f, i) => simplices.push({ verts: [i], key: `${i}`, dim: 0, f }));
  for (const [key, f] of complex.edges) {
    simplices.push({ verts: key.split(",").map(Number), key, dim: 1, f });
  }
  for (const [key, f] of complex.triangles) {
    simplices.push({ verts: key.split(",").map(Number), key, dim: 2, f });
  }
  simplices.sort((a, b) => a.f - b.f || a.dim - b.dim || (a.key < b.key ? -1 : a.key > b.key ? 1 : 0));

  const indexOf = new Map<string, number>();
  simplices.forEach((s, idx) => indexOf.set(s.key, idx));

  const pivotToCol = new Map<number, number[]>();
  const paired = new Set<number>();
  const killers = new Set<number>();
  const pairs: Pair[] = [];

  for (let j = 0; j < simplices.length; j++) {
    const s = simplices[j]!;
    if (s.dim === 0) continue;
    let col: number[] = [];
    for (let skip = 0; skip < s.verts.length; skip++) {
      const faceKey = s.verts.filter((_, idx) => idx !== skip).join(",");
      const fi = indexOf.get(faceKey);
      assert.ok(fi !== undefined, `missing face ${faceKey} of ${s.key}`);
      col.push(fi);
    }
    col.sort((a, b) => a - b);

    while (col.length > 0) {
      const low = col[col.length - 1]!;
      const prev = pivotToCol.get(low);
      if (!prev) break;
      col = xorSorted(col, prev);
    }

    if (col.length > 0) {
      const low = col[col.length - 1]!;
      pivotToCol.set(low, col);
      paired.add(low);
      killers.add(j);
      const dim = simplices[low]!.dim;
      const birth = simplices[low]!.f;
      const death = s.f;
      if (dim <= maxDim && death > birth) pairs.push({ dim, birth, death });
    }
  }

  for (let i = 0; i < simplices.length; i++) {
    if (!paired.has(i) && !killers.has(i) && simplices[i]!.dim <= maxDim) {
      pairs.push({ dim: simplices[i]!.dim, birth: simplices[i]!.f, death: Infinity });
    }
  }
  return pairs;
}

function sortPairsForCompare(pairs: Pair[]): Pair[] {
  return [...pairs].sort(
    (a, b) => a.dim - b.dim || a.birth - b.birth || (a.death === b.death ? 0 : a.death - b.death),
  );
}

function assertPairsEqual(got: Pair[], exp: Pair[], label: string): void {
  const a = sortPairsForCompare(got);
  const b = sortPairsForCompare(exp);
  assert.equal(a.length, b.length, `${label}: pair count mismatch (${a.length} vs ${b.length})`);
  for (let i = 0; i < a.length; i++) {
    assert.equal(a[i]!.dim, b[i]!.dim, `${label}[${i}]: dim mismatch`);
    assert.ok(Math.abs(a[i]!.birth - b[i]!.birth) < 1e-12, `${label}[${i}]: birth mismatch`);
    if (b[i]!.death === Infinity) assert.equal(a[i]!.death, Infinity, `${label}[${i}]: expected essential`);
    else assert.ok(Math.abs(a[i]!.death - b[i]!.death) < 1e-12, `${label}[${i}]: death mismatch`);
  }
}

const cloud = pointCloud(cwRows());

test("Delaunay–Čech simplices, radii, and persistence match independent Delaunay MEB & Z/2 reduction", () => {
  const dcRes = cechPersistence(cloud, { maxRadius: Infinity, maxSimplexDim: 2, complex: true });
  assert.equal(dcRes.scale, "radius");

  const gotGeom = extractComplex2D(dcRes.complex!);
  const expGeom = independentDelaunayCech(CW_POINTS);

  assert.equal(gotGeom.simplexCount, 191);
  assert.equal(gotGeom.edges.length, expGeom.edges.size);
  assert.equal(gotGeom.triangles.length, expGeom.triangles.size);
  assert.equal(gotGeom.simplexCount, CW_POINTS.length + expGeom.edges.size + expGeom.triangles.size);

  for (const e of gotGeom.edges) {
    const key = e.u < e.v ? `${e.u},${e.v}` : `${e.v},${e.u}`;
    const expF = expGeom.edges.get(key);
    assert.ok(expF !== undefined, `unexpected Delaunay edge ${key}`);
    assert.ok(Math.abs(e.filtration - expF) < 1e-12, `edge ${key} radius mismatch`);
  }
  for (const tr of gotGeom.triangles) {
    const key = [tr.u, tr.v, tr.w].sort((a, b) => a - b).join(",");
    const expF = expGeom.triangles.get(key);
    assert.ok(expF !== undefined, `unexpected Delaunay triangle ${key}`);
    assert.ok(Math.abs(tr.filtration - expF) < 1e-12, `triangle ${key} MEB radius mismatch`);
  }

  // Preview cutoff highlights the ring edges without filling either loop.
  const previewEdges = gotGeom.edges.filter((e) => e.filtration <= CECH_PREVIEW_RADIUS);
  const previewTris = gotGeom.triangles.filter((tr) => tr.filtration <= CECH_PREVIEW_RADIUS);
  assert.ok(previewEdges.length > 0 && previewEdges.length < gotGeom.edges.length);
  assert.ok(previewTris.length < gotGeom.triangles.length);

  const gotPairs = extractPairs(dcRes.pairs);
  const expPairs = independentPersistenceZ2(expGeom, 1);
  assertPairsEqual(gotPairs, expPairs, "Delaunay–Čech");

  // Summary table selects all H1 + top 5 H0 (10 of 45).
  assert.equal(gotPairs.length, 45);
  assert.equal(selectRowsForTable(gotPairs, 5).length, 10);
});

test("Delaunay–Čech diagram squared equals unweighted alphaPersistence diagram (homotopy equivalence)", () => {
  const dcRes = cechPersistence(cloud, { maxRadius: Infinity, maxSimplexDim: 2 });
  const dcSquared: Pair[] = extractPairs(dcRes.pairs).map((p) => ({
    dim: p.dim,
    birth: p.birth * p.birth,
    death: p.death === Infinity ? Infinity : p.death * p.death,
  }));

  const cloud3D = pointCloud(CW_POINTS.map(([x, y]) => [x, y, 0]));
  const alphaRes = alphaPersistence(cloud3D);
  const alphaPairs = extractPairs(alphaRes.pairs, 1);

  assertPairsEqual(dcSquared, alphaPairs, "Čech^2 vs Alpha");
});

test("witnessComplex simplices, filtrations, and persistence match independent definition across (L, a)", () => {
  const landmarksList = [LANDMARKS_MIN, 6, 8, DEFAULT_LANDMARKS, 18, LANDMARKS_MAX];
  const relaxations = [RELAXATION_MIN, 0.5, DEFAULT_RELAXATION, 1.5, 2.0, RELAXATION_MAX];

  for (const L of landmarksList) {
    let prevEdges = new Map<string, number>();
    let prevTris = new Map<string, number>();
    let prevCount = 0;

    for (const a of relaxations) {
      const wc = witnessComplex(cloud, { landmarks: L, maxSquaredRelaxation: a, maxSimplexDim: 2 });
      const wd = persistence(wc);
      assert.equal(wd.scale, "squaredRelaxation");

      const gotGeom = extractComplex2D(wc);
      const expGeom = independentWitnessComplex(CW_POINTS, L, a);

      assert.equal(gotGeom.edges.length, expGeom.edges.size, `L=${L} a=${a}: edge count mismatch`);
      assert.equal(
        gotGeom.triangles.length,
        expGeom.triangles.size,
        `L=${L} a=${a}: triangle count mismatch`,
      );
      assert.equal(
        gotGeom.simplexCount,
        L + expGeom.edges.size + expGeom.triangles.size,
        `L=${L} a=${a}: total`,
      );

      const curEdges = new Map<string, number>();
      for (const e of gotGeom.edges) {
        const key = e.u < e.v ? `${e.u},${e.v}` : `${e.v},${e.u}`;
        const expF = expGeom.edges.get(key);
        assert.ok(expF !== undefined, `L=${L} a=${a}: unexpected edge ${key}`);
        assert.ok(Math.abs(e.filtration - expF) < 1e-12, `L=${L} a=${a}: edge ${key} filtration mismatch`);
        assert.ok(e.filtration >= 0 && e.filtration <= a + 1e-12);
        curEdges.set(key, e.filtration);
      }

      const curTris = new Map<string, number>();
      for (const tr of gotGeom.triangles) {
        const key = [tr.u, tr.v, tr.w].sort((a, b) => a - b).join(",");
        const expF = expGeom.triangles.get(key);
        assert.ok(expF !== undefined, `L=${L} a=${a}: unexpected triangle ${key}`);
        assert.ok(
          Math.abs(tr.filtration - expF) < 1e-12,
          `L=${L} a=${a}: triangle ${key} filtration mismatch`,
        );
        assert.ok(tr.filtration >= 0 && tr.filtration <= a + 1e-12);
        curTris.set(key, tr.filtration);
      }

      // Monotonicity in relaxation cutoff a: existing simplices remain with identical filtration values.
      assert.ok(gotGeom.simplexCount >= prevCount, `L=${L} a=${a}: simplex count decreased`);
      for (const [k, f] of prevEdges) {
        assert.ok(curEdges.has(k) && Math.abs(curEdges.get(k)! - f) < 1e-12);
      }
      for (const [k, f] of prevTris) {
        assert.ok(curTris.has(k) && Math.abs(curTris.get(k)! - f) < 1e-12);
      }
      prevEdges = curEdges;
      prevTris = curTris;
      prevCount = gotGeom.simplexCount;

      const gotPairs = extractPairs(wd.pairs);
      const expPairs = independentPersistenceZ2(expGeom, 1);
      assertPairsEqual(gotPairs, expPairs, `Witness(L=${L}, a=${a})`);
    }
  }
});

test("the figure's story holds: two Čech rings, landmark threshold for small loop, and relaxation filling", () => {
  // Delaunay–Čech finds both rings within [0, CECH_DIAGRAM_MAX].
  const dcRes = cechPersistence(cloud, { maxRadius: Infinity, maxSimplexDim: 2 });
  const dcH1 = extractPairs(dcRes.pairs).filter((p) => p.dim === 1);
  assert.ok(dcH1.length >= 2);
  assert.equal(fmt(dcH1[0]!.birth, 3), "0.128");
  assert.equal(fmt(dcH1[0]!.death, 3), "0.901");
  assert.equal(fmt(dcH1[1]!.birth, 3), "0.106");
  assert.equal(fmt(dcH1[1]!.death, 3), "0.495");
  assert.ok(dcH1[0]!.death <= CECH_DIAGRAM_MAX);

  const witnessH1 = (L: number, a: number) => {
    const wc = witnessComplex(cloud, { landmarks: L, maxSquaredRelaxation: a, maxSimplexDim: 2 });
    const wd = persistence(wc);
    const pairs = extractPairs(wd.pairs);
    return { simplexCount: wc.filtrations.length, pairs, h1: pairs.filter((p) => p.dim === 1) };
  };

  // Too few landmarks miss the smaller loop (or both loops at L = 4).
  assert.equal(witnessH1(LANDMARKS_MIN, DEFAULT_RELAXATION).h1.length, 0);
  assert.equal(witnessH1(6, DEFAULT_RELAXATION).h1.length, 1);
  assert.equal(witnessH1(8, DEFAULT_RELAXATION).h1.length, 1);

  // Default state (L = 12, a = 1.0): 104 simplices, 2 loops — larger still essential, smaller dead at 0.439.
  const def = witnessH1(DEFAULT_LANDMARKS, DEFAULT_RELAXATION);
  assert.equal(def.simplexCount, 104);
  assert.equal(def.h1.length, 2);
  assert.equal(fmt(def.h1[0]!.birth, 3), "0.000");
  assert.equal(def.h1[0]!.death, Infinity);
  assert.equal(fmt(def.h1[1]!.birth, 3), "0.000");
  assert.equal(fmt(def.h1[1]!.death, 3), "0.439");

  // Low relaxation (L = 12, a = 0.05): both loops essential (0, ∞), stacked with count = 2 in diagram.
  const low = witnessH1(DEFAULT_LANDMARKS, RELAXATION_MIN);
  assert.equal(low.simplexCount, 25);
  assert.equal(low.h1.length, 2);
  assert.ok(low.h1.every((p) => p.birth === 0 && p.death === Infinity));
  const groupedLowH1 = groupOverlapping(low.pairs).filter((g) => g.dim === 1);
  assert.equal(groupedLowH1.length, 1);
  assert.equal(groupedLowH1[0]!.count, 2);

  // Raising relaxation to 2.0 fills the larger loop too (death 1.732), leaving no essential H1 class.
  const high = witnessH1(DEFAULT_LANDMARKS, 2.0);
  assert.equal(high.simplexCount, 201);
  assert.equal(high.h1.length, 2);
  assert.ok(high.h1.every((p) => Number.isFinite(p.death) && p.death <= WITNESS_DIAGRAM_MAX));
  assert.equal(fmt(high.h1[0]!.death, 3), "1.732");
  assert.equal(fmt(high.h1[1]!.death, 3), "0.439");

  // Maximum landmarks (L = 24, a = 2.0): 1628 simplices, both loops finite.
  const dense = witnessH1(LANDMARKS_MAX, 2.0);
  assert.equal(dense.simplexCount, 1628);
  assert.equal(dense.h1.length, 2);
  assert.equal(fmt(dense.h1[0]!.birth, 3), "0.001");
  assert.equal(fmt(dense.h1[0]!.death, 3), "1.797");
  assert.equal(fmt(dense.h1[1]!.birth, 3), "0.000");
  assert.equal(fmt(dense.h1[1]!.death, 3), "0.526");
});
