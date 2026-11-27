/**
 * Integration tests of the Getting started alpha example (`AlphaExample.tsx` / `alpha-example.ts`):
 * runs its exact point cloud through `@topolab/tda`'s `alphaPersistence` and `bettiNumbers`,
 * checking every pair and Betti number against an independent from-scratch 2D Delaunay triangulation,
 * exact circumradius / Gabriel alpha filtration, Kruskal MST, and Z/2 persistence reduction.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { alphaPersistence, bettiNumbers, load, pointCloud } from "@topolab/tda";
import {
  CLOUD_PAD,
  CLOUD_SIZE,
  INITIAL_T,
  barsOf,
  cloudScale,
  exampleRows,
  fmt,
  niceTicks,
  tMaxFor,
} from "../../src/tda-docs/examples/alpha-example.ts";

await load();

type Pt2 = [number, number];

function dist2(a: Pt2, b: Pt2): number {
  const dx = a[0] - b[0];
  const dy = a[1] - b[1];
  return dx * dx + dy * dy;
}

/** Exact circumcentre and squared circumradius of a non-collinear 2D triangle. */
function circumcircle(a: Pt2, b: Pt2, c: Pt2): { ux: number; uy: number; r2: number } | null {
  const [ax, ay] = a;
  const [bx, by] = b;
  const [cx, cy] = c;
  const d = 2 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
  if (Math.abs(d) < 1e-12) return null;
  const a2 = ax * ax + ay * ay;
  const b2 = bx * bx + by * by;
  const c2 = cx * cx + cy * cy;
  const ux = (a2 * (by - cy) + b2 * (cy - ay) + c2 * (ay - by)) / d;
  const uy = (a2 * (cx - bx) + b2 * (ax - cx) + c2 * (bx - ax)) / d;
  return { ux, uy, r2: (ax - ux) ** 2 + (ay - uy) ** 2 };
}

interface Simplex {
  verts: number[];
  filt: number;
}

/**
 * Independent 2D unweighted Delaunay triangulation and Alpha filtration computed from scratch
 * using the empty-circumcircle test and Gabriel / attached edge rule.
 */
function independentAlpha2D(pts: Pt2[]): {
  simplices: Simplex[];
  triangles: { verts: [number, number, number]; r2: number }[];
  edges: Map<string, number>;
} {
  const n = pts.length;
  const triangles: { verts: [number, number, number]; r2: number }[] = [];

  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      for (let k = j + 1; k < n; k++) {
        const cc = circumcircle(pts[i]!, pts[j]!, pts[k]!);
        if (!cc) continue;
        let empty = true;
        for (let m = 0; m < n; m++) {
          if (m === i || m === j || m === k) continue;
          const dm2 = (pts[m]![0] - cc.ux) ** 2 + (pts[m]![1] - cc.uy) ** 2;
          if (dm2 <= cc.r2 + 1e-12) {
            empty = false;
            break;
          }
        }
        if (empty) triangles.push({ verts: [i, j, k], r2: cc.r2 });
      }
    }
  }

  // Collect Delaunay edges and their incident triangles.
  const incident = new Map<string, { u: number; v: number; tris: { opp: number; r2: number }[] }>();
  const addEdge = (u: number, v: number, opp: number, r2: number) => {
    const a = Math.min(u, v);
    const b = Math.max(u, v);
    const key = `${a},${b}`;
    let entry = incident.get(key);
    if (!entry) {
      entry = { u: a, v: b, tris: [] };
      incident.set(key, entry);
    }
    entry.tris.push({ opp, r2 });
  };
  for (const t of triangles) {
    const [a, b, c] = t.verts;
    addEdge(a, b, c, t.r2);
    addEdge(b, c, a, t.r2);
    addEdge(a, c, b, t.r2);
  }

  // Gabriel test: edge (u, v) is attached to an incident triangle with opposite vertex opp
  // iff the angle at opp is obtuse: (p_u - p_opp) · (p_v - p_opp) < 0.
  const edges = new Map<string, number>();
  for (const [key, { u, v, tris }] of incident) {
    const pu = pts[u]!;
    const pv = pts[v]!;
    const halfDist2 = dist2(pu, pv) / 4;
    let attached = Infinity;
    for (const tr of tris) {
      const po = pts[tr.opp]!;
      const dot = (pu[0] - po[0]) * (pv[0] - po[0]) + (pu[1] - po[1]) * (pv[1] - po[1]);
      if (dot < 0 && tr.r2 < attached) attached = tr.r2;
    }
    edges.set(key, attached < Infinity ? attached : halfDist2);
  }

  const simplices: Simplex[] = [];
  for (let i = 0; i < n; i++) simplices.push({ verts: [i], filt: 0 });
  for (const [key, filt] of edges) {
    const [u, v] = key.split(",").map(Number);
    simplices.push({ verts: [u!, v!], filt });
  }
  for (const t of triangles) simplices.push({ verts: [...t.verts], filt: t.r2 });

  simplices.sort((a, b) => {
    if (a.filt !== b.filt) return a.filt - b.filt;
    if (a.verts.length !== b.verts.length) return a.verts.length - b.verts.length;
    for (let i = 0; i < a.verts.length; i++) {
      if (a.verts[i] !== b.verts[i]) return a.verts[i]! - b.verts[i]!;
    }
    return 0;
  });

  return { simplices, triangles, edges };
}

/** Independent Z/2 persistent homology via standard boundary matrix column reduction. */
function reduceZ2(simplices: Simplex[]): { dim: number; birth: number; death: number }[] {
  const indexOf = new Map<string, number>();
  simplices.forEach((s, idx) => indexOf.set(s.verts.join(","), idx));

  const cols: Set<number>[] = simplices.map((s) => {
    if (s.verts.length <= 1) return new Set<number>();
    const boundary = new Set<number>();
    for (let i = 0; i < s.verts.length; i++) {
      const face = s.verts.filter((_, idx) => idx !== i).join(",");
      const row = indexOf.get(face);
      assert.ok(row !== undefined, `complex is closed: face ${face}`);
      boundary.add(row);
    }
    return boundary;
  });

  const pivotOf = (col: Set<number>): number => {
    let max = -1;
    for (const r of col) if (r > max) max = r;
    return max;
  };

  const lowToCol = new Map<number, number>();
  const paired = new Set<number>();
  const pairs: { dim: number; birth: number; death: number }[] = [];

  for (let j = 0; j < cols.length; j++) {
    const col = cols[j]!;
    let low = pivotOf(col);
    while (low !== -1 && lowToCol.has(low)) {
      const k = lowToCol.get(low)!;
      for (const r of cols[k]!) {
        if (col.has(r)) col.delete(r);
        else col.add(r);
      }
      low = pivotOf(col);
    }
    if (low !== -1) {
      lowToCol.set(low, j);
      paired.add(low);
      paired.add(j);
      const birth = simplices[low]!.filt;
      const death = simplices[j]!.filt;
      if (death > birth) {
        pairs.push({ dim: simplices[low]!.verts.length - 1, birth, death });
      }
    }
  }

  for (let i = 0; i < simplices.length; i++) {
    if (!paired.has(i)) {
      pairs.push({ dim: simplices[i]!.verts.length - 1, birth: simplices[i]!.filt, death: Infinity });
    }
  }

  return pairs;
}

/** Independent connected components of the union of closed disks of radius sqrt(t). */
function ballComponents(pts: Pt2[], t: number): number {
  const n = pts.length;
  const parent = Array.from({ length: n }, (_, i) => i);
  const find = (x: number): number => (parent[x] === x ? x : (parent[x] = find(parent[x]!)));
  let comps = n;
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      // Two balls of radius sqrt(t) intersect iff dist(i, j) <= 2 sqrt(t) <=> dist2 <= 4t.
      if (dist2(pts[i]!, pts[j]!) <= 4 * t + 1e-12) {
        const ru = find(i);
        const rv = find(j);
        if (ru !== rv) {
          parent[ru] = rv;
          comps--;
        }
      }
    }
  }
  return comps;
}

const rows = exampleRows();
const pts2: Pt2[] = rows.map((r) => [r[0]!, r[1]!]);
const diagram = alphaPersistence(pointCloud(rows));
const bars = barsOf(diagram.pairs);
const tMax = tMaxFor(bars);
const indep = independentAlpha2D(pts2);
const indepPairs = reduceZ2(indep.simplices);

test("scale and every H0/H1/H2/H3 pair match the independent 2D Delaunay-Alpha reduction", () => {
  assert.equal(diagram.scale, "squaredRadius");
  assert.equal(diagram.pairs.length, 4);
  assert.equal(diagram.pairs[2]!.length, 0, "planar cloud has empty H2");
  assert.equal(diagram.pairs[3]!.length, 0, "planar cloud has empty H3");

  const pkgH0 = bars.filter((b) => b.dim === 0);
  const pkgH1 = bars.filter((b) => b.dim === 1);
  const indH0 = indepPairs
    .filter((p) => p.dim === 0)
    .sort((a, b) => (b.death === Infinity ? 1 : 0) - (a.death === Infinity ? 1 : 0) || b.death - a.death);
  const indH1 = indepPairs.filter((p) => p.dim === 1).sort((a, b) => b.death - b.birth - (a.death - a.birth));

  assert.equal(pkgH0.length, 12);
  assert.equal(indH0.length, 12);
  assert.equal(pkgH0[0]!.death, Infinity);
  assert.equal(indH0[0]!.death, Infinity);
  // Unweighted alpha vertices enter at -weight = -0 (as documented on the Getting started page).
  assert.ok(Object.is(pkgH0[0]!.birth, -0));

  for (let i = 1; i < 12; i++) {
    assert.ok(Object.is(pkgH0[i]!.birth, -0));
    assert.ok(
      Math.abs(pkgH0[i]!.death - indH0[i]!.death) < 1e-12,
      `H0 bar ${i}: ${pkgH0[i]!.death} vs ${indH0[i]!.death}`,
    );
  }

  assert.equal(pkgH1.length, 1);
  assert.equal(indH1.length, 1);
  assert.ok(Math.abs(pkgH1[0]!.birth - indH1[0]!.birth) < 1e-12, "H1 birth matches independent reduction");
  assert.ok(Math.abs(pkgH1[0]!.death - indH1[0]!.death) < 1e-12, "H1 death matches independent reduction");
});

test("H1 birth is the squared half-length of the longest perimeter edge and H1 death is the largest acute Delaunay circumradius squared", () => {
  // The 12 points sit in order around the circle; the longest perimeter edge closes the cycle.
  let maxPerimHalfDist2 = 0;
  for (let i = 0; i < pts2.length; i++) {
    const d2 = dist2(pts2[i]!, pts2[(i + 1) % pts2.length]!) / 4;
    if (d2 > maxPerimHalfDist2) maxPerimHalfDist2 = d2;
  }

  // Acute Delaunay triangles (all three dot products positive) are unattached and fill the interior cavity;
  // obtuse exterior hull triangles attach to their longest edge and contribute zero persistence.
  const isAcute = ([a, b, c]: [number, number, number]) => {
    const pa = pts2[a]!;
    const pb = pts2[b]!;
    const pc = pts2[c]!;
    const dot = (p: Pt2, q: Pt2, r: Pt2) => (p[0] - r[0]) * (q[0] - r[0]) + (p[1] - r[1]) * (q[1] - r[1]);
    return dot(pb, pc, pa) > 0 && dot(pa, pc, pb) > 0 && dot(pa, pb, pc) > 0;
  };
  const acuteDelaunay = indep.triangles.filter((t) => isAcute(t.verts));
  assert.ok(acuteDelaunay.length >= 1, "at least one acute interior Delaunay triangle");
  const maxAcuteR2 = Math.max(...acuteDelaunay.map((t) => t.r2));

  const h1 = bars.find((b) => b.dim === 1)!;
  assert.ok(
    Math.abs(h1.birth - maxPerimHalfDist2) < 1e-12,
    `H1 birth ${h1.birth} === longest perimeter edge d²/4 ${maxPerimHalfDist2}`,
  );
  assert.ok(
    Math.abs(h1.death - maxAcuteR2) < 1e-12,
    `H1 death ${h1.death} === largest acute Delaunay circumradius² ${maxAcuteR2}`,
  );

  // Matches the Getting started page's printed comment.
  assert.equal(h1.birth, 0.08786725000000002);
  assert.equal(h1.death, 0.7883927373008658);
});

test("bettiNumbers at slider positions match bar counts and independent ball-union connectivity", () => {
  const positions = [0, 0.04, 0.08, INITIAL_T, 0.78, 0.8, tMax];
  for (const t of positions) {
    const betti = Array.from(bettiNumbers(diagram, t));
    assert.equal(betti.length, 4);
    for (let d = 0; d < 4; d++) {
      const fromBars = bars.filter((b) => b.dim === d && b.birth <= t && t < b.death).length;
      assert.equal(betti[d], fromBars, `t=${t}, H${d}: bettiNumbers matches bar count`);
    }
    assert.equal(betti[0], ballComponents(pts2, t), `t=${t}: β₀ matches union-of-balls components`);
  }

  // The guide's story across slider extremes and default t = 0.3:
  assert.deepEqual(Array.from(bettiNumbers(diagram, 0)), [12, 0, 0, 0]);
  assert.deepEqual(Array.from(bettiNumbers(diagram, 0.08)), [6, 0, 0, 0]);
  assert.deepEqual(Array.from(bettiNumbers(diagram, INITIAL_T)), [1, 1, 0, 0]);
  assert.deepEqual(Array.from(bettiNumbers(diagram, 0.8)), [1, 0, 0, 0]);
  assert.deepEqual(Array.from(bettiNumbers(diagram, tMax)), [1, 0, 0, 0]);
});

test("barcode ticks and cloud scale fit the figure's computed range", () => {
  const tickLabels = niceTicks(tMax).map(fmt);
  assert.deepEqual(tickLabels, ["0", "0.2", "0.4", "0.6", "0.8"]);

  const sc = cloudScale(tMax);
  const rMax = sc.radius(tMax);
  for (const [px, py] of pts2) {
    assert.ok(sc.x(px) - rMax >= CLOUD_PAD - 1e-12);
    assert.ok(sc.x(px) + rMax <= CLOUD_SIZE - CLOUD_PAD + 1e-12);
    assert.ok(sc.y(py) - rMax >= CLOUD_PAD - 1e-12);
    assert.ok(sc.y(py) + rMax <= CLOUD_SIZE - CLOUD_PAD + 1e-12);
  }
});
