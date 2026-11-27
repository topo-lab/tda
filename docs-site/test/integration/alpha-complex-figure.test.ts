/**
 * Integration test of the Alpha complex guide figure (AlphaComplexExample.tsx): its exact input built
 * with alpha-complex-example.ts, run through @topolab/tda, and checked against completely independent
 * geometry (weighted regular triangulation & alpha filtration), independent Z/2 boundary-matrix
 * persistence reduction, BFS connected components, Euler characteristic, and the Cech homotopy theorem.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { load, pointCloud, alphaComplex, persistence, bettiNumbers, cechPersistence } from "@topolab/tda";
import {
  ALPHA_POINTS,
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
  pairStatus,
  weightsFor,
  type DiagramPair,
} from "../../src/tda-docs/examples/alpha-complex-example.ts";

await load();

const WEIGHTS_TO_CHECK = [DEFAULT_W, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, W_MAX];

// --- Independent weighted regular triangulation & alpha filtration (2D planar cloud) ---

function powerDist(p: readonly [number, number], q: readonly [number, number, number], wq: number): number {
  const dx = p[0] - q[0];
  const dy = p[1] - q[1];
  return dx * dx + dy * dy - wq;
}

function triangleOrthosphere(
  pts: readonly (readonly [number, number, number])[],
  ws: readonly number[],
  i: number,
  j: number,
  k: number,
): { cx: number; cy: number; r2: number } | null {
  const [x1, y1] = pts[i]!;
  const [x2, y2] = pts[j]!;
  const [x3, y3] = pts[k]!;
  const a1 = 2 * (x2 - x1);
  const b1 = 2 * (y2 - y1);
  const c1 = x2 * x2 + y2 * y2 - ws[j]! - (x1 * x1 + y1 * y1 - ws[i]!);
  const a2 = 2 * (x3 - x1);
  const b2 = 2 * (y3 - y1);
  const c2 = x3 * x3 + y3 * y3 - ws[k]! - (x1 * x1 + y1 * y1 - ws[i]!);
  const det = a1 * b2 - a2 * b1;
  if (Math.abs(det) < 1e-12) return null;
  const cx = (c1 * b2 - c2 * b1) / det;
  const cy = (a1 * c2 - a2 * c1) / det;
  const r2 = (cx - x1) ** 2 + (cy - y1) ** 2 - ws[i]!;
  return { cx, cy, r2 };
}

function edgeOrthosphere(
  pts: readonly (readonly [number, number, number])[],
  ws: readonly number[],
  i: number,
  j: number,
): { cx: number; cy: number; r2: number } {
  const [x1, y1] = pts[i]!;
  const [x2, y2] = pts[j]!;
  const dx = x2 - x1;
  const dy = y2 - y1;
  const L2 = dx * dx + dy * dy;
  const lam = (L2 + ws[i]! - ws[j]!) / (2 * L2);
  return { cx: x1 + lam * dx, cy: y1 + lam * dy, r2: lam * lam * L2 - ws[i]! };
}

interface IndependentAlpha {
  vertexBirth: (number | null)[];
  hidden: number[];
  edges: Map<string, number>;
  triangles: Map<string, number>;
}

/** Exact brute-force weighted regular triangulation and alpha filtration in the plane. */
function independentWeightedAlpha(
  pts: readonly (readonly [number, number, number])[],
  ws: readonly number[],
): IndependentAlpha {
  const n = pts.length;
  const triangles = new Map<string, number>();
  const edgeAcc = new Map<string, { u: number; v: number; opps: number[]; triVals: number[] }>();
  const visible = new Set<number>();

  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      for (let k = j + 1; k < n; k++) {
        const o = triangleOrthosphere(pts, ws, i, j, k);
        if (!o) continue;
        let regular = true;
        for (let m = 0; m < n; m++) {
          if (m === i || m === j || m === k) continue;
          if (powerDist([o.cx, o.cy], pts[m]!, ws[m]!) <= o.r2 + 1e-12) {
            regular = false;
            break;
          }
        }
        if (!regular) continue;
        triangles.set(`${i},${j},${k}`, o.r2);
        visible.add(i);
        visible.add(j);
        visible.add(k);
        for (const [u, v, opp] of [
          [i, j, k],
          [i, k, j],
          [j, k, i],
        ] as const) {
          const key = `${u},${v}`;
          let entry = edgeAcc.get(key);
          if (!entry) {
            entry = { u, v, opps: [], triVals: [] };
            edgeAcc.set(key, entry);
          }
          entry.opps.push(opp);
          entry.triVals.push(o.r2);
        }
      }
    }
  }

  const edges = new Map<string, number>();
  const incidentEdges: { other: number; f: number }[][] = Array.from({ length: n }, () => []);
  for (const [key, e] of edgeAcc) {
    const o = edgeOrthosphere(pts, ws, e.u, e.v);
    const attached = e.opps.some((opp) => powerDist([o.cx, o.cy], pts[opp]!, ws[opp]!) < o.r2 - 1e-12);
    const f = attached ? Math.min(...e.triVals) : o.r2;
    edges.set(key, f);
    incidentEdges[e.u]!.push({ other: e.v, f });
    incidentEdges[e.v]!.push({ other: e.u, f });
  }

  const vertexBirth: (number | null)[] = Array.from({ length: n }, (_, i) => {
    if (!visible.has(i)) return null;
    const attached = incidentEdges[i]!.some(
      ({ other }) => powerDist([pts[i]![0], pts[i]![1]], pts[other]!, ws[other]!) < -ws[i]! - 1e-12,
    );
    return attached ? Math.min(...incidentEdges[i]!.map((e) => e.f)) : -ws[i]!;
  });
  const hidden = vertexBirth.flatMap((b, i) => (b === null ? [i] : []));
  return { vertexBirth, hidden, edges, triangles };
}

// --- Independent Z/2 persistent homology reduction ---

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

function independentPersistenceZ2(alpha: IndependentAlpha): DiagramPair[] {
  const simplices: { verts: number[]; key: string; dim: number; f: number }[] = [];
  alpha.vertexBirth.forEach((f, i) => {
    if (f !== null) simplices.push({ verts: [i], key: `${i}`, dim: 0, f });
  });
  for (const [key, f] of alpha.edges) {
    const verts = key.split(",").map(Number);
    simplices.push({ verts, key, dim: 1, f });
  }
  for (const [key, f] of alpha.triangles) {
    const verts = key.split(",").map(Number);
    simplices.push({ verts, key, dim: 2, f });
  }
  simplices.sort((a, b) => a.f - b.f || a.dim - b.dim || (a.key < b.key ? -1 : a.key > b.key ? 1 : 0));

  const indexOf = new Map<string, number>();
  simplices.forEach((s, idx) => indexOf.set(s.key, idx));

  const pivotToCol = new Map<number, number[]>();
  const paired = new Set<number>();
  const killers = new Set<number>();
  const pairs: DiagramPair[] = [];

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
      const birth = simplices[low]!.f;
      const death = s.f;
      if (death > birth) pairs.push({ dim: simplices[low]!.dim, birth, death });
    }
  }

  for (let i = 0; i < simplices.length; i++) {
    if (!paired.has(i) && !killers.has(i)) {
      pairs.push({ dim: simplices[i]!.dim, birth: simplices[i]!.f, death: Infinity });
    }
  }
  return pairs;
}

/** Independent connected-component count of the active 1-skeleton at squared radius `t`. */
function bfsComponents(
  vertexBirth: (number | null)[],
  edges: { u: number; v: number; filtration: number }[],
  t: number,
): number {
  const active = new Set<number>();
  vertexBirth.forEach((b, i) => {
    if (b !== null && b <= t) active.add(i);
  });
  const adj = new Map<number, number[]>();
  for (const v of active) adj.set(v, []);
  for (const e of edges) {
    if (e.filtration <= t) {
      adj.get(e.u)!.push(e.v);
      adj.get(e.v)!.push(e.u);
    }
  }
  const seen = new Set<number>();
  let comps = 0;
  for (const start of active) {
    if (seen.has(start)) continue;
    comps++;
    const stack = [start];
    seen.add(start);
    while (stack.length > 0) {
      const cur = stack.pop()!;
      for (const nxt of adj.get(cur)!) {
        if (!seen.has(nxt)) {
          seen.add(nxt);
          stack.push(nxt);
        }
      }
    }
  }
  return comps;
}

function sortPairsForCompare(pairs: DiagramPair[]): DiagramPair[] {
  return [...pairs].sort(
    (a, b) => a.dim - b.dim || a.birth - b.birth || (a.death === b.death ? 0 : a.death - b.death),
  );
}

const cloud = pointCloud(alphaRows());

test("alphaComplex simplices and filtration values match independent weighted regular triangulation across w", () => {
  for (const w of WEIGHTS_TO_CHECK) {
    const ws = weightsFor(w);
    const complex = alphaComplex(cloud, { weights: ws });
    assert.equal(complex.scale, "squaredRadius");

    const got = extractAlphaSimplices(complex, ALPHA_POINTS.length);
    const exp = independentWeightedAlpha(ALPHA_POINTS, ws);

    assert.deepEqual(got.hidden, exp.hidden, `hidden mismatch at w=${w}`);
    assert.equal(
      got.simplexCount,
      ALPHA_POINTS.length - exp.hidden.length + exp.edges.size + exp.triangles.size,
      `simplexCount mismatch at w=${w}`,
    );

    for (let i = 0; i < ALPHA_POINTS.length; i++) {
      if (exp.vertexBirth[i] === null) {
        assert.equal(got.vertexBirth[i], null, `vertex ${i} should be hidden at w=${w}`);
      } else {
        assert.ok(
          Math.abs(got.vertexBirth[i]! - exp.vertexBirth[i]!) < 1e-12,
          `vertex ${i} birth mismatch at w=${w}: got ${got.vertexBirth[i]}, exp ${exp.vertexBirth[i]}`,
        );
      }
    }

    assert.equal(got.edges.length, exp.edges.size, `edge count mismatch at w=${w}`);
    for (const e of got.edges) {
      const key = e.u < e.v ? `${e.u},${e.v}` : `${e.v},${e.u}`;
      const expF = exp.edges.get(key);
      assert.ok(expF !== undefined, `unexpected edge ${key} at w=${w}`);
      assert.ok(Math.abs(e.filtration - expF) < 1e-12, `edge ${key} filtration mismatch at w=${w}`);
    }

    assert.equal(got.triangles.length, exp.triangles.size, `triangle count mismatch at w=${w}`);
    for (const tr of got.triangles) {
      const key = [tr.u, tr.v, tr.w].sort((a, b) => a - b).join(",");
      const expF = exp.triangles.get(key);
      assert.ok(expF !== undefined, `unexpected triangle ${key} at w=${w}`);
      assert.ok(Math.abs(tr.filtration - expF) < 1e-12, `triangle ${key} filtration mismatch at w=${w}`);
    }
  }
});

test("persistence pairs match independent Z/2 boundary-matrix reduction across w", () => {
  for (const w of WEIGHTS_TO_CHECK) {
    const ws = weightsFor(w);
    const complex = alphaComplex(cloud, { weights: ws });
    const diagram = persistence(complex);
    const got = sortPairsForCompare(extractDiagramPairs(diagram.pairs));
    const exp = sortPairsForCompare(independentPersistenceZ2(independentWeightedAlpha(ALPHA_POINTS, ws)));

    assert.equal(got.length, exp.length, `pair count mismatch at w=${w}`);
    for (let i = 0; i < got.length; i++) {
      assert.equal(got[i]!.dim, exp[i]!.dim, `dim mismatch at w=${w}, idx=${i}`);
      assert.ok(Math.abs(got[i]!.birth - exp[i]!.birth) < 1e-12, `birth mismatch at w=${w}, idx=${i}`);
      if (exp[i]!.death === Infinity) {
        assert.equal(got[i]!.death, Infinity, `expected essential pair at w=${w}, idx=${i}`);
      } else {
        assert.ok(Math.abs(got[i]!.death - exp[i]!.death) < 1e-12, `death mismatch at w=${w}, idx=${i}`);
      }
    }

    // Verify diagramAxis covers every finite pair.
    const finiteDeaths = got.filter((p) => p.death !== Infinity).map((p) => p.death);
    const { lo, hi } = diagramAxis(w, Math.max(...finiteDeaths));
    for (const p of got) {
      assert.ok(p.birth >= lo - 1e-12 && p.birth <= hi + 1e-12, `birth ${p.birth} outside [${lo}, ${hi}]`);
      if (p.death !== Infinity) {
        assert.ok(p.death >= lo - 1e-12 && p.death <= hi + 1e-12, `death ${p.death} outside [${lo}, ${hi}]`);
      }
    }
  }
});

test("Betti numbers match active pair counts, BFS components, and planar Euler characteristic across (w, t)", () => {
  for (const w of [0, 0.3, 0.4, 0.7]) {
    const complex = alphaComplex(cloud, { weights: weightsFor(w) });
    const diagram = persistence(complex);
    const geom = extractAlphaSimplices(complex, ALPHA_POINTS.length);
    const pairs = extractDiagramPairs(diagram.pairs);

    const tPositions =
      w > 0 ? [-w, -w / 2, 0, 0.05, DEFAULT_T, 0.4, T_MAX] : [0, 0.05, DEFAULT_T, 0.4, T_MAX];
    for (const t of tPositions) {
      const betti = Array.from(bettiNumbers(diagram, t));
      const b0 = betti[0] ?? 0;
      const b1 = betti[1] ?? 0;
      const b2 = betti[2] ?? 0;
      assert.equal(b2, 0, `planar complex must have b2 = 0 at w=${w}, t=${t}`);

      const activeH0 = pairs.filter((p) => p.dim === 0 && pairStatus(p, t) === "active").length;
      const activeH1 = pairs.filter((p) => p.dim === 1 && pairStatus(p, t) === "active").length;
      assert.equal(b0, activeH0, `b0 vs active H0 pairs at w=${w}, t=${t}`);
      assert.equal(b1, activeH1, `b1 vs active H1 pairs at w=${w}, t=${t}`);

      const comps = bfsComponents(geom.vertexBirth, geom.edges, t);
      assert.equal(b0, comps, `b0 vs BFS connected components at w=${w}, t=${t}`);

      const { vertices, edges, triangles } = countSimplicesAt(geom, t);
      assert.equal(vertices - edges + triangles, b0 - b1, `Euler characteristic failed at w=${w}, t=${t}`);
    }
  }
});

test("unweighted alpha diagram equals the squared Delaunay–Čech diagram (homotopy equivalence)", () => {
  const alphaDiagram = persistence(alphaComplex(cloud, { weights: weightsFor(0) }));
  const alphaPairs = sortPairsForCompare(extractDiagramPairs(alphaDiagram.pairs));

  const cloud2D = pointCloud(ALPHA_POINTS.map((p) => [p[0], p[1]]));
  const cechDiagram = cechPersistence(cloud2D, { maxRadius: Infinity, maxSimplexDim: 2 });
  const cechSquared: DiagramPair[] = [];
  cechDiagram.pairs.forEach((flat, dim) => {
    for (let i = 0; i + 1 < flat.length; i += 2) {
      const b = flat[i]!;
      const d = flat[i + 1]!;
      cechSquared.push({ dim, birth: b * b, death: d === Infinity ? Infinity : d * d });
    }
  });
  const exp = sortPairsForCompare(cechSquared);

  assert.equal(alphaPairs.length, exp.length);
  for (let i = 0; i < alphaPairs.length; i++) {
    assert.equal(alphaPairs[i]!.dim, exp[i]!.dim);
    assert.ok(Math.abs(alphaPairs[i]!.birth - exp[i]!.birth) < 1e-12);
    if (exp[i]!.death === Infinity) assert.equal(alphaPairs[i]!.death, Infinity);
    else assert.ok(Math.abs(alphaPairs[i]!.death - exp[i]!.death) < 1e-12);
  }
});

test("the figure's story holds: default loop, vertex shift to -w, earlier loop death, and hidden power cells", () => {
  const snapshots = WEIGHTS_TO_CHECK.map((w) => {
    const complex = alphaComplex(cloud, { weights: weightsFor(w) });
    const diagram = persistence(complex);
    const geom = extractAlphaSimplices(complex, ALPHA_POINTS.length);
    const pairs = extractDiagramPairs(diagram.pairs);
    const mainH1 = pairs.find((p) => p.dim === 1)!;
    return { w, complex, diagram, geom, pairs, mainH1 };
  });

  // Default state (w = 0, t = 0.25).
  const s0 = snapshots[0]!;
  assert.equal(s0.geom.simplexCount, 57);
  assert.deepEqual(s0.geom.hidden, []);
  assert.deepEqual(countSimplicesAt(s0.geom, DEFAULT_T), { vertices: 14, edges: 22, triangles: 8 });
  assert.deepEqual(Array.from(bettiNumbers(s0.diagram, DEFAULT_T)).slice(0, 2), [1, 1]);
  assert.equal(fmt(s0.mainH1.birth, 4), "0.0825");
  assert.equal(fmt(s0.mainH1.death, 4), "0.5209");

  // Raising w shifts point 12's creation to -w, and at t = -w (w > 0) only that vertex is present.
  for (const s of snapshots) {
    assert.ok(Math.abs(s.geom.vertexBirth[WEIGHTED_INDEX]! - -s.w) < 1e-12);
    if (s.w > 0) {
      assert.deepEqual(countSimplicesAt(s.geom, -s.w), { vertices: 1, edges: 0, triangles: 0 });
      assert.deepEqual(Array.from(bettiNumbers(s.diagram, -s.w)).slice(0, 2), [1, 0]);
    }
  }

  // Raising w strictly lowers the main H1 loop's death filtration value.
  for (let i = 1; i < snapshots.length; i++) {
    assert.ok(
      snapshots[i]!.mainH1.death < snapshots[i - 1]!.mainH1.death,
      `expected main H1 death to decrease from w=${snapshots[i - 1]!.w} to w=${snapshots[i]!.w}`,
    );
  }

  // At w = 0.4: 1 hidden point (index 12), main H1 = (0.0825, 0.3499), 51 simplices.
  const s04 = snapshots.find((s) => s.w === 0.4)!;
  assert.equal(s04.geom.simplexCount, 51);
  assert.deepEqual(s04.geom.hidden, [12]);
  assert.deepEqual(countSimplicesAt(s04.geom, DEFAULT_T), { vertices: 13, edges: 22, triangles: 9 });
  assert.deepEqual(Array.from(bettiNumbers(s04.diagram, DEFAULT_T)).slice(0, 2), [1, 1]);
  assert.equal(fmt(s04.mainH1.birth, 4), "0.0825");
  assert.equal(fmt(s04.mainH1.death, 4), "0.3499");

  // At w = 0.7 (W_MAX): 2 hidden points (indices 12 and 13), main H1 = (0.0825, 0.2489), loop already destroyed at t = 0.25.
  const s07 = snapshots.find((s) => s.w === W_MAX)!;
  assert.equal(s07.geom.simplexCount, 45);
  assert.deepEqual(s07.geom.hidden, [12, 13]);
  assert.deepEqual(countSimplicesAt(s07.geom, DEFAULT_T), { vertices: 12, edges: 21, triangles: 10 });
  assert.deepEqual(Array.from(bettiNumbers(s07.diagram, DEFAULT_T)).slice(0, 2), [1, 0]);
  assert.equal(fmt(s07.mainH1.birth, 4), "0.0825");
  assert.equal(fmt(s07.mainH1.death, 4), "0.2489");
});
