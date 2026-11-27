/**
 * Integration tests of the Rips complex figure: its inputs (rips-example.ts) through the vendored
 * `@topolab/tda` package, checked against independent geometry, Kruskal MST, graph connectivity,
 * and Z/2 cycle/cocycle invariants.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { bettiNumbers, load, materialize, pointCloud, ripsComplex, ripsPersistence } from "@topolab/tda";
import {
  INITIAL_SCALE,
  POINT_COUNT,
  barsOf,
  extractSimplices,
  fmt,
  initialPoints,
  longestH1PairIndex,
  sampleNoisyCircle,
  scaleMaxFor,
  type Point2D,
  type RepKind,
} from "../../src/tda-docs/examples/rips-example.ts";

await load();

/** Pairwise Euclidean distance between two 2D points. */
function dist(a: Point2D, b: Point2D): number {
  return Math.hypot(a[0] - b[0], a[1] - b[1]);
}

/** Independent Kruskal MST edge lengths on a 2D point cloud (the finite H0 deaths of its Rips filtration). */
function kruskalMstWeights(pts: Point2D[]): number[] {
  const n = pts.length;
  const edges: { u: number; v: number; w: number }[] = [];
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      edges.push({ u: i, v: j, w: dist(pts[i]!, pts[j]!) });
    }
  }
  edges.sort((a, b) => a.w - b.w);

  const parent = Array.from({ length: n }, (_, i) => i);
  const find = (x: number): number => (parent[x] === x ? x : (parent[x] = find(parent[x]!)));
  const mst: number[] = [];
  for (const e of edges) {
    const ru = find(e.u);
    const rv = find(e.v);
    if (ru !== rv) {
      parent[ru] = rv;
      mst.push(e.w);
    }
  }
  return mst;
}

/** Independent connected-component count of the graph with edges of length <= threshold. */
function connectedComponents(pts: Point2D[], threshold: number): number {
  const n = pts.length;
  const parent = Array.from({ length: n }, (_, i) => i);
  const find = (x: number): number => (parent[x] === x ? x : (parent[x] = find(parent[x]!)));
  let comps = n;
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      if (dist(pts[i]!, pts[j]!) <= threshold) {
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

/** Independent edge and triangle filtration values from pairwise Euclidean distances. */
function independentComplex(pts: Point2D[]) {
  const n = pts.length;
  const edgeMap = new Map<string, number>();
  const triMap = new Map<string, number>();
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      edgeMap.set(`${i},${j}`, dist(pts[i]!, pts[j]!));
    }
  }
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      const dij = edgeMap.get(`${i},${j}`)!;
      for (let k = j + 1; k < n; k++) {
        const d = Math.max(dij, edgeMap.get(`${i},${k}`)!, edgeMap.get(`${j},${k}`)!);
        triMap.set(`${i},${j},${k}`, d);
      }
    }
  }
  return { edgeMap, triMap };
}

/** Canonical key for an undirected edge. */
function edgeKey(u: number, v: number): string {
  return u < v ? `${u},${v}` : `${v},${u}`;
}

/** Runs the exact computation performed by `RipsExample.tsx`. */
function runFigure(pts: Point2D[], kind: RepKind) {
  const cloud = pointCloud(pts);
  const complex = ripsComplex(cloud, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
  const diagram = ripsPersistence(cloud, {
    maxDim: 1,
    representatives: { kind, dims: [1] },
  });
  const materialized = diagram.representatives ? materialize(diagram.representatives) : [];
  const { edges, triangles } = extractSimplices(complex);
  const bars = barsOf(diagram.pairs);
  const reps = materialized.filter((r) => r.dim === 1);
  return { complex, diagram, edges, triangles, bars, reps, scaleMax: scaleMaxFor(bars) };
}

/** Checks every independent invariant on a point cloud for both cycle and cocycle representatives. */
function assertAllInvariants(label: string, pts: Point2D[], scales: number[]) {
  const cycRes = runFigure(pts, "cycles");
  const cocRes = runFigure(pts, "cocycles");
  const { edgeMap, triMap } = independentComplex(pts);
  const n = pts.length;

  // 1. Scale and total simplex count: n + C(n,2) + C(n,3).
  assert.equal(cycRes.diagram.scale, "edgeLength", `${label}: scale`);
  assert.equal(cycRes.complex.filtrations.length, n + edgeMap.size + triMap.size, `${label}: simplex count`);
  assert.equal(cycRes.edges.length, edgeMap.size, `${label}: edge count`);
  assert.equal(cycRes.triangles.length, triMap.size, `${label}: triangle count`);

  // 2. Every edge and triangle filtration matches pairwise Euclidean distance / max edge length.
  for (const e of cycRes.edges) {
    const expected = edgeMap.get(edgeKey(e.u, e.v));
    assert.ok(expected !== undefined, `${label}: edge (${e.u}, ${e.v}) exists`);
    assert.ok(Math.abs(e.filtration - expected) < 1e-12, `${label}: edge (${e.u}, ${e.v}) filtration`);
  }
  for (const t of cycRes.triangles) {
    const verts = [t.a, t.b, t.c].sort((a, b) => a - b);
    const expected = triMap.get(`${verts[0]},${verts[1]},${verts[2]}`);
    assert.ok(expected !== undefined, `${label}: triangle (${verts}) exists`);
    assert.ok(Math.abs(t.filtration - expected) < 1e-12, `${label}: triangle (${verts}) filtration`);
  }

  // 3. H0 pairs match Kruskal's MST weights + 1 essential pair (0, Infinity).
  const h0 = cycRes.bars.filter((b) => b.dim === 0);
  assert.equal(h0.length, n, `${label}: n H0 bars`);
  assert.equal(h0[0]!.birth, 0);
  assert.equal(h0[0]!.death, Infinity);
  const h0FiniteDeaths = h0
    .slice(1)
    .map((b) => b.death)
    .sort((a, b) => a - b);
  const mst = kruskalMstWeights(pts);
  assert.equal(h0FiniteDeaths.length, mst.length);
  for (let i = 0; i < mst.length; i++) {
    assert.equal(h0[i + 1]!.birth, 0);
    assert.ok(Math.abs(h0FiniteDeaths[i]! - mst[i]!) < 1e-12, `${label}: MST edge ${i}`);
  }

  // 4. Cycles and cocycles produce identical persistence pairs.
  assert.deepEqual(
    cycRes.bars.map((b) => [b.dim, b.birth, b.death]),
    cocRes.bars.map((b) => [b.dim, b.birth, b.death]),
    `${label}: cycles and cocycles share the same diagram`,
  );

  // 5. At every slider position: Betti numbers match bar counts, β₀ matches independent graph components,
  //    and visible edge/triangle counts match independent distance thresholds.
  for (const s of scales) {
    const betti = Array.from(bettiNumbers(cycRes.diagram, s));
    const expectedB0 = cycRes.bars.filter((b) => b.dim === 0 && b.birth <= s && s < b.death).length;
    const expectedB1 = cycRes.bars.filter((b) => b.dim === 1 && b.birth <= s && s < b.death).length;
    assert.equal(betti[0], expectedB0, `${label} s=${s}: β₀ matches bars`);
    assert.equal(betti[1], expectedB1, `${label} s=${s}: β₁ matches bars`);
    assert.equal(betti[0], connectedComponents(pts, s), `${label} s=${s}: β₀ matches graph components`);

    const visEdges = cycRes.edges.filter((e) => e.filtration <= s).length;
    const visTris = cycRes.triangles.filter((t) => t.filtration <= s).length;
    let indepEdges = 0;
    for (const d of edgeMap.values()) if (d <= s) indepEdges++;
    let indepTris = 0;
    for (const d of triMap.values()) if (d <= s) indepTris++;
    assert.equal(visEdges, indepEdges, `${label} s=${s}: visible edge count`);
    assert.equal(visTris, indepTris, `${label} s=${s}: visible triangle count`);
  }

  // 6. H1 representative cycles: zero boundary mod 2, all edges <= birth, attains birth, sorted unique vertices.
  for (const rep of cycRes.reps) {
    assert.ok(rep.simplices.length >= 3, `${label}: H1 cycle has at least 3 edges`);
    const deg = new Map<number, number>();
    let maxEdge = 0;
    for (let i = 0; i < rep.simplices.length; i++) {
      const [u, v] = rep.simplices[i]!;
      assert.equal(rep.coefficients[i], 1, `${label}: Z/2 coefficient is 1`);
      const d = dist(pts[u!]!, pts[v!]!);
      assert.ok(d <= rep.birth + 1e-12, `${label}: cycle edge (${u},${v}) length ${d} <= birth ${rep.birth}`);
      if (d > maxEdge) maxEdge = d;
      deg.set(u!, (deg.get(u!) ?? 0) + 1);
      deg.set(v!, (deg.get(v!) ?? 0) + 1);
    }
    assert.ok(Math.abs(maxEdge - rep.birth) < 1e-12, `${label}: cycle attains birth`);
    for (const [v, count] of deg) {
      assert.equal(count % 2, 0, `${label}: zero boundary at vertex ${v} (degree ${count})`);
    }
    assert.deepEqual(
      rep.vertices,
      [...deg.keys()].sort((a, b) => a - b),
      `${label}: cycle vertices list`,
    );
  }

  // 7. H1 representative cocycles: vanishes mod 2 on boundary of every triangle entering strictly before death,
  //    contains an edge attaining birth, and pairs to 1 mod 2 with its matching cycle.
  for (const coc of cocRes.reps) {
    assert.ok(coc.simplices.length >= 1, `${label}: H1 cocycle non-empty`);
    const cocEdges = new Set<string>();
    let hasBirthEdge = false;
    for (let i = 0; i < coc.simplices.length; i++) {
      const [u, v] = coc.simplices[i]!;
      assert.equal(coc.coefficients[i], 1);
      const d = dist(pts[u!]!, pts[v!]!);
      assert.ok(
        d >= coc.birth - 1e-12,
        `${label}: cocycle edge (${u},${v}) length ${d} >= birth ${coc.birth}`,
      );
      if (Math.abs(d - coc.birth) < 1e-12) hasBirthEdge = true;
      cocEdges.add(edgeKey(u!, v!));
    }
    assert.ok(hasBirthEdge, `${label}: cocycle includes a birth-length edge`);

    for (const t of cycRes.triangles) {
      if (t.filtration < coc.death - 1e-12) {
        const hits =
          (cocEdges.has(edgeKey(t.a, t.b)) ? 1 : 0) +
          (cocEdges.has(edgeKey(t.b, t.c)) ? 1 : 0) +
          (cocEdges.has(edgeKey(t.a, t.c)) ? 1 : 0);
        assert.equal(hits % 2, 0, `${label}: cocycle vanishes on pre-death triangle (${t.a},${t.b},${t.c})`);
      }
    }

    const matchingCyc = cycRes.reps.find((r) => r.pairIndex === coc.pairIndex);
    if (matchingCyc) {
      let pairing = 0;
      for (const [u, v] of matchingCyc.simplices) {
        if (cocEdges.has(edgeKey(u!, v!))) pairing++;
      }
      assert.equal(pairing % 2, 1, `${label}: Kronecker pairing <cocycle, cycle> === 1 (mod 2)`);
    }
  }

  return { cycRes, cocRes };
}

test("default cloud: documented story, counts, Betti numbers, cycle and cocycle", () => {
  const pts = initialPoints();
  assert.equal(pts.length, POINT_COUNT);
  const { cycRes, cocRes } = assertAllInvariants("default", pts, [0, 0.35, INITIAL_SCALE, 1.2, 1.65, 2]);

  // Story & displayed numbers verified against independent invariants.
  assert.equal(cycRes.scaleMax, 2);
  const h1 = cycRes.bars.filter((b) => b.dim === 1);
  assert.equal(h1.length, 1);
  assert.equal(longestH1PairIndex(cycRes.bars), 0);
  assert.equal(fmt(h1[0]!.birth), "0.576");
  assert.equal(fmt(h1[0]!.death), "1.609");

  // Before birth (s = 0.35): disconnected, no loop yet.
  assert.deepEqual(Array.from(bettiNumbers(cycRes.diagram, 0.35)), [12, 0]);
  assert.equal(cycRes.edges.filter((e) => e.filtration <= 0.35).length, 8);
  assert.equal(cycRes.triangles.filter((t) => t.filtration <= 0.35).length, 0);

  // Default s = 0.75: single connected loop (β₀ = 1, β₁ = 1), 37 edges, 17 triangles.
  assert.deepEqual(Array.from(bettiNumbers(cycRes.diagram, INITIAL_SCALE)), [1, 1]);
  assert.equal(cycRes.edges.filter((e) => e.filtration <= INITIAL_SCALE).length, 37);
  assert.equal(cycRes.triangles.filter((t) => t.filtration <= INITIAL_SCALE).length, 17);

  // Past death (s = 1.65): triangles fill the loop (β₀ = 1, β₁ = 0).
  assert.deepEqual(Array.from(bettiNumbers(cycRes.diagram, 1.65)), [1, 0]);
  assert.equal(cycRes.edges.filter((e) => e.filtration <= 1.65).length, 107);
  assert.equal(cycRes.triangles.filter((t) => t.filtration <= 1.65).length, 240);

  // Representative edge counts.
  assert.equal(cycRes.reps[0]!.simplices.length, 20);
  assert.equal(cocRes.reps[0]!.simplices.length, 12);
});

test("New sample (seeds 8 and 9): preserves noisy-circle loop story and all invariants", () => {
  for (const seed of [8, 9]) {
    const pts = sampleNoisyCircle(seed);
    const { cycRes } = assertAllInvariants(`seed-${seed}`, pts, [0, 0.35, INITIAL_SCALE, 1.65, 2]);
    const h1 = cycRes.bars.filter((b) => b.dim === 1);
    assert.ok(h1.length >= 1, `seed ${seed} has an H1 loop`);
    assert.ok(h1[0]!.death - h1[0]!.birth > 0.7, `seed ${seed} has a persistent H1 loop`);
  }

  // Seed 8 is the first click of "New sample" in RipsExample (seedRef starts at 8).
  const s8 = runFigure(sampleNoisyCircle(8), "cycles");
  const s8Coc = runFigure(sampleNoisyCircle(8), "cocycles");
  const lead = s8.bars.find((b) => b.dim === 1)!;
  assert.equal(fmt(lead.birth), "0.529");
  assert.equal(fmt(lead.death), "1.509");
  assert.equal(s8.reps[0]!.simplices.length, 20);
  assert.equal(s8Coc.reps[0]!.simplices.length, 17);
  assert.deepEqual(Array.from(bettiNumbers(s8.diagram, INITIAL_SCALE)), [1, 1]);
  assert.equal(s8.edges.filter((e) => e.filtration <= INITIAL_SCALE).length, 40);
  assert.equal(s8.triangles.filter((t) => t.filtration <= INITIAL_SCALE).length, 22);
});

test("dragging a point into the centre shortens the loop's death and preserves all invariants", () => {
  const defaultRes = runFigure(initialPoints(), "cycles");
  const defaultDeath = defaultRes.bars.find((b) => b.dim === 1)!.death;

  const dragged = initialPoints();
  dragged[0] = [0, 0];
  const { cycRes } = assertAllInvariants("dragged-centre", dragged, [0, 0.35, INITIAL_SCALE, 1.2, 2]);
  const h1 = cycRes.bars.filter((b) => b.dim === 1);
  // Putting a point at the centre bridges the circle so no H1 loop survives as long as before.
  const maxDeath = h1.length > 0 ? Math.max(...h1.map((b) => b.death)) : 0;
  assert.ok(maxDeath < defaultDeath, `centred point lowers H1 death (${maxDeath} < ${defaultDeath})`);
});
