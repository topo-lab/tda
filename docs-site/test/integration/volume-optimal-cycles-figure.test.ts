/**
 * Integration tests of the Volume-optimal cycles figure: builds the exact input of
 * VolumeOptimalCyclesExample.tsx through `@topolab/tda` and verifies every returned cycle,
 * bounded volume, boundary identity, filtration condition, Euclidean radius and optimality
 * against independent algebraic and dual-graph checks.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { alphaComplex, load, materialize, persistence, pointCloud, volumeOptimalCycles } from "@topolab/tda";
import {
  DIAGRAM_MAX,
  MIN_PERSISTENCE,
  VOC_POINTS,
  fmt3,
  meshEdgesOf,
  sortCycles,
  vocRows,
} from "../../src/tda-docs/examples/volume-optimal-cycles-example.ts";

await load();

const complex = alphaComplex(pointCloud(vocRows()));
const simplices = materialize(complex);
const meshEdges = meshEdgesOf(simplices);
const rawCycles = volumeOptimalCycles(complex, { dim: 1, minPersistence: MIN_PERSISTENCE });
const cycles = sortCycles(materialize(rawCycles));

const keyOf = (verts: readonly number[]) => [...verts].sort((a, b) => a - b).join(",");

const filtrationByKey = new Map<string, number>();
for (const s of simplices) filtrationByKey.set(keyOf(s.vertices), s.filtration);

/** Squared 2D distance between two planar points in VOC_POINTS. */
function distSq2(i: number, j: number): number {
  const a = VOC_POINTS[i]!;
  const b = VOC_POINTS[j]!;
  const dx = a[0] - b[0];
  const dy = a[1] - b[1];
  return dx * dx + dy * dy;
}

/** Squared circumradius of planar triangle (i, j, k) computed directly from coordinates. */
function triangleCircumradiusSq2(i: number, j: number, k: number): number {
  const a = VOC_POINTS[i]!;
  const b = VOC_POINTS[j]!;
  const c = VOC_POINTS[k]!;
  const ab2 = distSq2(i, j);
  const bc2 = distSq2(j, k);
  const ca2 = distSq2(k, i);
  const twiceArea = Math.abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
  return (ab2 * bc2 * ca2) / (4 * twiceArea * twiceArea);
}

test("every cycle is the exact Z/2 boundary of its volume, has empty boundary, and matches cycleVertices", () => {
  assert.equal(cycles.length, 5);
  for (let idx = 0; idx < cycles.length; idx++) {
    const c = cycles[idx]!;
    // 1. Compute Z/2 boundary ∂2(volumeSimplices) directly by parity of triangle edges.
    const edgeParity = new Map<string, number>();
    for (const tri of c.volumeSimplices) {
      assert.equal(tri.length, 3, `cycle #${idx + 1} volume simplex is a triangle`);
      const s = [...tri].sort((a, b) => a - b);
      for (const e of [
        [s[0]!, s[1]!],
        [s[1]!, s[2]!],
        [s[0]!, s[2]!],
      ]) {
        const k = `${e[0]},${e[1]}`;
        edgeParity.set(k, (edgeParity.get(k) ?? 0) ^ 1);
      }
    }
    const boundaryFromVolume = [...edgeParity.entries()]
      .filter(([, p]) => p === 1)
      .map(([k]) => k)
      .sort();
    const reportedCycleEdges = c.cycleSimplices.map((e) => keyOf(e)).sort();
    assert.deepEqual(
      reportedCycleEdges,
      boundaryFromVolume,
      `cycle #${idx + 1} cycleSimplices equals ∂2(volumeSimplices) over Z/2`,
    );

    // 2. Compute Z/2 boundary ∂1(cycleSimplices): every vertex must have even degree (in fact degree 2 for a simple loop).
    const deg = new Map<number, number>();
    for (const e of c.cycleSimplices) {
      assert.equal(e.length, 2, `cycle #${idx + 1} boundary simplex is an edge`);
      deg.set(e[0]!, (deg.get(e[0]!) ?? 0) + 1);
      deg.set(e[1]!, (deg.get(e[1]!) ?? 0) + 1);
    }
    for (const [v, d] of deg.entries()) {
      assert.equal(d % 2, 0, `cycle #${idx + 1} vertex ${v} has even degree (∂1 = 0)`);
      assert.equal(d, 2, `cycle #${idx + 1} is a simple closed loop at vertex ${v}`);
    }

    // 3. cycleVertices matches the exact distinct vertices of cycleSimplices.
    const expectedVerts = [...deg.keys()].sort((a, b) => a - b);
    assert.deepEqual(
      [...c.cycleVertices].sort((a, b) => a - b),
      expectedVerts,
    );
  }
});

test("every volume satisfies Obayashi's persistent-volume filtration rules and exact Euclidean radii", () => {
  for (let idx = 0; idx < cycles.length; idx++) {
    const c = cycles[idx]!;
    assert.ok(c.birth >= 0 && c.death <= DIAGRAM_MAX, `cycle #${idx + 1} fits diagram axes`);
    assert.ok(c.death - c.birth > MIN_PERSISTENCE, `cycle #${idx + 1} exceeds MIN_PERSISTENCE`);

    // All boundary edges exist in the complex with filtration <= birth, and at least one attains birth.
    let maxEdgeFilt = -Infinity;
    for (const e of c.cycleSimplices) {
      const f = filtrationByKey.get(keyOf(e));
      assert.ok(f !== undefined, `cycle #${idx + 1} edge in alpha complex`);
      assert.ok(f <= c.birth + 1e-12, `cycle #${idx + 1} edge enters by birth`);
      if (f > maxEdgeFilt) maxEdgeFilt = f;
    }
    assert.ok(Math.abs(maxEdgeFilt - c.birth) < 1e-12, `cycle #${idx + 1} attains birth on its boundary`);

    // All volume triangles exist in the complex with birth < filtration <= death, and max attains death.
    let maxTriFilt = -Infinity;
    let deathTri: number[] | null = null;
    for (const tri of c.volumeSimplices) {
      const f = filtrationByKey.get(keyOf(tri));
      assert.ok(f !== undefined, `cycle #${idx + 1} triangle in alpha complex`);
      assert.ok(f > c.birth + 1e-12, `cycle #${idx + 1} volume triangle enters strictly after birth`);
      assert.ok(f <= c.death + 1e-12, `cycle #${idx + 1} volume triangle enters by death`);
      if (f > maxTriFilt) {
        maxTriFilt = f;
        deathTri = tri;
      }
    }
    assert.ok(Math.abs(maxTriFilt - c.death) < 1e-12, `cycle #${idx + 1} attains death on a volume triangle`);

    // Hand-computed geometry: death equals the squared circumradius of the death triangle,
    // and birth equals the squared half-edge length of a boundary edge.
    const r2 = triangleCircumradiusSq2(deathTri![0]!, deathTri![1]!, deathTri![2]!);
    assert.ok(Math.abs(r2 - c.death) < 1e-12, `cycle #${idx + 1} death equals hand-computed circumradius^2`);

    const birthMatchesHalfEdge = c.cycleSimplices.some(
      ([u, v]) => Math.abs(distSq2(u!, v!) / 4 - c.birth) < 1e-12,
    );
    assert.ok(birthMatchesHalfEdge, `cycle #${idx + 1} birth equals hand-computed half-edge^2`);
  }
});

test("returned pairs match independent persistence() and each volume equals the exact dual-graph component", () => {
  // 1. Independent persistence() call agrees on the exact 5 finite H1 pairs with persistence > MIN_PERSISTENCE.
  const diag = persistence(complex);
  const h1Raw = diag.pairs[1]!;
  const expectedPairs: [number, number][] = [];
  for (let i = 0; i + 1 < h1Raw.length; i += 2) {
    const b = h1Raw[i]!;
    const d = h1Raw[i + 1]!;
    if (Number.isFinite(d) && d - b > MIN_PERSISTENCE) expectedPairs.push([b, d]);
  }
  expectedPairs.sort((a, b) => b[1] - b[0] - (a[1] - a[0]) || a[0] - b[0]);
  assert.equal(cycles.length, expectedPairs.length);
  for (let i = 0; i < cycles.length; i++) {
    assert.ok(Math.abs(cycles[i]!.birth - expectedPairs[i]![0]) < 1e-12);
    assert.ok(Math.abs(cycles[i]!.death - expectedPairs[i]![1]) < 1e-12);
  }

  // 2. Independent dual-graph BFS (Alexander duality in 2D): starting from the death triangle and
  // crossing only interior edges with filtration > birth recovers the exact unique minimal volume.
  const triangles = simplices.filter((s) => s.vertices.length === 3);
  const edgeToTris = new Map<string, number[]>();
  triangles.forEach((tri, tIdx) => {
    const s = [...tri.vertices].sort((a, b) => a - b);
    for (const e of [`${s[0]},${s[1]}`, `${s[1]},${s[2]}`, `${s[0]},${s[2]}`]) {
      const list = edgeToTris.get(e) ?? [];
      list.push(tIdx);
      edgeToTris.set(e, list);
    }
  });

  for (let idx = 0; idx < cycles.length; idx++) {
    const c = cycles[idx]!;
    const startIdx = triangles.findIndex((t) => Math.abs(t.filtration - c.death) < 1e-12);
    assert.ok(startIdx >= 0, `found death triangle for cycle #${idx + 1}`);

    const visited = new Set<number>([startIdx]);
    const queue = [startIdx];
    while (queue.length > 0) {
      const cur = queue.shift()!;
      const s = [...triangles[cur]!.vertices].sort((a, b) => a - b);
      for (const e of [`${s[0]},${s[1]}`, `${s[1]},${s[2]}`, `${s[0]},${s[2]}`]) {
        const edgeFilt = filtrationByKey.get(e)!;
        // Never cross edges already alive at birth.
        if (edgeFilt <= c.birth + 1e-12) continue;
        for (const nb of edgeToTris.get(e)!) {
          if (!visited.has(nb)) {
            visited.add(nb);
            queue.push(nb);
          }
        }
      }
    }

    const bfsKeys = [...visited].map((tIdx) => keyOf(triangles[tIdx]!.vertices)).sort();
    const reportedKeys = c.volumeSimplices.map((tri) => keyOf(tri)).sort();
    assert.deepEqual(
      reportedKeys,
      bfsKeys,
      `cycle #${idx + 1} optimal volume matches independent dual-graph BFS component`,
    );
  }
});

test("displayed values and figure story match what the e2e spec asserts for all 5 pairs", () => {
  assert.equal(complex.filtrations.length, 99);
  assert.equal(meshEdges.length, 49);

  const expected = [
    { pair: "(0.050, 0.459)", pers: "0.409", tris: 8, edges: 10, verts: [0, 1, 2, 3, 4, 5, 6, 7, 8, 9] },
    { pair: "(0.070, 0.231)", pers: "0.161", tris: 5, edges: 7, verts: [10, 11, 12, 13, 14, 15, 16] },
    { pair: "(0.082, 0.147)", pers: "0.065", tris: 3, edges: 5, verts: [0, 9, 10, 16, 17] },
    { pair: "(0.056, 0.103)", pers: "0.047", tris: 3, edges: 5, verts: [15, 16, 17, 18, 19] },
    { pair: "(0.061, 0.095)", pers: "0.034", tris: 2, edges: 4, verts: [0, 1, 10, 20] },
  ];

  assert.equal(cycles.length, expected.length);
  expected.forEach((exp, idx) => {
    const c = cycles[idx]!;
    assert.equal(`(${fmt3(c.birth)}, ${fmt3(c.death)})`, exp.pair);
    assert.equal(fmt3(c.persistence), exp.pers);
    assert.equal(c.volumeSimplices.length, exp.tris);
    assert.equal(c.cycleSimplices.length, exp.edges);
    assert.deepEqual(c.cycleVertices, exp.verts);
  });
});
