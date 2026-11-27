/**
 * Integration test of the Box filtration figure (BoxFiltrationExample.tsx): builds the figure's
 * planar point clouds with box-filtration-example.ts, runs `boxFiltrationPersistence` and
 * `bettiNumbers` from `@topolab/tda`, and independently verifies:
 * - every simplex filtration and finite diagram value lies on the `j · stepSize` grid;
 * - box containment (`p_i ∈ B_i(j) ⊆ B_∞(p_i, j · stepSize)`) and monotonicity (`B_i(j) ⊆ B_i(j+1)`);
 * - the Helly nerve at every step directly from box-interval intersections (edges and triangles);
 * - β0 and β1 at every step via independent union-find + F2 Gaussian elimination on ∂2;
 * - exact ℓ∞-Rips behaviour at growth = 1 and discrete behaviour at growth = 0;
 * - the figure's default story, growth slider sweep, and point-drag / keyboard mutations.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { load, pointCloud, boxFiltrationPersistence, bettiNumbers } from "@topolab/tda";
import {
  DEFAULT_GROWTH,
  DEFAULT_STEP,
  DEFAULT_STEP_SIZE,
  activeSimplicesAt,
  clampPoint,
  defaultPoints,
  extractBoxPairs,
  groupBoxPairs,
  isBoxPairActive,
  stepValue,
} from "../../src/tda-docs/examples/box-filtration-example.ts";

await load();

interface Box2D {
  lower: number[];
  upper: number[];
}

/** Whether a set of 2D axis-aligned boxes has a non-empty common intersection (closed intervals). */
function boxesIntersect(boxes: readonly Box2D[]): boolean {
  for (let axis = 0; axis < 2; axis++) {
    let lo = -Infinity;
    let hi = Infinity;
    for (const b of boxes) {
      if (b.lower[axis]! > lo) lo = b.lower[axis]!;
      if (b.upper[axis]! < hi) hi = b.upper[axis]!;
    }
    if (lo > hi) return false;
  }
  return true;
}

/** Independently build the 1- and 2-simplices of the nerve of `boxes` via exact interval intersection. */
function independentNerve(boxes: readonly Box2D[]): {
  edges: [number, number][];
  triangles: [number, number, number][];
} {
  const n = boxes.length;
  const edges: [number, number][] = [];
  const triangles: [number, number, number][] = [];
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      if (!boxesIntersect([boxes[i]!, boxes[j]!])) continue;
      edges.push([i, j]);
      for (let k = j + 1; k < n; k++) {
        if (boxesIntersect([boxes[i]!, boxes[j]!, boxes[k]!])) {
          // Verify Helly property explicitly: pairwise intersection implies triple intersection.
          assert.ok(
            boxesIntersect([boxes[i]!, boxes[k]!]) && boxesIntersect([boxes[j]!, boxes[k]!]),
            `triple (${i},${j},${k}) also intersects pairwise`,
          );
          triangles.push([i, j, k]);
        }
      }
    }
  }
  return { edges, triangles };
}

/**
 * Independent β0 and β1 of a 2-skeleton `(n vertices, edges, triangles)` over F2:
 * - β0 via union-find on `(V, E)`.
 * - rank(∂2) via exact F2 Gaussian elimination on the `|E| × |T|` boundary matrix (represented with BigInt bitsets).
 * - β1 = |E| - (|V| - β0) - rank(∂2).
 */
function independentBetti01(
  nVerts: number,
  edges: readonly [number, number][],
  triangles: readonly [number, number, number][],
): [number, number] {
  const parent = Array.from({ length: nVerts }, (_, i) => i);
  const find = (x: number): number => {
    let r = x;
    while (parent[r]! !== r) r = parent[r]!;
    while (parent[x]! !== r) {
      const next = parent[x]!;
      parent[x] = r;
      x = next;
    }
    return r;
  };
  for (const [u, v] of edges) {
    const ru = find(u);
    const rv = find(v);
    if (ru !== rv) parent[ru] = rv;
  }
  const b0 = new Set(parent.map((_, i) => find(i))).size;

  const edgeIndex = new Map<string, number>();
  edges.forEach(([u, v], idx) => {
    const a = Math.min(u, v);
    const b = Math.max(u, v);
    edgeIndex.set(`${a},${b}`, idx);
  });

  // Each triangle column is a bitset over edge indices (|E| <= 66 fits cleanly in BigInt).
  const basis = new Map<number, bigint>(); // pivot bit -> reduced column
  for (const [a, b, c] of triangles) {
    const verts = [a, b, c].sort((u, v) => u - v);
    const e0 = edgeIndex.get(`${verts[0]},${verts[1]}`);
    const e1 = edgeIndex.get(`${verts[0]},${verts[2]}`);
    const e2 = edgeIndex.get(`${verts[1]},${verts[2]}`);
    assert.ok(e0 !== undefined && e1 !== undefined && e2 !== undefined, "triangle boundary edges exist");
    let col = (1n << BigInt(e0)) ^ (1n << BigInt(e1)) ^ (1n << BigInt(e2));
    while (col !== 0n) {
      // Lowest set bit index as pivot.
      const lowbit = col & -col;
      const pivot = lowbit.toString(2).length - 1;
      const existing = basis.get(pivot);
      if (existing === undefined) {
        basis.set(pivot, col);
        break;
      }
      col ^= existing;
    }
  }
  const rankD2 = basis.size;
  const rankD1 = nVerts - b0;
  const b1 = edges.length - rankD1 - rankD2;
  return [b0, b1];
}

function canonEdges(edges: readonly [number, number][]): string[] {
  return edges.map(([u, v]) => (u < v ? `${u},${v}` : `${v},${u}`)).sort();
}

function canonTriangles(tris: readonly [number, number, number][]): string[] {
  return tris.map((t) => [...t].sort((a, b) => a - b).join(",")).sort();
}

/** Run the exact call `BoxFiltrationExample` makes and check all independent geometric & homological invariants. */
function checkBoxState(pts: [number, number][], growth: number, label: string) {
  const res = boxFiltrationPersistence(pointCloud(pts), {
    stepSize: DEFAULT_STEP_SIZE,
    growth,
    maxSimplexDim: 2,
    boxes: true,
    complex: true,
  });
  const complex = res.complex!;
  const pairs = extractBoxPairs(res.pairs);
  assert.equal(complex.diagnostics.iterationCapHits, 0, `${label}: zero iterationCapHits`);
  assert.equal(complex.stepSize, DEFAULT_STEP_SIZE);
  assert.equal(complex.boxes!.length, complex.numSteps + 1);

  // 1. Every simplex filtration and every finite birth/death is an exact integer multiple of stepSize.
  for (let i = 0; i < complex.filtrations.length; i++) {
    const f = complex.filtrations[i]!;
    const j = Math.round(f / complex.stepSize);
    assert.ok(j >= 0 && j <= complex.numSteps, `${label}: simplex ${i} step ${j} in [0, numSteps]`);
    assert.equal(f, stepValue(j, complex.stepSize), `${label}: simplex ${i} filtration is exact j*stepSize`);
  }
  for (const p of pairs) {
    const jb = Math.round(p.birth / complex.stepSize);
    assert.equal(p.birth, stepValue(jb, complex.stepSize), `${label}: birth on step grid`);
    if (Number.isFinite(p.death)) {
      const jd = Math.round(p.death / complex.stepSize);
      assert.equal(p.death, stepValue(jd, complex.stepSize), `${label}: death on step grid`);
    }
  }

  // 2. Box containment, ℓ∞ ball bound, and monotonicity across steps.
  const eps = 1e-12;
  for (let j = 0; j <= complex.numSteps; j++) {
    const rad = stepValue(j, complex.stepSize);
    const stepBoxes = complex.boxes![j]!;
    assert.equal(stepBoxes.length, pts.length);
    for (let i = 0; i < pts.length; i++) {
      const b = stepBoxes[i]!;
      const p = pts[i]!;
      for (let axis = 0; axis < 2; axis++) {
        if (j === 0) {
          assert.equal(b.lower[axis], p[axis], `${label}: step 0 box lower equals point`);
          assert.equal(b.upper[axis], p[axis], `${label}: step 0 box upper equals point`);
        }
        assert.ok(b.lower[axis]! <= p[axis]! + eps, `${label}: point inside box lower at step ${j}`);
        assert.ok(b.upper[axis]! >= p[axis]! - eps, `${label}: point inside box upper at step ${j}`);
        assert.ok(b.lower[axis]! >= p[axis]! - rad - eps, `${label}: box lower inside ℓ∞ ball at step ${j}`);
        assert.ok(b.upper[axis]! <= p[axis]! + rad + eps, `${label}: box upper inside ℓ∞ ball at step ${j}`);
        if (j > 0) {
          const prev = complex.boxes![j - 1]![i]!;
          assert.ok(b.lower[axis]! <= prev.lower[axis]! + eps, `${label}: lower monotone at step ${j}`);
          assert.ok(b.upper[axis]! >= prev.upper[axis]! - eps, `${label}: upper monotone at step ${j}`);
        }
      }
    }
  }

  // 3 & 4. Independent Helly nerve + independent F2 homology at every step j = 0..numSteps.
  for (let j = 0; j <= complex.numSteps; j++) {
    const active = activeSimplicesAt(complex, j);
    const expected = independentNerve(complex.boxes![j]!);
    assert.deepEqual(canonEdges(active.edges), canonEdges(expected.edges), `${label} step ${j}: nerve edges`);
    assert.deepEqual(
      canonTriangles(active.triangles),
      canonTriangles(expected.triangles),
      `${label} step ${j}: nerve triangles`,
    );

    const val = stepValue(j, complex.stepSize);
    const b = bettiNumbers(res, val);
    const expectedB01 = independentBetti01(pts.length, expected.edges, expected.triangles);
    assert.deepEqual([b[0] ?? 0, b[1] ?? 0], expectedB01, `${label} step ${j}: Betti matches F2 homology`);

    // Active persistence pairs at val must also equal [β0, β1].
    const activeH0 = pairs.filter((p) => p.dim === 0 && isBoxPairActive(p, val)).length;
    const activeH1 = pairs.filter((p) => p.dim === 1 && isBoxPairActive(p, val)).length;
    assert.deepEqual(
      [b[0] ?? 0, b[1] ?? 0],
      [activeH0, activeH1],
      `${label} step ${j}: active pairs match Betti`,
    );
  }

  return { res, complex, pairs };
}

test("default state (growth = 0.5): asymmetric boxes, exact H0/H1 pairs, nerve counts, and story", () => {
  const pts = defaultPoints();
  const { res, complex, pairs } = checkBoxState(pts, DEFAULT_GROWTH, "default α=0.5");

  assert.equal(complex.numSteps, 19);
  assert.equal(complex.numEdges, 66);

  // One essential H0, eleven H0 [0, 0.9), and one H1 [0.9, 1.4).
  const h0 = pairs.filter((p) => p.dim === 0);
  const h1 = pairs.filter((p) => p.dim === 1);
  assert.equal(h0.length, 12);
  assert.equal(h1.length, 1);
  assert.equal(h1[0]!.birth, stepValue(9, DEFAULT_STEP_SIZE));
  assert.equal(h1[0]!.death, stepValue(14, DEFAULT_STEP_SIZE));

  const grouped = groupBoxPairs(pairs);
  const mult11 = grouped.find((g) => g.dim === 0 && g.birth === 0 && Math.abs(g.death - 0.9) < 1e-9);
  assert.ok(mult11);
  assert.equal(mult11.count, 11);

  // At default step j = 9 (t = 0.9): loop is born, 20 edges, 8 triangles, β0 = 1, β1 = 1, and boxes are asymmetric.
  const at9 = activeSimplicesAt(complex, DEFAULT_STEP);
  assert.equal(at9.edges.length, 20);
  assert.equal(at9.triangles.length, 8);
  const b9 = bettiNumbers(res, stepValue(DEFAULT_STEP, DEFAULT_STEP_SIZE));
  assert.deepEqual([b9[0], b9[1]], [1, 1]);
  const hasAsymmetricBox = complex.boxes![DEFAULT_STEP]!.some((b) => {
    const w = b.upper[0]! - b.lower[0]!;
    const h = b.upper[1]! - b.lower[1]!;
    return Math.abs(w - h) > 0.05;
  });
  assert.ok(hasAsymmetricBox, "at α = 0.5 and step 9, boxes grow asymmetrically (non-square rectangles)");

  // At step j = 14 (t = 1.4): loop is destroyed, 64 edges, 200 triangles, β0 = 1, β1 = 0.
  const at14 = activeSimplicesAt(complex, 14);
  assert.equal(at14.edges.length, 64);
  assert.equal(at14.triangles.length, 200);
  const b14 = bettiNumbers(res, stepValue(14, DEFAULT_STEP_SIZE));
  assert.deepEqual([b14[0], b14[1]], [1, 0]);
});

test("growth = 0 (discrete): boxes never grow, 0 edges, 12 essential H0 classes, β0 = 12, β1 = 0", () => {
  const pts = defaultPoints();
  const { complex, pairs } = checkBoxState(pts, 0, "α=0");

  assert.equal(complex.numEdges, 0);
  assert.equal(pairs.length, 12);
  assert.ok(pairs.every((p) => p.dim === 0 && p.birth === 0 && p.death === Infinity));

  for (let j = 0; j <= complex.numSteps; j++) {
    for (let i = 0; i < pts.length; i++) {
      assert.deepEqual(complex.boxes![j]![i]!.lower, pts[i]);
      assert.deepEqual(complex.boxes![j]![i]!.upper, pts[i]);
    }
  }
});

test("growth = 1 (ℓ∞ squares): matches exact ℓ∞-Rips filtration sampled on the stepSize grid", () => {
  const pts = defaultPoints();
  const { complex, pairs } = checkBoxState(pts, 1, "α=1");

  // Every box at step j is the exact ℓ∞ square [p - j*π, p + j*π].
  for (let j = 0; j <= complex.numSteps; j++) {
    const r = stepValue(j, DEFAULT_STEP_SIZE);
    for (let i = 0; i < pts.length; i++) {
      const b = complex.boxes![j]![i]!;
      assert.ok(Math.abs(b.lower[0]! - (pts[i]![0] - r)) < 1e-12);
      assert.ok(Math.abs(b.upper[0]! - (pts[i]![0] + r)) < 1e-12);
      assert.ok(Math.abs(b.lower[1]! - (pts[i]![1] - r)) < 1e-12);
      assert.ok(Math.abs(b.upper[1]! - (pts[i]![1] + r)) < 1e-12);
    }
  }

  // Every edge {u, v} enters at exact step ceil(d_∞(p_u, p_v) / (2 * stepSize)).
  const edgeBirth = new Map<string, number>();
  for (let i = 0; i < complex.filtrations.length; i++) {
    const a = complex.offsets[i]!;
    const b = complex.offsets[i + 1]!;
    if (b - a === 2) {
      const u = complex.vertices[a]!;
      const v = complex.vertices[a + 1]!;
      edgeBirth.set(
        u < v ? `${u},${v}` : `${v},${u}`,
        Math.round(complex.filtrations[i]! / DEFAULT_STEP_SIZE),
      );
    }
  }
  assert.equal(edgeBirth.size, 66);
  for (let u = 0; u < pts.length; u++) {
    for (let v = u + 1; v < pts.length; v++) {
      const dInf = Math.max(Math.abs(pts[u]![0] - pts[v]![0]), Math.abs(pts[u]![1] - pts[v]![1]));
      const expectedStep = Math.ceil(dInf / (2 * DEFAULT_STEP_SIZE) - 1e-12);
      assert.equal(edgeBirth.get(`${u},${v}`), expectedStep, `ℓ∞-Rips birth step for edge (${u},${v})`);
    }
  }

  // Story: H1 loop appears much earlier ([0.3, 0.9)) than at α = 0.5 ([0.9, 1.4)).
  const h1 = pairs.filter((p) => p.dim === 1);
  assert.equal(h1.length, 1);
  assert.equal(h1[0]!.birth, stepValue(3, DEFAULT_STEP_SIZE));
  assert.equal(h1[0]!.death, stepValue(9, DEFAULT_STEP_SIZE));
});

test("growth sweep (0.25, 0.5, 0.75, 1.0): higher aggressiveness creates the H1 loop earlier", () => {
  const pts = defaultPoints();
  const h1Births: number[] = [];
  for (const g of [0.25, 0.5, 0.75, 1.0]) {
    const { pairs } = checkBoxState(pts, g, `α=${g}`);
    const h1 = pairs.filter((p) => p.dim === 1);
    assert.equal(h1.length, 1, `single H1 loop at α=${g}`);
    h1Births.push(h1[0]!.birth);
  }
  assert.deepEqual(h1Births, [
    stepValue(16, DEFAULT_STEP_SIZE),
    stepValue(9, DEFAULT_STEP_SIZE),
    stepValue(6, DEFAULT_STEP_SIZE),
    stepValue(3, DEFAULT_STEP_SIZE),
  ]);
  for (let i = 1; i < h1Births.length; i++) {
    assert.ok(h1Births[i]! < h1Births[i - 1]!, "H1 birth decreases as growth increases");
  }
});

test("dragging point 0 to origin destroys the H1 loop; keyboard nudges satisfy all invariants", () => {
  const dragged = defaultPoints();
  dragged[0] = clampPoint(0, 0);
  const centered = checkBoxState(dragged, DEFAULT_GROWTH, "drag pt0 -> (0,0)");
  assert.equal(centered.complex.numSteps, 11);
  assert.equal(centered.complex.numEdges, 66);
  assert.equal(centered.pairs.filter((p) => p.dim === 1).length, 0, "center point fills loop");

  // Keyboard move: 17 ArrowLeft presses on point 0 (1 - 17*0.06 = -0.02).
  const nudged = defaultPoints();
  nudged[0] = clampPoint(1 - 17 * 0.06, 0);
  const moved = checkBoxState(nudged, DEFAULT_GROWTH, "keyboard pt0 -> (-0.02, 0)");
  assert.equal(moved.complex.numSteps, 11);
  assert.equal(moved.pairs.filter((p) => p.dim === 1).length, 0, "moving point 0 to origin destroys loop");
});
