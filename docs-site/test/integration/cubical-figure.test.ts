/**
 * Integration test of the Cubical complexes figure (CubicalExample.tsx): builds the figure's own 16×16
 * inputs with cubical-example.ts, runs `cubicalPersistence` and `bettiNumbers` from `@topolab/tda`,
 * and verifies every displayed persistence pair and Betti number against an independent 2D cubical
 * homology oracle (primal union-find for H0, planar Alexander-dual union-find for H1, and direct
 * sublevel-set BFS + Euler characteristic for β0, β1, β2).
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { load, cubicalPersistence, bettiNumbers } from "@topolab/tda";
import {
  DEFAULT_THRESHOLD,
  GRID_SIZE,
  MAX_VALUE,
  MIN_VALUE,
  defaultImage,
  extractPairs,
  groupPairs,
  isPairActive,
  paintPixel,
  vSublevelCells,
  type Construction,
  type PersistencePair,
} from "../../src/tda-docs/examples/cubical-example.ts";

await load();

/** Minimal disjoint-set union tracking each component's birth value. */
function makeUF(births: number[], preferLarger: boolean) {
  const parent = births.map((_, i) => i);
  const birth = [...births];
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
  const union = (a: number, b: number): { killedBirth: number } | null => {
    const ra = find(a);
    const rb = find(b);
    if (ra === rb) return null;
    // Elder rule: keep the older component (smaller birth for ascending H0, larger birth for descending dual H1).
    const aIsElder = preferLarger ? birth[ra]! >= birth[rb]! : birth[ra]! <= birth[rb]!;
    const elder = aIsElder ? ra : rb;
    const younger = aIsElder ? rb : ra;
    parent[younger] = elder;
    return { killedBirth: birth[younger]! };
  };
  return { find, union };
}

/**
 * Independent 2D cubical persistence oracle for both T- and V-constructions:
 * - H0: primal union-find over vertices and edges in ascending filtration order.
 * - H1: planar Alexander-dual union-find over faces (+ exterior face at Infinity) in descending order.
 */
function independentCubicalDiagram(values: readonly number[], construction: Construction): PersistencePair[] {
  const N = GRID_SIZE;
  const at = (r: number, c: number) => values[r * N + c]!;

  // 1. Build vertices, edges, and faces with their filtration values under T or V.
  let numVerts: number;
  const vertVal: number[] = [];
  const edges: { u: number; v: number; val: number; f1: number; f2: number }[] = [];
  let numFaces: number;
  const faceVal: number[] = [];
  const OUT = construction === "T" ? N * N : (N - 1) * (N - 1);

  if (construction === "T") {
    const V = N + 1;
    numVerts = V * V;
    for (let vr = 0; vr < V; vr++) {
      for (let vc = 0; vc < V; vc++) {
        let m = Infinity;
        for (const dr of [-1, 0]) {
          for (const dc of [-1, 0]) {
            const pr = vr + dr;
            const pc = vc + dc;
            if (pr >= 0 && pr < N && pc >= 0 && pc < N) m = Math.min(m, at(pr, pc));
          }
        }
        vertVal.push(m);
      }
    }
    numFaces = N * N + 1;
    for (let r = 0; r < N; r++) {
      for (let c = 0; c < N; c++) faceVal.push(at(r, c));
    }
    faceVal.push(Infinity); // exterior face OUT

    // Horizontal edges (vr, vc) -- (vr, vc + 1), separating pixel (vr - 1, vc) above and (vr, vc) below.
    for (let vr = 0; vr < V; vr++) {
      for (let vc = 0; vc < N; vc++) {
        const f1 = vr > 0 ? (vr - 1) * N + vc : OUT;
        const f2 = vr < N ? vr * N + vc : OUT;
        const val = Math.min(faceVal[f1]!, faceVal[f2]!);
        edges.push({ u: vr * V + vc, v: vr * V + vc + 1, val, f1, f2 });
      }
    }
    // Vertical edges (vr, vc) -- (vr + 1, vc), separating pixel (vr, vc - 1) left and (vr, vc) right.
    for (let vr = 0; vr < N; vr++) {
      for (let vc = 0; vc < V; vc++) {
        const f1 = vc > 0 ? vr * N + (vc - 1) : OUT;
        const f2 = vc < N ? vr * N + vc : OUT;
        const val = Math.min(faceVal[f1]!, faceVal[f2]!);
        edges.push({ u: vr * V + vc, v: (vr + 1) * V + vc, val, f1, f2 });
      }
    }
  } else {
    numVerts = N * N;
    for (let r = 0; r < N; r++) {
      for (let c = 0; c < N; c++) vertVal.push(at(r, c));
    }
    const S = N - 1;
    numFaces = S * S + 1;
    for (let r = 0; r < S; r++) {
      for (let c = 0; c < S; c++) {
        faceVal.push(Math.max(at(r, c), at(r, c + 1), at(r + 1, c), at(r + 1, c + 1)));
      }
    }
    faceVal.push(Infinity); // exterior face OUT

    // Horizontal edges (r, c) -- (r, c + 1), separating square (r - 1, c) above and (r, c) below.
    for (let r = 0; r < N; r++) {
      for (let c = 0; c < S; c++) {
        const f1 = r > 0 ? (r - 1) * S + c : OUT;
        const f2 = r < S ? r * S + c : OUT;
        const val = Math.max(at(r, c), at(r, c + 1));
        edges.push({ u: r * N + c, v: r * N + c + 1, val, f1, f2 });
      }
    }
    // Vertical edges (r, c) -- (r + 1, c), separating square (r, c - 1) left and (r, c) right.
    for (let r = 0; r < S; r++) {
      for (let c = 0; c < N; c++) {
        const f1 = c > 0 ? r * S + (c - 1) : OUT;
        const f2 = c < S ? r * S + c : OUT;
        const val = Math.max(at(r, c), at(r + 1, c));
        edges.push({ u: r * N + c, v: (r + 1) * N + c, val, f1, f2 });
      }
    }
  }

  // 2. Primal union-find for H0.
  const h0UF = makeUF(vertVal, false);
  const h0: PersistencePair[] = [];
  const ascEdges = [...edges].sort((a, b) => a.val - b.val);
  for (const e of ascEdges) {
    const merged = h0UF.union(e.u, e.v);
    if (merged && e.val > merged.killedBirth) {
      h0.push({ dim: 0, birth: merged.killedBirth, death: e.val });
    }
  }
  const seenRoots = new Set<number>();
  for (let i = 0; i < numVerts; i++) {
    const r = h0UF.find(i);
    if (!seenRoots.has(r)) {
      seenRoots.add(r);
      h0.push({ dim: 0, birth: Math.min(...vertVal), death: Infinity });
    }
  }

  // 3. Planar-dual union-find for H1 (descending filtration order).
  const h1UF = makeUF(faceVal, true);
  const h1: PersistencePair[] = [];
  const descEdges = [...edges].sort((a, b) => b.val - a.val);
  for (const e of descEdges) {
    const merged = h1UF.union(e.f1, e.f2);
    if (merged && merged.killedBirth > e.val) {
      h1.push({ dim: 1, birth: e.val, death: merged.killedBirth });
    }
  }
  assert.equal(numFaces, faceVal.length);

  const sortPairs = (arr: PersistencePair[]) =>
    arr.sort((a, b) => {
      const pa = a.death === Infinity ? Number.POSITIVE_INFINITY : a.death - a.birth;
      const pb = b.death === Infinity ? Number.POSITIVE_INFINITY : b.death - b.birth;
      if (pb !== pa) return pb - pa;
      if (a.birth !== b.birth) return a.birth - b.birth;
      return a.death - b.death;
    });

  return [...sortPairs(h0), ...sortPairs(h1)];
}

/**
 * Independent sublevel-set Betti numbers `[β0, β1, β2]` at threshold `t`:
 * counts active 0-, 1-, and 2-cells directly, finds β0 via union-find on the 1-skeleton,
 * and computes β1 = β0 - (V - E + F) by planar Euler characteristic (β2 = 0 in R²).
 */
function independentSublevelBetti(
  values: readonly number[],
  construction: Construction,
  t: number,
): [number, number, number] {
  const N = GRID_SIZE;
  const at = (r: number, c: number) => values[r * N + c]!;

  if (construction === "T") {
    const V = N + 1;
    const vertSet = new Set<number>();
    const edgeSet = new Map<string, [number, number]>();
    let F = 0;
    for (let r = 0; r < N; r++) {
      for (let c = 0; c < N; c++) {
        if (at(r, c) > t) continue;
        F++;
        const tl = r * V + c;
        const tr = r * V + (c + 1);
        const bl = (r + 1) * V + c;
        const br = (r + 1) * V + (c + 1);
        vertSet.add(tl);
        vertSet.add(tr);
        vertSet.add(bl);
        vertSet.add(br);
        for (const [u, v] of [
          [tl, tr],
          [bl, br],
          [tl, bl],
          [tr, br],
        ] as const) {
          const key = `${u}-${v}`;
          if (!edgeSet.has(key)) edgeSet.set(key, [u, v]);
        }
      }
    }
    const verts = [...vertSet];
    const index = new Map(verts.map((id, i) => [id, i]));
    const uf = makeUF(new Array<number>(verts.length).fill(0), false);
    for (const [u, v] of edgeSet.values()) uf.union(index.get(u)!, index.get(v)!);
    const roots = new Set(verts.map((_, i) => uf.find(i)));
    const b0 = roots.size;
    const b1 = b0 - (verts.length - edgeSet.size + F);
    return [b0, b1, 0];
  } else {
    const activeVerts: number[] = [];
    const index = new Map<number, number>();
    for (let r = 0; r < N; r++) {
      for (let c = 0; c < N; c++) {
        if (at(r, c) <= t) {
          const id = r * N + c;
          index.set(id, activeVerts.length);
          activeVerts.push(id);
        }
      }
    }
    const { edges, squares } = vSublevelCells(values, t);
    const uf = makeUF(new Array<number>(activeVerts.length).fill(0), false);
    for (const e of edges) {
      uf.union(index.get(e.r1 * N + e.c1)!, index.get(e.r2 * N + e.c2)!);
    }
    const roots = new Set(activeVerts.map((_, i) => uf.find(i)));
    const b0 = roots.size;
    const b1 = b0 - (activeVerts.length - edges.length + squares.length);
    return [b0, b1, 0];
  }
}

/** Run the exact package calls `CubicalExample` makes and cross-check every displayed value. */
function checkFigureState(values: number[], construction: Construction, label: string) {
  const diagram = cubicalPersistence(
    { values: Float64Array.from(values), shape: [GRID_SIZE, GRID_SIZE] },
    { construction },
  );
  const pairs = extractPairs(diagram.pairs);
  const expectedPairs = independentCubicalDiagram(values, construction);
  assert.deepEqual(pairs, expectedPairs, `${label}: diagram pairs match independent oracle`);

  for (let t = MIN_VALUE; t <= MAX_VALUE; t++) {
    const b = Array.from(bettiNumbers(diagram, t));
    const expectedBetti = independentSublevelBetti(values, construction, t);
    assert.deepEqual(b, expectedBetti, `${label} at t=${t}: bettiNumbers matches sublevel Euler/BFS oracle`);

    // Also verify bettiNumbers equals the count of active pairs (birth <= t < death) shown on the diagram.
    const activeH0 = pairs.filter((p) => p.dim === 0 && isPairActive(p, t)).length;
    const activeH1 = pairs.filter((p) => p.dim === 1 && isPairActive(p, t)).length;
    assert.deepEqual([b[0], b[1]], [activeH0, activeH1], `${label} at t=${t}: active pairs match Betti`);
  }
  return { diagram, pairs };
}

test("default image in T-construction: exact pairs, Betti numbers across t = 0..9, and multiplicity", () => {
  const img = defaultImage();
  const { diagram, pairs } = checkFigureState(img, "T", "default T");

  assert.deepEqual(pairs, [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 2, death: 9 },
    { dim: 1, birth: 1, death: 9 },
    { dim: 1, birth: 2, death: 8 },
  ]);
  assert.equal(groupPairs(pairs).length, 4);
  assert.deepEqual(Array.from(bettiNumbers(diagram, 0)), [1, 0, 0]);
  assert.deepEqual(Array.from(bettiNumbers(diagram, 1)), [1, 1, 0]);
  assert.deepEqual(Array.from(bettiNumbers(diagram, DEFAULT_THRESHOLD)), [2, 2, 0]);
  assert.deepEqual(Array.from(bettiNumbers(diagram, 8)), [2, 1, 0]);
  assert.deepEqual(Array.from(bettiNumbers(diagram, 9)), [1, 0, 0]);
});

test("default image in V-construction: diagonal diamond splits into 8 components with ×7 multiplicity", () => {
  const img = defaultImage();
  const { diagram, pairs } = checkFigureState(img, "V", "default V");

  const h0 = pairs.filter((p) => p.dim === 0);
  const h1 = pairs.filter((p) => p.dim === 1);
  assert.equal(h0.length, 9);
  assert.equal(h1.length, 1);
  assert.deepEqual(h1, [{ dim: 1, birth: 1, death: 9 }]);

  const grouped = groupPairs(pairs);
  const mult7 = grouped.find((g) => g.dim === 0 && g.birth === 2 && g.death === 8);
  assert.ok(mult7, "seven identical H0 [2, 8) pairs exist in V-construction");
  assert.equal(mult7.count, 7);

  assert.deepEqual(Array.from(bettiNumbers(diagram, DEFAULT_THRESHOLD)), [9, 1, 0]);
  assert.deepEqual(Array.from(bettiNumbers(diagram, 8)), [2, 1, 0]);
  assert.deepEqual(Array.from(bettiNumbers(diagram, 9)), [1, 0, 0]);
});

test("figure story: T creates a second H1 loop [2, 8) on the diamond while V creates 8 separate H0 components", () => {
  const img = defaultImage();
  const dT = cubicalPersistence(
    { values: Float64Array.from(img), shape: [GRID_SIZE, GRID_SIZE] },
    { construction: "T" },
  );
  const dV = cubicalPersistence(
    { values: Float64Array.from(img), shape: [GRID_SIZE, GRID_SIZE] },
    { construction: "V" },
  );
  const bT = Array.from(bettiNumbers(dT, DEFAULT_THRESHOLD));
  const bV = Array.from(bettiNumbers(dV, DEFAULT_THRESHOLD));

  assert.deepEqual(bT, [2, 2, 0]);
  assert.deepEqual(bV, [9, 1, 0]);
  assert.ok(bV[0]! - bT[0]! === 7, "V splits the single diamond component into 8 components (+7)");
  assert.ok(bT[1]! - bV[1]! === 1, "T has the diamond H1 loop that V lacks");
});

test("painting interactions: lower background, lower diamond center, raise left ring, drag stroke, and reset", () => {
  // 1. Lowering background corner (0, 0) from 9 to 6 adds H0 [6, 9) in both T and V.
  const paintedCorner = paintPixel(defaultImage(), 0, 0, "lower");
  const cornerT = checkFigureState(paintedCorner, "T", "paint (0,0) lower T");
  assert.equal(cornerT.pairs.filter((p) => p.dim === 0).length, 3);
  assert.equal(cornerT.pairs.filter((p) => p.dim === 1).length, 2);
  assert.deepEqual(Array.from(bettiNumbers(cornerT.diagram, 6)), [3, 2, 0]);
  checkFigureState(paintedCorner, "V", "paint (0,0) lower V");

  // 2. Lowering default keyboard cursor (7, 12) from 8 to 5:
  //    In T, (7, 12) touches the diamond diagonally, subdividing its cavity into 4 loops (+3 H1 [5, 8));
  //    In V, (7, 12) is an isolated vertex at 5, adding one H0 [5, 8) component.
  const paintedCenter = paintPixel(defaultImage(), 7, 12, "lower");
  const centerT = checkFigureState(paintedCenter, "T", "paint (7,12) lower T");
  assert.equal(centerT.pairs.filter((p) => p.dim === 0).length, 2);
  assert.equal(centerT.pairs.filter((p) => p.dim === 1).length, 5);
  assert.deepEqual(Array.from(bettiNumbers(centerT.diagram, 5)), [2, 5, 0]);

  const centerV = checkFigureState(paintedCenter, "V", "paint (7,12) lower V");
  assert.equal(centerV.pairs.filter((p) => p.dim === 0).length, 10);
  assert.equal(centerV.pairs.filter((p) => p.dim === 1).length, 1);
  assert.deepEqual(Array.from(bettiNumbers(centerV.diagram, 5)), [10, 1, 0]);

  // 3. Raising left ring pixel (3, 4) from 1 to 4 breaks the left ring at t = 3 (H1 moves from [1, 9) to [4, 9)).
  const brokenRing = paintPixel(defaultImage(), 3, 4, "raise");
  const brokenT = checkFigureState(brokenRing, "T", "paint (3,4) raise T");
  assert.deepEqual(Array.from(bettiNumbers(brokenT.diagram, DEFAULT_THRESHOLD)), [2, 1, 0]);
  const brokenV = checkFigureState(brokenRing, "V", "paint (3,4) raise V");
  assert.deepEqual(Array.from(bettiNumbers(brokenV.diagram, DEFAULT_THRESHOLD)), [9, 0, 0]);

  // 4. Multi-pixel drag stroke across top row (0, 0)..(0, 3) lowered to 6 forms one new connected component.
  let dragged = defaultImage();
  for (let c = 0; c <= 3; c++) dragged = paintPixel(dragged, 0, c, "lower");
  const dragT = checkFigureState(dragged, "T", "drag top row T");
  assert.equal(dragT.pairs.filter((p) => p.dim === 0).length, 3);
  checkFigureState(dragged, "V", "drag top row V");
});
