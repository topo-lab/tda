/**
 * Integration test of the zigzag persistence figure: its three operation sequences (zigzag-example.ts)
 * run through the vendored `@topolab/tda` package and checked against independent Z/2 simplicial
 * homology at every step, independent inclusion-map ranks on every monotone segment, and the hand-derived
 * barcodes for each sequence's story.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { load, insertOp, removeOp, zigzagPersistence } from "@topolab/tda";
import {
  DEFAULT_STEP,
  ZIGZAG_SEQUENCES,
  activeBetti,
  complexAt,
  zigzagBarsOf,
  type ComplexSnapshot,
  type ZigzagBar,
  type ZigzagSequenceId,
  type ZigzagStep,
} from "../../src/tda-docs/examples/zigzag-example.ts";

await load();

/** Rank over GF(2) of a matrix given as row bitmasks (number of rows arbitrary, up to 30 columns). */
function rankGF2(rows: readonly number[]): number {
  const basis: number[] = [];
  for (let r of rows) {
    for (const b of basis) {
      const hi = 31 - Math.clz32(b);
      if ((r >>> hi) & 1) r ^= b;
    }
    if (r !== 0) {
      basis.push(r);
      basis.sort((a, b) => b - a);
    }
  }
  return basis.length;
}

/** Nullspace basis (as column-index bitmasks) of an m x n matrix over GF(2), given as m row masks. */
function nullspaceGF2(rows: readonly number[], cols: number): number[] {
  const pivots = new Map<number, number>(); // pivot col -> reduced row mask
  for (let r of rows) {
    while (r !== 0) {
      const p = 31 - Math.clz32(r);
      const existing = pivots.get(p);
      if (existing !== undefined) r ^= existing;
      else {
        pivots.set(p, r);
        break;
      }
    }
  }
  // Back-substitute so each pivot column has a single 1 across all pivot rows.
  const pivotCols = [...pivots.keys()].sort((a, b) => a - b);
  for (const p of pivotCols) {
    const rowP = pivots.get(p)!;
    for (const [q, rowQ] of pivots) {
      if (q !== p && (rowQ >>> p) & 1) pivots.set(q, rowQ ^ rowP);
    }
  }
  const basis: number[] = [];
  for (let c = 0; c < cols; c++) {
    if (pivots.has(c)) continue;
    let vec = 1 << c;
    for (const [p, rowP] of pivots) {
      if ((rowP >>> c) & 1) vec |= 1 << p;
    }
    basis.push(vec);
  }
  return basis;
}

/**
 * Independent simplicial homology over GF(2) computed directly from a ComplexSnapshot's vertices,
 * edges, and triangles. Also asserts d1 o d2 = 0 and the Euler-Poincare identity.
 */
function independentBetti(snap: ComplexSnapshot): readonly [number, number, number] {
  const vIdx = new Map(snap.vertices.map((v, i) => [v, i]));
  const edgeKey = (u: number, v: number) => (u < v ? `${u},${v}` : `${v},${u}`);
  const eIdx = new Map(snap.edges.map((e, i) => [edgeKey(e.verts[0], e.verts[1]), i]));

  // d1: |V| rows, |E| cols
  const d1Rows = new Array<number>(snap.vertices.length).fill(0);
  snap.edges.forEach((e, col) => {
    d1Rows[vIdx.get(e.verts[0])!]! ^= 1 << col;
    d1Rows[vIdx.get(e.verts[1])!]! ^= 1 << col;
  });

  // d2: |E| rows, |T| cols
  const d2Rows = new Array<number>(snap.edges.length).fill(0);
  snap.triangles.forEach((t, col) => {
    const [a, b, c] = t.verts;
    for (const [u, v] of [
      [a, b],
      [b, c],
      [a, c],
    ] as const) {
      const row = eIdx.get(edgeKey(u, v));
      assert.notEqual(row, undefined, `missing boundary edge {${u},${v}}`);
      d2Rows[row!]! ^= 1 << col;
    }
  });

  // Verify d1 o d2 = 0 over GF(2).
  for (let t = 0; t < snap.triangles.length; t++) {
    for (let v = 0; v < snap.vertices.length; v++) {
      let sum = 0;
      for (let e = 0; e < snap.edges.length; e++) {
        if ((d1Rows[v]! >>> e) & 1 && (d2Rows[e]! >>> t) & 1) sum ^= 1;
      }
      assert.equal(sum, 0, "d1 o d2 must vanish over GF(2)");
    }
  }

  const r1 = rankGF2(d1Rows);
  const r2 = rankGF2(d2Rows);
  const b0 = snap.vertices.length - r1;
  const b1 = snap.edges.length - r1 - r2;
  const b2 = snap.triangles.length - r2;

  assert.equal(
    snap.vertices.length - snap.edges.length + snap.triangles.length,
    b0 - b1 + b2,
    "Euler-Poincare identity",
  );
  return [b0, b1, b2];
}

/**
 * Independent rank of the inclusion-induced map H_q(sub) -> H_q(sup) over GF(2), for q in {0, 1},
 * where `sub` is a subcomplex of `sup`.
 */
function inclusionRankGF2(sub: ComplexSnapshot, sup: ComplexSnapshot, q: 0 | 1): number {
  const edgeKey = (u: number, v: number) => (u < v ? `${u},${v}` : `${v},${u}`);
  if (q === 0) {
    const supV = new Map(sup.vertices.map((v, i) => [v, i]));
    // Boundaries B0(sup) = image of d1^sup, each column as a vertex bitmask in sup.
    const b0Cols = sup.edges.map((e) => (1 << supV.get(e.verts[0])!) | (1 << supV.get(e.verts[1])!));
    // Cycles Z0(sub) = all vertices of sub, mapped into sup.
    const z0Cols = sub.vertices.map((v) => 1 << supV.get(v)!);
    return rankGF2([...b0Cols, ...z0Cols]) - rankGF2(b0Cols);
  }
  const subV = new Map(sub.vertices.map((v, i) => [v, i]));
  const subD1 = new Array<number>(sub.vertices.length).fill(0);
  sub.edges.forEach((e, col) => {
    subD1[subV.get(e.verts[0])!]! ^= 1 << col;
    subD1[subV.get(e.verts[1])!]! ^= 1 << col;
  });
  const z1Sub = nullspaceGF2(subD1, sub.edges.length);

  const supE = new Map(sup.edges.map((e, i) => [edgeKey(e.verts[0], e.verts[1]), i]));
  // Image of Z1(sub) inside C1(sup), as edge bitmasks in sup.
  const imgZ1 = z1Sub.map((mask) => {
    let supMask = 0;
    sub.edges.forEach((e, i) => {
      if ((mask >>> i) & 1) supMask |= 1 << supE.get(edgeKey(e.verts[0], e.verts[1]))!;
    });
    return supMask;
  });
  // Boundaries B1(sup) = image of d2^sup, each triangle boundary as an edge bitmask in sup.
  const b1Cols = sup.triangles.map((t) => {
    const [a, b, c] = t.verts;
    return (
      (1 << supE.get(edgeKey(a, b))!) | (1 << supE.get(edgeKey(b, c))!) | (1 << supE.get(edgeKey(a, c))!)
    );
  });
  return rankGF2([...b1Cols, ...imgZ1]) - rankGF2(b1Cols);
}

/** Runs `zigzagPersistence` exactly as ZigzagExample.tsx does. */
function runFigure(steps: readonly ZigzagStep[]): ZigzagBar[] {
  const ops = steps.map((s) =>
    s.type === "insert" ? insertOp(s.cell, [...s.boundary], s.dim) : removeOp(s.cell),
  );
  const z = zigzagPersistence(ops);
  return zigzagBarsOf(z.indexPairs, steps);
}

const SEQUENCE_IDS: readonly ZigzagSequenceId[] = ["break-rebuild", "cap-puncture", "merge-loops"];
const computed = new Map<ZigzagSequenceId, ZigzagBar[]>(
  SEQUENCE_IDS.map((id) => [id, runFigure(ZIGZAG_SEQUENCES[id])]),
);

test("activeBetti matches independent GF(2) simplicial homology at every step of every preset", () => {
  for (const id of SEQUENCE_IDS) {
    const seq = ZIGZAG_SEQUENCES[id];
    const bars = computed.get(id)!;
    for (let step = 0; step < seq.length; step++) {
      const [b0, b1, b2] = independentBetti(complexAt(seq, step));
      assert.equal(b2, 0, `${id} step ${step}: no 2-cycles`);
      assert.deepEqual(activeBetti(bars, step), [b0, b1], `${id} step ${step}`);
    }
  }
});

test("bars spanning every monotone segment match independent GF(2) inclusion-map ranks", () => {
  // On any contiguous segment [a, b] where all operations after a have the same type (all insertions
  // or all removals), K_a and K_b nest, and the number of zigzag bars containing [a, b] must equal
  // the rank of the inclusion-induced map between H_q(K_a) and H_q(K_b).
  for (const id of SEQUENCE_IDS) {
    const seq = ZIGZAG_SEQUENCES[id];
    const bars = computed.get(id)!;
    for (let a = 0; a < seq.length; a++) {
      for (let b = a + 1; b < seq.length; b++) {
        const dir = seq[a + 1]!.type;
        let monotone = true;
        for (let k = a + 1; k <= b; k++) {
          if (seq[k]!.type !== dir) {
            monotone = false;
            break;
          }
        }
        if (!monotone) continue;
        const snapA = complexAt(seq, a);
        const snapB = complexAt(seq, b);
        for (const q of [0, 1] as const) {
          const expectedRank =
            dir === "insert" ? inclusionRankGF2(snapA, snapB, q) : inclusionRankGF2(snapB, snapA, q);
          const spanning = bars.filter((bar) => bar.dim === q && bar.birth <= a && b < bar.death).length;
          assert.equal(spanning, expectedRank, `${id} H${q} monotone ${dir} segment [${a}, ${b}]`);
        }
      }
    }
  }
});

test("break-rebuild story: loop breaks, removal creates and destroys H0, reused ids rebuild loop", () => {
  const bars = computed.get("break-rebuild")!;
  assert.equal(bars.length, 8);
  assert.deepEqual(activeBetti(bars, DEFAULT_STEP["break-rebuild"]), [1, 1]);
  assert.deepEqual(activeBetti(bars, 8), [1, 0]);
  assert.deepEqual(activeBetti(bars, 9), [2, 0]);
  assert.deepEqual(activeBetti(bars, 10), [1, 0]);
  assert.deepEqual(activeBetti(bars, 13), [1, 1]);

  assert.deepEqual(bars, [
    { dim: 0, birth: 0, death: Infinity, birthKind: "insert", deathKind: "persists" },
    { dim: 0, birth: 1, death: 4, birthKind: "insert", deathKind: "insert" },
    { dim: 0, birth: 2, death: 5, birthKind: "insert", deathKind: "insert" },
    { dim: 0, birth: 3, death: 6, birthKind: "insert", deathKind: "insert" },
    { dim: 0, birth: 9, death: 10, birthKind: "remove", deathKind: "remove" },
    { dim: 0, birth: 11, death: 12, birthKind: "insert", deathKind: "insert" },
    { dim: 1, birth: 7, death: 8, birthKind: "insert", deathKind: "remove" },
    { dim: 1, birth: 13, death: Infinity, birthKind: "insert", deathKind: "persists" },
  ]);
});

test("cap-puncture story: H1 exhibits all four finite endpoint combinations (insert/remove x insert/remove)", () => {
  const bars = computed.get("cap-puncture")!;
  assert.equal(bars.length, 8);
  assert.deepEqual(activeBetti(bars, DEFAULT_STEP["cap-puncture"]), [1, 1]);
  assert.deepEqual(activeBetti(bars, 6), [1, 0]); // capped by triangle {0, 1, 2}
  assert.deepEqual(activeBetti(bars, 10), [1, 2]); // both loops open
  assert.deepEqual(activeBetti(bars, 14), [1, 0]); // final removal breaks remaining loop

  const h1 = bars.filter((b) => b.dim === 1);
  assert.deepEqual(h1, [
    { dim: 1, birth: 5, death: 6, birthKind: "insert", deathKind: "insert" },
    { dim: 1, birth: 7, death: 11, birthKind: "remove", deathKind: "insert" },
    { dim: 1, birth: 10, death: 12, birthKind: "insert", deathKind: "remove" },
    { dim: 1, birth: 13, death: 14, birthKind: "remove", deathKind: "remove" },
  ]);
  const kinds = new Set(h1.map((b) => `${b.birthKind}/${b.deathKind}`));
  assert.deepEqual(kinds, new Set(["insert/insert", "remove/insert", "insert/remove", "remove/remove"]));
});

test("merge-loops story: removing shared diagonal merges two loops so one H1 class survives across op 9", () => {
  const bars = computed.get("merge-loops")!;
  assert.equal(bars.length, 7);
  assert.deepEqual(activeBetti(bars, 8), [1, 2]); // two triangles' boundaries sharing diagonal {2, 0}
  assert.deepEqual(activeBetti(bars, DEFAULT_STEP["merge-loops"]), [1, 1]); // op 9 removes diagonal
  assert.deepEqual(activeBetti(bars, 10), [1, 0]); // op 10 removes outer edge {0, 1}
  assert.deepEqual(activeBetti(bars, 11), [1, 1]); // op 11 reinserts diagonal, closing {0, 2, 3}

  const h1 = bars.filter((b) => b.dim === 1);
  assert.deepEqual(h1, [
    { dim: 1, birth: 6, death: 9, birthKind: "insert", deathKind: "remove" },
    { dim: 1, birth: 8, death: 10, birthKind: "insert", deathKind: "remove" },
    { dim: 1, birth: 11, death: Infinity, birthKind: "insert", deathKind: "persists" },
  ]);
  // One H1 bar spans strictly across the removal at op 9 (birth < 9 < death).
  assert.equal(h1.filter((b) => b.birth < 9 && b.death > 9).length, 1);
});
