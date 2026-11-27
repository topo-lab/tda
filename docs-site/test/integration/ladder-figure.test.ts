/**
 * Integration test of the commutative ladders figure: its point clouds and presets (ladder-example.ts)
 * run through the vendored `@topolab/tda/ladder` entry point (`ripsThinningLadder`, `decomposeCL4`) and
 * checked against:
 *  1. an independent Vietoris-Rips thinning filtration built from pairwise Euclidean distances;
 *  2. independent GF(2) simplicial homology at all 8 vertices of CL(4);
 *  3. independent GF(2) inclusion-induced map ranks on all 30 ordered pairs (a, r1) <= (b, r2) in CL(4),
 *     which uniquely determine the interval summand multiplicities including cross-row couplings;
 *  4. each preset and toggled-point story the figure presents.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { pointCloud } from "@topolab/tda";
import { load, ripsThinningLadder, decomposeCL4 } from "@topolab/tda/ladder";
import {
  EDGE_LENGTHS,
  PRESET_CONFIGS,
  cloudPoints,
  complexAtVertex,
  dimAtVertex,
  formatDimVector,
  plainFiltration,
  plainSummands,
  type LadderComplexAtVertex,
  type LadderPresetId,
  type PlainLadderFiltration,
  type PlainSummand,
} from "../../src/tda-docs/examples/ladder-example.ts";

await load();

/** Highest set bit index of a positive BigInt. */
function highestBit(x: bigint): number {
  return x.toString(2).length - 1;
}

/** Rank over GF(2) of a matrix given as row BigInt bitmasks. */
function rankGF2(rows: readonly bigint[]): number {
  const pivots = new Map<number, bigint>();
  for (let r of rows) {
    while (r !== 0n) {
      const p = highestBit(r);
      const existing = pivots.get(p);
      if (existing !== undefined) r ^= existing;
      else {
        pivots.set(p, r);
        break;
      }
    }
  }
  return pivots.size;
}

/** Nullspace basis (as column-index BigInt bitmasks) of an m x n matrix over GF(2). */
function nullspaceGF2(rows: readonly bigint[], cols: number): bigint[] {
  const pivots = new Map<number, bigint>();
  for (let r of rows) {
    while (r !== 0n) {
      const p = highestBit(r);
      const existing = pivots.get(p);
      if (existing !== undefined) r ^= existing;
      else {
        pivots.set(p, r);
        break;
      }
    }
  }
  const pivotCols = [...pivots.keys()].sort((a, b) => a - b);
  for (const p of pivotCols) {
    const rowP = pivots.get(p)!;
    for (const [q, rowQ] of pivots) {
      if (q !== p && (rowQ >> BigInt(p)) & 1n) pivots.set(q, rowQ ^ rowP);
    }
  }
  const basis: bigint[] = [];
  for (let c = 0; c < cols; c++) {
    if (pivots.has(c)) continue;
    let vec = 1n << BigInt(c);
    for (const [p, rowP] of pivots) {
      if ((rowP >> BigInt(c)) & 1n) vec |= 1n << BigInt(p);
    }
    basis.push(vec);
  }
  return basis;
}

const edgeKey = (u: number, v: number) => (u < v ? `${u},${v}` : `${v},${u}`);

/** Independent GF(2) simplicial Betti numbers (b0, b1, b2) of a 2-dimensional complex. */
function independentBetti(complex: LadderComplexAtVertex): readonly [number, number, number] {
  const vIdx = new Map(complex.vertices.map((v, i) => [v, i]));
  const eIdx = new Map(complex.edges.map((e, i) => [edgeKey(e[0], e[1]), i]));

  const d1Rows = new Array<bigint>(complex.vertices.length).fill(0n);
  complex.edges.forEach((e, col) => {
    const bit = 1n << BigInt(col);
    d1Rows[vIdx.get(e[0])!]! ^= bit;
    d1Rows[vIdx.get(e[1])!]! ^= bit;
  });

  const d2Rows = new Array<bigint>(complex.edges.length).fill(0n);
  complex.triangles.forEach((t, col) => {
    const bit = 1n << BigInt(col);
    const [a, b, c] = t;
    for (const [u, v] of [
      [a, b],
      [b, c],
      [a, c],
    ] as const) {
      const row = eIdx.get(edgeKey(u, v));
      assert.notEqual(row, undefined, `missing boundary edge {${u},${v}}`);
      d2Rows[row!]! ^= bit;
    }
  });

  const r1 = rankGF2(d1Rows);
  const r2 = rankGF2(d2Rows);
  const b0 = complex.vertices.length - r1;
  const b1 = complex.edges.length - r1 - r2;
  const b2 = complex.triangles.length - r2;
  assert.equal(
    complex.vertices.length - complex.edges.length + complex.triangles.length,
    b0 - b1 + b2,
    "Euler-Poincare identity",
  );
  return [b0, b1, b2];
}

/** Independent GF(2) rank of the inclusion-induced map H_q(sub) -> H_q(sup) for sub <= sup. */
function inclusionRankGF2(sub: LadderComplexAtVertex, sup: LadderComplexAtVertex, q: 0 | 1): number {
  if (q === 0) {
    const supV = new Map(sup.vertices.map((v, i) => [v, i]));
    const b0Cols = sup.edges.map((e) => (1n << BigInt(supV.get(e[0])!)) | (1n << BigInt(supV.get(e[1])!)));
    const z0Cols = sub.vertices.map((v) => 1n << BigInt(supV.get(v)!));
    return rankGF2([...b0Cols, ...z0Cols]) - rankGF2(b0Cols);
  }

  const subV = new Map(sub.vertices.map((v, i) => [v, i]));
  const subD1 = new Array<bigint>(sub.vertices.length).fill(0n);
  sub.edges.forEach((e, col) => {
    const bit = 1n << BigInt(col);
    subD1[subV.get(e[0])!]! ^= bit;
    subD1[subV.get(e[1])!]! ^= bit;
  });
  const z1Sub = nullspaceGF2(subD1, sub.edges.length);

  const supE = new Map(sup.edges.map((e, i) => [edgeKey(e[0], e[1]), i]));
  const imgZ1 = z1Sub.map((mask) => {
    let supMask = 0n;
    sub.edges.forEach((e, i) => {
      if ((mask >> BigInt(i)) & 1n) supMask |= 1n << BigInt(supE.get(edgeKey(e[0], e[1]))!);
    });
    return supMask;
  });
  const b1Cols = sup.triangles.map((t) => {
    const [a, b, c] = t;
    return (
      (1n << BigInt(supE.get(edgeKey(a, b))!)) |
      (1n << BigInt(supE.get(edgeKey(b, c))!)) |
      (1n << BigInt(supE.get(edgeKey(a, c))!))
    );
  });
  return rankGF2([...b1Cols, ...imgZ1]) - rankGF2(b1Cols);
}

/** Independently constructs the Rips thinning ladder (maxSimplexDim = 2) from Euclidean distances. */
function independentRipsThinning(
  points: readonly (readonly [number, number])[],
  keep: readonly boolean[],
  edgeLengths: readonly number[],
): Map<string, readonly [number, number]> {
  const m = points.length;
  const dist = (i: number, j: number) =>
    Math.hypot(points[i]![0] - points[j]![0], points[i]![1] - points[j]![1]);
  const enterCol = (diam: number): number => {
    for (let c = 0; c < edgeLengths.length; c++) {
      if (diam <= edgeLengths[c]!) return c + 1;
    }
    return 0;
  };
  const out = new Map<string, readonly [number, number]>();
  for (let i = 0; i < m; i++) {
    out.set(`${i}`, [keep[i] ? 1 : 0, 1]);
  }
  for (let i = 0; i < m; i++) {
    for (let j = i + 1; j < m; j++) {
      const col = enterCol(dist(i, j));
      if (col === 0) continue;
      out.set(`${i},${j}`, [keep[i] && keep[j] ? col : 0, col]);
    }
  }
  for (let i = 0; i < m; i++) {
    for (let j = i + 1; j < m; j++) {
      for (let k = j + 1; k < m; k++) {
        const diam = Math.max(dist(i, j), dist(j, k), dist(i, k));
        const col = enterCol(diam);
        if (col === 0) continue;
        out.set(`${i},${j},${k}`, [keep[i] && keep[j] && keep[k] ? col : 0, col]);
      }
    }
  }
  return out;
}

/** Converts a PlainLadderFiltration into a canonical simplex -> [lower, upper] map. */
function filtrationToMap(f: PlainLadderFiltration): Map<string, readonly [number, number]> {
  const out = new Map<string, readonly [number, number]>();
  for (let i = 0; i < f.lower.length; i++) {
    const verts = f.vertices
      .slice(f.offsets[i]!, f.offsets[i + 1]!)
      .sort((a, b) => a - b)
      .join(",");
    out.set(verts, [f.lower[i]!, f.upper[i]!]);
  }
  return out;
}

/** Runs `ripsThinningLadder` + `decomposeCL4` exactly as LadderExample.tsx does. */
function runFigure(withCenter: boolean, keep: readonly boolean[], dim: 0 | 1) {
  const pts = cloudPoints(withCenter).map((p) => [p[0], p[1]]);
  const filt = ripsThinningLadder(pointCloud(pts), {
    keep: [...keep],
    edgeLengths: [...EDGE_LENGTHS],
  });
  const decomp = decomposeCL4(filt, { dim });
  return {
    filtration: plainFiltration(filt),
    summands: plainSummands(decomp.summands),
    isIntervalDecomposable: decomp.isIntervalDecomposable,
  };
}

/**
 * Checks whether an interval summand's support includes (col, row) and returns the expected rank
 * of the structure map (a, r1) -> (b, r2) from the interval decomposition.
 */
function intervalDecompositionRank(
  summands: readonly PlainSummand[],
  n: number,
  a: number,
  r1: 1 | 2,
  b: number,
  r2: 1 | 2,
): number {
  const idx1 = (r1 - 1) * n + (a - 1);
  const idx2 = (r2 - 1) * n + (b - 1);
  let total = 0;
  for (const s of summands) {
    assert.notEqual(s.kind, "non-interval", `unexpected non-interval summand ${s.name}`);
    if ((s.dimensionVector[idx1] ?? 0) > 0 && (s.dimensionVector[idx2] ?? 0) > 0) {
      total += s.multiplicity;
    }
  }
  return total;
}

interface ConfigCase {
  readonly label: string;
  readonly withCenter: boolean;
  readonly keep: readonly boolean[];
}

const CASES: readonly ConfigCase[] = [
  ...(["square", "triangle", "center", "all"] as readonly LadderPresetId[]).map((id) => ({
    label: `preset:${id}`,
    withCenter: PRESET_CONFIGS[id].withCenter,
    keep: PRESET_CONFIGS[id].keep,
  })),
  // Interactive point-toggle states reachable from the cloud picker.
  {
    label: "square+pt1",
    withCenter: false,
    keep: [true, true, true, false, true, false, true, false],
  },
  {
    label: "center+centerKept",
    withCenter: true,
    keep: [true, false, true, false, true, false, true, false, true],
  },
  {
    label: "noneKept",
    withCenter: false,
    keep: [false, false, false, false, false, false, false, false],
  },
];

test("ripsThinningLadder matches independent Euclidean Vietoris-Rips construction on every config", () => {
  for (const cfg of CASES) {
    const pts = cloudPoints(cfg.withCenter);
    const { filtration } = runFigure(cfg.withCenter, cfg.keep, 1);
    const actual = filtrationToMap(filtration);
    const expected = independentRipsThinning(pts, cfg.keep, EDGE_LENGTHS);
    assert.equal(actual.size, expected.size, `${cfg.label}: simplex count`);
    for (const [key, cols] of expected) {
      assert.deepEqual(actual.get(key), cols, `${cfg.label}: simplex {${key}}`);
    }
  }
});

test("dimAtVertex matches independent GF(2) Betti numbers at all 8 CL(4) vertices in H0 and H1", () => {
  for (const cfg of CASES) {
    for (const dim of [0, 1] as const) {
      const { filtration, summands } = runFigure(cfg.withCenter, cfg.keep, dim);
      for (const row of [1, 2] as const) {
        for (let col = 1; col <= 4; col++) {
          const betti = independentBetti(complexAtVertex(filtration, col, row));
          assert.equal(
            dimAtVertex(summands, 4, col, row),
            betti[dim],
            `${cfg.label} H${dim} at (col=${col}, row=${row})`,
          );
        }
      }
    }
  }
});

test("summand couplings match independent GF(2) inclusion ranks on all 30 ordered pairs of CL(4)", () => {
  for (const cfg of CASES) {
    for (const dim of [0, 1] as const) {
      const { filtration, summands, isIntervalDecomposable } = runFigure(cfg.withCenter, cfg.keep, dim);
      assert.equal(isIntervalDecomposable, true, `${cfg.label} H${dim} interval-decomposable`);
      for (const r1 of [1, 2] as const) {
        for (const r2 of [1, 2] as const) {
          if (r1 > r2) continue;
          for (let a = 1; a <= 4; a++) {
            for (let b = a; b <= 4; b++) {
              const sub = complexAtVertex(filtration, a, r1);
              const sup = complexAtVertex(filtration, b, r2);
              const expectedRank = inclusionRankGF2(sub, sup, dim);
              const actualRank = intervalDecompositionRank(summands, 4, a, r1, b, r2);
              assert.equal(actualRank, expectedRank, `${cfg.label} H${dim} map (${a},${r1})->(${b},${r2})`);
            }
          }
        }
      }
    }
  }
});

test("figure stories: square couples, triangle drops row 1, center breaks coupling, all matches rows", () => {
  // Default: square in H1 — 92 simplices, single two-row coupled interval [1,2]_2 ⊔ [2,3]_1.
  const sqH1 = runFigure(PRESET_CONFIGS.square.withCenter, PRESET_CONFIGS.square.keep, 1);
  assert.equal(sqH1.filtration.lower.length, 92);
  assert.equal(sqH1.isIntervalDecomposable, true);
  assert.deepEqual(
    sqH1.summands.map((s) => [s.name, s.multiplicity, s.kind, formatDimVector(s.dimensionVector, 4)]),
    [["[1,2]_2 ⊔ [2,3]_1", 1, "coupled", "[1100/0110]"]],
  );

  // Square in H0: 4 isolated vertices in lower row col 1 merge at col 2.
  const sqH0 = runFigure(PRESET_CONFIGS.square.withCenter, PRESET_CONFIGS.square.keep, 0);
  assert.deepEqual(
    sqH0.summands.map((s) => [s.name, s.multiplicity, s.kind]),
    [
      ["[1,1]_1", 3, "lower"],
      ["[1,4]_2 ⊔ [1,4]_1", 1, "coupled"],
    ],
  );

  // Triangle in H1: 3 kept points form no lower loop, leaving only the upper octagon loop [1,2]_2.
  const triH1 = runFigure(PRESET_CONFIGS.triangle.withCenter, PRESET_CONFIGS.triangle.keep, 1);
  assert.equal(triH1.filtration.lower.length, 92);
  assert.deepEqual(
    triH1.summands.map((s) => [s.name, s.multiplicity, s.kind]),
    [["[1,2]_2", 1, "upper"]],
  );

  // With center point in H1: 129 simplices; center fills upper loop at col 2, breaking coupling into
  // disjoint upper [1,1]_2 and lower [2,3]_1 summands.
  const ctrH1 = runFigure(PRESET_CONFIGS.center.withCenter, PRESET_CONFIGS.center.keep, 1);
  assert.equal(ctrH1.filtration.lower.length, 129);
  assert.deepEqual(
    ctrH1.summands.map((s) => [s.name, s.multiplicity, s.kind]),
    [
      ["[2,3]_1", 1, "lower"],
      ["[1,1]_2", 1, "upper"],
    ],
  );

  // All 8 kept: lower and upper rows are identical in both H0 and H1.
  const allH1 = runFigure(PRESET_CONFIGS.all.withCenter, PRESET_CONFIGS.all.keep, 1);
  assert.deepEqual(
    allH1.summands.map((s) => [s.name, s.multiplicity, s.kind]),
    [["[1,2]_2 ⊔ [1,2]_1", 1, "coupled"]],
  );
  const allH0 = runFigure(PRESET_CONFIGS.all.withCenter, PRESET_CONFIGS.all.keep, 0);
  assert.deepEqual(
    allH0.summands.map((s) => [s.name, s.multiplicity, s.kind]),
    [["[1,4]_2 ⊔ [1,4]_1", 1, "coupled"]],
  );

  // Toggling point 1 into square shortens the lower loop from [2,3]_1 to [2,2]_1.
  const sqPlus1 = runFigure(false, [true, true, true, false, true, false, true, false], 1);
  assert.deepEqual(
    sqPlus1.summands.map((s) => [s.name, s.multiplicity, s.kind]),
    [["[1,2]_2 ⊔ [2,2]_1", 1, "coupled"]],
  );

  // Toggling the center point into the lower row kills the lower loop completely.
  const ctrPlusC = runFigure(true, [true, false, true, false, true, false, true, false, true], 1);
  assert.deepEqual(
    ctrPlusC.summands.map((s) => [s.name, s.multiplicity, s.kind]),
    [["[1,1]_2", 1, "upper"]],
  );
});
