/**
 * Integration tests of the k-fold cover figure: builds the exact input of KFoldCoverExample.tsx
 * through `@topolab/tda` and verifies every displayed quantity and the guide's story against
 * independent geometric, simplicial and combinatorial checks.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  alphaPersistence,
  bettiNumbers,
  kFoldCoverPersistence,
  load,
  materialize,
  pointCloud,
} from "@topolab/tda";
import {
  DEFAULT_T,
  KFOLD_POINTS,
  K_VALUES,
  OUTLIER_INDEX,
  SLICE_BOUND,
  T_MAX,
  fmt3,
  kFoldRows,
  kthSquaredDistanceGrid,
  pairsOf,
} from "../../src/tda-docs/examples/k-fold-cover-example.ts";

await load();

const results = new Map(
  K_VALUES.map((k) => {
    const res = kFoldCoverPersistence(pointCloud(kFoldRows()), { k, complex: true });
    return [k, { res, pairs: pairsOf(res.pairs), simplices: materialize(res.complex!) }] as const;
  }),
);

/** Independently counts Betti numbers at t directly from persistence pairs: birth <= t < death. */
function independentBetti(pairs: { dim: number; birth: number; death: number }[], t: number): number[] {
  const counts = [0, 0, 0, 0];
  for (const p of pairs) {
    if (p.dim < counts.length && p.birth <= t && t < p.death) counts[p.dim]!++;
  }
  return counts;
}

/** Squared 3D Euclidean distance between two points. */
function distSq3(a: readonly [number, number, number], b: readonly [number, number, number]): number {
  const dx = a[0] - b[0];
  const dy = a[1] - b[1];
  const dz = a[2] - b[2];
  return dx * dx + dy * dy + dz * dz;
}

/** Squared circumradius of a 3D triangle (a, b, c) computed directly from side lengths. */
function triangleCircumradiusSq3(
  a: readonly [number, number, number],
  b: readonly [number, number, number],
  c: readonly [number, number, number],
): number {
  const ab2 = distSq3(a, b);
  const bc2 = distSq3(b, c);
  const ca2 = distSq3(c, a);
  const ux = b[0] - a[0];
  const uy = b[1] - a[1];
  const uz = b[2] - a[2];
  const vx = c[0] - a[0];
  const vy = c[1] - a[1];
  const vz = c[2] - a[2];
  const cx = uy * vz - uz * vy;
  const cy = uz * vx - ux * vz;
  const cz = ux * vy - uy * vx;
  const fourAreaSq = cx * cx + cy * cy + cz * cz;
  return (ab2 * bc2 * ca2) / (4 * fourAreaSq);
}

test("order-k mosaic invariants hold for every k in K_VALUES", () => {
  for (const k of K_VALUES) {
    const { res, simplices } = results.get(k)!;
    const complex = res.complex!;
    assert.equal(complex.diagnostics.intervalAnomalies, 0, `k=${k} has zero interval anomalies`);

    // Every mosaic vertex is a distinct, strictly increasing k-subset of 0..18.
    const seen = new Set<string>();
    for (const subset of complex.mosaicVertices) {
      assert.equal(subset.length, k, `k=${k} mosaic vertex is a k-subset`);
      for (let i = 0; i < subset.length; i++) {
        assert.ok(subset[i]! >= 0 && subset[i]! < KFOLD_POINTS.length);
        if (i > 0) assert.ok(subset[i]! > subset[i - 1]!, "subset indices strictly increasing");
      }
      const key = subset.join(",");
      assert.ok(!seen.has(key), `duplicate mosaic vertex ${key} at k=${k}`);
      seen.add(key);
    }

    // Filtration is monotone from every face to every coface.
    const byKey = new Map<string, number>();
    for (const s of simplices) {
      const sorted = [...s.vertices].sort((a, b) => a - b);
      byKey.set(sorted.join(","), s.filtration);
    }
    for (const s of simplices) {
      if (s.vertices.length <= 1) continue;
      const sorted = [...s.vertices].sort((a, b) => a - b);
      for (let drop = 0; drop < sorted.length; drop++) {
        const faceKey = sorted.filter((_, idx) => idx !== drop).join(",");
        const faceVal = byKey.get(faceKey);
        assert.ok(faceVal !== undefined, `missing face ${faceKey} at k=${k}`);
        assert.ok(faceVal! <= s.filtration + 1e-12, `face ${faceKey} enters after coface at k=${k}`);
      }
    }
  }
});

test("Betti numbers match independent pair counts and simplicial Euler characteristic at slider positions", () => {
  const sampleTs = [0, 0.05, 0.2, 0.3, DEFAULT_T, 0.7, 0.95, T_MAX];
  for (const k of K_VALUES) {
    const { res, pairs, simplices } = results.get(k)!;
    for (const t of sampleTs) {
      const got = Array.from(bettiNumbers(res, t));
      const fromPairs = independentBetti(pairs, t);
      assert.deepEqual(got, fromPairs, `k=${k}, t=${t} bettiNumbers matches pair count`);

      // Independently compute Euler characteristic chi = V - E + F - T of the t-sublevel complex.
      const fVec = [0, 0, 0, 0];
      for (const s of simplices) {
        if (s.filtration <= t) fVec[s.vertices.length - 1]!++;
      }
      const chiSimplicial = fVec[0]! - fVec[1]! + fVec[2]! - fVec[3]!;
      const chiHomology = got[0]! - got[1]! + got[2]! - got[3]!;
      assert.equal(chiHomology, chiSimplicial, `k=${k}, t=${t} Euler characteristic matches`);
    }

    // Extremes: at t = 0, k = 1 has 19 singletons while k >= 2 is empty; at t = T_MAX, one contractible component.
    assert.deepEqual(Array.from(bettiNumbers(res, 0)), [k === 1 ? KFOLD_POINTS.length : 0, 0, 0, 0]);
    assert.deepEqual(Array.from(bettiNumbers(res, T_MAX)), [1, 0, 0, 0]);
  }
});

test("k = 1 matches the ordinary 3D alpha complex and its lead H1 birth/death are exact hand-computed radii", () => {
  const { res, pairs } = results.get(1)!;
  assert.equal(res.complex!.mosaicVertices.length, KFOLD_POINTS.length);

  // Guide contract: k = 1 is the ordinary alpha complex.
  const alphaPairs = pairsOf(alphaPersistence(pointCloud(kFoldRows())).pairs);
  assert.equal(pairs.length, alphaPairs.length);
  for (let i = 0; i < pairs.length; i++) {
    assert.equal(pairs[i]!.dim, alphaPairs[i]!.dim);
    assert.ok(Math.abs(pairs[i]!.birth - alphaPairs[i]!.birth) < 1e-12);
    if (Number.isFinite(pairs[i]!.death)) {
      assert.ok(Math.abs(pairs[i]!.death - alphaPairs[i]!.death) < 1e-12);
    } else {
      assert.equal(alphaPairs[i]!.death, Infinity);
    }
  }

  // Independent hand geometry: lead H1 birth equals squared half-length of a ring edge;
  // lead H1 death equals squared circumradius of a triangle involving the outlier.
  const leadH1 = pairs.find((p) => p.dim === 1)!;
  let birthMatch = false;
  for (let i = 0; i < KFOLD_POINTS.length; i++) {
    for (let j = i + 1; j < KFOLD_POINTS.length; j++) {
      if (Math.abs(distSq3(KFOLD_POINTS[i]!, KFOLD_POINTS[j]!) / 4 - leadH1.birth) < 1e-12) {
        birthMatch = true;
      }
    }
  }
  assert.ok(birthMatch, "k=1 lead H1 birth matches a hand-computed squared half-edge length");

  let deathMatch = false;
  for (let i = 0; i < KFOLD_POINTS.length; i++) {
    for (let j = i + 1; j < KFOLD_POINTS.length; j++) {
      for (let m = j + 1; m < KFOLD_POINTS.length; m++) {
        const r2 = triangleCircumradiusSq3(KFOLD_POINTS[i]!, KFOLD_POINTS[j]!, KFOLD_POINTS[m]!);
        if (Math.abs(r2 - leadH1.death) < 1e-12) {
          deathMatch = true;
        }
      }
    }
  }
  assert.ok(deathMatch, "k=1 lead H1 death matches a hand-computed triangle squared circumradius");
});

test("the figure's story holds: outlier destroys H1 early at k = 1, while k >= 2 recovers the ring cavity", () => {
  const lead = (k: (typeof K_VALUES)[number]) => results.get(k)!.pairs.find((p) => p.dim === 1)!;

  // At k = 1, the outlier destroys the ring's H1 class at 0.319, before DEFAULT_T = 0.45.
  const h1k1 = lead(1);
  assert.ok(h1k1.death < DEFAULT_T, "k=1 H1 dies before DEFAULT_T");
  assert.deepEqual(Array.from(bettiNumbers(results.get(1)!.res, DEFAULT_T)), [1, 0, 0, 0]);

  // Removing the outlier independently confirms the ring alone persists past 0.92 at k = 1.
  const ringOnly = kFoldRows().filter((_, idx) => idx !== OUTLIER_INDEX);
  const ringLead = pairsOf(kFoldCoverPersistence(pointCloud(ringOnly), { k: 1 }).pairs).find(
    (p) => p.dim === 1,
  )!;
  assert.ok(ringLead.death > 0.92, "ring without outlier persists past 0.92");

  // For k = 2, 3, 4, the lone interior outlier cannot be covered k times, so the ring cavity persists past 0.92.
  for (const k of [2, 3, 4] as const) {
    const h1 = lead(k);
    assert.ok(h1.death > 0.92, `k=${k} lead H1 persists past 0.92 (got ${h1.death})`);
    assert.ok(h1.birth < DEFAULT_T && DEFAULT_T < h1.death, `k=${k} lead H1 alive at DEFAULT_T`);
    assert.ok(bettiNumbers(results.get(k)!.res, DEFAULT_T)[1]! >= 1, `k=${k} has beta_1 >= 1 at DEFAULT_T`);
  }
  // At k = 2, the cavity death matches the outlier-free ring's exact death.
  assert.ok(Math.abs(lead(2).death - ringLead.death) < 1e-12);

  // Independent check on the z = 0 slice grid: at (0, 0, 0), k = 1 is covered at DEFAULT_T while k >= 2 is not.
  const n = 21;
  const stride = n + 2;
  const centerIdx = ((n - 1) / 2 + 1) * stride + ((n - 1) / 2 + 1);
  for (const k of K_VALUES) {
    const grid = kthSquaredDistanceGrid(KFOLD_POINTS, k, n, SLICE_BOUND);
    if (k === 1) {
      assert.ok(grid[centerIdx]! <= DEFAULT_T, "origin is covered at k=1, t=DEFAULT_T");
    } else {
      assert.ok(grid[centerIdx]! > DEFAULT_T, `origin is uncovered cavity at k=${k}, t=DEFAULT_T`);
    }
  }
});

test("displayed summary values match what the e2e spec asserts across k and slider positions", () => {
  const expected: Record<
    number,
    { lead: string; pers: string; bettiDefault: number[]; mosaicVertices: number; pairCount: number }
  > = {
    1: {
      lead: "(0.033, 0.319)",
      pers: "0.286",
      bettiDefault: [1, 0, 0, 0],
      mosaicVertices: 19,
      pairCount: 30,
    },
    2: {
      lead: "(0.129, 0.923)",
      pers: "0.794",
      bettiDefault: [1, 1, 0, 0],
      mosaicVertices: 67,
      pairCount: 48,
    },
    3: {
      lead: "(0.278, 0.927)",
      pers: "0.649",
      bettiDefault: [1, 1, 0, 0],
      mosaicVertices: 148,
      pairCount: 58,
    },
    4: {
      lead: "(0.399, 0.931)",
      pers: "0.532",
      bettiDefault: [1, 5, 0, 0],
      mosaicVertices: 218,
      pairCount: 64,
    },
  };

  for (const k of K_VALUES) {
    const { res, pairs } = results.get(k)!;
    const h1 = pairs.find((p) => p.dim === 1)!;
    const exp = expected[k]!;
    assert.equal(`(${fmt3(h1.birth)}, ${fmt3(h1.death)})`, exp.lead);
    assert.equal(fmt3(h1.death - h1.birth), exp.pers);
    assert.deepEqual(Array.from(bettiNumbers(res, DEFAULT_T)), exp.bettiDefault);
    assert.equal(res.complex!.mosaicVertices.length, exp.mosaicVertices);
    assert.equal(pairs.length, exp.pairCount);
  }

  // Additional slider position checked in e2e: k = 1 at t = 0.200 (inside the lead H1 bar).
  assert.deepEqual(Array.from(bettiNumbers(results.get(1)!.res, 0.2)), [1, 1, 0, 0]);
});
