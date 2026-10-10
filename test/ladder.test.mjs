/**
 * tda-wasm/ladder: the commutative-ladder engine through its TypeScript
 * wrapper (dist/ladder.js over dist/ladder/, built by scripts/build_ladder.sh).
 *
 * The Rust crate carries the mathematical oracles (dense representations,
 * Hom-dimension decompositions, random zigzags); these tests check the wasm
 * surface and wrapper end to end, against:
 *   - the Explorer record ladder/fixtures/cl4_courses.json (courses,
 *     remarks, non-interval dimension vectors, and the record's own bricks
 *     realized as filtrations and decomposed back),
 *   - arXiv:2310.03649 Example 4.10 (coupled vs. uncoupled H_1 classes),
 *   - Rips persistence (the Rust core of the main module) for the row diagrams of
 *     a Rips thinning ladder (Proposition 4.6: δ̃ on a row is that row's
 *     persistence diagram),
 *   - the topoLab.cpd.v1 rules of tda-explorer src/ladders/records.ts.
 */
import { readFileSync } from 'node:fs';
import { test } from 'node:test';
import assert from 'node:assert/strict';

import {
  initLadder,
  ladderVersion,
  intervalApproximation,
  connectedPersistenceDiagram,
  decomposeCL4,
  courseRank,
  cl4Catalogue,
  ripsThinningLadder,
  flattenLadderFiltration,
  ladderIntervalName,
  clnCatalogue,
} from '../dist/ladder.js';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';
import {
  exampleXa,
  exampleXb,
  realizeModule,
  recordArrows,
  restrictRecordModule,
  twoCircles,
} from './fixtures/ladder_filtrations.mjs';

const record = JSON.parse(readFileSync(new URL('../ladder/fixtures/cl4_courses.json', import.meta.url), 'utf8'));

await initLadder();

/** The checks of tda-explorer src/ladders/records.ts parseCpdRecord. */
function assertCpdRecord(r) {
  assert.equal(r.schema, 'topoLab.cpd.v1');
  assert.equal(r.death.convention, 'exclusive');
  assert.equal(typeof r.synthetic, 'boolean');
  for (const k of ['title', 'provenance', 'generator', 'todo', 'citation', 'essentialAssignment', 'lifetime', 'multiplicity']) {
    assert.equal(typeof r[k], 'string', k);
  }
  assert.equal(typeof r.death.note, 'string');
  assert.ok(Number.isInteger(r.homologyDimension));
  const n = r.ladder.length;
  assert.ok(Number.isInteger(n) && n >= 2);
  assert.equal(typeof r.ladder.orientation, 'string');
  for (const v of Object.values(r.ladder.rows)) assert.equal(typeof v, 'string');
  const ids = new Set();
  for (const p of [...r.upper, ...r.lower]) {
    assert.ok(!ids.has(p.id), `duplicate id ${p.id}`);
    ids.add(p.id);
    assert.ok(Number.isInteger(p.birth) && Number.isInteger(p.death));
    assert.ok(p.birth >= 1 && p.birth < p.death && p.death <= n + 1, `${p.id} outside the diagram`);
    assert.ok(Number.isInteger(p.multiplicity) && p.multiplicity !== 0);
  }
  for (const c of r.couplings) {
    assert.ok(!ids.has(c.id), `duplicate id ${c.id}`);
    ids.add(c.id);
    const [up, low] = [c.upper, c.lower];
    // (4.2) in diagram coordinates: 1 ≤ b₂ ≤ b₁ ≤ d₂−1, d₂ ≤ d₁ ≤ n+1
    assert.ok(1 <= up.birth && up.birth <= low.birth && low.birth <= up.death - 1 && up.death <= low.death && low.death <= n + 1, `${c.id} violates (4.2)`);
    // the slope condition of T_{2/1}: −1 ≤ (d₂ − b₁)/(b₂ − d₁) ≤ 0
    const slope = (up.death - low.birth) / (up.birth - low.death);
    assert.ok(-1 <= slope && slope <= 0, `${c.id} slope ${slope}`);
    assert.ok(Number.isInteger(c.multiplicity) && c.multiplicity !== 0);
  }
}

test('the engine loads and reports its version', () => {
  assert.match(ladderVersion(), /^\d+\.\d+\.\d+$/);
});

test('the CL(4) catalogue is the Explorer record', () => {
  const { indecomposables, courses } = cl4Catalogue();
  assert.equal(indecomposables.length, 76);
  assert.equal(courses.length, 76);
  courses.forEach((c, i) => {
    const r = record.courses[i];
    assert.equal(c.id, r.id);
    assert.equal(c.remark, r.remark);
    assert.deepEqual(c.labels.map((l) => [...l]), r.labels.map((l) => l.vertex));
  });
  const intervals = indecomposables.filter((x) => x.interval !== null);
  assert.equal(intervals.length, 55);
  for (const [k, dv] of record.indecomposables.nonIntervals.entries()) {
    const x = indecomposables[55 + k];
    assert.equal(x.name, dv.name);
    assert.deepEqual(x.dimensionVector, [...dv.bottom, ...dv.top]);
  }
  for (const x of intervals) assert.equal(ladderIntervalName(x.interval), x.name);
});

test('Example 4.10: coupled in X_a, not in X_b', () => {
  for (const prime of [2, 3, 32749]) {
    const a = intervalApproximation(exampleXa(), { dimension: 1, prime });
    const b = intervalApproximation(exampleXb(), { dimension: 1, prime });
    assert.equal(a.hasNegative, false);
    const ra = connectedPersistenceDiagram(a, { title: 'X_a', provenance: 'arXiv:2310.03649 Example 4.10, filtration X_a' });
    const rb = connectedPersistenceDiagram(b, { title: 'X_b', provenance: 'arXiv:2310.03649 Example 4.10, filtration X_b' });
    assertCpdRecord(ra);
    assertCpdRecord(rb);
    for (const r of [ra, rb]) {
      assert.deepEqual(r.upper.map(({ birth, death, multiplicity }) => [birth, death, multiplicity]), [[3, 4, 1]]);
      assert.deepEqual(r.lower.map(({ birth, death, multiplicity }) => [birth, death, multiplicity]), [[3, 4, 1]]);
    }
    assert.deepEqual(ra.couplings.map(({ upper, lower, multiplicity }) => [upper, lower, multiplicity]), [
      [{ birth: 3, death: 4 }, { birth: 3, death: 4 }, 1],
    ]);
    assert.deepEqual(rb.couplings, []);
    // CL(4) exactly: X_a is the interval [3,3]_2 ⊔ [3,3]_1, X_b two one-row intervals.
    const da = decomposeCL4(exampleXa(), { dimension: 1, prime });
    const db = decomposeCL4(exampleXb(), { dimension: 1, prime });
    assert.deepEqual(da.summands.map((s) => [s.name, s.multiplicity]), [['[3,3]_2 ⊔ [3,3]_1', 1]]);
    assert.deepEqual(db.summands.map((s) => [s.name, s.multiplicity]).sort(), [['[3,3]_1', 1], ['[3,3]_2', 1]]);
    assert.equal(courseRank(exampleXa(), [[3, 1], [3, 2]], { dimension: 1, prime }), 1);
    assert.equal(courseRank(exampleXb(), [[3, 1], [3, 2]], { dimension: 1, prime }), 0);
  }
});

test("the record's 21 bricks, realized as filtrations, decompose back exactly over GF(5) and GF(32749)", () => {
  for (const module of record.nonIntervalModules) {
    const f = realizeModule(4, module.dims, recordArrows(module));
    for (const prime of [5, 32749]) {
      const d = decomposeCL4(f, { dimension: 1, prime });
      assert.deepEqual(d.summands.map((s) => [s.name, s.multiplicity]), [[module.name, 1]], `${module.name} over GF(${prime})`);
      assert.equal(d.isIntervalDecomposable, false);
      const a = intervalApproximation(f, { dimension: 1, prime });
      assert.ok(a.delta.length === 55);
    }
  }
});

test("over GF(2) the record's N1 maps split, and the engine says so", () => {
  // The record's N1 has h3,2 · h2,2 = [1 1]·[1;1] = 2 ≡ 0 over GF(2), so its
  // realization is not N1 there; the decomposition must still add up.
  const n1 = record.nonIntervalModules[0];
  const f = realizeModule(4, n1.dims, recordArrows(n1));
  const d = decomposeCL4(f, { dimension: 1, prime: 2 });
  assert.ok(!d.summands.some((s) => s.name === 'N1' && s.multiplicity === 1 && d.summands.length === 1));
  const total = new Array(8).fill(0);
  for (const s of d.summands) s.dimensionVector.forEach((x, i) => (total[i] += s.multiplicity * x));
  assert.deepEqual(total, n1.dims);
});

test('sums of bricks and intervals decompose additively', () => {
  // N3 ⊕ N17 ⊕ the record's interval-free part, built by realizing each and
  // taking the disjoint union of the filtrations (shifting vertex labels).
  const parts = [record.nonIntervalModules[2], record.nonIntervalModules[16], record.nonIntervalModules[16]];
  const simplices = [];
  const lower = [];
  const upper = [];
  let shift = 0;
  for (const m of parts) {
    const f = realizeModule(4, m.dims, recordArrows(m));
    let max = 0;
    f.simplices.forEach((s, i) => {
      simplices.push(s.map((v) => v + shift));
      lower.push(f.lower[i]);
      upper.push(f.upper[i]);
      for (const v of s) max = Math.max(max, v);
    });
    shift += max + 1;
  }
  const d = decomposeCL4({ n: 4, simplices, lower, upper }, { dimension: 1, prime: 7 });
  assert.deepEqual(d.summands.map((s) => [s.name, s.multiplicity]), [['N3', 1], ['N17', 2]]);
  // H_0: one component per part, alive everywhere.
  const d0 = decomposeCL4({ n: 4, simplices, lower, upper }, { dimension: 0, prime: 7 });
  assert.deepEqual(d0.summands.map((s) => [s.name, s.multiplicity]), [['[1,4]_2 ⊔ [1,4]_1', 3]]);
});

test('CL(1)…CL(3) embed in CL(4): catalogue sizes and the two non-intervals of CL(3)', () => {
  assert.deepEqual([1, 2, 3, 4].map((n) => clnCatalogue(n).length), [3, 11, 29, 76]);
  const non = clnCatalogue(3).filter((x) => x.interval === null);
  // arXiv:2310.03649 Remark 6.1: (1 2 1 / 0 1 1) and (1 1 0 / 1 2 1); with the
  // padding at the start they are N1 and N9 of CL(4).
  assert.deepEqual(non.map((x) => [x.name, x.cl4Name, x.dimensionVector]), [
    ['N[121/011]', 'N1', [0, 1, 1, 1, 2, 1]],
    ['N[110/121]', 'N9', [1, 2, 1, 1, 1, 0]],
  ]);
  assert.deepEqual(clnCatalogue(1).map((x) => [x.name, x.cl4Name]), [
    ['[1,1]_1', '[4,4]_1'],
    ['[1,1]_2', '[4,4]_2'],
    ['[1,1]_2 ⊔ [1,1]_1', '[4,4]_2 ⊔ [4,4]_1'],
  ]);
  assert.ok(clnCatalogue(2).every((x) => x.interval !== null));
});

test("CL(3): the record's N1 and N9 restricted to columns 2–4, realized, decompose back on CL(3)", () => {
  for (const name of ['N1', 'N9']) {
    const m = restrictRecordModule(record.nonIntervalModules.find((x) => x.name === name), 2);
    const f = realizeModule(m.n, m.dims, m.arrows);
    for (const prime of [5, 32749, 2147483647]) {
      const d = decomposeCL4(f, { dimension: 1, prime });
      assert.equal(d.n, 3);
      assert.deepEqual(
        d.summands.map((s) => [s.name, s.cl4Name, s.multiplicity, s.dimensionVector]),
        [[name === 'N1' ? 'N[121/011]' : 'N[110/121]', name, 1, m.dims]],
        `${name} over GF(${prime})`,
      );
      assert.equal(d.isIntervalDecomposable, false);
    }
  }
});

test('CL(1)…CL(3) from data agree with the interval approximation on the same ladder (Theorem 3.24)', () => {
  // CL(1): a hollow triangle in both rows.
  const hollow = { n: 1, simplices: [[0], [1], [2], [0, 1], [1, 2], [0, 2]], lower: [1, 1, 1, 1, 1, 1], upper: [1, 1, 1, 1, 1, 1] };
  for (const prime of [2, 3, 2147483647]) {
    assert.deepEqual(decomposeCL4(hollow, { dimension: 1, prime }).summands.map((s) => [s.name, s.multiplicity]), [['[1,1]_2 ⊔ [1,1]_1', 1]]);
  }
  // Rips thinning ladders on CL(2) and CL(3): interval-decomposable here, so
  // the exact decomposition must equal δ computed on CL(n) itself.
  const { points, keep } = twoCircles();
  for (const thresholds of [[0.45, 1.1], [0.3, 0.75, 1.6]]) {
    const f = ripsThinningLadder(points, { keep, thresholds, maxDim: 2 });
    for (const prime of [2, 3, 2147483647]) {
      for (const dimension of [0, 1]) {
        const d = decomposeCL4(f, { dimension, prime });
        assert.equal(d.n, thresholds.length);
        assert.ok(d.isIntervalDecomposable);
        const a = intervalApproximation(f, { dimension, prime });
        const fromDelta = a.intervals.flatMap((iv, i) => (a.delta[i] !== 0 ? [[ladderIntervalName(iv), a.delta[i]]] : [])).sort();
        const fromDecomposition = d.summands.map((s) => [s.name, s.multiplicity]).sort();
        assert.deepEqual(fromDecomposition, fromDelta, `CL(${f.n}) H_${dimension} over GF(${prime})`);
      }
    }
  }
});

/** Row diagram of a Rips filtration from computeRipsPersistence, in ladder indices (death exclusive). */
function rowDiagram(gudhi, points, thresholds, q) {
  const flat = points.flat();
  const pairs = materialize(gudhi.computeRipsPersistence(flat, 2, q, thresholds[thresholds.length - 1], 2));
  const n = thresholds.length;
  const index = (value) => {
    const i = thresholds.findIndex((t) => value <= t);
    return i < 0 ? n + 1 : i + 1;
  };
  const counts = new Map();
  for (const p of pairs) {
    if (p.dimension !== q) continue;
    const b = index(p.birth);
    const d = Number.isFinite(p.death) ? index(p.death) : n + 1;
    if (b < d) counts.set(`${b},${d}`, (counts.get(`${b},${d}`) ?? 0) + 1);
  }
  return [...counts.entries()].map(([k, m]) => [...k.split(',').map(Number), m]).sort((x, y) => x[0] - y[0] || x[1] - y[1]);
}

test('Rips thinning ladder: the cPD rows are the Rips diagrams of the two clouds (Proposition 4.6)', async () => {
  const { points, keep } = twoCircles();
  const thresholds = [0.15, 0.3, 0.45, 0.6, 0.75, 0.9, 1.1, 1.3, 1.6, 2.1];
  // No pairwise distance sits on a threshold (a margin against rounding).
  for (let i = 0; i < points.length; i++)
    for (let j = i + 1; j < points.length; j++) {
      const dist = Math.hypot(points[i][0] - points[j][0], points[i][1] - points[j][1]);
      for (const t of thresholds) assert.ok(Math.abs(dist - t) > 1e-5);
    }
  const f = ripsThinningLadder(points, { keep, thresholds, maxDim: 2 });
  const flat = flattenLadderFiltration(f);
  assert.equal(flat.n, thresholds.length);
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  try {
    for (const q of [0, 1]) {
      const a = intervalApproximation(f, { dimension: q, prime: 2 });
      const r = connectedPersistenceDiagram(a, {
        title: `Rips thinning ladder, H_${q}`,
        provenance: 'test/fixtures/ladder_filtrations.mjs twoCircles()',
        rows: { 1: 'the thinned cloud', 2: 'the full cloud' },
      });
      assertCpdRecord(r);
      const kept = points.filter((_, i) => keep[i]);
      const rows = (side) => r[side].map((p) => [p.birth, p.death, p.multiplicity]);
      assert.deepEqual(rows('upper'), rowDiagram(gudhi, points, thresholds, q), `upper row H_${q}`);
      assert.deepEqual(rows('lower'), rowDiagram(gudhi, kept, thresholds, q), `lower row H_${q}`);
      if (q === 1) {
        // The big circle survives the thinning: some coupling joins a long
        // upper H_1 class to a long lower one.
        assert.ok(r.couplings.some((c) => c.multiplicity > 0 && c.upper.death - c.upper.birth >= 3 && c.lower.death - c.lower.birth >= 2));
      }
    }
  } finally {
    gudhi.dispose?.();
  }
});

test('invalid input is refused with a message', () => {
  const xa = exampleXa();
  const noA = { n: 4, simplices: xa.simplices.slice(1), lower: xa.lower.slice(1), upper: xa.upper.slice(1) };
  assert.throws(() => intervalApproximation(noA, { dimension: 1 }), /not closed/);
  assert.throws(() => intervalApproximation({ ...xa, simplices: xa.simplices.slice(1) }, { dimension: 1 }), /16 simplices but 17/);
  const bad = { ...xa, lower: xa.lower.map((v, i) => (i === 5 ? 1 : v)) };
  assert.throws(() => intervalApproximation(bad, { dimension: 1 }), /upper row must contain the lower row/);
  assert.throws(() => intervalApproximation(xa, { dimension: 1, prime: 4 }), /GF\(p\) for a prime/);
  assert.throws(() => decomposeCL4({ ...xa, n: 5 }, { dimension: 1 }), /CL\(4\)/);
  assert.throws(() => courseRank(xa, [[3, 2], [3, 1]], { dimension: 1 }), /alternating zigzag course/);
  assert.throws(() => intervalApproximation({ ...xa, lower: [1.5] }, { dimension: 1 }), TypeError);
});
