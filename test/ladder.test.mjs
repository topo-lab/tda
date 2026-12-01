/**
 * @topolab/tda/ladder: the commutative-ladder engine through its
 * TypeScript wrapper (dist/ladder.js over dist/ladder/, built by
 * scripts/build_ladder.sh).
 *
 * The Rust crate carries the mathematical oracles (dense representations,
 * Hom-dimension decompositions, random zigzags); these tests check the wasm
 * surface and wrapper end to end, against:
 *   - the Explorer record rust/tda-core/tests/fixtures/ladder/cl4_courses.json (courses,
 *     remarks, non-interval dimension vectors, and the record's own bricks
 *     realized as filtrations and decomposed back),
 *   - arXiv:2310.03649 Example 4.10 (coupled vs. uncoupled H_1 classes),
 *   - Rips persistence (the Rust core of the main module) for the row diagrams of
 *     a Rips thinning ladder (Proposition 4.6: δ̃ on a row is that row's
 *     persistence diagram),
 *   - the topolab.cpd.v1 rules of the TDA Explorer's record parser (parseCpdRecord);
 * and the module's lifecycle (load, unload, isLoaded, version) and refusals
 * (TypeError for a wrong type, RangeError for a value out of range or input
 * the engine refuses as "invalid input: …").
 */
import { readFileSync } from 'node:fs';
import { before, test } from 'node:test';
import assert from 'node:assert/strict';

import {
  load,
  unload,
  isLoaded,
  version,
  intervalApproximation,
  connectedPersistenceDiagram,
  decomposeCL4,
  courseRank,
  cl4Catalogue,
  ripsThinningLadder,
  flattenLadderFiltration,
  intervalName,
  clnCatalogue,
} from '@topolab/tda/ladder';
import * as tda from '@topolab/tda';
import {
  exampleXa,
  exampleXb,
  realizeModule,
  recordArrows,
  restrictRecordModule,
  twoCircles,
} from './fixtures/ladder_filtrations.mjs';

const record = JSON.parse(readFileSync(new URL('../rust/tda-core/tests/fixtures/ladder/cl4_courses.json', import.meta.url), 'utf8'));
const PACKAGE_VERSION = JSON.parse(readFileSync(new URL('../package.json', import.meta.url), 'utf8')).version;
const NOT_LOADED = { name: 'Error', message: '@topolab/tda/ladder is not loaded: await load() first' };

/** What a call throws (or `null`), recorded so the state of a fresh import can be checked inside a test. */
function outcome(f) {
  try {
    f();
    return null;
  } catch (e) {
    return { name: e.name, message: e.message };
  }
}

/** Every function that needs the engine, on valid input. */
const ENGINE_CALLS = {
  version: () => version(),
  cl4Catalogue: () => cl4Catalogue(),
  clnCatalogue: () => clnCatalogue(3),
  intervalApproximation: () => intervalApproximation(exampleXa(), { dim: 1 }),
  decomposeCL4: () => decomposeCL4(exampleXa(), { dim: 1 }),
  courseRank: () => courseRank(exampleXa(), [[3, 1], [3, 2]], { dim: 1 }),
  ripsThinningLadder: () => ripsThinningLadder(tda.pointCloud([[0, 0], [1, 0]]), { keep: [true, false], edgeLengths: [0.5, 2] }),
};

// The state a fresh import starts in, before anything in this file loads the engine.
const fresh = {
  loaded: isLoaded(),
  calls: Object.fromEntries(Object.entries(ENGINE_CALLS).map(([name, f]) => [name, outcome(f)])),
};

before(async () => {
  await load();
  await tda.load();
});

/** The fields of a record, in their order. */
const CPD_KEYS = ['schema', 'title', 'synthetic', 'provenance', 'generator', 'citation', 'ladder', 'homologyDimension',
  'essentialAssignment', 'death', 'lifetime', 'multiplicity', 'upper', 'lower', 'couplings'];

/** The checks of the TDA Explorer's parseCpdRecord. */
function assertCpdRecord(r) {
  assert.deepEqual(Object.keys(r), CPD_KEYS);
  assert.equal(r.schema, 'topolab.cpd.v1');
  assert.equal(r.death.convention, 'exclusive');
  assert.equal(typeof r.synthetic, 'boolean');
  for (const k of ['title', 'provenance', 'generator', 'citation', 'essentialAssignment', 'lifetime', 'multiplicity']) {
    assert.equal(typeof r[k], 'string', k);
  }
  assert.ok(r.provenance.trim() !== '', 'a record says where its numbers came from');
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

test('a fresh import is not loaded, and every function that needs the engine says so', () => {
  assert.equal(fresh.loaded, false);
  for (const [name, got] of Object.entries(fresh.calls)) assert.deepEqual(got, NOT_LOADED, name);
  // The pure helpers need no engine.
  assert.equal(flattenLadderFiltration(exampleXa()).n, 4);
  assert.equal(intervalName({ upper: [1, 2], lower: [2, 3] }), '[1,2]_2 ⊔ [2,3]_1');
});

test('load, unload, isLoaded, version: a failed load is retryable, unload then load works', async () => {
  assert.equal(isLoaded(), true);
  assert.equal(version(), PACKAGE_VERSION);
  assert.equal(PACKAGE_VERSION, '0.4.1');
  // While loaded, load() returns the settled load and ignores its source.
  await load(new Uint8Array([0, 1, 2, 3]));
  assert.equal(isLoaded(), true);

  unload();
  assert.equal(isLoaded(), false);
  for (const [name, f] of Object.entries(ENGINE_CALLS)) assert.throws(f, NOT_LOADED, name);
  unload(); // a second unload is harmless
  assert.equal(isLoaded(), false);

  // A load that fails (bytes that are not a module, a source of the wrong
  // type) rejects and is not kept: the next load() with a good source works.
  await assert.rejects(load(new Uint8Array([0, 1, 2, 3])), WebAssembly.CompileError);
  assert.equal(isLoaded(), false);
  await assert.rejects(load(42), { name: 'TypeError', message: 'source must be a URL, a Request, a Response, the bytes or a WebAssembly.Module' });
  assert.equal(isLoaded(), false);
  assert.throws(() => version(), NOT_LOADED);

  // The engine's bytes as a source (the package export ./ladder.wasm).
  const bytes = readFileSync(new URL('../dist/ladder/tda_ladder_bg.wasm', import.meta.url));
  await load(bytes);
  assert.equal(isLoaded(), true);
  assert.equal(version(), PACKAGE_VERSION);
  assert.equal(cl4Catalogue().indecomposables.length, 76);

  // unload then load (the default source) works again; caches are rebuilt.
  unload();
  assert.equal(isLoaded(), false);
  await load();
  assert.equal(isLoaded(), true);
  assert.equal(cl4Catalogue().courses.length, 76);
  assert.equal(clnCatalogue(2).length, 11);
  assert.equal(decomposeCL4(exampleXa(), { dim: 1 }).summands.length, 1);
});

test('concurrent loads: another source does not share a failure, the same source does, unload rejects every one', async () => {
  const bytes = readFileSync(new URL('../dist/ladder/tda_ladder_bg.wasm', import.meta.url));
  unload();
  const bad = load(new Uint8Array([0, 1, 2, 3]));
  const byDefault = load();
  const byBytes = load(bytes);
  await assert.rejects(bad, WebAssembly.CompileError);
  await byDefault;
  await byBytes;
  assert.equal(isLoaded(), true);
  assert.equal(version(), PACKAGE_VERSION);
  // The same source shares the load in progress.
  unload();
  const first = load(bytes);
  assert.equal(load(bytes), first);
  await first;
  // unload() while one load is in flight and another waits for it: both reject.
  unload();
  const failing = load(new Uint8Array([0, 1, 2, 3]));
  const waiting = load(bytes);
  unload();
  await assert.rejects(failing);
  await assert.rejects(waiting, /unload\(\) was called while load\(\) was in progress/);
  assert.equal(isLoaded(), false);
  await load();
  assert.equal(isLoaded(), true);
});

test('an entry of simplices is named by the caller\'s own indices', () => {
  const f = { n: 2, simplices: [[0], [1], [0, 1]], lower: [1, 1, 2], upper: [1, 1, 1] };
  const hole = [0, 1];
  delete hole[1];
  for (const [simplex, got] of [[[0, '1'], 'string 1'], [[0, null], 'null'], [[0, true], 'boolean true'], [hole, 'undefined']]) {
    assert.throws(() => flattenLadderFiltration({ ...f, simplices: [[0], [1], simplex] }),
      { name: 'TypeError', message: `simplices[2][1] must be a number, got ${got}` });
  }
  assert.throws(() => flattenLadderFiltration({ ...f, simplices: [[0], [1], [0, -1]] }),
    { name: 'RangeError', message: 'simplices[2][1] must be an integer from 0 to 4294967295, got -1' });
  assert.throws(() => flattenLadderFiltration({ ...f, simplices: [[0], 1, [0, 1]] }),
    { name: 'TypeError', message: 'simplices[1] must be an array of vertex ids, got number 1' });
  assert.throws(() => flattenLadderFiltration({ ...f, simplices: null }),
    { name: 'TypeError', message: 'simplices must be an array of vertex lists, got null' });
  const flat = flattenLadderFiltration(f);
  assert.deepEqual(Array.from(flat.offsets), [0, 1, 2, 4]);
  assert.deepEqual(Array.from(flat.vertices), [0, 1, 0, 1]);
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
  for (const x of intervals) assert.equal(intervalName(x.interval), x.name);
});

test('Example 4.10: coupled in X_a, not in X_b', () => {
  for (const coeff of [2, 3, 32749]) {
    const a = intervalApproximation(exampleXa(), { dim: 1, coeff });
    const b = intervalApproximation(exampleXb(), { dim: 1, coeff });
    assert.equal(a.hasNegative, false);
    assert.equal(a.dim, 1);
    assert.equal(a.coeff, coeff);
    const ra = connectedPersistenceDiagram(a, { title: 'X_a', provenance: 'arXiv:2310.03649 Example 4.10, filtration X_a' });
    const rb = connectedPersistenceDiagram(b, { title: 'X_b', provenance: 'arXiv:2310.03649 Example 4.10, filtration X_b' });
    assertCpdRecord(ra);
    assertCpdRecord(rb);
    assert.equal(ra.generator, `@topolab/tda/ladder ${PACKAGE_VERSION} (connectedPersistenceDiagram)`);
    assert.equal(ra.homologyDimension, 1);
    assert.match(ra.multiplicity, new RegExp(`^Computed over GF\\(${coeff}\\)\\.`));
    for (const r of [ra, rb]) {
      assert.deepEqual(r.upper.map(({ birth, death, multiplicity }) => [birth, death, multiplicity]), [[3, 4, 1]]);
      assert.deepEqual(r.lower.map(({ birth, death, multiplicity }) => [birth, death, multiplicity]), [[3, 4, 1]]);
    }
    assert.deepEqual(ra.couplings.map(({ upper, lower, multiplicity }) => [upper, lower, multiplicity]), [
      [{ birth: 3, death: 4 }, { birth: 3, death: 4 }, 1],
    ]);
    assert.deepEqual(rb.couplings, []);
    // CL(4) exactly: X_a is the interval [3,3]_2 ⊔ [3,3]_1, X_b two one-row intervals.
    const da = decomposeCL4(exampleXa(), { dim: 1, coeff });
    const db = decomposeCL4(exampleXb(), { dim: 1, coeff });
    assert.equal(da.dim, 1);
    assert.equal(da.coeff, coeff);
    assert.deepEqual(da.summands.map((s) => [s.name, s.multiplicity]), [['[3,3]_2 ⊔ [3,3]_1', 1]]);
    assert.deepEqual(db.summands.map((s) => [s.name, s.multiplicity]).sort(), [['[3,3]_1', 1], ['[3,3]_2', 1]]);
    assert.equal(courseRank(exampleXa(), [[3, 1], [3, 2]], { dim: 1, coeff }), 1);
    assert.equal(courseRank(exampleXb(), [[3, 1], [3, 2]], { dim: 1, coeff }), 0);
  }
});

test("the record's 21 bricks, realized as filtrations, decompose back exactly over GF(5) and GF(32749)", () => {
  for (const module of record.nonIntervalModules) {
    const f = realizeModule(4, module.dims, recordArrows(module));
    for (const coeff of [5, 32749]) {
      const d = decomposeCL4(f, { dim: 1, coeff });
      assert.deepEqual(d.summands.map((s) => [s.name, s.multiplicity]), [[module.name, 1]], `${module.name} over GF(${coeff})`);
      assert.equal(d.isIntervalDecomposable, false);
      const a = intervalApproximation(f, { dim: 1, coeff });
      assert.ok(a.delta.length === 55);
    }
  }
});

test("over GF(2) the record's N1 maps split, and the engine says so", () => {
  // The record's N1 has h3,2 · h2,2 = [1 1]·[1;1] = 2 ≡ 0 over GF(2), so its
  // realization is not N1 there; the decomposition must still add up.
  const n1 = record.nonIntervalModules[0];
  const f = realizeModule(4, n1.dims, recordArrows(n1));
  const d = decomposeCL4(f, { dim: 1, coeff: 2 });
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
  const d = decomposeCL4({ n: 4, simplices, lower, upper }, { dim: 1, coeff: 7 });
  assert.deepEqual(d.summands.map((s) => [s.name, s.multiplicity]), [['N3', 1], ['N17', 2]]);
  // H_0: one component per part, alive everywhere.
  const d0 = decomposeCL4({ n: 4, simplices, lower, upper }, { dim: 0, coeff: 7 });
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
    for (const coeff of [5, 32749, 2147483647]) {
      const d = decomposeCL4(f, { dim: 1, coeff });
      assert.equal(d.n, 3);
      assert.deepEqual(
        d.summands.map((s) => [s.name, s.cl4Name, s.multiplicity, s.dimensionVector]),
        [[name === 'N1' ? 'N[121/011]' : 'N[110/121]', name, 1, m.dims]],
        `${name} over GF(${coeff})`,
      );
      assert.equal(d.isIntervalDecomposable, false);
    }
  }
});

test('CL(1)…CL(3) from data agree with the interval approximation on the same ladder (Theorem 3.24)', () => {
  // CL(1): a hollow triangle in both rows.
  const hollow = { n: 1, simplices: [[0], [1], [2], [0, 1], [1, 2], [0, 2]], lower: [1, 1, 1, 1, 1, 1], upper: [1, 1, 1, 1, 1, 1] };
  for (const coeff of [2, 3, 2147483647]) {
    assert.deepEqual(decomposeCL4(hollow, { dim: 1, coeff }).summands.map((s) => [s.name, s.multiplicity]), [['[1,1]_2 ⊔ [1,1]_1', 1]]);
  }
  // Rips thinning ladders on CL(2) and CL(3): interval-decomposable here, so
  // the exact decomposition must equal δ computed on CL(n) itself.
  const { points, keep } = twoCircles();
  for (const edgeLengths of [[0.45, 1.1], [0.3, 0.75, 1.6]]) {
    const f = ripsThinningLadder(tda.pointCloud(points), { keep, edgeLengths, maxSimplexDim: 2 });
    for (const coeff of [2, 3, 2147483647]) {
      for (const dim of [0, 1]) {
        const d = decomposeCL4(f, { dim, coeff });
        assert.equal(d.n, edgeLengths.length);
        assert.ok(d.isIntervalDecomposable);
        const a = intervalApproximation(f, { dim, coeff });
        const fromDelta = a.intervals.flatMap((iv, i) => (a.delta[i] !== 0 ? [[intervalName(iv), a.delta[i]]] : [])).sort();
        const fromDecomposition = d.summands.map((s) => [s.name, s.multiplicity]).sort();
        assert.deepEqual(fromDecomposition, fromDelta, `CL(${f.n}) H_${dim} over GF(${coeff})`);
      }
    }
  }
});

/** Row diagram of a Rips filtration from ripsPersistence, in ladder indices (death exclusive). */
function rowDiagram(points, edgeLengths, q) {
  const D = tda.ripsPersistence(tda.pointCloud(points), { maxDim: q, maxEdgeLength: edgeLengths[edgeLengths.length - 1], coeff: 2 });
  const pairs = D.pairs[q];
  const n = edgeLengths.length;
  const index = (value) => {
    const i = edgeLengths.findIndex((t) => value <= t);
    return i < 0 ? n + 1 : i + 1;
  };
  const counts = new Map();
  for (let k = 0; k < pairs.length; k += 2) {
    const b = index(pairs[k]);
    const d = Number.isFinite(pairs[k + 1]) ? index(pairs[k + 1]) : n + 1;
    if (b < d) counts.set(`${b},${d}`, (counts.get(`${b},${d}`) ?? 0) + 1);
  }
  return [...counts.entries()].map(([k, m]) => [...k.split(',').map(Number), m]).sort((x, y) => x[0] - y[0] || x[1] - y[1]);
}

test('Rips thinning ladder: the cPD rows are the Rips diagrams of the two clouds (Proposition 4.6)', () => {
  const { points, keep } = twoCircles();
  const edgeLengths = [0.15, 0.3, 0.45, 0.6, 0.75, 0.9, 1.1, 1.3, 1.6, 2.1];
  // No pairwise distance sits on an edge length (a margin against rounding).
  for (let i = 0; i < points.length; i++)
    for (let j = i + 1; j < points.length; j++) {
      const dist = Math.hypot(points[i][0] - points[j][0], points[i][1] - points[j][1]);
      for (const t of edgeLengths) assert.ok(Math.abs(dist - t) > 1e-5);
    }
  const f = ripsThinningLadder(tda.pointCloud(points), { keep, edgeLengths, maxSimplexDim: 2 });
  const flat = flattenLadderFiltration(f);
  assert.equal(flat.n, edgeLengths.length);
  for (const q of [0, 1]) {
    const a = intervalApproximation(f, { dim: q, coeff: 2 });
    const r = connectedPersistenceDiagram(a, {
      title: `Rips thinning ladder, H_${q}`,
      provenance: 'test/fixtures/ladder_filtrations.mjs twoCircles()',
      rows: { 1: 'the thinned cloud', 2: 'the full cloud' },
    });
    assertCpdRecord(r);
    const kept = points.filter((_, i) => keep[i]);
    const rows = (side) => r[side].map((p) => [p.birth, p.death, p.multiplicity]);
    assert.deepEqual(rows('upper'), rowDiagram(points, edgeLengths, q), `upper row H_${q}`);
    assert.deepEqual(rows('lower'), rowDiagram(kept, edgeLengths, q), `lower row H_${q}`);
    if (q === 1) {
      // The big circle survives the thinning: some coupling joins a long
      // upper H_1 class to a long lower one.
      assert.ok(r.couplings.some((c) => c.multiplicity > 0 && c.upper.death - c.upper.birth >= 3 && c.lower.death - c.lower.birth >= 2));
    }
  }
});

test('coeff: the prime 2147483647 is accepted, 2147483659 and non-primes are refused', () => {
  const xa = exampleXa();
  const a2 = intervalApproximation(xa, { dim: 1, coeff: 2 });
  const aBig = intervalApproximation(xa, { dim: 1, coeff: 2147483647 });
  assert.equal(aBig.coeff, 2147483647);
  assert.deepEqual([...aBig.delta], [...a2.delta]);
  assert.deepEqual([...aBig.deltaTilde], [...a2.deltaTilde]);
  const dBig = decomposeCL4(xa, { dim: 1, coeff: 2147483647 });
  assert.equal(dBig.coeff, 2147483647);
  assert.deepEqual(dBig.summands.map((s) => [s.name, s.multiplicity]), [['[3,3]_2 ⊔ [3,3]_1', 1]]);
  assert.equal(courseRank(xa, [[3, 1], [3, 2]], { dim: 1, coeff: 2147483647 }), 1);
  for (const coeff of [2147483659, 4, 1, 0, -3, 2.5, NaN, Infinity]) {
    const refused = { name: 'RangeError', message: `coeff must be a prime from 2 to 2147483647, got ${coeff}` };
    assert.throws(() => intervalApproximation(xa, { dim: 1, coeff }), refused);
    assert.throws(() => decomposeCL4(xa, { dim: 1, coeff }), refused);
    assert.throws(() => courseRank(xa, [[3, 1], [3, 2]], { dim: 1, coeff }), refused);
  }
  assert.throws(() => intervalApproximation(xa, { dim: 1, coeff: '2' }), { name: 'TypeError', message: 'coeff must be a number, got string 2' });
});

test('invalid input is refused with a message naming it', () => {
  const xa = exampleXa();
  const range = (message) => ({ name: 'RangeError', message });
  const type = (message) => ({ name: 'TypeError', message });
  // Input the engine refuses: RangeError with its "invalid input: …" message.
  const noA = { n: 4, simplices: xa.simplices.slice(1), lower: xa.lower.slice(1), upper: xa.upper.slice(1) };
  assert.throws(() => intervalApproximation(noA, { dim: 1 }), range(/^invalid input: the complex is not closed: simplex \[0, 4\] has face \[0\], which is not listed$/));
  assert.throws(() => intervalApproximation({ ...xa, simplices: xa.simplices.slice(1) }, { dim: 1 }), range(/^invalid input: 16 simplices but 17 lower and 17 upper entries$/));
  const bad = { ...xa, lower: xa.lower.map((v, i) => (i === 5 ? 1 : v)) };
  assert.throws(() => intervalApproximation(bad, { dim: 1 }), range(/^invalid input: simplex 5 enters the lower row \(column 1\) before the upper row \(2\); the upper row must contain the lower row$/));
  assert.throws(() => courseRank(xa, [[3, 2], [3, 1]], { dim: 1 }), range(/^invalid input: labels .* are not an alternating zigzag course \(step 0\)$/));
  // Checks of the wrapper.
  assert.throws(() => decomposeCL4({ ...xa, n: 5 }, { dim: 1 }), range(/^n must be at most 4 \(CL\(1\)…CL\(3\) embed in CL\(4\)\), got 5$/));
  assert.throws(() => intervalApproximation({ ...xa, n: 0 }, { dim: 1 }), range(/^n must be an integer from 1 to 2147483647, got 0$/));
  assert.throws(() => clnCatalogue(5), range(/^n must be an integer from 1 to 4, got 5$/));
  assert.throws(() => intervalApproximation({ ...xa, lower: [1.5] }, { dim: 1 }), range(/^lower\[0\] must be an integer from 0 to 4294967295, got 1\.5$/));
  assert.throws(() => intervalApproximation({ ...xa, lower: ['1'] }, { dim: 1 }), type(/^lower\[0\] must be a number, got string 1$/));
  assert.throws(() => intervalApproximation(null, { dim: 1 }), type(/^filtration must be a ladder filtration, got null$/));
  assert.throws(() => intervalApproximation({ n: 4, lower: [], upper: [] }, { dim: 1 }), type(/^filtration must give its simplices as `simplices` or as `offsets` and `vertices`$/));
  assert.throws(() => intervalApproximation(xa, { dim: -1 }), range(/^dim must be an integer from 0 to 61, got -1$/));
  assert.throws(() => intervalApproximation(xa, { dim: 62 }), range(/^dim must be an integer from 0 to 61, got 62$/));
  assert.equal(intervalApproximation(xa, { dim: 61 }).hasNegative, false);
  assert.throws(() => intervalApproximation(xa, {}), type(/^dim must be a number, got undefined$/));
  assert.throws(() => intervalApproximation(xa, null), type(/^opts must be an object, got null$/));
  // An option name the function does not take is refused, named.
  assert.throws(() => intervalApproximation(xa, { dimension: 1, prime: 2 }), type(/^intervalApproximation: unknown option "dimension"$/));
  assert.throws(() => intervalApproximation(xa, { dim: 1, Coeff: 3 }), type(/^intervalApproximation: unknown option "Coeff" \(did you mean "coeff"\?\)$/));
  assert.throws(() => decomposeCL4(xa, { dim: 1, prime: 2 }), type(/^decomposeCL4: unknown option "prime"$/));
  assert.throws(() => courseRank(xa, [[3, 1], [3, 2]], { dim: 1, q: 1 }), type(/^courseRank: unknown option "q"$/));
  assert.throws(() => courseRank(xa, 'x', { dim: 1 }), type(/^labels must be an array of \[column, row\] pairs, got string x$/));
  // A label's entries are named by the caller's own indices, not flattened ones.
  const hole = [3, 2];
  delete hole[1];
  assert.throws(() => courseRank(xa, [[3, 1], hole], { dim: 1 }), type(/^labels\[1\]\[1\] must be a number, got undefined$/));
  assert.throws(() => courseRank(xa, [[3, 1], [3, '2']], { dim: 1 }), type(/^labels\[1\]\[1\] must be a number, got string 2$/));
  assert.throws(() => courseRank(xa, [[3, 1], [3, -2]], { dim: 1 }), range(/^labels\[1\]\[1\] must be an integer from 0 to 4294967295, got -2$/));
  assert.throws(() => courseRank(xa, [[3, 1], 3], { dim: 1 }), type(/^labels\[1\] must be a \[column, row\] pair, got number 3$/));
  assert.throws(() => courseRank(xa, [[3], [1, 3, 2]], { dim: 1 }), range(/^labels\[0\] must be a \[column, row\] pair, got length 1$/));
  assert.equal(courseRank(xa, [Uint32Array.of(3, 1), Uint32Array.of(3, 2)], { dim: 1 }), courseRank(xa, [[3, 1], [3, 2]], { dim: 1 }));
  // ripsThinningLadder.
  const { points, keep } = twoCircles();
  const cloud = tda.pointCloud(points);
  assert.throws(() => ripsThinningLadder(points, { keep, edgeLengths: [0.45, 1.1] }), type(/^points must be a point cloud \{ coords: Float64Array, d: number \}, got an array$/));
  assert.throws(() => ripsThinningLadder({ coords: Float64Array.of(0, NaN), d: 2 }, { keep: [true], edgeLengths: [1] }), range(/^points\.coords\[1\] must be finite, got NaN$/));
  assert.throws(() => ripsThinningLadder(cloud, { keep: [true], edgeLengths: [0.45, 1.1] }), range(/^keep must have one entry per point \(38\), got length 1$/));
  assert.throws(() => ripsThinningLadder(cloud, { edgeLengths: [0.45, 1.1] }), type(/^keep must be an array of booleans, got undefined$/));
  assert.throws(() => ripsThinningLadder(cloud, { keep }), type(/^edgeLengths must be an array of numbers, got undefined$/));
  // An option the function does not take (the 0.2 names) is refused, named.
  assert.throws(() => ripsThinningLadder(cloud, { keep, thresholds: [0.45, 1.1], maxDim: 2 }), type(/^ripsThinningLadder: unknown option "thresholds"$/));
  assert.throws(() => ripsThinningLadder(cloud, { keep, edgeLengths: [1], maxsimplexdim: 2 }), type(/^ripsThinningLadder: unknown option "maxsimplexdim" \(did you mean "maxSimplexDim"\?\)$/));
  // Every entry is checked: a number for an edge length, a boolean or 0/1 for keep.
  assert.throws(() => ripsThinningLadder(cloud, { keep, edgeLengths: ['0.45', 1.1] }), type(/^edgeLengths\[0\] must be a number, got string 0\.45$/));
  assert.throws(() => ripsThinningLadder(cloud, { keep, edgeLengths: [-1, 1.1] }), range(/^edgeLengths\[0\] must be non-negative, got -1$/));
  assert.throws(() => ripsThinningLadder(cloud, { keep: keep.map((k, i) => (i === 3 ? 'yes' : k)), edgeLengths: [1] }), type(/^keep\[3\] must be a boolean \(or 0 or 1\), got string yes$/));
  assert.equal(ripsThinningLadder(cloud, { keep: keep.map(Number), edgeLengths: [0.45, 1.1] }).n, 2);
  assert.throws(() => ripsThinningLadder(cloud, { keep, edgeLengths: [1], maxSimplexDim: -1 }), range(/^maxSimplexDim must be an integer from 0 to 8, got -1$/));
  // Refused by the engine (its message still says "thresholds" for the edge lengths).
  assert.throws(() => ripsThinningLadder(cloud, { keep, edgeLengths: [1.1, 0.45] }), range(/^edgeLengths must be strictly increasing, but edgeLengths\[1\] = 0\.45 follows 1\.1$/));
  assert.throws(() => ripsThinningLadder(cloud, { keep, edgeLengths: [] }), range(/^edgeLengths must hold at least one edge length$/));
  assert.throws(() => ripsThinningLadder(cloud, { keep, edgeLengths: [NaN] }), range(/^edgeLengths\[0\] must be finite, got NaN$/));
});

test('connectedPersistenceDiagram: the record and its meta are checked; synthetic can be set', () => {
  const a = intervalApproximation(exampleXa(), { dim: 1 });
  const meta = { title: 'X_a', provenance: 'arXiv:2310.03649 Example 4.10, filtration X_a' };
  const r = connectedPersistenceDiagram(a, meta);
  assertCpdRecord(r);
  assert.equal('todo' in r, false);
  assert.equal(r.synthetic, false);
  const invented = connectedPersistenceDiagram(a, { ...meta, synthetic: true, generator: 'a test', rows: { 1: 'thinned', 2: 'full' } });
  assertCpdRecord(invented);
  assert.equal(invented.synthetic, true);
  assert.equal(invented.generator, 'a test');
  assert.deepEqual(invented.ladder.rows, { 1: 'thinned', 2: 'full' });
  // A row left out keeps its default description: the record always describes both.
  assert.deepEqual(connectedPersistenceDiagram(a, { ...meta, rows: { 1: 'thinned' } }).ladder.rows, { 1: 'thinned', 2: 'the upper row' });
  const type = (message) => ({ name: 'TypeError', message });
  const range = (message) => ({ name: 'RangeError', message });
  assert.throws(() => connectedPersistenceDiagram(a, { ...meta, titel: 'x' }), type('connectedPersistenceDiagram: unknown meta field "titel"'));
  assert.throws(() => connectedPersistenceDiagram(a, { ...meta, Synthetic: true }), type('connectedPersistenceDiagram: unknown meta field "Synthetic" (did you mean "synthetic"?)'));
  assert.throws(() => connectedPersistenceDiagram(a, { ...meta, synthetic: 'yes' }), type('meta.synthetic must be a boolean, got string yes'));
  assert.throws(() => connectedPersistenceDiagram(a, { provenance: meta.provenance }), type('meta.title must be a string, got undefined'));
  assert.throws(() => connectedPersistenceDiagram(a, { ...meta, provenance: ' ' }), range('meta.provenance must not be empty'));
  assert.throws(() => connectedPersistenceDiagram(a, { ...meta, rows: { 3: 'x' } }), range('meta.rows may only describe rows "1" and "2", got "3"'));
  assert.throws(() => connectedPersistenceDiagram(a, { ...meta, rows: { 1: 7 } }), type('meta.rows[1] must be a string, got number 7'));
  assert.throws(() => connectedPersistenceDiagram(a), type('meta must be an object, got undefined'));
  assert.throws(() => connectedPersistenceDiagram({}, meta), type('a.n must be a number, got undefined'));
  assert.throws(() => connectedPersistenceDiagram({ ...a, deltaTilde: Array.from(a.deltaTilde) }, meta), type('a.deltaTilde must be an Int32Array, got an array'));
  assert.throws(() => connectedPersistenceDiagram({ ...a, deltaTilde: a.deltaTilde.subarray(1) }, meta),
    range(`a.deltaTilde must have one entry per interval (${a.intervals.length}), got length ${a.intervals.length - 1}`));
  assert.throws(() => connectedPersistenceDiagram({ ...a, intervals: [{ upper: [1, 9], lower: null }, ...a.intervals.slice(1)] }, meta),
    range('a.intervals[0] leaves CL(4)'));
});

test('intervalName checks its interval', () => {
  assert.equal(intervalName({ upper: [1, 2], lower: null }), '[1,2]_2');
  assert.equal(intervalName({ upper: null, lower: [2, 3] }), '[2,3]_1');
  assert.throws(() => intervalName(null), { name: 'TypeError', message: 'iv must be a ladder interval { upper, lower }, got null' });
  assert.throws(() => intervalName({ upper: [1], lower: null }), { name: 'TypeError', message: 'iv.upper must be null or a [birth, last] pair, got an array' });
  assert.throws(() => intervalName({ upper: [2, 1], lower: null }), { name: 'RangeError', message: 'iv.upper must have birth <= last, got [2, 1]' });
  assert.throws(() => intervalName({ upper: [0, 1], lower: null }), { name: 'RangeError', message: 'iv.upper[0] must be an integer from 1 to 4294967295, got 0' });
  assert.throws(() => intervalName({ upper: null, lower: null }), { name: 'RangeError', message: 'iv must have an upper row, a lower row or both' });
  assert.throws(() => intervalName({ upper: [2, 3], lower: [1, 3] }), {
    name: 'RangeError',
    message: 'iv = [2,3]_2 ⊔ [1,3]_1 is not an interval of CL(n): (4.2) needs upper birth <= lower birth <= upper last <= lower last',
  });
});

test('a ladder too long for memory is refused with TOO_LARGE before any index, and the engine lives on', () => {
  const tiny = { simplices: [[0]], lower: [1], upper: [1] };
  assert.throws(() => intervalApproximation({ ...tiny, n: 100000 }, { dim: 0 }), (e) => {
    assert.equal(e.constructor, RangeError, e.message);
    assert.equal(e.code, 'TOO_LARGE');
    assert.equal(e.details.capacityOverflow, true);
    assert.equal(e.details.function, 'intervalApproximation');
    assert.match(e.message, /Use a shorter ladder \(a smaller n\) or a smaller filtration\.$/);
    return true;
  });
  assert.equal(intervalApproximation({ ...tiny, n: 4 }, { dim: 0 }).delta.length, 55);
});
