/**
 * Differential harness for zigzag persistence backends.
 *
 * The engine has two zigzag backends (docs/ZIGZAG_BACKEND.md): the shipped
 * GUDHI 3.11 Zigzag_persistence, and the FastZigzag conversion path of
 * src/geom/zigzag_fast.hpp. Each has an index entry point and a filtered one,
 * and every check below runs for every backend. What this file pins, on the
 * same generated filtrations that benchmarks/benchmark_zigzag.mjs times, is
 * everything a backend has to reproduce:
 *
 *   1. the index-based entry point and the filtered entry point agree, bar for
 *      bar, on every fixture (with filtration = operation index the agreement
 *      is exact and includes zero-length bars; with real values the filtered
 *      path drops zero-length bars and the harness does the same);
 *   2. the bars are correct: at sampled operations the number of alive bars in
 *      each dimension equals the Betti number of the complex at that point,
 *      computed here by Z/2 boundary-matrix rank with no persistence code at
 *      all;
 *   3. an insert-only filtration through the zigzag API gives the diagram of
 *      computePersistence (GUDHI persistent cohomology, a different algorithm);
 *   4. the order of ids inside a boundary does not change the diagram;
 *   5. the two GUDHI documentation examples give the documented bars.
 *
 * Adding a backend: append `{ name, run(ops) -> bars in the index form }` to
 * BACKENDS and `{ name, run(ops) -> bars in the value form }` to
 * FILTERED_BACKENDS. Every case then runs for every backend, every pair of
 * index backends is compared with `same()`, and every filtered backend is
 * compared against every index backend mapped to values. Endpoints are input
 * filtration values copied through, never arithmetic, so the tolerance is
 * exact equality; a backend that stores values in single precision does not
 * meet the contract as written. Any disagreement is a bug in a backend, never
 * something to absorb with a tolerance.
 */
import { before, after, describe, test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, createInsertOp, createRemoveOp, materialize } from '../dist/persistent_cohomology.js';
import { loadCloud, windowZigzag, updownZigzag, insertOnly } from './fixtures/zigzag_filtrations.mjs';

// ---------------------------------------------------------------------------
// Canonical forms
// ---------------------------------------------------------------------------

/** Index form: { dimension, birth_index, death_index (-1 = essential) }. */
const indexForm = (bars) =>
  bars
    .map((b) => ({ d: b.dimension, b: b.birth_index, x: b.death_index < 0 ? Infinity : b.death_index }))
    .sort((p, q) => p.d - q.d || p.b - q.b || p.x - q.x);

/**
 * Value form: endpoints replaced by the filtration value of the operation at
 * which the event happened, zero-length bars dropped. This is what
 * computeFilteredZigzagPersistence returns for monotone filtration values.
 */
const valueForm = (bars, ops) =>
  bars
    .map((b) => ({
      d: b.dimension,
      b: ops[b.birth_index].filtration,
      x: b.death_index < 0 ? Infinity : ops[b.death_index].filtration,
    }))
    .filter((p) => p.x !== p.b)
    .sort((p, q) => p.d - q.d || p.b - q.b || p.x - q.x);

const filteredForm = (bars) =>
  bars
    .map((b) => ({ d: b.dimension, b: b.birth_value, x: b.death_value }))
    .sort((p, q) => p.d - q.d || p.b - q.b || p.x - q.x);

const same = (a, b) =>
  a.length === b.length && a.every((p, i) => p.d === b[i].d && p.b === b[i].b && p.x === b[i].x);

const describeDiff = (a, b) => {
  const key = (p) => `${p.d}:[${p.b},${p.x})`;
  const A = new Map(); const B = new Map();
  for (const p of a) A.set(key(p), (A.get(key(p)) ?? 0) + 1);
  for (const p of b) B.set(key(p), (B.get(key(p)) ?? 0) + 1);
  const onlyA = [...A].filter(([k, n]) => (B.get(k) ?? 0) !== n).slice(0, 5);
  const onlyB = [...B].filter(([k, n]) => (A.get(k) ?? 0) !== n).slice(0, 5);
  return `first: ${JSON.stringify(onlyA)} second: ${JSON.stringify(onlyB)}`;
};

// ---------------------------------------------------------------------------
// Independent oracle: Betti numbers of the complex after operation t
// ---------------------------------------------------------------------------

/** Rank over Z/2 of a matrix given as columns of sorted row ids. */
function rankZ2(columns) {
  const pivots = new Map(); // pivot row -> reduced column
  let rank = 0;
  for (let col of columns) {
    col = [...col].sort((a, b) => a - b);
    while (col.length) {
      const pivot = col[col.length - 1];
      const other = pivots.get(pivot);
      if (!other) break;
      // symmetric difference of two sorted arrays
      const merged = [];
      let i = 0; let j = 0;
      while (i < col.length || j < other.length) {
        if (j >= other.length || (i < col.length && col[i] < other[j])) merged.push(col[i++]);
        else if (i >= col.length || other[j] < col[i]) merged.push(other[j++]);
        else { i++; j++; }
      }
      col = merged;
    }
    if (col.length) { pivots.set(col[col.length - 1], col); rank++; }
  }
  return rank;
}

/** Betti numbers (dimensions 0..maxDim) of the set of cells present after op t. */
function bettiAfter(ops, t, maxDim) {
  const present = new Map(); // id -> { dim, boundary }
  for (let i = 0; i <= t; i++) {
    const op = ops[i];
    if (op.op_type === 0) present.set(op.cell_id, { dim: op.dimension, boundary: op.boundary });
    else present.delete(op.cell_id);
  }
  const byDim = Array.from({ length: maxDim + 2 }, () => []);
  for (const c of present.values()) if (c.dim <= maxDim + 1) byDim[c.dim].push(c);
  const ranks = byDim.map((cells, p) => (p === 0 ? 0 : rankZ2(cells.map((c) => c.boundary))));
  return Array.from({ length: maxDim + 1 }, (_, p) => byDim[p].length - ranks[p] - ranks[p + 1]);
}

/** Bars alive after op t, in the index form: born at or before t, not yet dead. */
function aliveAfter(bars, t, maxDim) {
  const counts = new Array(maxDim + 1).fill(0);
  for (const b of bars) if (b.d <= maxDim && b.b <= t && t < b.x) counts[b.d]++;
  return counts;
}

const sampleTimes = (m, want = 24) => {
  if (m <= 600) return Array.from({ length: m }, (_, i) => i);
  const ts = new Set([0, m - 1]);
  for (let k = 1; k < want; k++) ts.add(Math.floor((k * (m - 1)) / want));
  return [...ts].sort((a, b) => a - b);
};

// ---------------------------------------------------------------------------
// Cases and backends
// ---------------------------------------------------------------------------

const CASES = [
  { file: 'noisy_circle_2d.json', shape: 'window', r: 0.6, w: 20 },
  { file: 'ellipse_2d.json', shape: 'window', r: 1.0, w: 25 },
  { file: 'dogbone_2d.json', shape: 'window', r: 0.5, w: 30 },
  { file: 'sphere_3d.json', shape: 'window', r: 0.5, w: 50 },
  { file: 'dense_ring_sparse_ring_3d.json', shape: 'window', r: 0.3, w: 60 },
  { file: 'noisy_circle_2d.json', shape: 'updown', r: 0.6, rLo: 0.4, cycles: 3 },
  { file: 'dogbone_2d.json', shape: 'updown', r: 0.9, rLo: 0.5, cycles: 2 },
  { file: 'sphere_3d.json', shape: 'updown', r: 0.5, rLo: 0.4, cycles: 2 },
  { file: 'ellipse_2d.json', shape: 'insert', r: 1.0 },
  { file: 'sphere_3d.json', shape: 'insert', r: 0.5 },
];

const label = (c) => `${c.file} ${c.shape} r=${c.r}` + (c.w ? ` w=${c.w}` : '') + (c.rLo ? ` lo=${c.rLo} x${c.cycles}` : '');

describe('zigzag backends agree on the generated fixtures', () => {
  let g;
  const BACKENDS = [];
  const FILTERED_BACKENDS = [];
  const built = new Map();

  before(async () => {
    g = new GudhiPersistentCohomology();
    await g.initialize();
    // Index-form backends. A third backend goes here.
    BACKENDS.push({ name: 'gudhi-zigzag (index path)', run: (ops) => g.computeZigzagPersistence(ops).bars });
    BACKENDS.push({ name: 'fastzigzag (index path)', run: (ops) => g.computeZigzagPersistenceFast(ops).bars });
    // Value-form backends, compared against every index backend mapped to values.
    FILTERED_BACKENDS.push({ name: 'gudhi-zigzag (filtered path)', run: (ops) => g.computeFilteredZigzagPersistence(ops).bars });
    FILTERED_BACKENDS.push({ name: 'fastzigzag (filtered path)', run: (ops) => g.computeFilteredZigzagPersistenceFast(ops).bars });
  });
  after(() => g.dispose());

  const build = (c) => {
    const k = label(c);
    if (!built.has(k)) {
      const cloud = loadCloud(c.file);
      // The builder returns typed arrays; the fixtures take { vertices, filtration }[].
      const flat = g.computeRipsComplex(cloud.pts, cloud.dim, c.r, 2);
      const simplices = materialize(flat);
      const zz =
        c.shape === 'window' ? windowZigzag(simplices, cloud.n, c.w)
        : c.shape === 'updown' ? updownZigzag(simplices, c.rLo, c.cycles)
        : insertOnly(simplices);
      built.set(k, { ...zz, simplices, flat });
    }
    return built.get(k);
  };

  for (const c of CASES) {
    test(`${label(c)}: every backend pair agrees, index and filtered entry points agree`, () => {
      const { ops } = build(c);
      assert.ok(ops.some((o) => o.op_type === 1) || c.shape === 'insert', 'a zigzag case must contain removals');
      const results = BACKENDS.map((b) => ({ name: b.name, bars: indexForm(b.run(ops)) }));
      for (let i = 0; i < results.length; i++) {
        for (let j = i + 1; j < results.length; j++) {
          assert.ok(same(results[i].bars, results[j].bars),
            `${results[i].name} vs ${results[j].name}: ${describeDiff(results[i].bars, results[j].bars)}`);
        }
      }
      // Filtered entry points with filtration = operation index: exact, all bars.
      const byIndex = ops.map((o, i) => ({ ...o, filtration: i }));
      for (const fb of FILTERED_BACKENDS) {
        const filteredExact = filteredForm(fb.run(byIndex));
        assert.ok(same(results[0].bars, filteredExact),
          `${results[0].name} vs ${fb.name}(op index): ${describeDiff(results[0].bars, filteredExact)}`);
      }
      // Filtered entry points with the fixture's values: zero-length bars dropped.
      for (const fb of FILTERED_BACKENDS) {
        const filteredValues = filteredForm(fb.run(ops));
        assert.ok(filteredValues.length > 0);
        for (const b of BACKENDS) {
          const mapped = valueForm(b.run(ops), ops);
          assert.ok(same(mapped, filteredValues),
            `${b.name} mapped to values vs ${fb.name}: ${describeDiff(mapped, filteredValues)}`);
        }
      }
    });

    test(`${label(c)}: alive bars match Z/2 Betti numbers at sampled operations`, () => {
      const { ops } = build(c);
      let checked = 0;
      for (const backend of BACKENDS) {
        const bars = indexForm(backend.run(ops));
        for (const t of sampleTimes(ops.length)) {
          const expected = bettiAfter(ops, t, 2);
          const got = aliveAfter(bars, t, 2);
          assert.deepStrictEqual(got, expected,
            `${backend.name} after operation ${t}: alive ${got}, Betti ${expected}`);
          checked++;
        }
      }
      assert.ok(checked >= 24 * BACKENDS.length);
    });

    test(`${label(c)}: reversing the ids inside every boundary changes nothing`, () => {
      const { ops } = build(c);
      const reversed = ops.map((o) => ({ ...o, boundary: [...o.boundary].reverse() }));
      for (const backend of BACKENDS) {
        assert.ok(same(indexForm(backend.run(ops)), indexForm(backend.run(reversed))),
          `${backend.name} is sensitive to boundary order`);
      }
    });

    if (c.shape === 'insert') {
      test(`${label(c)}: equals computePersistence on the same filtration`, () => {
        const { ops, flat } = build(c);
        const standard = materialize(g.computePersistence(flat, 2))
          .map((p) => ({ d: p.dimension, b: p.birth, x: p.death === null || !Number.isFinite(p.death) ? Infinity : p.death }))
          .filter((p) => p.x !== p.b)
          .sort((p, q) => p.d - q.d || p.b - q.b || p.x - q.x);
        for (const fb of FILTERED_BACKENDS) {
          const zigzag = filteredForm(fb.run(ops));
          assert.ok(zigzag.length > 0);
          assert.ok(same(zigzag, standard), `${fb.name}: ${describeDiff(zigzag, standard)}`);
        }
      });
    }
  }

  test('GUDHI documentation examples: documented bars, both entry points', () => {
    // gudhi/zigzag_persistence.h, "Minimalistic example of usage".
    const idx = [
      createInsertOp(0, [], 0), createInsertOp(1, [], 0), createInsertOp(2, [0, 1], 1),
      createInsertOp(3, [], 0), createInsertOp(4, [0, 3], 1), createInsertOp(5, [1, 3], 1),
      createRemoveOp(4), createRemoveOp(2),
    ];
    for (const backend of BACKENDS) {
      assert.deepStrictEqual(indexForm(backend.run(idx)), [
        { d: 0, b: 0, x: Infinity }, { d: 0, b: 1, x: 2 }, { d: 0, b: 3, x: 4 }, { d: 0, b: 7, x: Infinity },
        { d: 1, b: 5, x: 6 },
      ], backend.name);
    }
    // gudhi/filtered_zigzag_persistence.h, "Minimalistic example of usage".
    const fil = [
      createInsertOp(2, [], 0, 0.1), createInsertOp(4, [], 0, 0.1), createInsertOp(5, [2, 4], 1, 0.3),
      createInsertOp(3, [], 0, 0.4), createInsertOp(6, [2, 3], 1, 0.4), createInsertOp(9, [4, 3], 1, 1.2),
      createRemoveOp(6, 1.5), createRemoveOp(5, 2.0),
    ];
    for (const fb of FILTERED_BACKENDS) {
      assert.deepStrictEqual(filteredForm(fb.run(fil)), [
        { d: 0, b: 0.1, x: 0.3 }, { d: 0, b: 0.1, x: Infinity }, { d: 0, b: 2.0, x: Infinity },
        { d: 1, b: 1.2, x: 1.5 },
      ], fb.name);
    }
  });
});
