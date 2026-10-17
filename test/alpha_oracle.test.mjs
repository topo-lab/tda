/**
 * Weighted alpha, end to end through the built wasm and the public API,
 * against an oracle recorded from the engine BEFORE the bulk builder
 * (archive/cpp:test/native/alpha_complex.hpp) and the direct reducer
 * (archive/cpp:test/native/twist_persistence.hpp) replaced the per-simplex
 * builder, the GUDHI simplex tree and GUDHI's annotation-matrix cohomology on
 * the alpha paths. Since 2026-10-11 the reducer is its Rust port,
 * rust/tda-core/src/persistence, reading the builder's arrays in place.
 *
 * Oracle: test/fixtures/alpha_oracle/oracle.json, written by record.mjs from
 * a build of feat/flat-abi at 6d655514; inputs from inputs.mjs (seeded,
 * platform-independent). For every case it holds the sha256 of the full
 * simplex stream (every simplex, its position, its vertex order, every value
 * bit) and of the diagram (every pair, its position, every bit) per field.
 * Each run writes a report of what it compared (path printed at the end).
 *
 * FAILURE LIST, written before the code. "how" says what catches it: oracle
 * = this file's recorded digests (alphaComplex, materialize(),
 * alphaPersistence with and without the complex, the raw exports) native  =
 * rust/tda-core/tests/alpha_native_cpp.rs and alpha_native_gudhi.rs (fixtures
 * recorded from the C++ builder, the frozen copy of the old one, and GUDHI;
 * the C++ tests archive/cpp:test/native/test_alpha_fast.cpp and
 * archive/cpp:test/native/test_alpha_persistence.cpp are on the branch
 * archive/cpp since 2026-10-16) live    = this file, alphaPersistence against
 * persistence() of alphaComplex() on the same input in the same build
 *
 * Builder F1  a face missing, duplicated or invented (enumeration, dedupe,
 * hidden or isolated vertices, vertex ids past 2^16) ..................
 * oracle, native F2  one dimension swept in a different order than
 * lexicographic: the Gabriel propagation assigns differently at near-ties
 * ........ oracle, native F3  a facet-table entry naming the wrong facet, or
 * the wrong vertex as the one opposite it (wrong Gabriel test)
 * ...................... oracle, native F4  value bits moved: power spheres
 * from a different vertex order, memoized for the wrong simplex, min/max
 * operands swapped (NaN- sensitive), far-from-origin or two-scale input
 * ............... oracle, native F5  -0 turned into +0 (unweighted vertex
 * values are exactly -0) .... oracle F6  the cutoff: drop f > bound, keep
 * NaN, keep a value equal to the bound, a non-positive raw bound means
 * unbounded, a bound below every edge leaves the vertices
 * ................................ oracle, native F7  lower-rank input:
 * coincident (max weight, first index on a tie, value -w), collinear (1D
 * regular triangulation), coplanar (2D) .. oracle, native F8  hidden
 * (redundant) weighted points and non-Gabriel vertices .... oracle, native F9
 * weights: zero and positive accepted, negative refused (by the wrapper since
 * 0.3; the engine keeps the recorded message) ...... oracle, native F10 1 to
 * 6 points .............................................. oracle, native F11
 * exact duplicate points: Geogram picked the surviving site with a randomized
 * insertion order, so the recorded output moved between calls (simplices,
 * values and diagram); the new builder must give the same output for the same
 * triangulation ............ native (shared triangulation); here counts,
 * invariants and live pairs only. Since 2026-10-15 the 3D triangulation keeps
 * the heaviest copy, the smallest index on a tie
 * (test/repeated_positions.test.mjs) F12 cospherical lattices (cubic, FCC,
 * BCC, 2D grid): mass value ties .. oracle, native F13 order among equal
 * values: the documented order (value, then dimension, then lexicographic on
 * the increasing vertex lists), -0 equal to +0 (was GUDHI's simplex-tree
 * order; see below) ......... oracle, native F14 size: 10,000 points here,
 * 100,000 in the benchmark; memory ...... oracle, benchmark F15
 * NaN/Infinity/missing input refused at the boundary, with a RangeError
 * naming the parameter ................................ this file F16
 * non-finite VALUES from finite input: +Infinity orders like any value; NaN
 * has no order (the old path ran it through std::stable_sort with a
 * comparator that is then not a strict weak order: undefined behaviour) and
 * was refused on every path; since 2026-10-17 the power sphere computes
 * every value (report 33), so no value is NaN and those inputs are
 * computed ......................... oracle (inf), this file (NaN) F17 builder errors
 * (Geogram returning no tetrahedra) keep the engine's text on every path
 * ........................................... oracle, native (unreachable
 * since the Rust triangulation of 2026-10-15, whose exact predicates do not
 * overflow on that input: its one recorded case,
 * extreme_scale_triangulation_fails, is re-recorded with the reason) Emission
 * (rust/tda-wasm/src/api/alpha.rs; the C++ glue before 2026-10-16) F18
 * alphaComplex: the recorded set in the documented order, the recorded
 * vertices/dimension/counts ............................. oracle F19
 * materialize() lists the same simplices; the weights as a number[] or a
 * Float64Array, or omitted when all zero, give the same arrays . oracle F20
 * alphaPersistence with and without `complex: true`; the complex it returns
 * is alphaComplex's ...................................... oracle F21 (the
 * complex handles: removed with the 0.3 API, nothing to check) Reducer
 * (archive/cpp:test/native/twist_persistence.hpp; since 2026-10-11 its Rust
 * port, rust/tda-core/src/persistence) F22 Z/2 pairs: same values, same order
 * as GUDHI's cohomology, zero- length pairs dropped by GUDHI's rule (death -
 * birth > 0) ...... oracle, native, live F23 Z/3, Z/5, Z/11 and Z/46337 the
 * same; torsion (RP^2) ........... oracle, native, live F24 essential classes
 * when a cutoff leaves several components and open H1/H2 classes (H0: the
 * elder rule, the documented pair order; higher: creator order)
 * ........................................ oracle, native, live F25
 * top-dimensional classes (persistence_dim_max semantics) ........ oracle,
 * native F26 vertex-only complexes and single vertices .....................
 * oracle, native F27 invalid fields: refused by the wrapper (any prime up to
 * 2^31 - 1 accepted since 0.3, so 46349 is accepted now) and by the raw
 * exports with the reducer's message ............................. this file,
 * native F28 monotonicity: the fused path lowered faces valued above a coface
 * before reducing; alpha values are monotone by construction (ascending
 * repair sweep), so that lowering is the identity and is not needed
 * ................................................... native F29 peak wasm
 * memory must not grow ................................ benchmark
 *
 * API 0.3: `alphaComplex({ coords, d: 3 }, { weights, maxSquaredRadius })`
 * lists the simplices in the documented order (value, then dimension, then
 * lexicographic on the increasing vertex lists) instead of the simplex-tree
 * order the oracle was recorded in. The recorded stream digests are kept and
 * compared exactly: the output re-sorted into the simplex-tree order
 * (simplexTreeOrder of ../fixtures/flat_api/digest.mjs) must have the
 * recorded digest, so the SET of simplices and every value bit is the
 * recording's, and the output itself must be in the documented order, so it
 * is the recorded simplices sorted that way; where the oracle stores the
 * whole stream (`full`), that stream is sorted into the documented order
 * here and compared with the output position by position.
 *
 * The diagrams: alphaPersistence returns one `[birth, death, …]` array per
 * dimension, 0 to 3; concatenated as `[dimension, birth, death] * m` they are
 * compared with the recorded digests. A recorded diagram whose dimension-0
 * classes moved (the elder rule, 2026-10-05: finite pairs by death edge, then
 * the essential classes by birth vertex, instead of GUDHI's union-find order)
 * is compared as a MULTISET (`multiset`, added by add_multisets.mjs from the
 * integration build at f99fed34, whose ordered digests are the recording),
 * and its pairs must be in the documented pair order; every other diagram
 * matches its ordered digest. The live check compares alphaPersistence with
 * persistence() of alphaComplex() in order, bit for bit: both reduce the
 * same complex in the same order. The report counts both kinds.
 */
import { after, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { load, alphaComplex, alphaPersistence, persistence, materialize } from '@topolab/tda-wasm';
import { module as loadedModule } from '../dist/load.js';
import { oracleCases, errorCases, nanValueCases, INVALID_FIELDS } from './fixtures/alpha_oracle/inputs.mjs';
import {
  complexDigest, simplicesToFlat, pairsDigest, dimensionCounts, hexBits,
  errorMessage, coordsOf,
} from './fixtures/alpha_oracle/digest.mjs';
import { multisetDigest } from './fixtures/engine_routing/digest.mjs';
import { simplexTreeOrder } from './fixtures/flat_api/digest.mjs';

await load();
const raw = loadedModule();

const here = dirname(fileURLToPath(import.meta.url));
const oracle = JSON.parse(readFileSync(join(here, 'fixtures', 'alpha_oracle', 'oracle.json'), 'utf8'));
const MAX_COEFF = 2147483647;
const REPORT_PATH = process.env.TDA_WASM_ALPHA_ORACLE_REPORT ?? join(tmpdir(), 'tda-wasm-alpha-oracle-report.json');
const report = { oracle: oracle.recordedWith, ran: new Date().toISOString(), cases: {}, checks: 0 };

/** The oracle's `{ x, y, z, weight }[]` as a point cloud and a weights array. */
const cloudOf = (points) => ({ coords: Float64Array.from(points.flatMap((p) => [p.x, p.y, p.z])), d: 3 });
const weightsOf = (points) => Float64Array.from(points.map((p) => p.weight));
/** The options of a case: its weights and, when it has one, its cutoff. */
const optionsOf = (points, maxSquaredRadius) =>
  maxSquaredRadius === undefined ? { weights: weightsOf(points) } : { weights: weightsOf(points), maxSquaredRadius };

/** A diagram's pairs as the recorded `[dimension, birth, death] * m`, dimension after dimension. */
const triplets = (D) => Float64Array.from(D.pairs.flatMap((p, k) => {
  const o = [];
  for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  return o;
}));

/** The double whose IEEE-754 bits are the 16 hex digits `hex`. */
const fromBits = (hex) => new Float64Array(new BigUint64Array([BigInt(`0x${hex}`)]).buffer)[0];

/** A recorded `full` stream as flat CSR arrays. */
const fullFlat = (full) => ({
  vertices: Int32Array.from(full.vertices),
  offsets: Uint32Array.from(full.offsets),
  filtrations: Float64Array.from(full.filtrationBits, fromBits),
});

/** The statistics the removed flatComplexStats() gave: distinct vertex ids, top dimension, counts per dimension. */
function stats(flat) {
  const counts = dimensionCounts(flat);
  const dims = Object.keys(counts).map(Number);
  return { vertices: new Set(flat.vertices).size, dimension: dims.length === 0 ? -1 : Math.max(...dims), dimensionCounts: counts };
}

/** Compare two simplices in the documented order: value (-0 = +0), dimension, then lexicographic on the increasing vertex lists. */
function documentedCompare(xv, xs, yv, ys) {
  if (xv < yv) return -1;
  if (xv > yv) return 1;
  if (xs.length !== ys.length) return xs.length - ys.length;
  for (let j = 0; j < xs.length; j++) if (xs[j] !== ys[j]) return xs[j] - ys[j];
  return 0;
}

/** Flat CSR arrays sorted into the documented order, each simplex's vertices increasing. */
function documentedOrder(flat) {
  const rows = [];
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    rows.push({ ids: Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])).sort((a, b) => a - b), value: flat.filtrations[i] });
  }
  rows.sort((a, b) => documentedCompare(a.value, a.ids, b.value, b.ids));
  return simplicesToFlat(rows.map((r) => ({ vertices: r.ids, filtration: r.value })));
}

/**
 * The documented order, the founder's decision "return complexes in
 * filtration order (value, then dimension, then lexicographic vertices)":
 * each simplex's vertices strictly increasing, and every simplex strictly
 * after the one before it (value, -0 equal to +0, then dimension, then
 * lexicographic on the increasing vertex lists). NaN fails (no order).
 */
function assertDocumentedOrder(flat, what) {
  const row = (i) => flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1]);
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const r = row(i);
    for (let j = 1; j < r.length; j++) assert.ok(r[j - 1] < r[j], `${what}: the vertices of simplex ${i} are not increasing`);
    assert.ok(!Number.isNaN(flat.filtrations[i]), `${what}: simplex ${i} has a NaN value`);
    if (i === 0) continue;
    assert.ok(
      documentedCompare(flat.filtrations[i - 1], row(i - 1), flat.filtrations[i], r) < 0,
      `${what}: simplex ${i} is not after simplex ${i - 1} in the documented order`
    );
  }
}

/**
 * The recorded simplices, in the documented order: the output re-sorted into
 * the recorded (simplex-tree) order has the recorded digest, the output is in
 * the documented order, and a recorded full stream sorted into the documented
 * order is the output, position by position.
 */
function assertComplex(flat, recorded, what) {
  report.checks++;
  assertDocumentedOrder(flat, what);
  const tree = simplexTreeOrder(flat);
  if (complexDigest(tree) !== recorded.sha256) {
    let where = '';
    if (recorded.full) {
      const bits = hexBits(tree.filtrations);
      const n = Math.max(bits.length, recorded.full.filtrationBits.length);
      for (let i = 0; i < n; i++) {
        const a = Array.from(tree.vertices.slice(tree.offsets[i], tree.offsets[i + 1])).join(',');
        const b = recorded.full.vertices.slice(recorded.full.offsets[i], recorded.full.offsets[i + 1]).join(',');
        if (a !== b || bits[i] !== recorded.full.filtrationBits[i]) {
          where = ` (first difference at simplex ${i} of the simplex-tree order: [${a}] ${bits[i]} vs [${b}] ${recorded.full.filtrationBits[i]})`;
          break;
        }
      }
    }
    assert.fail(`${what}: the simplices differ from the recording${where}`);
  }
  if (recorded.full) {
    assert.equal(complexDigest(flat), complexDigest(documentedOrder(fullFlat(recorded.full))),
      `${what}: not the recorded stream sorted into the documented order`);
  }
  return complexDigest(flat);
}

function assertPairs(flatPairs, recorded, what) {
  report.checks++;
  if (recorded.error) assert.fail(`${what}: recorded an error (${recorded.error}), got pairs`);
  const got = pairsDigest(flatPairs);
  if (got === recorded.sha256) {
    report.sameOrder = (report.sameOrder ?? 0) + 1;
    return got;
  }
  if (multisetDigest(flatPairs) !== recorded.multiset) {
    assert.fail(`${what}: diagram differs from the recording (${flatPairs.length / 3} pairs, recorded ${recorded.count})`);
  }
  assertDocumentedPairOrder(flatPairs, what);
  report.reordered = (report.reordered ?? 0) + 1;
  return got;
}

/** Per dimension: finite pairs (deaths non-decreasing), then essential (births non-decreasing). */
function assertDocumentedPairOrder(flatPairs, what) {
  let dim = -1, essential = false, last = -Infinity;
  for (let i = 0; i < flatPairs.length; i += 3) {
    const [d, b, e] = [flatPairs[i], flatPairs[i + 1], flatPairs[i + 2]];
    if (d !== dim) {
      assert.ok(d > dim, `${what}: dimensions not ascending`);
      dim = d; essential = false; last = -Infinity;
    }
    if (e === Infinity) {
      if (!essential) { essential = true; last = -Infinity; }
      assert.ok(!(b < last), `${what}: essential H${d} births out of order`);
      last = b;
    } else {
      assert.ok(!essential, `${what}: a finite H${d} pair after an essential one`);
      assert.ok(!(e < last), `${what}: finite H${d} deaths out of order`);
      last = e;
    }
  }
}

/** Closed under faces and exactly monotone (a face never above its coface). */
function assertFiltration(flat, what) {
  const key = (i) => Array.from(flat.vertices.slice(flat.offsets[i], flat.offsets[i + 1])).sort((a, b) => a - b).join(',');
  const value = new Map();
  for (let i = 0; i + 1 < flat.offsets.length; i++) value.set(key(i), flat.filtrations[i]);
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const vs = Array.from(flat.vertices.slice(flat.offsets[i], flat.offsets[i + 1])).sort((a, b) => a - b);
    if (vs.length < 2) continue;
    for (let skip = 0; skip < vs.length; skip++) {
      const face = vs.filter((_, j) => j !== skip).join(',');
      assert.ok(value.has(face), `${what}: face [${face}] of [${vs}] missing`);
      assert.ok(!(value.get(face) > flat.filtrations[i]), `${what}: face [${face}] above its coface [${vs}]`);
    }
  }
}

/** The diagram's shape: one array per dimension 0 to `top`, the alpha scale, the field asked for. */
function assertDiagramShape(D, field, top, what) {
  assert.equal(D.pairs.length, top + 1, `${what}: one array per dimension 0 to ${top}`);
  for (const p of D.pairs) assert.ok(p instanceof Float64Array && p.length % 2 === 0, `${what}: [birth, death, …] arrays`);
  assert.equal(D.scale, 'squaredRadius', `${what}: scale`);
  assert.equal(D.coeff, field, `${what}: coeff`);
}

/** The engine's message of a recorded 0.2 refusal: the recording without the wrapper's prefix. */
const engineText = (recorded) => recorded.replace(/^Alpha complex computation failed: /, '');

function isPrime(n) {
  if (!Number.isInteger(n) || n < 2) return false;
  for (let d = 2; d * d <= n; d++) if (n % d === 0) return false;
  return true;
}

describe('weighted alpha against the recorded oracle', () => {
  after(() => {
    writeFileSync(REPORT_PATH, JSON.stringify(report, null, 1) + '\n');
    console.log(`# alpha oracle report: ${REPORT_PATH} (${report.checks} digest checks)`);
  });

  test('the oracle file and the input generator describe the same cases', () => {
    assert.deepEqual(Object.keys(oracle.cases), oracleCases().map((c) => c.name));
  });

  for (const c of oracleCases()) {
    test(`${c.name}: alphaComplex, materialize() and alphaPersistence reproduce the recording`, () => {
      const rec = oracle.cases[c.name];
      const r = c.maxSquaredRadius;
      const cloud = cloudOf(c.points);
      const opts = optionsOf(c.points, r);
      const row = (report.cases[c.name] = { n: c.points.length, maxSquaredRadius: r ?? null });

      if (rec.error) {
        // F17: every path recorded the same message; the engine's text now
        // comes through as an Error without the wrapper's prefix.
        assert.equal(rec.error.flat, rec.error.legacy);
        assert.equal(rec.error.pipeline, rec.error.legacy);
        const expected = { name: 'Error', message: engineText(rec.error.legacy) };
        assert.throws(() => alphaComplex(cloud, opts), expected);
        assert.throws(() => alphaPersistence(cloud, { ...opts, coeff: 2 }), expected);
        assert.throws(() => alphaPersistence(cloud, { ...opts, coeff: 2, complex: true }), expected);
        row.error = expected.message;
        return;
      }

      if (rec.deterministic === false) {
        // F11: today's output moves between calls; pin what does not.
        const pipe = alphaPersistence(cloud, { ...opts, coeff: 2, complex: true });
        assert.deepEqual(dimensionCounts(pipe.complex), rec.dimensionCounts);
        assertFiltration(pipe.complex, c.name);
        assertDocumentedOrder(pipe.complex, c.name);
        for (const field of c.fields) {
          const p = alphaPersistence(cloud, { ...opts, coeff: field, complex: true });
          const twoCall = persistence(p.complex, { coeff: field });
          // the same complex, the same diagram in the same order
          assert.equal(pairsDigest(triplets(p)), pairsDigest(triplets(twoCall)), `${c.name}: live Z/${field}`);
          report.checks++;
        }
        row.deterministic = false;
        row.dimensionCounts = rec.dimensionCounts;
        return;
      }

      // F18: the recorded simplices in the documented order, and the recorded
      // vertices/dimension/counts.
      const complex = alphaComplex(cloud, opts);
      assert.equal(complex.scale, 'squaredRadius');
      const digest = assertComplex(complex, rec.complex, `${c.name} alphaComplex`);
      assert.equal(complex.filtrations.length, rec.complex.count);
      const s = stats(complex);
      assert.equal(s.vertices, rec.complex.vertices);
      assert.equal(s.dimension, rec.complex.dimension);
      assert.deepEqual(s.dimensionCounts, rec.complex.dimensionCounts);
      row.complex = digest;
      // F19: the objects, and the other forms of the same input.
      assertComplex(simplicesToFlat(materialize(complex)), rec.complex, `${c.name} materialize()`);
      const asArray = alphaComplex(cloud, { ...opts, weights: Array.from(opts.weights) });
      assert.equal(complexDigest(asArray), digest, `${c.name}: weights as a number[]`);
      if (opts.weights.every((w) => w === 0)) {
        const { weights, ...unweighted } = opts;
        assert.equal(complexDigest(alphaComplex(cloud, unweighted)), digest, `${c.name}: weights omitted`);
      }

      // F20, F22-F26: alphaPersistence, every field; with the complex on Z/2.
      row.pairs = {};
      for (const [field, recPairs] of Object.entries(rec.pairs)) {
        const f = Number(field);
        assert.ok(!recPairs.error, `${c.name} Z/${field}: the recording refused this field`);
        const pipe = alphaPersistence(cloud, { ...opts, coeff: f, complex: f === 2 });
        assertDiagramShape(pipe, f, 3, `${c.name} alphaPersistence Z/${field}`);
        row.pairs[field] = assertPairs(triplets(pipe), recPairs, `${c.name} alphaPersistence Z/${field}`);
        if (f === 2) {
          assert.equal(complexDigest(pipe.complex), digest, `${c.name}: alphaPersistence's complex is alphaComplex's`);
          assert.equal(pipe.complex.scale, 'squaredRadius');
        } else {
          assert.equal('complex' in pipe, false, `${c.name}: no complex unless asked for`);
        }
        // live: persistence() of the same complex, same build, the same
        // pairs in the same order (both reduce the documented order);
        // persistence() stops at the complex's top dimension.
        const twoCall = persistence(complex, { coeff: f });
        assertDiagramShape(twoCall, f, s.dimension, `${c.name} persistence() Z/${field}`);
        assert.equal(pairsDigest(triplets(twoCall)), pairsDigest(triplets(pipe)), `${c.name} two-call Z/${field}`);
        report.checks++;
      }
    });
  }

  test('F6: an infinite bound and a non-positive raw bound both mean unbounded', () => {
    const c = oracleCases().find((x) => x.name === 'uniform_weighted_300');
    const rec = oracle.cases[c.name];
    assertComplex(alphaComplex(cloudOf(c.points), { weights: weightsOf(c.points), maxSquaredRadius: Infinity }), rec.complex, 'Infinity bound');
    assertPairs(triplets(alphaPersistence(cloudOf(c.points), { weights: weightsOf(c.points), maxSquaredRadius: Infinity })), rec.pairs[2], 'Infinity bound, alphaPersistence');
    // the raw exports (the wrapper refuses a non-positive bound, see F15)
    const coords = Float64Array.from(coordsOf(c.points));
    for (const sentinel of [0, -5]) {
      assertComplex(raw.weightedAlphaComplexFlat(coords, sentinel), rec.complex, `raw bound ${sentinel}`);
      assertPairs(raw.weightedAlphaPipeline(coords, sentinel, 2, false).pairs, rec.pairs[2], `raw pipeline bound ${sentinel}`);
    }
  });

  test('F15, F9, F6: invalid input is refused by alphaComplex and alphaPersistence', () => {
    // The 0.2 wrapper's messages (recorded) gave way to 0.3's RangeErrors
    // naming the parameter; the engine's own refusals behind them keep the
    // recorded text (without the 0.2 prefix) on the raw exports.
    const cases = {
      nan_coordinate: (p) => ({ cloud: cloudOf(p), opts: optionsOf(p), message: 'points.coords[3] must be finite, got NaN' }),
      infinite_weight: (p) => ({ cloud: cloudOf(p), opts: optionsOf(p), message: 'weights[1] must be finite and non-negative, got Infinity' }),
      // a point without a weight: a weights array one short
      missing_weight: (p) => ({ cloud: cloudOf(p), opts: { weights: weightsOf(p).subarray(0, 1) }, message: 'weights must have one weight per point (2), got length 1' }),
      negative_weight: (p) => ({ cloud: cloudOf(p), opts: optionsOf(p), message: 'weights[1] must be finite and non-negative, got -1' }),
      empty_points: (p) => ({ cloud: cloudOf(p), opts: optionsOf(p), message: 'points.coords must hold a positive whole number of points of 3 coordinates, got length 0' }),
      max_squared_radius_zero: (p) => ({ cloud: cloudOf(p), opts: optionsOf(p, 0), message: 'maxSquaredRadius must be positive, got 0' }),
      max_squared_radius_negative: (p) => ({ cloud: cloudOf(p), opts: optionsOf(p, -1), message: 'maxSquaredRadius must be positive, got -1' }),
      max_squared_radius_nan: (p) => ({ cloud: cloudOf(p), opts: optionsOf(p, NaN), message: 'maxSquaredRadius must be positive, got NaN' }),
    };
    assert.deepEqual(Object.keys(cases), errorCases().map((e) => e.name));
    for (const e of errorCases()) {
      const rec = oracle.errors[e.name];
      assert.equal(rec.flat, rec.legacy, `${e.name}: recorded legacy = Flat`);
      const { cloud, opts, message } = cases[e.name](e.points);
      const expected = { name: 'RangeError', message };
      assert.throws(() => alphaComplex(cloud, opts), expected, `${e.name} alphaComplex`);
      assert.throws(() => alphaPersistence(cloud, opts), expected, `${e.name} alphaPersistence`);
      report.cases[e.name] = { refused: message };
    }
    // F9: the engine still refuses a negative weight and no point, with the
    // recorded message.
    for (const name of ['negative_weight', 'empty_points']) {
      const e = errorCases().find((x) => x.name === name);
      const coords = Float64Array.from(coordsOf(e.points));
      const want = engineText(oracle.errors[name].legacy);
      assert.equal(errorMessage(raw, () => raw.weightedAlphaComplexFlat(coords, 0)), want, `${name} raw`);
      assert.equal(errorMessage(raw, () => raw.weightedAlphaPipeline(coords, 0, 2, false)), want, `${name} raw pipeline`);
    }
    // Wrong types are TypeErrors.
    assert.throws(() => alphaComplex({ coords: [0, 0, 0], d: 3 }), { name: 'TypeError', message: /^points must be a point cloud/ });
    assert.throws(() => alphaComplex({ coords: Float64Array.of(0, 0), d: 2 }), { name: 'RangeError', message: 'points.d must be 3, got 2' });
    assert.throws(() => alphaComplex(cloudOf([{ x: 0, y: 0, z: 0 }]), { weights: 'none' }), { name: 'TypeError', message: /^weights must be a Float64Array or an array of numbers/ });
  });

  test('F27: invalid coefficient fields are refused by the wrapper and the raw exports', () => {
    const valid = oracleCases().find((c) => c.name === 'tetra_4_weighted').points;
    const cloud = cloudOf(valid);
    const coords = Float64Array.from(coordsOf(valid));
    const complex = alphaComplex(cloud, { weights: weightsOf(valid) });
    const reference = alphaPersistence(cloud, { weights: weightsOf(valid), coeff: 2 });
    const fields = [...new Set([...Object.keys(oracle.fieldErrors).map(Number), 2147483659, MAX_COEFF])];
    for (const f of fields) {
      if (isPrime(f) && f <= MAX_COEFF) {
        // 46349 was refused before 0.3 (the limit was 46337); any prime up to
        // 2^31 - 1 is a field now, and this complex has no torsion.
        const D = alphaPersistence(cloud, { weights: weightsOf(valid), coeff: f });
        assert.equal(multisetDigest(triplets(D)), multisetDigest(triplets(reference)), `Z/${f}`);
        assert.equal(pairsDigest(triplets(persistence(complex, { coeff: f }))), pairsDigest(triplets(D)), `two-call Z/${f}`);
        continue;
      }
      const expected = { name: 'RangeError', message: `coeff must be a prime from 2 to ${MAX_COEFF}, got ${f}` };
      assert.throws(() => alphaPersistence(cloud, { weights: weightsOf(valid), coeff: f }), expected, `field ${f}`);
      assert.throws(() => persistence(complex, { coeff: f }), expected, `two-call field ${f}`);
      if (Number.isInteger(f) && f <= MAX_COEFF) {
        // the raw exports: the reducer's own message (GUDHI's Field_Zp
        // messages, recorded, are gone with GUDHI)
        const message = `coefficient field must be a prime, got ${f}`;
        assert.equal(errorMessage(raw, () => raw.weightedAlphaPipeline(coords, 0, f, false)), message, `raw pipeline field ${f}`);
        assert.equal(errorMessage(raw, () => raw.persistenceFlat(complex.vertices, complex.offsets, complex.filtrations, f)), message, `raw persistence field ${f}`);
      }
    }
    // a fraction is truncated at the raw boundary (ToInt32 in the wasm-bindgen
    // module, as Embind's int did; recorded: no refusal)
    assert.equal(oracle.fieldErrors['2.5'].rawPipeline, null);
    assert.equal(errorMessage(raw, () => raw.weightedAlphaPipeline(coords, 0, 2.5, false)), null);
    assert.deepEqual(Object.keys(oracle.fieldErrors).map(Number).filter((f) => INVALID_FIELDS.includes(f)).sort(), [...INVALID_FIELDS].sort());
  });

  test('F16: the inputs whose values were NaN are computed (since 2026-10-17)', () => {
    // Until 2026-10-17 huge weights made the power sphere's arithmetic
    // overflow to NaN and every path refused the complex ("N filtration
    // value(s) are NaN"). The power sphere now falls back to exact
    // arithmetic (research/rust-port-2026-10, report 33): no value is NaN,
    // a squared radius beyond the double range is +-Infinity (the nearest
    // double), and the complex is returned.
    for (const c of nanValueCases()) {
      const opts = optionsOf(c.points);
      const cx = alphaComplex(cloudOf(c.points), opts);
      assert.ok(cx.filtrations.length > 0, c.name);
      assert.ok(cx.filtrations.every((v) => !Number.isNaN(v)), `${c.name}: no NaN`);
      assertDocumentedOrder(cx, c.name);
      const p = alphaPersistence(cloudOf(c.points), { ...opts, complex: true });
      assert.ok(p.complex.filtrations.every((v) => !Number.isNaN(v)), `${c.name}: no NaN in alphaPersistence's complex`);
      report.cases[c.name] = { computed: cx.filtrations.length };
    }
  });

  test('every alphaComplex output is in the documented order (value, then dimension, then lexicographic vertices)', () => {
    // The founder's decision, pinned on every deterministic oracle input,
    // with and without a cutoff, and on the complex alphaPersistence returns.
    let checked = 0;
    for (const c of oracleCases()) {
      const rec = oracle.cases[c.name];
      if (rec.error || rec.deterministic === false || c.points.length > 3000) continue;
      const opts = optionsOf(c.points, c.maxSquaredRadius);
      assertDocumentedOrder(alphaComplex(cloudOf(c.points), opts), c.name);
      assertDocumentedOrder(alphaPersistence(cloudOf(c.points), { ...opts, complex: true }).complex, `${c.name} (alphaPersistence)`);
      checked++;
    }
    const dup = oracleCases().find((c) => c.name === 'uniform_with_duplicates_72');
    assertDocumentedOrder(alphaComplex(cloudOf(dup.points), optionsOf(dup.points)), dup.name);
    assert.ok(checked >= 35, `${checked} cases`);
    report.documentedOrder = checked + 1;
  });
});
