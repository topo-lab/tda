/**
 * Engine routing, end to end through the public API, against the oracle
 * recorded from the engine BEFORE the persistence methods were routed
 * (test/fixtures/engine_routing/oracle.json, written by record.mjs from a
 * build of feat/engine-routing at 8651b51c; inputs from inputs.mjs).
 *
 * What was routed, and what "the same" means here:
 *   computeRipsPersistence(+FromDistanceMatrix)  Rust core. Replaces
 *       computeRipsComplexPersistence (GUDHI) and computeRipsPersistenceRipser
 *       (+FromDistanceMatrix, float32 Ripser). Same multiset of (dim, birth,
 *       death), every bit, as GUDHI on dimensions 0..maxDim with
 *       maxSimplexDimension = maxDim + 1; Math.fround of it is the old Ripser
 *       diagram.
 *   computeCubicalPersistence (2D, 3D), computeCubicalPersistence2D,
 *       computeCubicalPersistenceFromVertices2D  Rust core. Same multiset as
 *       GUDHI's bitmap (T) and the old C++ union-find (V); 1D and 4D input
 *       stays on GUDHI with the same pairs in the same order.
 *   computeBottleneckDistance(ForDimension)  exact solver ported from ot-wasm:
 *       the same value bits as the old exact solver.
 *   computeWassersteinDistance(ForDimension)  exact solver ported from
 *       ot-wasm, instead of Hera's auction with a relative error bound:
 *       exact <= Hera <= (1 + delta) exact, with the measured gaps reported.
 *   computeAlphaComplexPersistence  removed; computeWeightedAlphaPipeline
 *       with { withSimplices: true } returns the same complex and the same
 *       pairs in the same order.
 * Unchanged by routing, pinned here so the later reducer change cannot move
 * them: computePersistence, computePersistenceFlat, the Betti numbers, and
 * every builder's two-call, Pipeline and Handle persistence (same pairs, same
 * order, every field).
 *
 * FAILURE LIST, written before the routing code. "how" names the check.
 * Rips
 *  R1  a pair lost, gained or moved by one bit against GUDHI on dims
 *      0..maxDim (ties, duplicates, offsets of 1e6, a 1D line) ... byDim digests
 *  R2  the GUDHI path's top-dimension classes (H_k of the k-skeleton, all
 *      essential) leaking into the maxDim = k - 1 diagram ...... byDim digests
 *  R3  float32 vs double: Math.fround of the new diagram (zero-length pairs
 *      dropped) is the old Ripser diagram ..................... Ripser digests
 *  R4  thresholds: finite (diameter <= t kept), +Infinity (enclosing radius,
 *      no pair lost), tiny (vertices only), 0 (now accepted) ...... digests, errors
 *  R5  fields 2, 3, 5, 11, 251 and, beyond the old Ripser limit, 257 and
 *      46337, against GUDHI ............................................ digests
 *  R6  distance matrices: lower triangle read (an asymmetric matrix gives
 *      GUDHI's answer), +Infinity = no edge, zero entries .............. digests
 *  R7  invalid input refused; one point and a 1x1 matrix now accepted
 *      (one essential class); negative distances now refused ........ errors
 *  R8  typed-array input gives the same diagram as a plain array ..... digests
 * Cubical
 *  C1  2D T: GUDHI's multiset on every field (2D diagrams do not depend on
 *      the field) ...................................................... digests
 *  C2  3D T: GUDHI's multiset per field, 2..46337 (H1 can depend on it) .. digests
 *  C3  1D and 4D input still on GUDHI: same pairs, same order ......... digests
 *  C4  single pixel/voxel, one-row/one-column images, slabs of depth 1,
 *      plateaus, ties, negative values ................................. digests
 *  C5  V: the old union-find's multiset ............................... digests
 *  C6  invalid grids and fields refused with the same messages ......... errors
 * Distances
 *  D1  bottleneck: the old exact solver's value bits, all dimensions and per
 *      dimension (including an absent dimension: 0) ......................... bits
 *  D2  Wasserstein: exact <= Hera(1%) <= 1.01 exact; Hera(1e-6) within 1e-6;
 *      gaps measured and reported ...................................... bounds
 *  D3  q = Infinity is the bottleneck distance, bit for bit .............. bits
 *  D4  essential points matched by sorted birth, count mismatch +Infinity .. bits
 *  D5  greedy variants unchanged, bit for bit ........................... bits
 *  D6  invalid diagrams (NaN, death < birth, +Infinity birth, -Infinity
 *      death) refused on every distance method (the old engine returned
 *      numbers or aborted in Hera) ...................................... errors
 *  D7  invalid exponents refused with the same messages ................. errors
 *  D8  GUDHI/POT and Hera values of ot-wasm's fixture (L-infinity ground
 *      metric), and the CGAL-backed GUDHI bottleneck values that pinned the
 *      removed C++ solver, through the public API ................. tolerance
 * Alpha
 *  A1  Pipeline with simplices = computeAlphaComplexPersistence: complex
 *      stream and pairs (order included), fields 2 and 3; same refusals ... digests
 * Persistence of an explicit complex (computePersistence, computePersistenceFlat,
 * computeBettiNumbers, computeBettiCurve, and the Pipeline / Handle persistence
 * of every builder): GUDHI's Persistent_cohomology replaced by the twist
 * reducer of src/geom/twist_persistence.hpp, reading the same simplex tree.
 * Failure list, written before that change:
 *  U1  closure: missing faces implied by insert_simplex_and_subfaces (a face
 *      enters at the minimum over the listed simplices containing it), in any
 *      vertex order, repeated vertices merged, empty simplices ignored ... ordered
 *      digests of the 26 simplex lists (non-closed, duplicates, unsorted, ...)
 *  U2  filtration order: value, then GUDHI's reverse lexicographic order on
 *      the decreasing vertex lists, -0 equal to +0, +/-Infinity ordered ... ordered
 *      digests on ties (equal_values_everywhere, rp2_all_at_once, signed zeros)
 *  U3  pair order: per dimension, finite pairs by death simplex, then the
 *      essential classes in GUDHI's order (H0 from its unordered_map) ... ordered
 *      digests (disjoint components, cut-off builders)
 *  U4  fields 2, 3, 5, 11 and 46337, torsion (RP^2), large and negative
 *      vertex ids, a 6-simplex closure ................................ digests
 *  U5  every builder: complex, two-call, Pipeline and Handle per field; the
 *      Pipeline/Handle path lowers a face valued above a coface first (Čech
 *      emitted 15-16 such one-ulp inversions per case here) ................ digests
 *      Since 2026-10-05 the Čech cases are checked differently: see
 *      checkCechBuilder (value rule and Delaunay–Čech Pipeline/Handle).
 *  U6  Betti numbers and curves from the same diagrams ................. values
 *  U7  invalid fields refused with the same messages; malformed flat
 *      complexes refused with the same messages ......................... errors
 *  U8  input the simplex tree mishandled is refused with a message: vertex
 *      -1 (GUDHI's null vertex: an opaque "C++ exception of type char
 *      const*"), a NaN value (GUDHI sorted it with a comparator that is then
 *      no order: garbage pairs, or a trap), a non-integer vertex id (embind
 *      truncated 1.5 to 1) ................................................ errors
 *
 * The flat API (feat/flat-api) changed what the explicit-complex rows can
 * pin; the oracle is unchanged, the comparisons below were adapted:
 *   - computePersistence / computeBettiNumbers / computeBettiCurve take a
 *     FLAT, CLOSED, MONOTONE complex and list the pairs in the documented
 *     order (value, dimension, colex; see src/flat_abi.ts). U1: each simplex
 *     list is closed by hand exactly as insert_simplex_and_subfaces closed it
 *     (closeLikeGudhi, test/fixtures/flat_api/digest.mjs) and must give the
 *     recorded MULTISET; the raw list is accepted only when it already is a
 *     closed monotone complex (refusal messages: test/flat_api.test.mjs).
 *     U2/U3: the pair order of computePersistence is no longer GUDHI's (it
 *     depends on the complex only; pinned by test/flat_api.test.mjs P2), so
 *     these rows compare multisets (byDim and multiset digests) where they
 *     compared ordered digests. U6: Betti numbers come back as a Uint32Array,
 *     Betti curves as one Uint32Array per dimension (the recorded rows, one
 *     vector per grid value, are transposed to compare).
 *   - U5: the Rips builder no longer goes through GUDHI's simplex tree; its
 *     complex is re-sorted into GUDHI's order (value, then reverse
 *     lexicographic) and must then be byte-identical to the recorded one, and
 *     its Pipeline / Handle pairs are compared as multisets. The other
 *     builders keep their order: complex, Pipeline and Handle pairs still
 *     match the recorded ORDERED digests. Their two-call pairs (the complex
 *     re-ordered by computePersistence) are compared as multisets. Čech
 *     (feat/delaunay-cech, merged): checkCechBuilder; its two-call diagram
 *     closes the list by hand as insert_simplex_and_subfaces did
 *     (closeLikeGudhi), since computePersistence refuses the one-ulp
 *     inversions a Čech complex can still carry on inputs whose ties are not
 *     exact in double precision.
 *   - U7: the CSR checks of a flat complex moved into the engine, with new
 *     messages (still naming the offsets); the field messages are unchanged.
 *   - U8: vertex -1 is an ordinary vertex id now (any 32-bit integer);
 *     a NaN value and a non-integer id are refused with messages.
 *   - computeRipsPersistence and the cubical persistence methods return a
 *     Float64Array; the pairs compared are the same.
 *
 * No GUDHI in the module (2026-10-05, test/no_gudhi.test.mjs): the k-fold,
 * ellipsoid, wing, box and witness complexes are built by the Rust core (the
 * flag builder from edges, or the explicit path) in the documented order, like
 * the Rips complex, so U5 compares them as it compares the Rips complex:
 * re-sorted into GUDHI's order, byte for byte the recorded stream, and their
 * Pipeline / Handle pairs as multisets. Dimension 0 is the elder rule with the
 * documented pair order (src/geom/twist_persistence.hpp); the weighted alpha
 * rows, whose complex keeps its order, still match their ordered digests.
 *
 * Each run writes a report (path printed at the end) with what it compared
 * and the measured value differences (float32 vs double, Hera vs exact).
 */
import { after, before, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology, materialize, flatten } from '../dist/persistent_cohomology.js';
import {
  ripsCases, ripsErrorCases, ripsMatrixCases, ripsMatrixErrorCases, cubicalCases, vertexCubicalCases,
  cubicalErrorCases, distanceCases, distanceErrorCases, simplexListCases, builderCases,
  INVALID_FIELDS, INVALID_EXPONENTS,
} from './fixtures/engine_routing/inputs.mjs';
import { oracleCases as alphaCases, errorCases as alphaErrorCases } from './fixtures/alpha_oracle/inputs.mjs';
import {
  complexDigest, simplicesToFlat, pairsToFlat, errorMessage, diagramSummary, restrictByDim,
  bitsOf, triples, sortTriples, multisetDigest,
} from './fixtures/engine_routing/digest.mjs';
import { closeLikeGudhi } from './fixtures/flat_api/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const oracle = JSON.parse(readFileSync(join(here, 'fixtures', 'engine_routing', 'oracle.json'), 'utf8'));
const DISTANCE_FIXTURE = JSON.parse(readFileSync(join(here, 'fixtures', 'diagram_distances', 'persistence.json'), 'utf8'));
const REPORT_PATH = process.env.TDA_WASM_ROUTING_REPORT ?? join(tmpdir(), 'tda-wasm-engine-routing-report.json');
const report = {
  oracle: oracle.recordedWith,
  ran: new Date().toISOString(),
  checks: 0,
  ripsFloat32: { comparedRuns: 0, pairs: 0, maxAbsDiff: 0, maxRelDiff: 0 },
  wasserstein: {},
};

const tk = (t) => (t === Infinity ? 'inf' : String(t));
/** Flat pairs of a result: persistence methods return a Float64Array; object results (Ripser representatives) are flattened. */
const flatOf = (result) => (result instanceof Float64Array ? result : result.flatPairs ?? pairsToFlat(result.pairs));

/**
 * A flat complex re-sorted into GUDHI's simplex-tree order: by value (-0
 * equal to +0), then reverse lexicographic order of the decreasing vertex
 * lists (the largest vertices compared first, a prefix first), each vertex
 * list decreasing, as Simplex_tree::filtration_simplex_range lists them.
 */
function gudhiOrder(flat) {
  const rows = [];
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const ids = Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])).sort((a, b) => b - a);
    rows.push({ vertices: ids, filtration: flat.filtrations[i] });
  }
  rows.sort((a, b) => {
    if (a.filtration < b.filtration) return -1;
    if (a.filtration > b.filtration) return 1;
    const m = Math.min(a.vertices.length, b.vertices.length);
    for (let j = 0; j < m; j++) if (a.vertices[j] !== b.vertices[j]) return a.vertices[j] - b.vertices[j];
    return a.vertices.length - b.vertices.length;
  });
  return simplicesToFlat(rows);
}

/** Recorded Betti-curve rows (one vector per grid value) from per-dimension curves. */
function curveRows(curves, gridLength) {
  return Array.from({ length: gridLength }, (_, i) => curves.map((curve) => curve[i]));
}

/**
 * Whether a simplex list is already a closed, monotone complex with no empty
 * simplex, repeated vertex or repeated simplex: then the strict path takes it
 * as given, and it equals its closure.
 */
function isClosedMonotoneList(simplices) {
  if (simplices.length === 0) return false;
  const value = new Map();
  for (const s of simplices) {
    if (s.vertices.length === 0 || new Set(s.vertices).size !== s.vertices.length || Number.isNaN(s.filtration)) return false;
    const key = [...s.vertices].sort((a, b) => a - b).join(',');
    if (value.has(key)) return false;
    value.set(key, s.filtration);
  }
  const closed = closeLikeGudhi(simplices);
  if (closed.filtrations.length !== simplices.length) return false;
  for (let i = 0; i < closed.filtrations.length; i++) {
    const key = Array.from(closed.vertices.subarray(closed.offsets[i], closed.offsets[i + 1])).sort((a, b) => a - b).join(',');
    if (value.get(key) !== closed.filtrations[i]) return false;
  }
  return true;
}
const MAX_PRIME = 46337;

/** The diagram after Math.fround of every value, zero-length pairs dropped (Ripser's float32 view). */
function float32View(flatPairs) {
  const out = [];
  for (const [d, b, e] of triples(flatPairs)) {
    const fb = Math.fround(b);
    const fe = Number.isFinite(e) ? Math.fround(e) : e;
    if (fe > fb) out.push(d, fb, fe);
  }
  return Float64Array.from(out);
}

/** Whether some edge length d has d > t but fround(d) <= fround(t): Ripser cut it differently. */
function floatAmbiguousPoints(points, dim, t) {
  if (!Number.isFinite(t)) return false;
  const n = points.length / dim;
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      let s = 0;
      for (let k = 0; k < dim; k++) {
        const x = points[i * dim + k] - points[j * dim + k];
        s += x * x;
      }
      const d = Math.sqrt(s);
      if ((d > t) !== (Math.fround(d) > Math.fround(t))) return true;
    }
  }
  return false;
}

function floatAmbiguousMatrix(matrix, n, t) {
  if (!Number.isFinite(t)) return false;
  for (let i = 1; i < n; i++) {
    for (let j = 0; j < i; j++) {
      const d = matrix[i * n + j];
      if ((d > t) !== (Math.fround(d) > Math.fround(t))) return true;
    }
  }
  return false;
}

function measureFloat32(flatPairs) {
  const r = report.ripsFloat32;
  r.comparedRuns++;
  for (const [, b, e] of triples(flatPairs)) {
    for (const x of [b, e]) {
      if (!Number.isFinite(x)) continue;
      const diff = Math.abs(x - Math.fround(x));
      r.maxAbsDiff = Math.max(r.maxAbsDiff, diff);
      if (x !== 0) r.maxRelDiff = Math.max(r.maxRelDiff, diff / Math.abs(x));
    }
    r.pairs++;
  }
}

/** The diagram's per-dimension multisets must equal the recorded ones on dims <= maxDim. */
function assertByDim(flatPairs, recorded, maxDim, what) {
  report.checks++;
  const got = diagramSummary(flatPairs);
  for (const d of Object.keys(got.byDim)) assert.ok(Number(d) <= maxDim, `${what}: dimension ${d} > maxDim ${maxDim}`);
  assert.deepEqual(got.byDim, restrictByDim(recorded.byDim, maxDim), `${what}: diagram differs from the recorded GUDHI one`);
}

describe('routed engines against the recorded oracle', () => {
  let g;
  let module;
  before(async () => {
    g = new GudhiPersistentCohomology();
    await g.initialize();
    module = g.module;
  });
  after(() => {
    writeFileSync(REPORT_PATH, JSON.stringify(report, null, 1) + '\n');
    console.log(`# engine routing report: ${REPORT_PATH} (${report.checks} checks)`);
  });

  test('the oracle and the input generator describe the same cases', () => {
    assert.deepEqual(Object.keys(oracle.rips), ripsCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.ripsMatrix), ripsMatrixCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.cubical), cubicalCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.vertexCubical), vertexCubicalCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.distances), distanceCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.simplexLists), simplexListCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.builders), builderCases().map((c) => c.name));
  });

  // ---- Rips --------------------------------------------------------------
  for (const c of ripsCases()) {
    test(`Rips ${c.name}: GUDHI's diagram on dims 0..maxDim; fround of it is Ripser's`, () => {
      const rec = oracle.rips[c.name];
      for (const t of c.thresholds) {
        for (const k of c.ks) {
          const key = `t=${tk(t)},k=${k}`;
          const run = rec.runs[key];
          for (const p of c.fields) {
            const what = `${c.name} ${key} Z/${p}`;
            const result = g.computeRipsPersistence(c.points, c.dim, k - 1, t, p);
            const flat = flatOf(result);
            assertByDim(flat, run.gudhi[p], k - 1, what);
            const typed = g.computeRipsPersistence(Float64Array.from(c.points), c.dim, k - 1, t, p);
            assert.equal(diagramSummary(flatOf(typed)).ordered, diagramSummary(flat).ordered, `${what}: typed input`);
            const ripser = run.ripser[p];
            if (ripser && !ripser.error && !floatAmbiguousPoints(c.points, c.dim, t)) {
              report.checks++;
              assert.equal(multisetDigest(float32View(flat)), ripser.multiset, `${what}: fround = the old Ripser diagram`);
              measureFloat32(flat);
            }
          }
        }
      }
    });
  }

  for (const c of ripsMatrixCases()) {
    test(`Rips from a distance matrix ${c.name}`, () => {
      const rec = oracle.ripsMatrix[c.name];
      for (const t of c.thresholds) {
        for (const k of c.ks) {
          const key = `t=${tk(t)},k=${k}`;
          const run = rec.runs[key];
          for (const p of c.fields) {
            const what = `${c.name} ${key} Z/${p}`;
            const flat = flatOf(g.computeRipsPersistenceFromDistanceMatrix(c.matrix, c.n, k - 1, t, p));
            assertByDim(flat, run.gudhi[p], k - 1, what);
            const ripser = run.ripser[p];
            if (ripser && !ripser.error && !floatAmbiguousMatrix(c.matrix, c.n, t)) {
              report.checks++;
              assert.equal(multisetDigest(float32View(flat)), ripser.multiset, `${what}: fround = the old Ripser diagram`);
              measureFloat32(flat);
            }
            if (!c.symmetric) {
              // The removed Manual path read the upper triangle: a different complex.
              assert.notEqual(run.manualComplex, run.complex, `${what}: the recording shows the Manual path read the other triangle`);
            }
          }
        }
      }
    });
  }

  test('Rips: refusals, and what is now accepted', () => {
    for (const e of ripsErrorCases()) {
      const rec = oracle.ripsErrors[e.name];
      const message = errorMessage(module, () => g.computeRipsPersistence(e.points, e.dim, e.k - 1, e.threshold, 2));
      if (e.name === 'one_point') {
        assert.equal(message, null, 'one point is a diagram with one essential class');
        assert.deepEqual(Array.from(flatOf(g.computeRipsPersistence(e.points, e.dim, 1, e.threshold, 2))), [0, 0, Infinity]);
      } else if (e.name === 'zero_threshold') {
        assert.equal(message, null);
        assert.equal(rec.ripser, null, 'the old Ripser path accepted it too');
        assert.deepEqual(Array.from(flatOf(g.computeRipsPersistence(e.points, e.dim, 1, 0, 2))), [0, 0, Infinity, 0, 0, Infinity]);
      } else {
        assert.equal(message, rec.ripser, `${e.name}: the old Ripser method's message`);
      }
      report.checks++;
    }
    for (const p of INVALID_FIELDS) {
      assert.equal(
        errorMessage(module, () => g.computeRipsPersistence([0, 0, 1, 0, 0, 1], 2, 1, Infinity, p)),
        `modulus must be a prime integer in [2, ${MAX_PRIME}] (the characteristic of the coefficient field), got ${p}`
      );
      assert.equal(
        errorMessage(module, () => g.computeRipsPersistenceFromDistanceMatrix([0, 1, 1, 0], 2, 1, Infinity, p)),
        `modulus must be a prime integer in [2, ${MAX_PRIME}] (the characteristic of the coefficient field), got ${p}`
      );
    }
    assert.equal(
      errorMessage(module, () => g.computeRipsPersistence([0, 0, 1, 0], 2, 10)),
      'maxDim must be an integer in [0, 9] (the limit of the Rips engine), got 10'
    );
    for (const e of ripsMatrixErrorCases()) {
      const rec = oracle.ripsMatrixErrors[e.name];
      const message = errorMessage(module, () => g.computeRipsPersistenceFromDistanceMatrix(e.matrix, e.n, 1, Infinity, 2));
      if (e.name === 'one_point') {
        assert.equal(message, null);
        assert.deepEqual(Array.from(flatOf(g.computeRipsPersistenceFromDistanceMatrix(e.matrix, e.n, 1))), [0, 0, Infinity]);
      } else if (e.name === 'negative_entry') {
        assert.equal(rec.ripser, null, 'the old engine accepted a negative distance');
        assert.equal(message, 'Rips persistence from distance matrix failed: invalid input: distance (1, 0) must be non-negative, got -1');
      } else {
        assert.equal(message, rec.ripser, `${e.name}: the old Ripser method's message`);
      }
      report.checks++;
    }
  });

  test('Rips: the removed methods are gone', () => {
    for (const name of [
      'computeRipsComplexPersistence', 'computeRipsPersistenceRipser', 'computeRipsPersistenceRipserFromDistanceMatrix',
      'computeRipsComplexManual', 'computeRipsComplexFromDistanceMatrixManual', 'computeAlphaComplexPersistence',
      'computeCubicalPersistenceFlat', 'computeCubicalPersistenceFromVertices2DFlat',
    ]) {
      assert.equal(typeof g[name], 'undefined', name);
    }
  });

  // ---- Cubical -----------------------------------------------------------
  for (const c of cubicalCases()) {
    test(`cubical ${c.name} (${c.dims.join('x')})`, () => {
      const rec = oracle.cubical[c.name];
      const routed = c.dims.length === 2 || c.dims.length === 3;
      for (const p of c.fields) {
        const what = `${c.name} Z/${p}`;
        const summary = diagramSummary(flatOf(g.computeCubicalPersistence(c.dims, c.data, p)));
        report.checks++;
        if (routed) assert.equal(summary.multiset, rec.fields[p].multiset, `${what}: GUDHI's multiset`);
        else assert.equal(summary.ordered, rec.fields[p].ordered, `${what}: unchanged GUDHI path`);
        const typed = diagramSummary(flatOf(g.computeCubicalPersistence(c.dims, Float64Array.from(c.data), p)));
        assert.equal(typed.ordered, summary.ordered, `${what}: typed input`);
        if (c.dims.length === 2) {
          const twoD = diagramSummary(flatOf(g.computeCubicalPersistence2D(c.data, c.dims[0], c.dims[1])));
          assert.equal(twoD.multiset, rec.fields[p].multiset, `${what}: computeCubicalPersistence2D (field-free)`);
        }
      }
    });
  }

  for (const c of vertexCubicalCases()) {
    test(`cubical V ${c.name}`, () => {
      report.checks++;
      const r = g.computeCubicalPersistenceFromVertices2D(c.data, c.width, c.height);
      assert.equal(diagramSummary(flatOf(r)).multiset, oracle.vertexCubical[c.name].multiset);
      const typed = g.computeCubicalPersistenceFromVertices2D(Float64Array.from(c.data), c.width, c.height);
      assert.equal(diagramSummary(flatOf(typed)).multiset, oracle.vertexCubical[c.name].multiset);
    });
  }

  test('cubical: refusals keep their messages', () => {
    for (const e of cubicalErrorCases()) {
      const rec = oracle.cubicalErrors[e.name];
      assert.equal(errorMessage(module, () => g.computeCubicalPersistence(e.dims, e.data, 2)), rec.general, `${e.name} general`);
      if (e.dims.length === 2) {
        assert.equal(errorMessage(module, () => g.computeCubicalPersistence2D(e.data, e.dims[0], e.dims[1])), rec.twoD, `${e.name} 2D`);
        assert.equal(errorMessage(module, () => g.computeCubicalPersistenceFromVertices2D(e.data, e.dims[0], e.dims[1])), rec.vertex, `${e.name} V`);
      }
      report.checks++;
    }
    for (const p of INVALID_FIELDS) {
      const rec = oracle.cubicalErrors.invalidFields[String(p)];
      assert.equal(errorMessage(module, () => g.computeCubicalPersistence([5, 5], new Array(25).fill(0).map((_, i) => i % 7), p)), rec.general2d);
      assert.equal(errorMessage(module, () => g.computeCubicalPersistence([3, 3, 3], new Array(27).fill(0).map((_, i) => i % 5), p)), rec.general3d);
    }
  });

  // ---- Distances ---------------------------------------------------------
  const assertBits = (value, recorded, what) => {
    report.checks++;
    assert.ok(!recorded.error, `${what}: recorded an error (${recorded.error})`);
    assert.equal(bitsOf(value), recorded.bits, `${what}: ${value} vs recorded ${recorded.value}`);
  };
  const gap = (q, which, exact, hera) => {
    const key = `${which},q=${tk(q)}`;
    const row = (report.wasserstein[key] ??= { compared: 0, maxRelativeGap: 0, identical: 0 });
    row.compared++;
    if (exact === hera) row.identical++;
    if (exact > 0 && Number.isFinite(exact)) row.maxRelativeGap = Math.max(row.maxRelativeGap, (hera - exact) / exact);
  };
  /** The recorded value, from its bits (JSON wrote Infinity as null). */
  const recordedValue = (recorded) => new Float64Array(new BigUint64Array([BigInt('0x' + recorded.bits)]).buffer)[0];
  const assertHeraBound = (exact, recorded, delta, what) => {
    report.checks++;
    const hera = recordedValue(recorded);
    if (!Number.isFinite(hera) || !Number.isFinite(exact)) {
      assert.equal(exact, hera, `${what}: infinite`);
      return;
    }
    // Hera returns the cost of a feasible matching: never below the optimum
    // (up to summation order), at most (1 + delta) times it.
    assert.ok(exact <= hera * (1 + 1e-12), `${what}: exact ${exact} above Hera ${hera}`);
    assert.ok(hera <= exact * (1 + delta) * (1 + 1e-12), `${what}: Hera ${hera} beyond (1 + ${delta}) x exact ${exact}`);
  };

  for (const c of distanceCases()) {
    test(`distances ${c.name}`, () => {
      const rec = oracle.distances[c.name];
      const bottleneck = g.computeBottleneckDistance(c.a, c.b);
      assertBits(bottleneck, rec.bottleneck.eps0, `${c.name} bottleneck`);
      for (const q of c.qs) {
        const qk = tk(q);
        const w = g.computeWassersteinDistance(c.a, c.b, q);
        if (q === Infinity) {
          assertBits(w, rec.wasserstein.inf.default, `${c.name} W_inf`);
          assert.equal(bitsOf(w), bitsOf(bottleneck));
        } else {
          assertHeraBound(w, rec.wasserstein[qk].default, 0.01, `${c.name} W_${qk} (Hera 1%)`);
          assertHeraBound(w, rec.wasserstein[qk].tight, 1e-6, `${c.name} W_${qk} (Hera 1e-6)`);
          gap(q, 'default', w, recordedValue(rec.wasserstein[qk].default));
          gap(q, 'tight', w, recordedValue(rec.wasserstein[qk].tight));
        }
        assertBits(g.computeWassersteinDistanceGreedy(c.a, c.b, q), rec.greedy[qk], `${c.name} greedy q=${qk}`);
      }
      for (const [dim, per] of Object.entries(rec.perDimension)) {
        const d = Number(dim);
        assertBits(g.computeBottleneckDistanceForDimension(c.a, c.b, d), per.bottleneck, `${c.name} H${d} bottleneck`);
        for (const q of c.qs) {
          const qk = tk(q);
          const w = g.computeWassersteinDistanceForDimension(c.a, c.b, d, q);
          if (q === Infinity) assertBits(w, per.wasserstein.inf, `${c.name} H${d} W_inf`);
          else {
            assertHeraBound(w, per.wasserstein[qk], 0.01, `${c.name} H${d} W_${qk}`);
            gap(q, 'default', w, recordedValue(per.wasserstein[qk]));
          }
          assertBits(g.computeWassersteinDistanceForDimensionGreedy(c.a, c.b, d, q), per.greedy[qk], `${c.name} H${d} greedy q=${qk}`);
        }
      }
    });
  }

  test('distances: invalid diagrams are refused everywhere', () => {
    for (const e of distanceErrorCases()) {
      const rec = oracle.distanceErrors[e.name];
      if (e.name === 'negative_infinite_birth') {
        // (-Infinity, d) is an essential point of its own kind (GUDHI's and
        // Hera's convention), not an error: unmatched here, so +Infinity, as before.
        assert.equal(rec.bottleneck.value, 'Infinity');
        assert.equal(g.computeBottleneckDistance(e.a, e.b), Infinity);
        assert.equal(g.computeWassersteinDistance(e.a, e.b, 2), Infinity);
        continue;
      }
      for (const [name, run] of [
        ['bottleneck', () => g.computeBottleneckDistance(e.a, e.b)],
        ['bottleneck H1', () => g.computeBottleneckDistanceForDimension(e.a, e.b, 1)],
        ['wasserstein', () => g.computeWassersteinDistance(e.a, e.b, 2)],
        ['wasserstein H1', () => g.computeWassersteinDistanceForDimension(e.a, e.b, 1, 2)],
        ['greedy', () => g.computeWassersteinDistanceGreedy(e.a, e.b, 2)],
        ['greedy H1', () => g.computeWassersteinDistanceForDimensionGreedy(e.a, e.b, 1, 2)],
      ]) {
        const message = errorMessage(module, run);
        assert.match(message ?? '', /^pairs1\[0\] is not a persistence pair/, `${e.name} ${name} (the old engine: ${JSON.stringify(rec)})`);
        report.checks++;
      }
    }
    // A negative-infinite birth is an essential point of its own kind, not an error.
    assert.equal(g.computeBottleneckDistance([{ dimension: 0, birth: -Infinity, death: 1 }], [{ dimension: 0, birth: -Infinity, death: 1.5 }]), 0.5);
    for (const q of INVALID_EXPONENTS) {
      const rec = oracle.distanceErrors.invalidExponents[String(q)];
      const a = [{ dimension: 1, birth: 0, death: 1 }];
      const b = [{ dimension: 1, birth: 0.2, death: 0.5 }];
      assert.equal(errorMessage(module, () => g.computeWassersteinDistance(a, b, q)), rec.wasserstein);
      assert.equal(errorMessage(module, () => g.computeWassersteinDistanceGreedy(a, b, q)), rec.greedy);
      assert.equal(errorMessage(module, () => g.computeWassersteinDistanceForDimension(a, b, 1, q)), rec.forDimension);
    }
  });

  test('distances: GUDHI/POT and Hera values of the ported fixture (L-infinity ground metric)', () => {
    const num = (v) => (v === 'inf' ? Infinity : v === '-inf' ? -Infinity : v);
    const toPairs = (flat) => {
      const out = [];
      for (let i = 0; i < flat.length; i += 2) out.push({ dimension: 0, birth: num(flat[i]), death: num(flat[i + 1]) });
      return out;
    };
    const close = (ours, want, rel) =>
      (ours === Infinity && want === Infinity) || Math.abs(ours - want) <= rel * Math.max(Math.abs(want), 1);
    let compared = 0;
    for (const c of DISTANCE_FIXTURE.cases) {
      const x = toPairs(c.x);
      const y = toPairs(c.y);
      for (const [key, value] of Object.entries(c.wasserstein)) {
        const [q, p] = key.split(',');
        if (p !== 'inf') continue;
        const ours = g.computeWassersteinDistance(x, y, Number(q));
        assert.ok(close(ours, num(value), 1e-12), `${c.kind} n=${x.length} m=${y.length} W_${q}: ${ours} vs GUDHI ${num(value)}`);
        compared++;
      }
      const b = g.computeBottleneckDistance(x, y);
      for (const want of [c.bottleneck_gudhi, c.bottleneck_hera]) {
        assert.ok(close(b, num(want), 4 * Number.EPSILON), `${c.kind} bottleneck: ${b} vs ${num(want)}`);
        compared++;
      }
    }
    report.checks += compared;
    assert.ok(compared > 60, `compared ${compared}`);
  });

  test('distances: the CGAL-backed GUDHI bottleneck values (the former native fixture)', () => {
    const fx = JSON.parse(readFileSync(join(here, 'fixtures', 'diagram_distances', 'cgal_bottleneck.json'), 'utf8'));
    const toPairs = (d) => d.map(([b, e]) => ({ dimension: 0, birth: b, death: e === 'inf' ? Infinity : e }));
    for (const c of fx.cases) {
      const got = g.computeBottleneckDistance(toPairs(c.d1), toPairs(c.d2));
      const want = c.expected === 'inf' ? Infinity : c.expected;
      if (want === Infinity) assert.equal(got, Infinity, c.name);
      else assert.ok(Math.abs(got - want) <= 1e-9 * (1 + Math.abs(want)), `${c.name}: ${got} vs ${want}`);
      report.checks++;
    }
    assert.equal(fx.cases.length, 9);
  });

  // ---- Alpha -------------------------------------------------------------
  test('alpha: computeWeightedAlphaPipeline with simplices = the removed computeAlphaComplexPersistence', () => {
    const recorded = oracle.alphaComplexPersistence;
    for (const c of alphaCases()) {
      const rec = recorded[c.name];
      if (!rec) continue;
      for (const p of [2, 3]) {
        const r = g.computeWeightedAlphaPipeline(c.points, undefined, p, { withSimplices: true });
        assert.equal(complexDigest(r.complex), rec.complex, `${c.name}: complex`);
        assert.equal(diagramSummary(r.pairs).ordered, rec.fields[p].ordered, `${c.name} Z/${p}: pairs and order`);
        report.checks += 2;
      }
    }
    for (const e of alphaErrorCases()) {
      const rec = recorded[`error:${e.name}`];
      assert.equal(errorMessage(module, () => g.computeWeightedAlphaPipeline(e.points, undefined, 2, { withSimplices: true })), rec.error, e.name);
    }
  });

  // ---- Paths the routing must not move ------------------------------------
  // (the flat API changed their input and their pair order: see the header)
  for (const c of simplexListCases()) {
    test(`computePersistence ${c.name}`, () => {
      const rec = oracle.simplexLists[c.name];
      // U1: the list closed by hand as insert_simplex_and_subfaces closed it.
      const closed = closeLikeGudhi(c.simplices);
      const raw = simplicesToFlat(c.simplices);
      const asGiven = isClosedMonotoneList(c.simplices);
      for (const p of c.fields) {
        const want = rec.fields[p];
        if (closed.filtrations.length === 0) {
          // Only empty simplices: the old tree was empty and gave no pair; an
          // empty complex is refused, as an empty list always was.
          assert.equal(want.count, 0, `${c.name}: the old engine gave no pair`);
          assert.match(errorMessage(module, () => g.computePersistence(closed, p)), /empty complex/);
          report.checks++;
          continue;
        }
        const got = diagramSummary(g.computePersistence(closed, p));
        assert.deepEqual(got.byDim, want.byDim, `${c.name} Z/${p}: pairs per dimension (closed by hand)`);
        assert.equal(got.multiset, want.multiset, `${c.name} Z/${p}: multiset of pairs (closed by hand)`);
        report.checks++;
        if (asGiven) {
          // Already a closed monotone complex: taken as given, same multiset.
          assert.equal(diagramSummary(g.computePersistence(raw, p)).multiset, want.multiset, `${c.name} Z/${p}: as given`);
          report.checks++;
        }
      }
      if (!asGiven) {
        // Not a closed monotone duplicate-free list: refused, not repaired.
        assert.match(
          errorMessage(module, () => g.computePersistence(raw, 2)) ?? '',
          /not closed|not monotone|same simplex|twice|empty/,
          `${c.name}: the raw list is refused`
        );
        report.checks++;
      }
      const betti = oracle.bettiNumbers[c.name];
      if (betti) {
        for (const [key, want] of Object.entries(betti)) {
          const [kind, ...rest] = key.split(',');
          if (kind === 'curve') {
            const p = Number(rest[0].slice(2));
            const values = c.simplices.map((s) => s.filtration).filter((v) => Number.isFinite(v)).sort((a, b) => a - b);
            const ts = [values[0] - 1, values[0], values[Math.floor(values.length / 2)], values[values.length - 1]];
            if (closed.filtrations.length === 0) {
              // the old engine gave one empty vector per grid value; an empty complex is refused now
              assert.ok(want.every((row) => row.length === 0), `${c.name} ${key}`);
              assert.match(errorMessage(module, () => g.computeBettiCurve(closed, ts, p)), /empty/);
            } else {
              const curves = g.computeBettiCurve(closed, ts, p);
              assert.ok(curves.every((curve) => curve instanceof Uint32Array), `${c.name} ${key}: Uint32Array curves`);
              assert.deepEqual(curveRows(curves, ts.length).map((row) => Array.from(row)), want, `${c.name} ${key}`);
            }
          } else {
            const p = Number(kind.slice(2));
            const tBits = rest[0].slice(2);
            const t = new Float64Array(new BigUint64Array([BigInt('0x' + tBits)]).buffer)[0];
            assert.deepEqual(Array.from(g.computeBettiNumbers(closed, t, p)), want, `${c.name} ${key}`);
          }
          report.checks++;
        }
      }
    });
  }

  const FORMS = {
    rips: { arity: 4, object: 'computeRipsComplex', pipeline: 'computeRipsPipeline', handle: 'buildRipsComplexHandle', documentedOrder: true },
    cech: { arity: 4, object: 'computeCechComplex', pipeline: 'computeCechPipeline', handle: 'buildCechComplexHandle' },
    ellipsoidRips: { arity: 6, object: 'computeEllipsoidRipsComplex', pipeline: 'computeEllipsoidRipsPipeline', handle: 'buildEllipsoidRipsComplexHandle', documentedOrder: true },
    ellipsoidCech: { arity: 6, object: 'computeEllipsoidCechComplex', pipeline: 'computeEllipsoidCechPipeline', handle: 'buildEllipsoidCechComplexHandle', documentedOrder: true },
    wing: { arity: 6, object: 'computeWingComplex', pipeline: 'computeWingPipeline', handle: 'buildWingComplexHandle', documentedOrder: true },
    box: { arity: 7, object: 'computeBoxFiltration', pipeline: 'computeBoxFiltrationPipeline', handle: 'buildBoxFiltrationHandle', documentedOrder: true },
    kfold: { arity: 4, object: 'computeKFoldCoverComplex', pipeline: 'computeKFoldCoverPipeline', handle: 'buildKFoldCoverComplexHandle', documentedOrder: true },
    alpha: { arity: 2, object: 'computeWeightedAlphaComplex', pipeline: 'computeWeightedAlphaPipeline', handle: 'buildWeightedAlphaComplexHandle' },
    witness: { arity: 5, object: 'computeEuclideanWitnessComplex', documentedOrder: true },
  };
  /**
   * Čech, changed on purpose after the recording (2026-10-05): a coface now
   * takes the enclosing ball of ANY facet whose ball contains the opposite
   * vertex (not only its expansion parent's), so a ball shared by a facet and
   * a coface has one radius instead of two roundings of it; and the Pipeline
   * and Handle compute on the Delaunay–Čech complex for points in dimension
   * <= 3 (test/delaunay_cech.test.mjs). Checked against the recording: the
   * same number of simplices, and the same H0 diagram (edges are valued as
   * before). Checked instead of the rest: the Pipeline and Handle diagrams are
   * the two-call diagram of the full Čech complex in every dimension below
   * maxSimplexDimension, bit for bit, and have nothing at or above the point
   * dimension.
   */
  function checkCechBuilder(c, rec, form, args) {
    const complex = g[form.object](...args);
    assert.equal(complex.filtrations.length, rec.count, `${c.name}: simplices`);
    const [, dim, , k] = args;
    const below = (flat) => sortTriples(triples(flat).filter(([d]) => d < k));
    // The recorded two-call path read the list as insert_simplex_and_subfaces
    // does (a face valued above a coface lowered to it); computePersistence
    // takes closed monotone complexes only, so the list is closed that way
    // first (inputs whose ties are not exact, like this circle, can still
    // carry one-ulp inversions; WASM_HONESTY.md, "Čech: filtration
    // monotonicity").
    const closed = closeLikeGudhi(materialize(complex));
    for (const [field, want] of Object.entries(rec.fields)) {
      const p = Number(field);
      const twoCall = g.computePersistence(closed, p);
      assert.deepEqual(diagramSummary(twoCall).byDim['0'], want.twoCall.byDim['0'], `${c.name} Z/${p}: H0 as recorded`);
      const pipe = g[form.pipeline](...args, p).pairs;
      const handle = g[form.handle](...args);
      let viaHandle;
      try {
        viaHandle = handle.persistence(p);
      } finally {
        handle.dispose();
      }
      for (const [what, pairs] of [['Pipeline', pipe], ['Handle', viaHandle]]) {
        assert.deepEqual(below(pairs), below(twoCall), `${c.name} Z/${p}: ${what} below dimension ${k}`);
        assert.ok(triples(pairs).every(([d]) => d < dim), `${c.name} Z/${p}: ${what} has a class in dimension >= ${dim}`);
      }
      report.checks += 5;
    }
  }

  for (const c of builderCases()) {
    test(`builder ${c.name}: complex, two calls, Pipeline, Handle`, () => {
      const rec = oracle.builders[c.name];
      const form = FORMS[c.builder];
      const args = [...c.args];
      while (args.length < form.arity) args.push(undefined);
      if (c.builder === 'cech') {
        checkCechBuilder(c, rec, form, args);
        assert.equal(g.complexHandleCount(), 0);
        return;
      }
      // Every builder returns typed arrays (the Čech, ellipsoidal Čech and
      // witness builders since the integration of the flat API).
      const flat = g[form.object](...args);
      // In GUDHI's order the complex is byte for byte the recorded one; weighted
      // alpha still lists it so (every other builder: the documented order).
      assert.equal(complexDigest(gudhiOrder(flat)), rec.complex, `${c.name}: complex (in GUDHI's order)`);
      if (!form.documentedOrder) assert.equal(complexDigest(flat), rec.complex, `${c.name}: complex, order included`);
      for (const [field, want] of Object.entries(rec.fields)) {
        const p = Number(field);
        assert.equal(diagramSummary(g.computePersistence(flat, p)).multiset, want.twoCall.multiset, `${c.name} Z/${p}: two calls`);
        report.checks++;
        if (!form.pipeline) continue;
        // Pipelines and Handles of complexes in the documented order: multiset;
        // weighted alpha in its builder's order (order included).
        const digest = form.documentedOrder ? 'multiset' : 'ordered';
        const pipe = g[form.pipeline](...args, p);
        assert.equal(diagramSummary(pipe.pairs)[digest], want.pipeline[digest], `${c.name} Z/${p}: Pipeline`);
        const handle = g[form.handle](...args);
        try {
          assert.equal(diagramSummary(handle.persistence(p))[digest], want.pipeline[digest], `${c.name} Z/${p}: Handle`);
        } finally {
          handle.dispose();
        }
        report.checks += 2;
      }
      assert.equal(g.complexHandleCount(), 0);
    });
  }

  test('persistence: input the simplex tree mishandled is a plain value now, or refused with a message', () => {
    const recorded = oracle.simplexListErrors;
    // vertex -1: the old engine threw an exception with no message (GUDHI's
    // null vertex). Any 32-bit integer is a vertex id now.
    assert.match(recorded.vertex_minus_one.object.error, /no message/);
    const minusOne = [{ vertices: [-1, 0], filtration: 1 }, { vertices: [0], filtration: 0 }, { vertices: [-1], filtration: 0 }];
    assert.deepEqual(Array.from(g.computePersistence(flatten(minusOne), 2)), [0, 0, 1, 0, 0, Infinity]);
    assert.deepEqual(Array.from(g.computeBettiNumbers(flatten(minusOne), 1, 2)), [1, 0]);
    assert.deepEqual(g.computeBettiCurve(flatten(minusOne), [0, 1], 2).map((curve) => Array.from(curve)), [[2, 1], [0, 0]]);
    // The recorded list itself lacks the vertex -1: not closed, refused.
    assert.match(errorMessage(module, () => g.computePersistence(flatten(minusOne.slice(0, 2)), 2)), /not closed/);
    // NaN value: the old engine returned garbage pairs (or trapped)
    assert.ok(recorded.nan_value.object.count !== undefined || recorded.nan_value.object.error);
    const nan = [{ vertices: [0], filtration: 0 }, { vertices: [1], filtration: NaN }, { vertices: [0, 1], filtration: 1 }];
    assert.equal(errorMessage(module, () => g.computePersistence(flatten(nan), 2)), 'Persistence computation failed: invalid input: the value of simplex 1 is NaN');
    assert.equal(errorMessage(module, () => g.computeBettiNumbers(flatten(nan), 1, 2)), 'Betti numbers computation failed: invalid input: the value of simplex 1 is NaN');
    assert.equal(errorMessage(module, () => g.computeBettiCurve(flatten(nan), [1], 2)), 'Betti curve computation failed: invalid input: the value of simplex 1 is NaN');
    // a non-integer vertex id: embind used to truncate it; refused in a plain-array complex
    assert.equal(
      errorMessage(module, () => g.computePersistence({ vertices: [0, 1, 0, 1.5], offsets: [0, 1, 2, 4], filtrations: [0, 0, 1] }, 2)),
      'complex.vertices[3] must be an integer in [-2147483648, 2147483647], got 1.5'
    );
    // a Simplex[] is not a complex: flatten() first
    assert.match(errorMessage(module, () => g.computePersistence(nan, 2)), /use flatten\(\)/);
    assert.match(errorMessage(module, () => g.computePersistence({ vertices: 'ab', offsets: [0, 2], filtrations: [1] }, 2)), /use flatten\(\)/);
    // +/-Infinity stays a value (ordered like GUDHI orders it)
    assert.equal(g.computePersistence(flatten([{ vertices: [0], filtration: -Infinity }, { vertices: [1], filtration: Infinity }]), 2).length, 6);
    report.checks += 12;
  });

  test('persistence: invalid fields keep their messages', () => {
    const edge = [{ vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0 }, { vertices: [0, 1], filtration: 1 }];
    for (const p of INVALID_FIELDS) {
      const rec = oracle.simplexListErrors.invalidFields[String(p)];
      // computePersistenceFlat was merged into computePersistence (flat input only).
      assert.equal(errorMessage(module, () => g.computePersistence(flatten(edge), p)), rec.object);
      assert.equal(errorMessage(module, () => g.computePersistence(simplicesToFlat(edge), p)), rec.flat);
      assert.equal(errorMessage(module, () => g.computeBettiNumbers(flatten(edge), 0.5, p)), rec.betti);
      report.checks += 3;
    }
    // The CSR checks moved into the engine; the messages changed (recorded
    // ones in the assertion text) and still name the offsets.
    const malformed = oracle.simplexListErrors.flatMalformed;
    assert.match(errorMessage(module, () => g.computePersistence({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 1), filtrations: Float64Array.of(0, 0) }, 2)), /offsets must have length n \+ 1/, `was: ${malformed.offsetsTooShort}`);
    assert.match(errorMessage(module, () => g.computePersistence({ vertices: Int32Array.of(0, 1, 2), offsets: Uint32Array.of(0, 1, 2), filtrations: Float64Array.of(0, 0) }, 2)), /end at vertices.length/, `was: ${malformed.offsetsNotEndingAtLength}`);
    assert.match(errorMessage(module, () => g.computePersistence({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 2, 1, 2), filtrations: Float64Array.of(0, 0, 0) }, 2)), /offsets must be non-decreasing/, `was: ${malformed.offsetsDecreasing}`);
    assert.equal(typeof g.computePersistenceFlat, 'undefined');
  });
});
