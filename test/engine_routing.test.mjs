/**
 * Engine routing, end to end through the public API, against the oracle
 * recorded from the engine BEFORE the persistence methods were routed
 * (test/fixtures/engine_routing/oracle.json, written by record.mjs from a
 * build of feat/engine-routing at a1794308; inputs from inputs.mjs).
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
 * Items changed by the 0.3 API (see the end of this comment) say so.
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
 *      46337, against GUDHI; 0.3: also 2^31 - 1, against the Z/46337
 *      recording (no torsion of either order in these complexes) ....... digests
 *  R6  distance matrices: lower triangle read (an asymmetric matrix gives
 *      GUDHI's answer), +Infinity = no edge, zero entries .............. digests
 *  R7  invalid input refused; one point and a 1x1 matrix now accepted
 *      (one essential class); negative distances now refused. 0.3: refused
 *      with a TypeError or RangeError naming the parameter; the field 46349
 *      is accepted now, 2147483659 and 2147483646 are refused ...... errors
 *  R8  typed-array input gives the same diagram as a plain array. 0.3: a
 *      plain array is a TypeError; pointCloud(rows) gives the same diagram
 *      as { coords, d } .................................. digests, errors
 * Cubical
 *  C1  2D T: GUDHI's multiset on every field (2D diagrams do not depend on
 *      the field) ...................................................... digests
 *  C2  3D T: GUDHI's multiset per field, 2..46337 (H1 can depend on it);
 *      0.3: 2^31 - 1 against the Z/46337 recording ....................... digests
 *  C3  1D and 4D input (on GUDHI when recorded): same pairs, same order .. digests
 *  C4  single pixel/voxel, one-row/one-column images, slabs of depth 1,
 *      plateaus, ties, negative values ................................. digests
 *  C5  V: the old union-find's multiset ............................... digests
 *  C6  invalid grids and fields refused; 0.3: a RangeError naming
 *      image.values, image.shape or coeff; 46349 accepted ............... errors
 * Distances (0.3: one homology dimension per call; the old every-dimension
 * call is the same function on the pairs of every dimension in one array)
 *  D1  bottleneck: the old exact solver's value bits, all dimensions and per
 *      dimension (including an absent dimension: 0) ......................... bits
 *  D2  Wasserstein: exact <= Hera(1%) <= 1.01 exact; Hera(1e-6) within 1e-6;
 *      gaps measured and reported ...................................... bounds
 *  D3  q = Infinity is the bottleneck distance, bit for bit. 0.3: a finite
 *      order only (RangeError); the recorded W_inf is diagramBottleneck's
 *      value, bit for bit ....................................... bits, errors
 *  D4  essential points matched by sorted birth, count mismatch +Infinity .. bits
 *  D5  greedy variants unchanged, bit for bit. 0.3: removed from the API with
 *      their checks
 *  D6  invalid diagrams (NaN, death < birth, +Infinity birth, -Infinity
 *      death) refused on every distance method (the old engine returned
 *      numbers or aborted in Hera) ...................................... errors
 *  D7  invalid exponents refused (0.3: RangeError naming the order) ...... errors
 *  D8  GUDHI/POT and Hera values of ot-wasm's fixture (L-infinity ground
 *      metric), and the CGAL-backed GUDHI bottleneck values that pinned the
 *      removed C++ solver, through the public API ................. tolerance
 * Alpha
 *  A1  Pipeline with simplices = computeAlphaComplexPersistence: complex
 *      stream and pairs (order included), fields 2 and 3; same refusals.
 *      0.3: alphaPersistence with complex: true; the complex is listed in
 *      the documented order, so it is checked re-sorted into the simplex
 *      tree's order (byte for byte the recording) and in the documented
 *      order, and the pairs, whose order within a dimension follows that
 *      order now, as a multiset; refusals with the new messages ... digests, errors
 * Persistence of an explicit complex (computePersistence, computePersistenceFlat,
 * computeBettiNumbers, computeBettiCurve, and the Pipeline / Handle persistence
 * of every builder): GUDHI's Persistent_cohomology replaced by the twist
 * reducer of src/geom/twist_persistence.hpp, reading the same simplex tree
 * (since 2026-10-11 its Rust port, rust/tda-core/src/persistence, reduces in
 * the module; the C++ is archive/cpp:test/native/twist_persistence.hpp).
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
 *  U4  fields 2, 3, 5, 11 and 46337 (0.3: and 2^31 - 1, against the Z/46337
 *      recording), torsion (RP^2), large and negative vertex ids, a
 *      6-simplex closure ................................................ digests
 *  U5  every builder: complex, two-call, Pipeline and Handle per field; the
 *      Pipeline/Handle path lowers a face valued above a coface first (Čech
 *      emitted 15-16 such one-ulp inversions per case here) ................ digests
 *      Since 2026-10-05 the Čech cases are checked differently: see
 *      checkCechBuilder (value rule and Delaunay–Čech Pipeline/Handle).
 *      0.3: the Handle leg is gone with the handles; the Pipeline is the
 *      builder's xPersistence, equal to the two calls (the same arrays,
 *      order included), and xPersistence(…, { complex: true }).complex is
 *      xComplex's result, every field. The Rips builder has no fused call:
 *      ripsPersistence (maxDim = k - 1) is checked against the recorded
 *      Pipeline on dimensions below k.
 *  U6  Betti numbers and curves from the same diagrams ................. values
 *      0.3: read off the diagram (bettiNumbers, bettiCurve); the numbers
 *      at t = +Infinity in a test of their own (see there)
 *  U7  invalid fields refused with the same messages; malformed flat
 *      complexes refused with the same messages. 0.3: RangeError naming
 *      coeff (46349 accepted now); the engine's CSR messages ........... errors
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
 *     order (value, dimension, lexicographic). U1: each simplex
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
 * documented pair order (the reducer; since 2026-10-11 the Rust port,
 * rust/tda-core/src/persistence); the weighted alpha rows, whose complex
 * keeps its order, still match their ordered digests.
 *
 * The 0.3 API (2026-10-11, docs/MIGRATION-0.3.md); the oracle is unchanged:
 *   - every call is a plain function after load(): ripsPersistence,
 *     cubicalPersistence, persistence, the builders' xComplex and
 *     xPersistence, diagramBottleneck and diagramWasserstein. A diagram is one
 *     [birth, death, …] array per dimension; concatenated with the dimension
 *     in front of each pair (triplets() below) it is the old flat array, pair
 *     for pair, in the old order, so the recorded digests are compared as
 *     before.
 *   - the alpha complex is listed in the documented order (value, dimension,
 *     lexicographic), like every other builder: the weighted alpha rows compare it
 *     re-sorted into GUDHI's order (the recorded stream, byte for byte) and
 *     check the documented order, and compare their pairs as multisets.
 *   - ellipsoidCechComplex values are the radius, half the recorded values:
 *     its complex and pairs are doubled (exact) before they are compared, and
 *     its cutoff is maxRadius = maxFiltration / 2.
 *   - an empty complex has an empty diagram (0.2 refused it): what the
 *     recorded engine gave (no pair, one empty Betti vector per value).
 *   - bettiNumbers(diagram, t) has one entry per dimension of the diagram
 *     (the recording: one per dimension of the subcomplex at t); the recorded
 *     vector is compared padded with zeros.
 *   - refusals are TypeError or RangeError with the new messages; the
 *     recorded messages are kept in the assertion text.
 *
 * Each run writes a report (path printed at the end) with what it compared
 * and the measured value differences (float32 vs double, Hera vs exact).
 */
import { after, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as tda from '@topolab/tda-wasm';
import { module as engine } from '../dist/load.js';
import {
  ripsCases, ripsErrorCases, ripsMatrixCases, ripsMatrixErrorCases, cubicalCases, vertexCubicalCases,
  cubicalErrorCases, distanceCases, distanceErrorCases, simplexListCases, builderCases,
  INVALID_FIELDS, INVALID_EXPONENTS,
} from './fixtures/engine_routing/inputs.mjs';
import { oracleCases as alphaCases, errorCases as alphaErrorCases } from './fixtures/alpha_oracle/inputs.mjs';
import {
  complexDigest, simplicesToFlat, diagramSummary, restrictByDim,
  bitsOf, triples, sortTriples, multisetDigest,
} from './fixtures/engine_routing/digest.mjs';
import { closeLikeGudhi } from './fixtures/flat_api/digest.mjs';

await tda.load();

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
const MAX_PRIME = 46337;
/** The largest field of the 0.3 API (2^31 - 1); compared with the Z/46337 recording. */
const MAX_COEFF = 2147483647;
const COEFF_MESSAGE = /^coeff must be a prime from 2 to 2147483647, got /;

/** The old flat pairs [dimension, birth, death] * m of a diagram (its per-dimension arrays in order). */
const triplets = (D) => Float64Array.from(D.pairs.flatMap((p, k) => {
  const o = [];
  for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  return o;
}));
/** The fields a case runs: the recorded ones, and 2^31 - 1 where the recording reaches 46337. */
const withMaxCoeff = (fields) => (fields.map(Number).includes(MAX_PRIME) ? [...fields.map(Number), MAX_COEFF] : fields.map(Number));
/** The recorded field a run is compared with. */
const recordedField = (p) => (p === MAX_COEFF ? MAX_PRIME : p);

/** A point cloud from the fixtures' flat coordinates. */
const cloud = (flat, d) => ({ coords: Float64Array.from(flat), d });
/** The fixtures' flat coordinates as rows, for pointCloud(). */
const rowsOf = (flat, d) => Array.from({ length: flat.length / d }, (_, i) => flat.slice(i * d, (i + 1) * d));
/** A grid from the fixtures' extents, fastest axis first (NumPy's shape is the reverse). */
const grid = (dims, data) => ({ values: Float64Array.from(data), shape: [...dims].reverse() });
/** The pairs [birth, death, …] of a fixture diagram ({ dimension, birth, death }[]), of one dimension or of all. */
const pairsOf = (list, dim) => Float64Array.from(list.filter((q) => dim === undefined || q.dimension === dim).flatMap((q) => [q.birth, q.death]));

/** Values times `factor` (exact for 2), Infinity kept: the ellipsoidal Čech radius back on the recorded 2·radius scale. */
const scaled = (values, factor) => Float64Array.from(values, (x) => x * factor);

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

/**
 * The documented order of a complex: values non-decreasing (-0 equal to +0),
 * equal values by dimension, equal (value, dimension) by lexicographic order
 * of the increasing vertex lists; within a simplex the vertices increasing.
 */
function assertDocumentedOrder(flat, what) {
  const { vertices, offsets, filtrations } = flat;
  for (let i = 0; i < filtrations.length; i++) {
    const a = offsets[i], b = offsets[i + 1];
    for (let j = a + 1; j < b; j++) if (!(vertices[j - 1] < vertices[j])) assert.fail(`${what}: simplex ${i} vertices not increasing`);
    if (i === 0) continue;
    const pa = offsets[i - 1];
    if (filtrations[i - 1] < filtrations[i]) continue;
    if (filtrations[i - 1] > filtrations[i]) assert.fail(`${what}: value of simplex ${i} below its predecessor's`);
    if (a - pa < b - a) continue;
    if (a - pa > b - a) assert.fail(`${what}: simplex ${i} after a higher-dimensional one at the same value`);
    let cmp = 0;
    for (let j = 0; j < b - a && cmp === 0; j++) cmp = vertices[pa + j] - vertices[a + j];
    if (cmp >= 0) assert.fail(`${what}: simplices ${i - 1} and ${i} not in lexicographic order`);
  }
}

/** The value of a recorded Betti key `t=<16 hex digits>`. */
const bettiValue = (key) => new Float64Array(new BigUint64Array([BigInt('0x' + key.slice(2))]).buffer)[0];

/** Recorded Betti-curve rows (one vector per grid value) from per-dimension curves. */
function curveRows(curves, gridLength) {
  return Array.from({ length: gridLength }, (_, i) => curves.map((curve) => curve[i]));
}

/**
 * The 0.3 Betti numbers against a recorded vector: one entry per dimension
 * of the diagram now, where the recording had one per dimension of the
 * subcomplex at t; the extra entries must be 0.
 */
function assertBettiPadded(got, want, what) {
  assert.ok(got instanceof Uint32Array, `${what}: a Uint32Array`);
  assert.ok(got.length >= want.length, `${what}: ${got.length} entries, the recording has ${want.length}`);
  assert.deepEqual(Array.from(got.subarray(0, want.length)), want, what);
  assert.ok(got.subarray(want.length).every((x) => x === 0), `${what}: entries past the recorded ones must be 0, got ${Array.from(got)}`);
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
      const points = cloud(c.points, c.dim);
      const fromRows = tda.pointCloud(rowsOf(c.points, c.dim));
      for (const t of c.thresholds) {
        for (const k of c.ks) {
          const key = `t=${tk(t)},k=${k}`;
          const run = rec.runs[key];
          for (const p of withMaxCoeff(c.fields)) {
            const what = `${c.name} ${key} Z/${p}`;
            const opts = { maxDim: k - 1, maxEdgeLength: t, coeff: p };
            const result = tda.ripsPersistence(points, opts);
            assert.equal(result.pairs.length, k, `${what}: one array per dimension 0..maxDim`);
            const flat = triplets(result);
            assertByDim(flat, run.gudhi[recordedField(p)], k - 1, what);
            // R8: pointCloud(rows) is the same input
            assert.deepEqual(tda.ripsPersistence(fromRows, opts).pairs, result.pairs, `${what}: pointCloud(rows) input`);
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
      const matrix = { distances: Float64Array.from(c.matrix) };
      for (const t of c.thresholds) {
        for (const k of c.ks) {
          const key = `t=${tk(t)},k=${k}`;
          const run = rec.runs[key];
          for (const p of withMaxCoeff(c.fields)) {
            const what = `${c.name} ${key} Z/${p}`;
            const flat = triplets(tda.ripsPersistence(matrix, { maxDim: k - 1, maxEdgeLength: t, coeff: p }));
            assertByDim(flat, run.gudhi[recordedField(p)], k - 1, what);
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
    // R7: what each recorded refusal is now (the recorded Ripser message in the assertion text).
    const now = {
      empty: { name: 'RangeError', message: 'points.coords must hold a positive whole number of points of 2 coordinates, got length 0' },
      nan_coordinate: { name: 'RangeError', message: 'points.coords[2] must be finite, got NaN' },
      infinite_coordinate: { name: 'RangeError', message: 'points.coords[2] must be finite, got Infinity' },
      length_not_multiple: { name: 'RangeError', message: 'points.coords must hold a positive whole number of points of 2 coordinates, got length 3' },
      dimension_zero: { name: 'RangeError', message: 'points.d must be an integer from 1 to 4294967295, got 0' },
      negative_threshold: { name: 'RangeError', message: 'maxEdgeLength must be non-negative, got -1' },
      nan_threshold: { name: 'RangeError', message: 'maxEdgeLength must be non-negative, got NaN' },
      negative_max_dim: { name: 'RangeError', message: 'maxDim must be an integer from 0 to 9, got -1' },
      fractional_max_dim: { name: 'RangeError', message: 'maxDim must be an integer from 0 to 9, got 1.5' },
    };
    for (const e of ripsErrorCases()) {
      const rec = oracle.ripsErrors[e.name];
      const run = () => tda.ripsPersistence(cloud(e.points, e.dim), { maxDim: e.k - 1, maxEdgeLength: e.threshold, coeff: 2 });
      if (e.name === 'one_point') {
        assert.notEqual(rec.ripser, null, 'the old Ripser path refused it');
        // one point is a diagram with one essential class
        assert.deepEqual(Array.from(triplets(run())), [0, 0, Infinity]);
      } else if (e.name === 'zero_threshold') {
        assert.equal(rec.ripser, null, 'the old Ripser path accepted it too');
        assert.deepEqual(Array.from(triplets(run())), [0, 0, Infinity, 0, 0, Infinity]);
      } else {
        assert.ok(now[e.name], `${e.name}: no expected refusal`);
        assert.throws(run, now[e.name], `${e.name} (the old Ripser method: ${rec.ripser})`);
      }
      report.checks++;
    }
    // R8: coordinates are a Float64Array
    assert.throws(() => tda.ripsPersistence({ coords: [0, 0, 1, 0, 0, 1], d: 2 }),
      { name: 'TypeError', message: 'points must be a point cloud { coords: Float64Array, d: number }, got an object' });
    const triangle = cloud([0, 0, 1, 0, 0, 1], 2);
    const z2 = tda.ripsPersistence(triangle, { coeff: 2 });
    for (const p of INVALID_FIELDS) {
      if (p === 46349) {
        // a prime above the old limit 46337: a field now
        assert.deepEqual(tda.ripsPersistence(triangle, { coeff: p }).pairs, z2.pairs);
        assert.deepEqual(tda.ripsPersistence({ distances: Float64Array.of(0, 1, 1, 0) }, { coeff: p }).pairs, [Float64Array.of(0, 1, 0, Infinity), new Float64Array(0)]);
        continue;
      }
      assert.throws(() => tda.ripsPersistence(triangle, { coeff: p }), { name: 'RangeError', message: COEFF_MESSAGE }, `field ${p}`);
      assert.throws(() => tda.ripsPersistence({ distances: Float64Array.of(0, 1, 1, 0) }, { coeff: p }), { name: 'RangeError', message: COEFF_MESSAGE }, `field ${p}`);
    }
    assert.deepEqual(tda.ripsPersistence(triangle, { coeff: MAX_COEFF }).pairs, z2.pairs);
    for (const p of [2147483659, 2147483646]) {
      assert.throws(() => tda.ripsPersistence(triangle, { coeff: p }), { name: 'RangeError', message: `coeff must be a prime from 2 to 2147483647, got ${p}` });
    }
    assert.throws(() => tda.ripsPersistence(cloud([0, 0, 1, 0], 2), { maxDim: 10 }),
      { name: 'RangeError', message: 'maxDim must be an integer from 0 to 9, got 10' });
    const matrixNow = {
      size_mismatch: { name: 'RangeError', message: 'points.distances must hold n × n entries for a positive integer n, got length 5' },
      nan_entry: { name: 'RangeError', message: 'points.distances[1] must not be NaN' },
      empty: { name: 'RangeError', message: 'points.distances must hold n × n entries for a positive integer n, got length 0' },
    };
    for (const e of ripsMatrixErrorCases()) {
      const rec = oracle.ripsMatrixErrors[e.name];
      const run = () => tda.ripsPersistence({ distances: Float64Array.from(e.matrix) }, { maxDim: 1, maxEdgeLength: Infinity, coeff: 2 });
      if (e.name === 'one_point') {
        assert.deepEqual(Array.from(triplets(run())), [0, 0, Infinity]);
      } else if (e.name === 'negative_entry') {
        assert.equal(rec.ripser, null, 'the old engine accepted a negative distance');
        assert.throws(run, { name: 'RangeError', message: 'points.distances[2] (row 1, column 0) must be non-negative or Infinity, got -1' });
      } else {
        assert.throws(run, matrixNow[e.name], `${e.name} (the old Ripser method: ${rec.ripser})`);
      }
      report.checks++;
    }
  });

  test('Rips: the removed methods are gone', () => {
    const m = engine();
    for (const name of [
      'computeRipsComplexPersistence', 'computeRipsPersistenceRipser', 'computeRipsPersistenceRipserFromDistanceMatrix',
      'computeRipsComplexManual', 'computeRipsComplexFromDistanceMatrixManual', 'computeAlphaComplexPersistence',
      'computeCubicalPersistenceFlat', 'computeCubicalPersistenceFromVertices2DFlat',
    ]) {
      assert.equal(tda[name], undefined, `${name} (package)`);
      assert.equal(m[name], undefined, `${name} (module)`);
    }
  });

  // ---- Cubical -----------------------------------------------------------
  for (const c of cubicalCases()) {
    test(`cubical ${c.name} (${c.dims.join('x')})`, () => {
      const rec = oracle.cubical[c.name];
      const routed = c.dims.length === 2 || c.dims.length === 3;
      const image = grid(c.dims, c.data);
      for (const p of withMaxCoeff(c.fields)) {
        const what = `${c.name} Z/${p}`;
        const want = rec.fields[recordedField(p)];
        const D = tda.cubicalPersistence(image, { coeff: p });
        assert.equal(D.pairs.length, c.dims.length + 1, `${what}: one array per dimension 0..${c.dims.length}`);
        const summary = diagramSummary(triplets(D));
        report.checks++;
        if (routed) assert.equal(summary.multiset, want.multiset, `${what}: GUDHI's multiset`);
        else assert.equal(summary.ordered, want.ordered, `${what}: the recorded GUDHI pairs, in order`);
        if (c.dims.length === 2) {
          // C1: the default field gives the same 2D diagram
          const twoD = diagramSummary(triplets(tda.cubicalPersistence(image)));
          assert.equal(twoD.multiset, want.multiset, `${what}: the default field (2D is field-free)`);
        }
      }
    });
  }

  for (const c of vertexCubicalCases()) {
    test(`cubical V ${c.name}`, () => {
      report.checks++;
      const r = tda.cubicalPersistence({ values: Float64Array.from(c.data), shape: [c.height, c.width] }, { construction: 'V' });
      assert.equal(diagramSummary(triplets(r)).multiset, oracle.vertexCubical[c.name].multiset);
    });
  }

  test('cubical: refusals', () => {
    // C6: what each recorded refusal is now (the recorded message in the assertion text).
    const now = {
      size_mismatch: 'image.values must have one value per cell of the shape (9), got length 3',
      nan_value: 'image.values[1] must be finite, got NaN',
      infinite_value: 'image.values[1] must be finite, got Infinity',
      zero_extent: 'image.shape[1] must be an integer from 1 to 4294967295, got 0',
      empty_dims: 'image.shape must have from 1 to 16 axes, got 0',
      fractional_extent: 'image.shape[1] must be an integer from 1 to 4294967295, got 2.5',
    };
    for (const e of cubicalErrorCases()) {
      const rec = oracle.cubicalErrors[e.name];
      const image = grid(e.dims, e.data);
      assert.throws(() => tda.cubicalPersistence(image, { coeff: 2 }), { name: 'RangeError', message: now[e.name] }, `${e.name} (was: ${rec.general})`);
      if (e.dims.length === 2) {
        assert.throws(() => tda.cubicalPersistence(image), { name: 'RangeError', message: now[e.name] }, `${e.name} 2D (was: ${rec.twoD})`);
        assert.throws(() => tda.cubicalPersistence(image, { construction: 'V' }), { name: 'RangeError', message: now[e.name] }, `${e.name} V (was: ${rec.vertex})`);
      }
      report.checks++;
    }
    assert.throws(() => tda.cubicalPersistence({ values: [0, 1, 2, 3], shape: [2, 2] }),
      { name: 'TypeError', message: 'image.values must be a Float64Array, got an array' });
    const image2d = grid([5, 5], new Array(25).fill(0).map((_, i) => i % 7));
    const image3d = grid([3, 3, 3], new Array(27).fill(0).map((_, i) => i % 5));
    for (const p of [...INVALID_FIELDS, 2147483659]) {
      const rec = oracle.cubicalErrors.invalidFields[String(p)];
      if (p === 46349) {
        // a prime above the old limit: a field now (2D and 3D diagrams here are those of Z/2)
        assert.deepEqual(tda.cubicalPersistence(image2d, { coeff: p }).pairs, tda.cubicalPersistence(image2d).pairs);
        assert.deepEqual(tda.cubicalPersistence(image3d, { coeff: p }).pairs, tda.cubicalPersistence(image3d).pairs);
        continue;
      }
      const was = rec ? ` (was: ${rec.general2d})` : '';
      assert.throws(() => tda.cubicalPersistence(image2d, { coeff: p }), { name: 'RangeError', message: COEFF_MESSAGE }, `field ${p} 2D${was}`);
      assert.throws(() => tda.cubicalPersistence(image3d, { coeff: p }), { name: 'RangeError', message: COEFF_MESSAGE }, `field ${p} 3D${was}`);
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
  const ORDER_INFINITY = { name: 'RangeError', message: 'invalid parameter order=Infinity' };

  for (const c of distanceCases()) {
    test(`distances ${c.name}`, () => {
      const rec = oracle.distances[c.name];
      // The recorded every-dimension calls matched the pairs of all dimensions together.
      const a = pairsOf(c.a);
      const b = pairsOf(c.b);
      const bottleneck = tda.diagramBottleneck(a, b).distance;
      assertBits(bottleneck, rec.bottleneck.eps0, `${c.name} bottleneck`);
      for (const q of c.qs) {
        const qk = tk(q);
        if (q === Infinity) {
          // D3: a finite order only; the recorded W_inf is the bottleneck distance
          assert.throws(() => tda.diagramWasserstein(a, b, { order: q }), ORDER_INFINITY);
          assertBits(bottleneck, rec.wasserstein.inf.default, `${c.name} W_inf (diagramBottleneck)`);
          continue;
        }
        const w = tda.diagramWasserstein(a, b, { order: q }).distance;
        assertHeraBound(w, rec.wasserstein[qk].default, 0.01, `${c.name} W_${qk} (Hera 1%)`);
        assertHeraBound(w, rec.wasserstein[qk].tight, 1e-6, `${c.name} W_${qk} (Hera 1e-6)`);
        gap(q, 'default', w, recordedValue(rec.wasserstein[qk].default));
        gap(q, 'tight', w, recordedValue(rec.wasserstein[qk].tight));
      }
      for (const [dim, per] of Object.entries(rec.perDimension)) {
        const d = Number(dim);
        const ad = pairsOf(c.a, d);
        const bd = pairsOf(c.b, d);
        const perBottleneck = tda.diagramBottleneck(ad, bd).distance;
        assertBits(perBottleneck, per.bottleneck, `${c.name} H${d} bottleneck`);
        for (const q of c.qs) {
          const qk = tk(q);
          if (q === Infinity) {
            assert.throws(() => tda.diagramWasserstein(ad, bd, { order: q }), ORDER_INFINITY);
            assertBits(perBottleneck, per.wasserstein.inf, `${c.name} H${d} W_inf (diagramBottleneck)`);
            continue;
          }
          const w = tda.diagramWasserstein(ad, bd, { order: q }).distance;
          assertHeraBound(w, per.wasserstein[qk], 0.01, `${c.name} H${d} W_${qk}`);
          gap(q, 'default', w, recordedValue(per.wasserstein[qk]));
        }
      }
    });
  }

  test('distances: invalid diagrams are refused everywhere', () => {
    const INVALID = { name: 'RangeError', message: 'D: diagram points need birth <= death, no NaN, birth < +inf and death > -inf' };
    for (const e of distanceErrorCases()) {
      const rec = oracle.distanceErrors[e.name];
      if (e.name === 'negative_infinite_birth') {
        // (-Infinity, d) is an essential point of its own kind (GUDHI's and
        // Hera's convention), not an error: unmatched here, so +Infinity, as before.
        assert.equal(rec.bottleneck.value, 'Infinity');
        assert.equal(tda.diagramBottleneck(pairsOf(e.a), pairsOf(e.b)).distance, Infinity);
        assert.equal(tda.diagramWasserstein(pairsOf(e.a), pairsOf(e.b), { order: 2 }).distance, Infinity);
        continue;
      }
      for (const [name, run] of [
        ['bottleneck', () => tda.diagramBottleneck(pairsOf(e.a), pairsOf(e.b))],
        ['bottleneck H1', () => tda.diagramBottleneck(pairsOf(e.a, 1), pairsOf(e.b, 1))],
        ['wasserstein', () => tda.diagramWasserstein(pairsOf(e.a), pairsOf(e.b), { order: 2 })],
        ['wasserstein H1', () => tda.diagramWasserstein(pairsOf(e.a, 1), pairsOf(e.b, 1), { order: 2 })],
      ]) {
        assert.throws(run, INVALID, `${e.name} ${name} (the old engine: ${JSON.stringify(rec)})`);
        report.checks++;
      }
    }
    // A negative-infinite birth is an essential point of its own kind, not an error.
    assert.equal(tda.diagramBottleneck(Float64Array.of(-Infinity, 1), Float64Array.of(-Infinity, 1.5)).distance, 0.5);
    for (const q of INVALID_EXPONENTS) {
      const rec = oracle.distanceErrors.invalidExponents[String(q)];
      assert.throws(() => tda.diagramWasserstein(Float64Array.of(0, 1), Float64Array.of(0.2, 0.5), { order: q }),
        { name: 'RangeError', message: `invalid parameter order=${q}` }, `was: ${rec.wasserstein}`);
    }
    assert.throws(() => tda.diagramWasserstein(Float64Array.of(0, 1), Float64Array.of(0.2, 0.5), {}),
      { name: 'TypeError', message: 'order must be a number, got undefined' });
  });

  test('distances: GUDHI/POT and Hera values of the ported fixture (L-infinity ground metric)', () => {
    const num = (v) => (v === 'inf' ? Infinity : v === '-inf' ? -Infinity : v);
    const close = (ours, want, rel) =>
      (ours === Infinity && want === Infinity) || Math.abs(ours - want) <= rel * Math.max(Math.abs(want), 1);
    let compared = 0;
    for (const c of DISTANCE_FIXTURE.cases) {
      const x = Float64Array.from(c.x, num);
      const y = Float64Array.from(c.y, num);
      for (const [key, value] of Object.entries(c.wasserstein)) {
        const [q, p] = key.split(',');
        if (p !== 'inf') continue;
        const ours = tda.diagramWasserstein(x, y, { order: Number(q) }).distance;
        assert.ok(close(ours, num(value), 1e-12), `${c.kind} n=${x.length / 2} m=${y.length / 2} W_${q}: ${ours} vs GUDHI ${num(value)}`);
        compared++;
      }
      const b = tda.diagramBottleneck(x, y).distance;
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
    const toPairs = (d) => Float64Array.from(d.flatMap(([b, e]) => [b, e === 'inf' ? Infinity : e]));
    for (const c of fx.cases) {
      const got = tda.diagramBottleneck(toPairs(c.d1), toPairs(c.d2)).distance;
      const want = c.expected === 'inf' ? Infinity : c.expected;
      if (want === Infinity) assert.equal(got, Infinity, c.name);
      else assert.ok(Math.abs(got - want) <= 1e-9 * (1 + Math.abs(want)), `${c.name}: ${got} vs ${want}`);
      report.checks++;
    }
    assert.equal(fx.cases.length, 9);
  });

  // ---- Alpha -------------------------------------------------------------
  /** A Point3D[] fixture as a point cloud and its weights (a missing weight is NaN, refused). */
  const alphaInput = (points) => ({
    points: { coords: Float64Array.from(points.flatMap((q) => [q.x, q.y, q.z])), d: 3 },
    weights: Float64Array.from(points, (q) => (q.weight === undefined ? NaN : q.weight)),
  });

  test('alpha: alphaPersistence with complex: true = the removed computeAlphaComplexPersistence', () => {
    const recorded = oracle.alphaComplexPersistence;
    for (const c of alphaCases()) {
      const rec = recorded[c.name];
      if (!rec) continue;
      const { points, weights } = alphaInput(c.points);
      const complex = tda.alphaComplex(points, { weights });
      for (const p of [2, 3]) {
        const r = tda.alphaPersistence(points, { weights, coeff: p, complex: true });
        // A1: the recorded stream, in the simplex tree's order; the documented order as listed
        assert.equal(complexDigest(gudhiOrder(r.complex)), rec.complex, `${c.name}: complex (in GUDHI's order)`);
        assertDocumentedOrder(r.complex, `${c.name}: complex`);
        assert.deepEqual(r.complex, complex, `${c.name}: complex: true = alphaComplex`);
        assert.equal(diagramSummary(triplets(r)).multiset, rec.fields[p].multiset, `${c.name} Z/${p}: pairs (multiset)`);
        report.checks += 3;
      }
    }
    // The recorded messages are in the assertion text.
    const now = {
      nan_coordinate: 'points.coords[3] must be finite, got NaN',
      infinite_weight: 'weights[1] must be finite and non-negative, got Infinity',
      missing_weight: 'weights[1] must be finite and non-negative, got NaN',
      negative_weight: 'weights[1] must be finite and non-negative, got -1',
      empty_points: 'points.coords must hold a positive whole number of points of 3 coordinates, got length 0',
      max_squared_radius_zero: 'maxSquaredRadius must be positive, got 0',
      max_squared_radius_negative: 'maxSquaredRadius must be positive, got -1',
      max_squared_radius_nan: 'maxSquaredRadius must be positive, got NaN',
    };
    for (const e of alphaErrorCases()) {
      const rec = recorded[`error:${e.name}`];
      const { points, weights } = alphaInput(e.points);
      assert.throws(() => tda.alphaPersistence(points, { weights, maxSquaredRadius: e.maxSquaredRadius, coeff: 2, complex: true }),
        { name: 'RangeError', message: now[e.name] }, `${e.name} (was: ${rec.error})`);
    }
  });

  // ---- Paths the routing must not move ------------------------------------
  // (the flat API changed their input and their pair order: see the header)
  for (const c of simplexListCases()) {
    test(`persistence ${c.name}`, () => {
      const rec = oracle.simplexLists[c.name];
      // U1: the list closed by hand as insert_simplex_and_subfaces closed it.
      const closed = closeLikeGudhi(c.simplices);
      const raw = simplicesToFlat(c.simplices);
      const asGiven = isClosedMonotoneList(c.simplices);
      const diagrams = new Map();
      for (const p of withMaxCoeff(c.fields)) {
        const want = rec.fields[recordedField(p)];
        const D = tda.persistence(closed, { coeff: p });
        diagrams.set(p, D);
        if (closed.filtrations.length === 0) {
          // Only empty simplices: the old tree was empty and gave no pair; so
          // does the empty complex now.
          assert.equal(want.count, 0, `${c.name}: the old engine gave no pair`);
          assert.deepEqual(D.pairs, [], `${c.name}: an empty diagram`);
          report.checks++;
          continue;
        }
        const got = diagramSummary(triplets(D));
        assert.deepEqual(got.byDim, want.byDim, `${c.name} Z/${p}: pairs per dimension (closed by hand)`);
        assert.equal(got.multiset, want.multiset, `${c.name} Z/${p}: multiset of pairs (closed by hand)`);
        report.checks++;
        if (asGiven) {
          // Already a closed monotone complex: taken as given, same multiset.
          assert.equal(diagramSummary(triplets(tda.persistence(raw, { coeff: p }))).multiset, want.multiset, `${c.name} Z/${p}: as given`);
          report.checks++;
        }
      }
      if (!asGiven) {
        // Not a closed monotone duplicate-free list: refused, not repaired.
        assert.throws(() => tda.persistence(raw), { name: 'RangeError', message: /not closed|not monotone|same simplex|twice|empty/ },
          `${c.name}: the raw list is refused`);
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
            // U6: read off the diagram; an empty complex has no curve, so every recorded row is empty
            const curves = tda.bettiCurve(diagrams.get(p), ts);
            assert.ok(curves.every((curve) => curve instanceof Uint32Array), `${c.name} ${key}: Uint32Array curves`);
            assert.deepEqual(curveRows(curves, ts.length).map((row) => Array.from(row)), want, `${c.name} ${key}`);
          } else {
            const p = Number(kind.slice(2));
            const t = bettiValue(rest[0]);
            // t = +Infinity: the todo test below
            if (t === Infinity) continue;
            assertBettiPadded(tda.bettiNumbers(diagrams.get(p), t), want, `${c.name} ${key}`);
          }
          report.checks++;
        }
      }
    });
  }

  /**
   * U6 at t = +Infinity, apart: the recording (0.2's computeBettiNumbers) has
   * the Betti numbers of the whole complex there, one per essential class,
   * and so does bettiNumbers, which counts an essential class at every
   * t >= birth, t = +Infinity included.
   */
  test('Betti numbers at t = +Infinity: the whole complex (as recorded and documented)', () => {
    for (const c of simplexListCases()) {
      const closed = closeLikeGudhi(c.simplices);
      for (const [key, want] of Object.entries(oracle.bettiNumbers[c.name] ?? {})) {
        const [kind, tKey] = key.split(',');
        if (kind === 'curve' || bettiValue(tKey) !== Infinity) continue;
        const D = tda.persistence(closed, { coeff: Number(kind.slice(2)) });
        assertBettiPadded(tda.bettiNumbers(D, Infinity), want, `${c.name} ${key}`);
      }
    }
  });

  /**
   * The builders through the 0.3 API. `complex` builds the complex the
   * recording describes, `fused` is the builder's own xPersistence (the old
   * Pipeline), `factor` brings the values back to the recorded scale.
   */
  const FORMS = {
    rips: (a) => ({ points: cloud(a[0], a[1]), opts: { maxEdgeLength: a[2], maxSimplexDim: a[3] }, complex: tda.ripsComplex,
      rips: { maxDim: a[3] - 1, maxEdgeLength: a[2] } }),
    cech: (a) => ({ points: cloud(a[0], a[1]), opts: { maxRadius: a[2], maxSimplexDim: a[3] }, complex: tda.cechComplex,
      fused: tda.cechPersistence, fusedComplex: tda.delaunayCechComplex }),
    ellipsoidRips: (a) => ({ points: cloud(a[0], a[1]), opts: { neighbors: a[2], axes: a[3], maxSimplexDim: a[4], maxEdgeLength: a[5] },
      complex: tda.ellipsoidRipsComplex, fused: tda.ellipsoidRipsPersistence }),
    // values are the radius now, half the recorded 2·radius; the cutoff maxRadius = maxFiltration / 2
    ellipsoidCech: (a) => ({ points: cloud(a[0], a[1]), opts: { neighbors: a[2], axes: a[3], maxSimplexDim: a[4], maxRadius: a[5] / 2 },
      complex: tda.ellipsoidCechComplex, fused: tda.ellipsoidCechPersistence, factor: 2 }),
    wing: (a) => ({ points: cloud(a[0], 2), opts: { q: a[1], theta: a[2], normals: a[3], maxSimplexDim: a[4], maxEpsilon: a[5] },
      complex: tda.wingComplex, fused: tda.wingPersistence }),
    box: (a) => ({ points: cloud(a[0], a[1]), opts: { stepSize: a[2], growth: a[3], maxSteps: a[4], maxSimplexDim: a[5], boxes: a[6] },
      complex: tda.boxFiltration, fused: tda.boxFiltrationPersistence }),
    kfold: (a) => ({ points: cloud(a[0], 3), opts: { k: a[1], ...(a[2] === undefined ? {} : { maxSquaredRadius: a[2] }), maxSimplexDim: a[3] },
      complex: tda.kFoldCoverComplex, fused: tda.kFoldCoverPersistence }),
    alpha: (a) => ({ points: cloud(a[0].flatMap((q) => [q.x, q.y, q.z]), 3), opts: { weights: a[0].map((q) => q.weight) },
      complex: tda.alphaComplex, fused: tda.alphaPersistence, wasOrdered: true }),
    witness: (a) => ({ points: cloud(a[0], a[1]), opts: { landmarks: a[2], maxSquaredRelaxation: a[3], maxSimplexDim: a[4] },
      complex: tda.witnessComplex }),
  };
  /** A complex's arrays with its values times `factor` (the recorded scale). */
  const onRecordedScale = (flat, factor) => (factor ? { ...flat, filtrations: scaled(flat.filtrations, factor) } : flat);
  /** A diagram's old flat pairs with births and deaths times `factor`. */
  const pairsOnRecordedScale = (D, factor) => {
    const flat = triplets(D);
    if (factor) for (let i = 0; i < flat.length; i += 3) { flat[i + 1] *= factor; flat[i + 2] *= factor; }
    return flat;
  };

  /**
   * Čech, changed on purpose after the recording (2026-10-05): a coface now
   * takes the enclosing ball of ANY facet whose ball contains the opposite
   * vertex (not only its expansion parent's), so a ball shared by a facet and
   * a coface has one radius instead of two roundings of it; and the Pipeline
   * and Handle compute on the Delaunay–Čech complex for points in dimension
   * <= 3 (test/delaunay_cech.test.mjs). Checked against the recording: the
   * same number of simplices, and the same H0 diagram (edges are valued as
   * before). Checked instead of the rest: the Pipeline (0.3: cechPersistence;
   * the Handle is gone) diagram is the two-call diagram of the full Čech
   * complex in every dimension below maxSimplexDimension, bit for bit, and has
   * nothing at or above the point dimension; with complex: true it returns the
   * Delaunay–Čech complex, whose two-call diagram it is (same arrays).
   */
  function checkCechBuilder(c, rec, form) {
    const complex = form.complex(form.points, form.opts);
    assert.equal(complex.filtrations.length, rec.count, `${c.name}: simplices`);
    const dim = form.points.d;
    const k = form.opts.maxSimplexDim;
    const below = (flat) => sortTriples(triples(flat).filter(([d]) => d < k));
    // The recorded two-call path read the list as insert_simplex_and_subfaces
    // does (a face valued above a coface lowered to it); persistence() takes
    // closed monotone complexes only, so the list is closed that way first
    // (inputs whose ties are not exact, like this circle, can still carry
    // one-ulp inversions; WASM_HONESTY.md, "Čech: filtration monotonicity").
    const closed = closeLikeGudhi(tda.materialize(complex));
    const delaunay = form.fusedComplex(form.points, form.opts);
    for (const p of withMaxCoeff(Object.keys(rec.fields))) {
      const want = rec.fields[recordedField(p)];
      const twoCall = triplets(tda.persistence(closed, { coeff: p }));
      assert.deepEqual(diagramSummary(twoCall).byDim['0'], want.twoCall.byDim['0'], `${c.name} Z/${p}: H0 as recorded`);
      const fused = form.fused(form.points, { ...form.opts, coeff: p });
      assert.equal('complex' in fused, false, `${c.name}: no complex without complex: true`);
      const pipe = triplets(fused);
      assert.deepEqual(below(pipe), below(twoCall), `${c.name} Z/${p}: cechPersistence below dimension ${k}`);
      assert.ok(triples(pipe).every(([d]) => d < dim), `${c.name} Z/${p}: cechPersistence has a class in dimension >= ${dim}`);
      const withComplex = form.fused(form.points, { ...form.opts, coeff: p, complex: true });
      assert.deepEqual(withComplex.complex, delaunay, `${c.name}: complex: true = delaunayCechComplex`);
      assert.deepEqual(withComplex.pairs, fused.pairs, `${c.name} Z/${p}: the same pairs with complex: true`);
      assert.deepEqual(tda.persistence(delaunay, { coeff: p }).pairs, fused.pairs, `${c.name} Z/${p}: cechPersistence = persistence(delaunayCechComplex)`);
      report.checks += 6;
    }
  }

  for (const c of builderCases()) {
    test(`builder ${c.name}: complex, two calls, xPersistence`, () => {
      const rec = oracle.builders[c.name];
      const form = FORMS[c.builder](c.args);
      if (c.builder === 'cech') {
        checkCechBuilder(c, rec, form);
        return;
      }
      // Every builder returns typed arrays, in the documented order.
      const flat = form.complex(form.points, form.opts);
      // In GUDHI's order the complex is byte for byte the recorded one.
      assert.equal(complexDigest(gudhiOrder(onRecordedScale(flat, form.factor))), rec.complex, `${c.name}: complex (in GUDHI's order)`);
      // Weighted alpha was recorded in its builder's order (GUDHI's); it is listed in the documented order now.
      if (form.wasOrdered) assertDocumentedOrder(flat, c.name);
      for (const p of withMaxCoeff(Object.keys(rec.fields))) {
        const want = rec.fields[recordedField(p)];
        const two = tda.persistence(flat, { coeff: p });
        assert.equal(diagramSummary(pairsOnRecordedScale(two, form.factor)).multiset, want.twoCall.multiset, `${c.name} Z/${p}: two calls`);
        report.checks++;
        if (form.rips) {
          // No fused Rips builder call: ripsPersistence on the dimensions it reports.
          const D = tda.ripsPersistence(form.points, { ...form.rips, coeff: p });
          assertByDim(triplets(D), want.pipeline, form.rips.maxDim, `${c.name} Z/${p}: ripsPersistence`);
          continue;
        }
        if (!form.fused) continue;
        // The Pipeline: multiset as recorded (weighted alpha, recorded in order:
        // its pair order follows the documented simplex order now).
        const fused = form.fused(form.points, { ...form.opts, coeff: p });
        assert.equal('complex' in fused, false, `${c.name}: no complex without complex: true`);
        assert.equal(diagramSummary(pairsOnRecordedScale(fused, form.factor)).multiset, want.pipeline.multiset, `${c.name} Z/${p}: xPersistence`);
        assert.deepEqual(fused.pairs, two.pairs, `${c.name} Z/${p}: xPersistence = two calls, order included`);
        const withComplex = form.fused(form.points, { ...form.opts, coeff: p, complex: true });
        assert.deepEqual(withComplex.complex, flat, `${c.name}: complex: true = the builder's result`);
        assert.deepEqual(withComplex.pairs, fused.pairs, `${c.name} Z/${p}: the same pairs with complex: true`);
        report.checks += 4;
      }
    });
  }

  test('persistence: input the simplex tree mishandled is a plain value now, or refused with a message', () => {
    const recorded = oracle.simplexListErrors;
    // vertex -1: the old engine threw an exception with no message (GUDHI's
    // null vertex). Any 32-bit integer is a vertex id now.
    assert.match(recorded.vertex_minus_one.object.error, /no message/);
    const minusOne = [{ vertices: [-1, 0], filtration: 1 }, { vertices: [0], filtration: 0 }, { vertices: [-1], filtration: 0 }];
    const D = tda.persistence(tda.flatten(minusOne));
    assert.deepEqual(Array.from(triplets(D)), [0, 0, 1, 0, 0, Infinity]);
    assert.deepEqual(Array.from(tda.bettiNumbers(D, 1)), [1, 0]);
    assert.deepEqual(tda.bettiCurve(D, [0, 1]).map((curve) => Array.from(curve)), [[2, 1], [0, 0]]);
    // The recorded list itself lacks the vertex -1: not closed, refused.
    assert.throws(() => tda.persistence(tda.flatten(minusOne.slice(0, 2))), { name: 'RangeError', message: /not closed/ });
    // NaN value: the old engine returned garbage pairs (or trapped). The
    // Betti functions read a diagram now, so persistence() is the one refusal.
    assert.ok(recorded.nan_value.object.count !== undefined || recorded.nan_value.object.error);
    const nan = [{ vertices: [0], filtration: 0 }, { vertices: [1], filtration: NaN }, { vertices: [0, 1], filtration: 1 }];
    assert.throws(() => tda.persistence(tda.flatten(nan)), { name: 'RangeError', message: 'invalid input: the value of simplex 1 is NaN' });
    // a non-integer vertex id: embind used to truncate it; refused in a plain-array complex
    assert.throws(() => tda.persistence({ vertices: [0, 1, 0, 1.5], offsets: [0, 1, 2, 4], filtrations: [0, 0, 1] }),
      { name: 'RangeError', message: 'complex.vertices[3] must be an integer from -2147483648 to 2147483647, got 1.5' });
    // a Simplex[] is not a complex: flatten() first
    const notAComplex = /^complex must be a complex \{ vertices, offsets, filtrations \}/;
    assert.throws(() => tda.persistence(nan), { name: 'TypeError', message: notAComplex });
    assert.throws(() => tda.persistence({ vertices: 'ab', offsets: [0, 2], filtrations: [1] }), { name: 'TypeError', message: notAComplex });
    // +/-Infinity stays a value (ordered like GUDHI orders it)
    assert.equal(triplets(tda.persistence(tda.flatten([{ vertices: [0], filtration: -Infinity }, { vertices: [1], filtration: Infinity }]))).length, 6);
    report.checks += 10;
  });

  test('persistence: invalid fields and malformed complexes are refused', () => {
    const edge = [{ vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0 }, { vertices: [0, 1], filtration: 1 }];
    const z2 = tda.persistence(tda.flatten(edge)).pairs;
    for (const p of [...INVALID_FIELDS, 2147483659, 2147483646]) {
      const rec = oracle.simplexListErrors.invalidFields[String(p)];
      if (p === 46349) {
        // a prime above the old limit 46337: a field now
        assert.deepEqual(tda.persistence(tda.flatten(edge), { coeff: p }).pairs, z2);
        continue;
      }
      // computePersistenceFlat was merged into computePersistence; the Betti
      // functions read a diagram and take no field.
      const was = rec ? ` (was: ${rec.object})` : '';
      assert.throws(() => tda.persistence(tda.flatten(edge), { coeff: p }), { name: 'RangeError', message: COEFF_MESSAGE }, `field ${p}${was}`);
      assert.throws(() => tda.persistence(simplicesToFlat(edge), { coeff: p }), { name: 'RangeError', message: COEFF_MESSAGE }, `field ${p}${was}`);
      report.checks += 2;
    }
    assert.deepEqual(tda.persistence(tda.flatten(edge), { coeff: MAX_COEFF }).pairs, z2);
    // The CSR checks are the engine's; the messages changed (recorded ones in
    // the assertion text) and still name the offsets.
    const malformed = oracle.simplexListErrors.flatMalformed;
    assert.throws(() => tda.persistence({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 1), filtrations: Float64Array.of(0, 0) }),
      { name: 'RangeError', message: /offsets must have length n \+ 1/ }, `was: ${malformed.offsetsTooShort}`);
    assert.throws(() => tda.persistence({ vertices: Int32Array.of(0, 1, 2), offsets: Uint32Array.of(0, 1, 2), filtrations: Float64Array.of(0, 0) }),
      { name: 'RangeError', message: /end at vertices.length/ }, `was: ${malformed.offsetsNotEndingAtLength}`);
    assert.throws(() => tda.persistence({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 2, 1, 2), filtrations: Float64Array.of(0, 0, 0) }),
      { name: 'RangeError', message: /offsets must be non-decreasing/ }, `was: ${malformed.offsetsDecreasing}`);
    assert.equal(tda.computePersistenceFlat, undefined);
    assert.equal(tda.computePersistence, undefined);
  });
});
