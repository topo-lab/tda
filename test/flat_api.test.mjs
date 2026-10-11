/**
 * The flat API, end to end through the public API, against the oracle recorded
 * from the object API BEFORE it (test/fixtures/flat_api/oracle.json, written
 * by record.mjs from a build of feat/engine-routing at 07d79435; inputs from
 * inputs.mjs).
 *
 * What changed, and what "the same" means here:
 *   computeRipsComplex(+FromDistanceMatrix), computeRipsPipeline,
 *       buildRipsComplexHandle  a flag-complex builder in the Rust core
 *       (clique enumeration over a sorted neighbour graph) instead of GUDHI's
 *       Rips_complex + simplex tree. Same SET of (vertex ids, value bits); the
 *       order is the documented one (value, dimension, lexicographic), not GUDHI's.
 *   computeCubicalComplex(2D/3D)  a cell builder in the Rust core instead of
 *       GUDHI's bitmap. Same cells, same values, same order (GUDHI's bitmap
 *       order is the documented one); typed arrays instead of objects. Since
 *       2026-10-05 (no GUDHI in the module) a cell whose smallest top cells
 *       carry both -0 and +0 is at -0 (the minimum in the IEEE total order),
 *       not at the sign GUDHI's propagation order left on it: on an input
 *       with both signs of zero the cells, order and numbers are compared
 *       with the recording with -0 read as +0 (`orderedPositiveZeros`, added
 *       by add_positive_zeros.mjs from the recorded build), and every value
 *       bit, signs included, with the definition; on every other input the
 *       recording is compared bit for bit as before, and the definition too.
 *   computePersistence, computeBettiNumbers, computeBettiCurve  a flat
 *       complex in, validated (closed, monotone) and ordered by the Rust core,
 *       reduced by src/geom/twist_persistence.hpp (since 2026-10-11 its
 *       Rust port, rust/tda-core/src/persistence): no simplex tree. Same
 *       diagram (multiset, every bit) as the old path on the same complex;
 *       the old implicit closure is gone (closed input is required).
 *   Every builder returns typed arrays; every persistence method returns
 *   Float64Array pairs; materialize() rebuilds the old objects.
 *
 * The 0.3 API (2026-10-11, docs/MIGRATION-0.3.md); the oracle is unchanged:
 *   plain functions after load() (ripsComplex, cubicalComplex, persistence,
 *   bettiNumbers and bettiCurve on a diagram, each builder's xComplex and
 *   xPersistence); point clouds { coords: Float64Array, d }, grids
 *   { values, shape } in NumPy's order (the fixtures' extents reversed);
 *   diagrams one [birth, death, …] array per dimension, compared as the old
 *   flat [dimension, birth, death] * m (triplets() below: the same pairs in
 *   the same order). The handles and `withSimplices` are gone (H2, H3
 *   below); the alpha complex is listed in the documented order (A1); the
 *   ellipsoidal Čech values are the radius, half the recorded ones (doubled,
 *   exactly, before they are compared); an empty complex has an empty
 *   diagram; refusals are TypeError or RangeError with the new messages.
 *
 * FAILURE LIST, written before the code. "how" names the check. Items
 * changed by the 0.3 API say so.
 * Rips complex builder
 *  R1  a simplex missing or extra against GUDHI's Rips_complex + expansion
 *      (caps 0 to 40, ties, duplicates, thresholds, 1D to 6D) .... set digests
 *  R2  a value off by one bit (distance summed in another order or with the
 *      operands swapped, the max over edges wrong) ............ set digests
 *  R3  not the documented order: values non-decreasing; equal values by
 *      dimension; equal (value, dimension) by lexicographic order of the
 *      increasing vertex lists; the vertices of a simplex increasing .. checked
 *      on every output
 *  R4  threshold: d <= t kept (equality included), +Infinity keeps every
 *      pair; 0, negative and NaN refused (NaN used to give vertices only) .. digests, errors
 *  R5  distance matrix: strict lower triangle read; a +Infinity entry is an
 *      edge valued +Infinity under the +Infinity threshold (GUDHI); zeros;
 *      negative entries now refused (GUDHI took them: the edge came before
 *      its vertices) ....................................... digests, errors
 *  R6  isolated vertices kept; a single point now accepted ...... digests
 *  R7  Float64Array input = plain array input, bit for bit. 0.3: a plain
 *      array is a TypeError (coordinates and distances); pointCloud(rows)
 *      input = { coords, d } input, bit for bit ........... arrays equal, errors
 *  R8  a complex too large for memory refused with a message, not a crash .. error
 *  R9  a fractional simplex-dimension cap refused (embind truncated it) .. error
 *  (0.3: every refusal checked with its class and message)
 * Cubical complex builder
 *  C1  cells, values and order identical to GUDHI's bitmap (value,
 *      dimension, position) in 1D to 5D, ties, plateaus, signed zeros .... ordered digests
 *  C2  dimensions[i] (0.3: dims[i]) is the number of odd bitmap coordinates
 *      of cells[i] .............................................. checked
 *  C3  the 2D and 3D conveniences = the general builder; typed input =
 *      plain input. 0.3: one function, no conveniences; a plain array is a
 *      TypeError ............................................... errors
 *  C4  invalid grids refused (0.3: RangeError naming image.values or
 *      image.shape) ................................................ errors
 * Persistence of an explicit flat complex
 *  P1  the old diagram (multiset, every bit) on every closed monotone
 *      complex: the builders' outputs, the simplex lists closed by hand,
 *      larger Rips complexes; fields 2 to 46337 (0.3: and 2^31 - 1, against
 *      the Z/46337 recording) ................................... byDim digests
 *  P2  the pair order is a function of the complex, not of how it is
 *      listed: shuffled simplices and shuffled vertex lists give the same
 *      Float64Array (0.3: the same per-dimension arrays) ...... arrays equal
 *  P3  a missing face refused, naming the simplex and the face ... errors
 *  P4  a face valued above a coface refused, naming both; the Čech
 *      builder's one-ulp inversions included where it still has them
 *      (feat/delaunay-cech, merged, changed its values; see checkCechCase)
 *      ......................................................... errors, digests
 *  P5  duplicate simplices, a repeated vertex, an empty simplex refused .. errors
 *  P6  malformed CSR (offsets length, start, end, decreasing) refused .. errors
 *  P7  NaN refused; +/-Infinity, -0, negative and large vertex ids accepted .. digests, errors
 *  P8  invalid fields refused with the old messages; empty complex refused.
 *      0.3: RangeError naming coeff; 46349 accepted; the empty complex has
 *      an empty diagram (what the recorded engine gave) ........... errors, values
 *  P9  torsion: RP^2 over Z/2 and Z/3 .......................... digests
 * Betti numbers and curve (one persistence computation each; 0.3: read off
 * the diagram, bettiNumbers(D, t) and bettiCurve(D, grid))
 *  B1  numbers at every distinct value, below and above = old (birth == t
 *      counts, death == t does not); length = top dimension of the
 *      subcomplex + 1. 0.3: one entry per dimension of the diagram, the
 *      recorded vector compared padded with zeros; t = +Infinity in a test
 *      of its own (see there) ................................... values
 *  B2  curves on scrambled grids = old, one curve per dimension ... values
 *  B3  empty complex, empty grid, NaN refused as before. 0.3: the empty
 *      complex has no Betti number and no curve, an empty grid gives empty
 *      curves; NaN refused (RangeError naming t or grid) ...... errors, values
 * Pipelines and handles (0.3: the builders' xPersistence; no handles)
 *  H1  Pipeline pairs = computePersistence(builder output) for the builders
 *      in the documented order (same Float64Array), the old multiset for all.
 *      0.3: xPersistence = persistence(xComplex), the same arrays, for every
 *      builder (every builder lists the documented order); the Rips builder
 *      has no fused call, ripsPersistence (maxDim = k - 1) is checked against
 *      the recorded Pipeline below dimension k ............. arrays, digests
 *  H2  Handle persistence = Pipeline; Handle simplices = builder output;
 *      every handle freed. 0.3: removed with the handles
 *  H3  { withSimplices: true } complex = builder output. 0.3: { complex:
 *      true }, every field of the builder's result (extras included) .. deep equal
 * Weighted alpha
 *  A1  computeWeightedAlphaComplex = the old Flat arrays, order included;
 *      Float64Array [x, y, z, w]* input = Point3D[] input. 0.3: alphaComplex
 *      lists the documented order: the recorded ordered digest is compared
 *      with the complex re-sorted into the simplex tree's order, and the
 *      documented order is checked; weights as an array = as a Float64Array
 *      ..................................................... ordered digests
 * API shape
 *  S1  builders return typed arrays, persistence returns Float64Array;
 *      materialize() rebuilds the old objects; flatten() turns a Simplex[]
 *      back into a complex. 0.3: materialize(pairs) is removed (refused);
 *      flatten(simplices, scale) = the complex, scale included .... deep equal
 *  S2  the merged *Flat twins and computePersistenceFlat are gone ... typeof
 *  S3  distances and representations take Float64Array pairs and give the
 *      numbers they give for PersistencePair[]. 0.3: one dimension's pairs,
 *      a number[] gives what the Float64Array gives .............. values
 *
 * Each run writes a report (path printed at the end) with what it compared.
 */
import { after, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as tda from '@topolab/tda-wasm';
import {
  ripsComplexCases, ripsComplexErrorCases, ripsMatrixComplexCases, ripsMatrixComplexErrorCases,
  cubicalComplexCases, cubicalComplexErrorCases, simplexListCases, builderCases, largeComplexCases,
  bettiValues, bettiGrid, MAX_PRIME,
} from './fixtures/flat_api/inputs.mjs';
import { oracleCases as alphaCases } from './fixtures/alpha_oracle/inputs.mjs';
import {
  setDigest, countsByDimension, setListing, cellsDigest, simplicesToFlat, simplexTreeOrder,
  diagramSummary, complexDigest, bitsOf, closeLikeGudhi, closureAndMonotonicity, triples, sortTriples, restrictByDim,
} from './fixtures/flat_api/digest.mjs';

await tda.load();

const here = dirname(fileURLToPath(import.meta.url));
const oracle = JSON.parse(readFileSync(join(here, 'fixtures', 'flat_api', 'oracle.json'), 'utf8'));
const REPORT_PATH = process.env.TDA_WASM_FLAT_API_REPORT ?? join(tmpdir(), 'tda-wasm-flat-api-report.json');
const report = {
  oracle: oracle.recordedWith,
  ran: new Date().toISOString(),
  checks: { ripsComplexes: 0, matrixComplexes: 0, cubicalComplexes: 0, diagrams: 0, bettiNumbers: 0, bettiCurves: 0, refusals: 0, orderChecks: 0 },
  simplicesCompared: 0,
  cellsCompared: 0,
  nowAccepted: [],
  nowRefused: [],
};

const tk = (t) => (t === Infinity ? 'inf' : String(t));
/** The largest field of the 0.3 API (2^31 - 1); compared with the Z/46337 recording. */
const MAX_COEFF = 2147483647;
const COEFF_MESSAGE = /^coeff must be a prime from 2 to 2147483647, got /;
/** The fields a case runs: the recorded ones, and 2^31 - 1 where the recording reaches 46337. */
const withMaxCoeff = (fields) => (fields.map(Number).includes(MAX_PRIME) ? [...fields.map(Number), MAX_COEFF] : fields.map(Number));
/** The recorded field a run is compared with. */
const recordedField = (p) => (p === MAX_COEFF ? MAX_PRIME : p);

/** The old flat pairs [dimension, birth, death] * m of a diagram (its per-dimension arrays in order). */
const triplets = (D) => Float64Array.from(D.pairs.flatMap((p, k) => {
  const o = [];
  for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  return o;
}));
/** A point cloud from the fixtures' flat coordinates. */
const cloud = (flat, d) => ({ coords: Float64Array.from(flat), d });
/** The fixtures' flat coordinates as rows, for pointCloud(). */
const rowsOf = (flat, d) => Array.from({ length: flat.length / d }, (_, i) => flat.slice(i * d, (i + 1) * d));
/** A grid from the fixtures' extents, fastest axis first (NumPy's shape is the reverse). */
const grid = (dims, data) => ({ values: Float64Array.from(data), shape: [...dims].reverse() });
/** A complex's arrays with its values times `factor` (exact for 2): the ellipsoidal Čech radius on the recorded 2·radius scale. */
const onRecordedScale = (flat, factor) => (factor ? { ...flat, filtrations: Float64Array.from(flat.filtrations, (x) => x * factor) } : flat);
/** A diagram's old flat pairs with births and deaths times `factor`. */
const pairsOnRecordedScale = (D, factor) => {
  const flat = triplets(D);
  if (factor) for (let i = 0; i < flat.length; i += 3) { flat[i + 1] *= factor; flat[i + 2] *= factor; }
  return flat;
};
/** The top dimension of a complex (-1 when empty). */
const topDimension = (flat) => {
  let top = -1;
  for (let i = 0; i + 1 < flat.offsets.length; i++) top = Math.max(top, flat.offsets[i + 1] - flat.offsets[i] - 1);
  return top;
};

/**
 * A refusal: `expected` is null (any throw), a RegExp for the message, or
 * { name, message } (the class, and a string or a RegExp). Returns the
 * message, kept for the report.
 */
function refused(run, expected, what) {
  let error = null;
  try {
    run();
  } catch (e) {
    error = e;
  }
  assert.ok(error !== null, `${what}: expected a refusal`);
  const message = error instanceof Error ? error.message : String(error);
  if (expected instanceof RegExp) assert.match(message, expected, `${what}: ${message}`);
  else if (expected) {
    assert.equal(error.name, expected.name, `${what}: ${error.name}: ${message}`);
    if (expected.message instanceof RegExp) assert.match(message, expected.message, what);
    else assert.equal(message, expected.message, what);
  }
  report.checks.refusals++;
  return message;
}

/**
 * R3: the documented order. Values non-decreasing (-0 equal to +0); equal
 * values by dimension; equal (value, dimension) by lexicographic order of
 * the increasing vertex lists; within a simplex the vertices strictly
 * increasing.
 */
function assertDocumentedOrder(flat, what) {
  const { vertices, offsets, filtrations } = flat;
  const n = filtrations.length;
  for (let i = 0; i < n; i++) {
    const a = offsets[i], b = offsets[i + 1];
    for (let j = a + 1; j < b; j++) {
      if (!(vertices[j - 1] < vertices[j])) assert.fail(`${what}: simplex ${i} vertices not increasing`);
    }
    if (i === 0) continue;
    const pa = offsets[i - 1];
    const fv = filtrations[i - 1], gv = filtrations[i];
    if (fv < gv) continue;
    if (fv > gv) assert.fail(`${what}: value of simplex ${i} (${gv}) below its predecessor's (${fv})`);
    const dp = a - pa, dc = b - a;
    if (dp < dc) continue;
    if (dp > dc) assert.fail(`${what}: simplex ${i} (dimension ${dc - 1}) after a higher-dimensional one at the same value`);
    let cmp = 0;
    for (let j = 0; j < dc && cmp === 0; j++) cmp = vertices[pa + j] - vertices[a + j];
    if (cmp >= 0) assert.fail(`${what}: simplices ${i - 1} and ${i} not in lexicographic order`);
  }
  report.checks.orderChecks++;
}

function assertTypedComplex(flat, what, scale) {
  assert.ok(flat.vertices instanceof Int32Array, `${what}: vertices is an Int32Array`);
  assert.ok(flat.offsets instanceof Uint32Array, `${what}: offsets is a Uint32Array`);
  assert.ok(flat.filtrations instanceof Float64Array, `${what}: filtrations is a Float64Array`);
  assert.equal(flat.offsets.length, flat.filtrations.length + 1, `${what}: offsets length`);
  assert.equal(flat.offsets[0], 0);
  assert.equal(flat.offsets[flat.offsets.length - 1], flat.vertices.length);
  if (scale !== undefined) assert.equal(flat.scale, scale, `${what}: scale`);
}

function assertSameComplexSet(flat, recorded, what) {
  assert.deepEqual(countsByDimension(flat), recorded.counts, `${what}: simplex counts per dimension`);
  if (recorded.listing) assert.deepEqual(setListing(flat), recorded.listing, `${what}: simplices`);
  assert.equal(setDigest(flat), recorded.set, `${what}: set of (vertices, value bits) differs from GUDHI's`);
  report.simplicesCompared += flat.filtrations.length;
}

function assertSameArrays(a, b, what) {
  assert.deepEqual(Array.from(a.offsets), Array.from(b.offsets), `${what}: offsets`);
  assert.deepEqual(Array.from(a.vertices), Array.from(b.vertices), `${what}: vertices`);
  assert.equal(Buffer.compare(Buffer.from(a.filtrations.buffer, a.filtrations.byteOffset, a.filtrations.byteLength),
    Buffer.from(b.filtrations.buffer, b.filtrations.byteOffset, b.filtrations.byteLength)), 0, `${what}: filtration bits`);
}

/** The diagram's per-dimension multisets (every bit) must equal the recorded ones; `pairs` the old flat form. */
function assertSameDiagram(pairs, recorded, what) {
  assert.ok(pairs instanceof Float64Array, `${what}: pairs is a Float64Array`);
  assert.equal(pairs.length % 3, 0);
  const got = diagramSummary(pairs);
  if (recorded.pairs) assert.deepEqual(diagramSummary(pairs, { full: true }).pairs, recorded.pairs, `${what}: pairs`);
  assert.deepEqual(got.byDim, recorded.byDim, `${what}: diagram differs from the recorded one`);
  assert.equal(got.multiset, recorded.multiset, `${what}: multiset`);
  report.checks.diagrams++;
}

/** A diagram's shape: one Float64Array per dimension 0..top, on `scale`, over Z/coeff. */
function assertDiagramShape(D, top, scale, coeff, what) {
  assert.equal(D.pairs.length, top + 1, `${what}: one array per dimension 0..${top}`);
  assert.ok(D.pairs.every((p) => p instanceof Float64Array && p.length % 2 === 0), `${what}: [birth, death, …] Float64Arrays`);
  assert.equal(D.scale, scale, `${what}: scale`);
  assert.equal(D.coeff, coeff, `${what}: coeff`);
}

/** The simplex list as flat arrays, shuffled (simplices and vertex lists) by a fixed permutation. */
function shuffled(flat, seed) {
  let s = seed >>> 0;
  const rand = (k) => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s % k;
  };
  const n = flat.filtrations.length;
  const order = Array.from({ length: n }, (_, i) => i);
  for (let i = n - 1; i > 0; i--) {
    const j = rand(i + 1);
    [order[i], order[j]] = [order[j], order[i]];
  }
  const offsets = new Uint32Array(n + 1);
  const vertices = new Int32Array(flat.vertices.length);
  const filtrations = new Float64Array(n);
  let at = 0;
  order.forEach((src, i) => {
    const ids = Array.from(flat.vertices.subarray(flat.offsets[src], flat.offsets[src + 1]));
    for (let k = ids.length - 1; k > 0; k--) {
      const j = rand(k + 1);
      [ids[k], ids[j]] = [ids[j], ids[k]];
    }
    vertices.set(ids, at);
    at += ids.length;
    offsets[i + 1] = at;
    filtrations[i] = flat.filtrations[src];
  });
  return { vertices, offsets, filtrations };
}

/**
 * What the strict path must say about a raw simplex list: null (accepted) or
 * the pattern of the first refusal, in the engine's documented checking
 * order: empty simplices, NaN values, repeated vertex simplices, then each
 * simplex in input order (a vertex that is not a 0-simplex, a vertex listed
 * twice), then repeated simplices, then missing faces and inversions. An
 * empty list is the empty complex (0.3: accepted, an empty diagram).
 */
function expectedRefusal(simplices) {
  if (simplices.length === 0) return null;
  if (simplices.some((s) => s.vertices.length === 0)) return /empty/;
  if (simplices.some((s) => Number.isNaN(s.filtration))) return /NaN/;
  const vertexSimplices = simplices.filter((s) => s.vertices.length === 1).map((s) => s.vertices[0]);
  if (new Set(vertexSimplices).size !== vertexSimplices.length) return /same simplex/;
  const vertexSet = new Set(vertexSimplices);
  for (const s of simplices) {
    if (s.vertices.length < 2) continue;
    if (s.vertices.some((v) => !vertexSet.has(v))) return /not closed/;
    if (new Set(s.vertices).size !== s.vertices.length) return /twice/;
  }
  const keys = new Set();
  for (const s of simplices) {
    const key = [...s.vertices].sort((a, b) => a - b).join(',');
    if (keys.has(key)) return /same simplex/;
    keys.add(key);
  }
  const { missing, inversions } = closureAndMonotonicity(simplicesToFlat(simplices));
  if (missing > 0) return /not closed/;
  if (inversions > 0) return /not monotone/;
  return null;
}

/**
 * The 0.3 Betti numbers against a recorded vector: one entry per dimension
 * of the diagram now, where the recording had one per dimension of the
 * subcomplex at t; the extra entries must be 0.
 */
function assertBettiPadded(got, want, what) {
  assert.ok(got instanceof Uint32Array, `${what}: Betti numbers are a Uint32Array`);
  assert.ok(got.length >= want.length, `${what}: ${got.length} entries, the recording has ${want.length}`);
  assert.deepEqual(Array.from(got.subarray(0, want.length)), want, what);
  assert.ok(got.subarray(want.length).every((x) => x === 0), `${what}: entries past the recorded ones must be 0, got ${Array.from(got)}`);
}

/** The complexes whose Betti numbers at t = +Infinity the todo test checks: [complex, recorded betti, what]. */
const bettiAtInfinity = [];

after(() => {
  writeFileSync(REPORT_PATH, JSON.stringify(report, null, 2) + '\n');
  console.log(`flat API report: ${REPORT_PATH}`);
});

describe('flat API against the recorded object API', () => {
  test('the oracle and the input generator describe the same cases', () => {
    assert.deepEqual(Object.keys(oracle.ripsComplex), ripsComplexCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.ripsMatrixComplex), ripsMatrixComplexCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.cubicalComplex), cubicalComplexCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.simplexLists), simplexListCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.builders), builderCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.large), largeComplexCases().map((c) => c.name));
  });

  // ---- Rips complexes ----------------------------------------------------------------
  for (const c of ripsComplexCases()) {
    test(`Rips complex ${c.name}: GUDHI's simplices and values, in the documented order`, () => {
      const recorded = oracle.ripsComplex[c.name];
      const points = cloud(c.points, c.dim);
      const fromRows = tda.pointCloud(rowsOf(c.points, c.dim));
      for (const t of c.thresholds) {
        for (const k of c.ks) {
          const key = `t=${tk(t)},k=${k}`;
          const rec = recorded.runs[key];
          const what = `${c.name} ${key}`;
          const opts = { maxEdgeLength: t, maxSimplexDim: k };
          if (rec.error) {
            if (c.name === 'single_point') {
              // R6: now accepted: the one vertex at 0.
              const flat = tda.ripsComplex(points, opts);
              assert.deepEqual(Array.from(flat.vertices), [0]);
              assert.deepEqual(Array.from(flat.filtrations), [0]);
              report.nowAccepted.push(`ripsComplex ${what} (old: ${rec.error})`);
            } else {
              // the only other recorded refusal: a zero threshold
              assert.equal(t, 0, `${what}: recorded refusal ${rec.error}`);
              refused(() => tda.ripsComplex(points, opts), { name: 'RangeError', message: 'maxEdgeLength must be positive, got 0' }, what);
            }
            continue;
          }
          const flat = tda.ripsComplex(points, opts);
          assertTypedComplex(flat, what, 'edgeLength');
          assertSameComplexSet(flat, rec, what);
          assertDocumentedOrder(flat, what);
          assertSameArrays(tda.ripsComplex(fromRows, opts), flat, `${what}: pointCloud(rows) input`);
          report.checks.ripsComplexes++;
        }
      }
    });
  }

  test('Rips complex: refusals, and what changed', () => {
    // The recorded messages are in the assertion text.
    const now = {
      empty: 'points.coords must hold a positive whole number of points of 2 coordinates, got length 0',
      nan_coordinate: 'points.coords[2] must be finite, got NaN',
      infinite_coordinate: 'points.coords[2] must be finite, got Infinity',
      length_not_multiple: 'points.coords must hold a positive whole number of points of 2 coordinates, got length 3',
      dimension_zero: 'points.d must be an integer from 1 to 4294967295, got 0',
      negative_threshold: 'maxEdgeLength must be positive, got -1',
      zero_threshold: 'maxEdgeLength must be positive, got 0',
      nan_threshold: 'maxEdgeLength must be positive, got NaN',
      negative_cap: 'maxSimplexDim must be an integer from 0 to 2147483647, got -1',
      fractional_cap: 'maxSimplexDim must be an integer from 0 to 2147483647, got 1.5',
    };
    for (const e of ripsComplexErrorCases()) {
      const old = oracle.ripsComplexErrors[e.name];
      const message = refused(() => tda.ripsComplex(cloud(e.points, e.dim), { maxEdgeLength: e.threshold, maxSimplexDim: e.k }),
        { name: 'RangeError', message: now[e.name] }, `${e.name} (old: ${old})`);
      if (old === null) report.nowRefused.push(`ripsComplex ${e.name}: ${message}`);
    }
    // R9 and R4: the two inputs the old engine took without a word.
    refused(() => tda.ripsComplex(cloud([0, 0, 1, 1], 2), { maxEdgeLength: NaN, maxSimplexDim: 2 }), /maxEdgeLength/, 'NaN threshold');
    refused(() => tda.ripsComplex(cloud([0, 0, 1, 1, 2, 2], 2), { maxEdgeLength: 5, maxSimplexDim: 1.5 }), /integer/, 'fractional cap');
    // R7: coordinates are a Float64Array
    refused(() => tda.ripsComplex({ coords: [0, 0, 1, 1], d: 2 }, { maxEdgeLength: 1 }),
      { name: 'TypeError', message: 'points must be a point cloud { coords: Float64Array, d: number }, got an object' }, 'plain coordinates');
    // R8: a complex that cannot fit is refused, not a crash: the complete
    // 9-skeleton of 200 points has about 2.4e16 simplices.
    const pts = cloud(Array.from({ length: 400 }, (_, i) => (i * 0.618) % 1), 2);
    refused(() => tda.ripsComplex(pts, { maxEdgeLength: Infinity, maxSimplexDim: 9 }), { name: 'Error', message: /too large/ }, 'too large');
    // the module is still usable afterwards
    assert.equal(tda.ripsComplex(cloud([0, 0, 1, 0], 2), { maxEdgeLength: 2, maxSimplexDim: 1 }).filtrations.length, 3);
  });

  for (const c of ripsMatrixComplexCases()) {
    test(`Rips complex from a distance matrix ${c.name}`, () => {
      const recorded = oracle.ripsMatrixComplex[c.name];
      const matrix = { distances: Float64Array.from(c.matrix) };
      for (const t of c.thresholds) {
        for (const k of c.ks) {
          const key = `t=${tk(t)},k=${k}`;
          const rec = recorded.runs[key];
          const what = `${c.name} ${key}`;
          const opts = { maxEdgeLength: t, maxSimplexDim: k };
          if (rec.error) {
            refused(() => tda.ripsComplex(matrix, opts), null, what);
            continue;
          }
          const flat = tda.ripsComplex(matrix, opts);
          assertTypedComplex(flat, what, 'edgeLength');
          assertSameComplexSet(flat, rec, what);
          assertDocumentedOrder(flat, what);
          report.checks.matrixComplexes++;
        }
      }
    });
  }

  test('Rips complex from a distance matrix: refusals, and what changed', () => {
    const now = {
      size_mismatch: { name: 'RangeError', message: 'points.distances must hold n × n entries for a positive integer n, got length 5' },
      nan_entry: { name: 'RangeError', message: 'points.distances[1] must not be NaN' },
      negative_entry: { name: 'RangeError', message: 'points.distances[2] (row 1, column 0) must be non-negative or Infinity, got -1' },
      empty: { name: 'RangeError', message: 'points.distances must hold n × n entries for a positive integer n, got length 0' },
    };
    for (const e of ripsMatrixComplexErrorCases()) {
      const old = oracle.ripsMatrixComplexErrors[e.name];
      const run = () => tda.ripsComplex({ distances: Float64Array.from(e.matrix) }, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
      if (e.name === 'one_point') {
        // R6: a 1 x 1 matrix is one vertex now.
        assert.deepEqual(Array.from(run().vertices), [0]);
        report.nowAccepted.push(`ripsComplex one_point matrix (old: ${old})`);
        continue;
      }
      if (e.name === 'negative_entry_upper_only') {
        // Only the strict lower triangle is read, so a negative upper entry is ignored, as before.
        assert.deepEqual(Array.from(run().filtrations), [0, 0, 2]);
        continue;
      }
      const message = refused(run, now[e.name], `${e.name} (old: ${old})`);
      if (old === null) report.nowRefused.push(`ripsComplex matrix ${e.name}: ${message}`);
    }
    // R7: distances are a Float64Array
    refused(() => tda.ripsComplex({ distances: [0, 1, 1, 0] }, { maxEdgeLength: 2 }),
      { name: 'TypeError', message: 'points.distances must be a Float64Array, got an array' }, 'plain distances');
  });

  // ---- Cubical complexes -----------------------------------------------------------------
  for (const c of cubicalComplexCases()) {
    test(`cubical complex ${c.name} (${c.dims.join('x')}): GUDHI's cells, values and order`, () => {
      const rec = oracle.cubicalComplex[c.name];
      const cc = tda.cubicalComplex(grid(c.dims, c.data));
      assert.ok(cc.cells instanceof Uint32Array && cc.dims instanceof Uint8Array && cc.filtrations instanceof Float64Array);
      // the shape in NumPy's order: the fixture's extents (fastest axis first) reversed
      assert.deepEqual(cc.shape, [...c.dims].reverse());
      assert.equal(cc.scale, 'value');
      assert.equal(cc.cells.length, rec.count);
      // Every value bit against the definition: the smallest value, in the
      // IEEE total order, of the top cells containing the cell.
      const definitionValue = (id) => {
        let best;
        const visit = (axis, rest, pixel, stride) => {
          if (axis === c.dims.length) {
            const v = c.data[pixel];
            if (best === undefined || v < best || (v === best && Object.is(v, -0))) best = v;
            return;
          }
          const e = 2 * c.dims[axis] + 1;
          const x = rest % e;
          const next = Math.floor(rest / e);
          const options = x % 2 === 1 ? [(x - 1) / 2] : [x / 2 - 1, x / 2];
          for (const q of options) if (q >= 0 && q < c.dims[axis]) visit(axis + 1, next, pixel + q * stride, stride * c.dims[axis]);
        };
        visit(0, id, 0, 1);
        return best;
      };
      for (let i = 0; i < cc.cells.length; i++) {
        const want = definitionValue(cc.cells[i]);
        if (!Object.is(cc.filtrations[i], want)) assert.fail(`${c.name}: cell ${cc.cells[i]} at ${Object.is(cc.filtrations[i], -0) ? '-0' : cc.filtrations[i]}, the definition gives ${Object.is(want, -0) ? '-0' : want}`);
      }
      const data = Array.from(c.data);
      if (data.some((x) => Object.is(x, -0)) && data.some((x) => Object.is(x, 0))) {
        assert.ok(rec.orderedPositiveZeros, `${c.name}: no sign-free recording`);
        assert.equal(cellsDigest(cc.cells, Float64Array.from(cc.filtrations, (x) => (x === 0 ? 0 : x))), rec.orderedPositiveZeros,
          `${c.name}: cells, numbers or order differ from GUDHI's bitmap (-0 read as +0)`);
      } else {
        if (rec.listing) assert.deepEqual(Array.from(cc.cells, (id, i) => `${id}:${bitsOf(cc.filtrations[i])}`), rec.listing);
        assert.equal(cellsDigest(cc.cells, cc.filtrations), rec.ordered, `${c.name}: cells, values or order differ from GUDHI's bitmap`);
      }
      // C2: the dimension of a cell is the number of odd coordinates of its bitmap position.
      const extents = c.dims.map((s) => 2 * s + 1);
      for (let i = 0; i < cc.cells.length; i++) {
        let rest = cc.cells[i];
        let odd = 0;
        for (const e of extents) {
          odd += (rest % e) & 1;
          rest = Math.floor(rest / e);
        }
        if (odd !== cc.dims[i]) assert.fail(`${c.name}: cell ${cc.cells[i]} has dimension ${cc.dims[i]}, expected ${odd}`);
      }
      report.checks.cubicalComplexes++;
      report.cellsCompared += cc.cells.length;
    });
  }

  test('cubical complex: refusals', () => {
    // C4: the recorded messages (general, and the removed 2D convenience) are in the assertion text.
    const now = {
      size_mismatch: 'image.values must have one value per cell of the shape (9), got length 3',
      nan_value: 'image.values[1] must be finite, got NaN',
      infinite_value: 'image.values[1] must be finite, got Infinity',
      zero_extent: 'image.shape[1] must be an integer from 1 to 4294967295, got 0',
      empty_dims: 'image.shape must have from 1 to 16 axes, got 0',
      fractional_extent: 'image.shape[1] must be an integer from 1 to 4294967295, got 2.5',
    };
    for (const e of cubicalComplexErrorCases()) {
      const old = oracle.cubicalComplexErrors[e.name];
      refused(() => tda.cubicalComplex(grid(e.dims, e.data)), { name: 'RangeError', message: now[e.name] },
        `${e.name} (old: ${old.general}; 2D: ${old.twoD})`);
    }
    // C3: values are a Float64Array
    refused(() => tda.cubicalComplex({ values: [1, 2, 3, 4], shape: [2, 2] }),
      { name: 'TypeError', message: 'image.values must be a Float64Array, got an array' }, 'plain values');
  });

  // ---- Persistence of explicit complexes ---------------------------------------------------
  for (const c of simplexListCases()) {
    test(`persistence ${c.name}: closed by hand = old implicit closure; raw list judged strictly`, () => {
      const rec = oracle.simplexLists[c.name];
      const closed = closeLikeGudhi(c.simplices);
      if (closed.filtrations.length === 0) {
        // Only empty simplices: the old path built an empty tree and returned
        // an empty diagram; so does the empty complex now (the flat API
        // refused it).
        assert.equal(rec.fields[2].count, 0);
        assert.deepEqual(tda.persistence(closed).pairs, []);
        report.nowAccepted.push(`persistence ${c.name}: an empty diagram, as recorded`);
      } else {
        for (const p of withMaxCoeff(c.fields)) {
          const r = rec.fields[recordedField(p)];
          if (r.error) {
            refused(() => tda.persistence(closed, { coeff: p }), null, `${c.name} Z/${p}`);
            continue;
          }
          const D = tda.persistence(closed, { coeff: p });
          assertDiagramShape(D, topDimension(closed), 'value', p, `${c.name} Z/${p}`);
          assertSameDiagram(triplets(D), r, `${c.name} Z/${p} (closed by hand)`);
          // P2: the order of the pairs depends on the complex only.
          assert.deepEqual(tda.persistence(shuffled(closed, 7 + p), { coeff: p }).pairs, D.pairs, `${c.name} Z/${p}: shuffled input`);
        }
      }
      // P3-P7: the raw list is accepted only if it is a closed monotone complex.
      const raw = simplicesToFlat(c.simplices);
      const expected = expectedRefusal(c.simplices);
      if (expected === null) {
        if (rec.fields[2].error) refused(() => tda.persistence(raw), null, c.name);
        else assertSameDiagram(triplets(tda.persistence(raw)), rec.fields[2], `${c.name} (raw)`);
      } else {
        const message = refused(() => tda.persistence(raw), { name: 'RangeError', message: expected }, `${c.name} (raw)`);
        report.nowRefused.push(`persistence ${c.name}: ${message}`);
      }
    });
  }

  for (const c of simplexListCases()) {
    test(`Betti numbers and curve ${c.name}`, () => {
      const rec = oracle.simplexLists[c.name].betti;
      checkBetti(closeLikeGudhi(c.simplices), c.simplices.map((s) => s.filtration), rec, c.name);
    });
  }

  /** B1, B2 on one complex: the numbers and curves read off its diagram per recorded field (t = +Infinity: the todo test). */
  function checkBetti(flat, values, rec, what) {
    const ts = bettiValues(values);
    const grid = bettiGrid(values);
    assert.deepEqual(ts.map(bitsOf), rec.ts, `${what}: Betti values`);
    for (const [p, numbers] of Object.entries(rec.numbers)) {
      const D = tda.persistence(flat, { coeff: Number(p) });
      ts.forEach((t, i) => {
        const old = numbers[i];
        if (old.error) {
          refused(() => tda.bettiNumbers(D, t), null, `${what} betti t=${t}`);
          return;
        }
        if (t === Infinity) {
          bettiAtInfinity.push([flat, Number(p), old, `${what} Z/${p}`]);
          return;
        }
        assertBettiPadded(tda.bettiNumbers(D, t), old, `${what} Z/${p}: Betti numbers at ${t}`);
        report.checks.bettiNumbers++;
      });
      const oldCurve = rec.curve[p];
      if (oldCurve.error) {
        refused(() => tda.bettiCurve(D, grid), null, `${what} curve`);
        continue;
      }
      const curves = tda.bettiCurve(D, grid);
      // One curve per dimension; the old result had one vector per grid value
      // (none for the empty complex, which has no curve now).
      const dims = oldCurve.length > 0 ? oldCurve[0].length : 0;
      assert.equal(curves.length, dims, `${what}: one curve per dimension`);
      for (let d = 0; d < dims; d++) {
        assert.ok(curves[d] instanceof Uint32Array);
        assert.deepEqual(Array.from(curves[d]), oldCurve.map((row) => row[d]), `${what} Z/${p}: Betti curve of dimension ${d}`);
      }
      report.checks.bettiCurves++;
    }
  }

  for (const c of largeComplexCases()) {
    test(`larger complex ${c.name}: the new Rips builder's complex, its diagram, Betti numbers and curve`, () => {
      const rec = oracle.large[c.name];
      const flat = tda.ripsComplex(cloud(c.points, c.dim), { maxEdgeLength: c.threshold, maxSimplexDim: c.k });
      assertSameComplexSet(flat, rec, c.name);
      for (const p of withMaxCoeff(c.fields)) {
        const D = tda.persistence(flat, { coeff: p });
        assertDiagramShape(D, topDimension(flat), 'edgeLength', p, `${c.name} Z/${p}`);
        assertSameDiagram(triplets(D), rec.fields[recordedField(p)], `${c.name} Z/${p}`);
        assert.deepEqual(tda.persistence(shuffled(flat, p), { coeff: p }).pairs, D.pairs, `${c.name}: shuffled`);
      }
      checkBetti(flat, Array.from(flat.filtrations), rec.betti, c.name);
    });
  }

  test('persistence: malformed and non-filtration input is refused with a message', () => {
    const edge = { vertices: Int32Array.of(0, 1, 1, 0), offsets: Uint32Array.of(0, 1, 2, 4), filtrations: Float64Array.of(0, 0, 1) };
    assert.equal(triplets(tda.persistence(edge)).length, 6);
    // P6: CSR shape
    const offsetsShape = { name: 'RangeError', message: /offsets must have length n \+ 1/ };
    refused(() => tda.persistence({ ...edge, offsets: Uint32Array.of(0, 1, 2) }), offsetsShape, 'offsets too short');
    refused(() => tda.persistence({ ...edge, offsets: Uint32Array.of(1, 1, 2, 4) }), offsetsShape, 'offsets start');
    refused(() => tda.persistence({ ...edge, offsets: Uint32Array.of(0, 1, 2, 3) }), offsetsShape, 'offsets end');
    refused(() => tda.persistence({ ...edge, offsets: Uint32Array.of(0, 2, 1, 4) }), { name: 'RangeError', message: /offsets must be non-decreasing/ }, 'offsets decreasing');
    // P5: the same edge twice, in two vertex orders; a vertex listed twice
    refused(() => tda.persistence({ vertices: Int32Array.of(0, 1, 0, 1, 1, 0), offsets: Uint32Array.of(0, 1, 2, 4, 6), filtrations: Float64Array.of(0, 0, 1, 1) }),
      { name: 'RangeError', message: /same simplex/ }, 'duplicate');
    refused(() => tda.persistence({ vertices: Int32Array.of(0, 1, 0, 0, 1), offsets: Uint32Array.of(0, 1, 2, 5), filtrations: Float64Array.of(0, 0, 1) }),
      { name: 'RangeError', message: /twice/ }, 'repeated vertex');
    // P3: a missing face, named
    const m4 = refused(() => tda.persistence({ vertices: Int32Array.of(0, 1, 2, 0, 1, 2), offsets: Uint32Array.of(0, 1, 2, 3, 6), filtrations: Float64Array.of(0, 0, 0, 1) }),
      { name: 'RangeError', message: /not closed/ }, 'missing edges');
    assert.match(m4, /\[?2, 1, 0\]?|0, 1, 2|2,1,0/, 'the simplex is named');
    // P4: a face above a coface, named with both values
    const m5 = refused(() => tda.persistence({ vertices: Int32Array.of(0, 1, 1, 0), offsets: Uint32Array.of(0, 1, 2, 4), filtrations: Float64Array.of(0, 2, 1) }),
      { name: 'RangeError', message: /not monotone/ }, 'inversion');
    assert.match(m5, /2/, 'the values are named');
    // P5: an empty simplex
    refused(() => tda.persistence({ vertices: Int32Array.of(0, 1, 0, 1), offsets: Uint32Array.of(0, 0, 1, 2, 4), filtrations: Float64Array.of(0, 0, 0, 1) }),
      { name: 'RangeError', message: /empty/ }, 'empty simplex');
    // P7: NaN
    refused(() => tda.persistence({ ...edge, filtrations: Float64Array.of(0, NaN, 1) }), { name: 'RangeError', message: 'invalid input: the value of simplex 1 is NaN' }, 'NaN');
    // P8: the empty complex has an empty diagram (the flat API refused it); fields
    const empty = { vertices: new Int32Array(0), offsets: Uint32Array.of(0), filtrations: new Float64Array(0) };
    assert.deepEqual(tda.persistence(empty).pairs, []);
    for (const p of [4, 2.5, 1, 0, -3, NaN, 2147483659, 2147483646]) refused(() => tda.persistence(edge, { coeff: p }), { name: 'RangeError', message: COEFF_MESSAGE }, `field ${p}`);
    // 46349, refused below the old limit 46337, and 2^31 - 1 are fields now
    for (const p of [46349, MAX_COEFF]) assert.deepEqual(tda.persistence(edge, { coeff: p }).pairs, tda.persistence(edge).pairs, `field ${p}`);
    // B3
    assert.deepEqual(Array.from(tda.bettiNumbers(tda.persistence(empty), 1)), []);
    refused(() => tda.bettiNumbers(tda.persistence(edge), NaN), { name: 'RangeError', message: 't must not be NaN' }, 'NaN Betti value');
    assert.deepEqual(tda.bettiCurve(tda.persistence(edge), []), [new Uint32Array(0), new Uint32Array(0)], 'empty grid: empty curves');
    assert.deepEqual(tda.bettiCurve(tda.persistence(empty), [1]), [], 'the empty complex has no curve');
    refused(() => tda.bettiCurve(tda.persistence(edge), [0, NaN]), { name: 'RangeError', message: 'grid[1] must not be NaN' }, 'NaN grid');
  });

  // ---- Builders: complex, two calls, xPersistence ------------------------------------------
  const FORMS = {
    rips: (a) => ({ points: cloud(a[0], a[1]), opts: { maxEdgeLength: a[2], maxSimplexDim: a[3] }, complex: tda.ripsComplex, scale: 'edgeLength',
      rips: { maxDim: a[3] - 1, maxEdgeLength: a[2] } }),
    cech: (a) => ({ points: cloud(a[0], a[1]), opts: { maxRadius: a[2], maxSimplexDim: a[3] }, complex: tda.cechComplex, scale: 'radius',
      fused: tda.cechPersistence, fusedComplex: tda.delaunayCechComplex }),
    ellipsoidRips: (a) => ({ points: cloud(a[0], a[1]), opts: { neighbors: a[2], axes: a[3], maxSimplexDim: a[4], maxEdgeLength: a[5] },
      complex: tda.ellipsoidRipsComplex, fused: tda.ellipsoidRipsPersistence, scale: 'edgeLength' }),
    // values are the radius now, half the recorded 2·radius; the cutoff maxRadius = maxFiltration / 2
    ellipsoidCech: (a) => ({ points: cloud(a[0], a[1]), opts: { neighbors: a[2], axes: a[3], maxSimplexDim: a[4], maxRadius: a[5] / 2 },
      complex: tda.ellipsoidCechComplex, fused: tda.ellipsoidCechPersistence, scale: 'radius', factor: 2 }),
    wing: (a) => ({ points: cloud(a[0], 2), opts: { q: a[1], theta: a[2], normals: a[3], maxSimplexDim: a[4], maxEpsilon: a[5] },
      complex: tda.wingComplex, fused: tda.wingPersistence, scale: 'epsilon' }),
    box: (a) => ({ points: cloud(a[0], a[1]), opts: { stepSize: a[2], growth: a[3], maxSteps: a[4], maxSimplexDim: a[5], boxes: a[6] },
      complex: tda.boxFiltration, fused: tda.boxFiltrationPersistence, scale: 'growthRadius' }),
    kfold: (a) => ({ points: cloud(a[0], 3), opts: { k: a[1], ...(a[2] === undefined ? {} : { maxSquaredRadius: a[2] }), maxSimplexDim: a[3] },
      complex: tda.kFoldCoverComplex, fused: tda.kFoldCoverPersistence, scale: 'squaredRadius' }),
    alpha: (a) => ({ points: cloud(a[0].flatMap((q) => [q.x, q.y, q.z]), 3), opts: { weights: a[0].map((q) => q.weight) },
      complex: tda.alphaComplex, fused: tda.alphaPersistence, scale: 'squaredRadius' }),
    witness: (a) => ({ points: cloud(a[0], a[1]), opts: { landmarks: a[2], maxSquaredRelaxation: a[3], maxSimplexDim: a[4] },
      complex: tda.witnessComplex, scale: 'squaredRelaxation' }),
  };
  /**
   * Čech, changed on purpose after the recording by feat/delaunay-cech
   * (merged): a coface takes the enclosing ball of any facet whose ball
   * contains the vertex it omits (GUDHI's MEB rule), so a ball shared by a
   * facet and a coface has one radius instead of two roundings of it (values
   * moved by at most 6.6e-16 relatively, the simplices unchanged), and the
   * Pipeline and Handle compute on the Delaunay–Čech complex for points in
   * dimension 1 to 3. Checked against the recording, as
   * test/engine_routing.test.mjs checks the same recording: the simplices per
   * dimension and the H0 diagram (edges are valued as before). Checked
   * instead of the rest: the strict path refuses the complex exactly when it
   * still has a face above a coface; the Pipeline (0.3: cechPersistence)
   * gives the full complex's diagram (closed as insert_simplex_and_subfaces
   * closed it) in every dimension below maxSimplexDimension, and nothing at
   * or above the point dimension; with complex: true it returns the
   * Delaunay–Čech complex, in the documented order, whose two-call diagram
   * it is (the same arrays). The Handle legs are gone with the handles.
   */
  function checkCechCase(c, rec, form) {
    const flat = form.complex(form.points, form.opts);
    assertTypedComplex(flat, c.name, 'radius');
    assert.deepEqual(countsByDimension(flat), rec.counts, `${c.name}: simplex counts per dimension`);
    const { missing, inversions } = closureAndMonotonicity(flat);
    assert.equal(missing, 0, `${c.name}: closed`);
    const dim = form.points.d;
    const k = form.opts.maxSimplexDim;
    const below = (pairs) => sortTriples(triples(pairs).filter(([d]) => d < k));
    const closed = closeLikeGudhi(tda.materialize(flat));
    const delaunay = form.fusedComplex(form.points, form.opts);
    assertTypedComplex(delaunay, `${c.name}: delaunayCechComplex`, 'radius');
    assertDocumentedOrder(delaunay, `${c.name}: delaunayCechComplex`);
    for (const p of withMaxCoeff(Object.keys(rec.fields))) {
      const r = rec.fields[recordedField(p)];
      const twoCall = triplets(tda.persistence(closed, { coeff: p }));
      if (inversions > 0) {
        const message = refused(() => tda.persistence(flat, { coeff: p }), { name: 'RangeError', message: /not monotone/ }, `${c.name} Z/${p}`);
        if (p === 2) report.nowRefused.push(`persistence(${c.name}): ${message}`);
      } else {
        assert.equal(diagramSummary(triplets(tda.persistence(flat, { coeff: p }))).multiset, diagramSummary(twoCall).multiset, `${c.name} Z/${p}: as given`);
      }
      assert.deepEqual(diagramSummary(twoCall).byDim['0'], r.twoCall.byDim['0'], `${c.name} Z/${p}: H0 as recorded`);
      report.checks.diagrams++;
      const fused = form.fused(form.points, { ...form.opts, coeff: p });
      assert.equal('complex' in fused, false, `${c.name}: no complex without complex: true`);
      assertDiagramShape(fused, k, 'radius', p, `${c.name} Z/${p}: cechPersistence`);
      const pipe = triplets(fused);
      assert.deepEqual(below(pipe), below(twoCall), `${c.name} Z/${p}: cechPersistence below dimension ${k}`);
      assert.ok(triples(pipe).every(([d]) => d < dim), `${c.name} Z/${p}: cechPersistence has a class in dimension >= ${dim}`);
      const withComplex = form.fused(form.points, { ...form.opts, coeff: p, complex: true });
      assert.deepEqual(withComplex.pairs, fused.pairs);
      assert.deepEqual(withComplex.complex, delaunay, `${c.name}: complex: true = delaunayCechComplex`);
      assert.deepEqual(tda.persistence(delaunay, { coeff: p }).pairs, fused.pairs, `${c.name} Z/${p}: cechPersistence = persistence(delaunayCechComplex)`);
    }
  }

  for (const c of builderCases()) {
    test(`builder ${c.name}: complex, two calls, xPersistence`, () => {
      const rec = oracle.builders[c.name];
      const form = FORMS[c.builder](c.args);
      if (c.builder === 'cech') {
        checkCechCase(c, rec, form);
        return;
      }
      const flat = form.complex(form.points, form.opts);
      // Every builder returns typed arrays, in the documented order.
      assertTypedComplex(flat, c.name, form.scale);
      const recordedScale = onRecordedScale(flat, form.factor);
      assertSameComplexSet(recordedScale, rec, c.name);
      assertDocumentedOrder(flat, c.name);
      for (const p of withMaxCoeff(Object.keys(rec.fields))) {
        const r = rec.fields[recordedField(p)];
        const twoCall = tda.persistence(flat, { coeff: p });
        assertDiagramShape(twoCall, topDimension(flat), form.scale, p, `${c.name} Z/${p} two calls`);
        assertSameDiagram(pairsOnRecordedScale(twoCall, form.factor), r.twoCall, `${c.name} Z/${p} two calls`);
        if (form.rips) {
          // H1: no fused Rips builder call; ripsPersistence on the dimensions it reports.
          const D = tda.ripsPersistence(form.points, { ...form.rips, coeff: p });
          assertDiagramShape(D, form.rips.maxDim, 'edgeLength', p, `${c.name} Z/${p}: ripsPersistence`);
          assert.deepEqual(diagramSummary(triplets(D)).byDim, restrictByDim(r.pipeline.byDim, form.rips.maxDim), `${c.name} Z/${p}: ripsPersistence`);
          report.checks.diagrams++;
          continue;
        }
        if (!form.fused) continue;
        const fused = form.fused(form.points, { ...form.opts, coeff: p });
        assert.equal('complex' in fused, false, `${c.name}: no complex without complex: true`);
        assertSameDiagram(pairsOnRecordedScale(fused, form.factor), r.pipeline, `${c.name} Z/${p} xPersistence`);
        // H1: the same arrays as the two calls, order included
        assert.deepEqual(fused.pairs, twoCall.pairs, `${c.name} Z/${p}: xPersistence = two calls, same order`);
        // H3: complex: true returns the builder's result, every field
        const withComplex = form.fused(form.points, { ...form.opts, coeff: p, complex: true });
        assert.deepEqual(withComplex.complex, flat, `${c.name}: complex: true = the builder's result`);
        assert.deepEqual(withComplex.pairs, fused.pairs);
      }
      checkBetti(recordedScale, Array.from(recordedScale.filtrations), rec.betti, c.name);
    });
  }

  // ---- Weighted alpha -------------------------------------------------------------------------
  test('weighted alpha: alphaComplex gives the old Flat arrays (re-sorted into their order), in the documented order', () => {
    for (const c of alphaCases()) {
      const rec = oracle.alpha[c.name];
      if (rec.nondeterministic) continue;
      const points = cloud(c.points.flatMap((q) => [q.x, q.y, q.z]), 3);
      const weights = c.points.map((q) => q.weight);
      const opts = { weights, ...(c.maxSquaredRadius === undefined ? {} : { maxSquaredRadius: c.maxSquaredRadius }) };
      if (rec.error) {
        refused(() => tda.alphaComplex(points, opts), { name: 'Error', message: rec.error.replace(/^Alpha complex computation failed: /, '') }, c.name);
        continue;
      }
      const flat = tda.alphaComplex(points, opts);
      assertTypedComplex(flat, c.name, 'squaredRadius');
      assert.equal(flat.filtrations.length, rec.count, `${c.name}: simplices`);
      assert.equal(complexDigest(simplexTreeOrder(flat)), rec.ordered, `${c.name}: alpha arrays (in the simplex tree's order)`);
      assertDocumentedOrder(flat, c.name);
      assertSameArrays(tda.alphaComplex(points, { ...opts, weights: Float64Array.from(weights) }), flat, `${c.name}: weights as a Float64Array`);
    }
  });

  // ---- API shape -------------------------------------------------------------------------------
  test('materialize() rebuilds the objects; flatten() is its inverse', () => {
    const flat = tda.ripsComplex(cloud([0, 0, 1, 0, 0, 1], 2), { maxEdgeLength: 2, maxSimplexDim: 2 });
    const simplices = tda.materialize(flat);
    assert.deepEqual(simplices.map((s) => s.vertices.length), Array.from({ length: flat.filtrations.length }, (_, i) => flat.offsets[i + 1] - flat.offsets[i]));
    for (let i = 0; i < simplices.length; i++) {
      assert.deepEqual(simplices[i].vertices, Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])));
      assert.equal(simplices[i].filtration, flat.filtrations[i]);
    }
    assertSameArrays(tda.flatten(simplices), flat, 'flatten(materialize(x)) = x');
    assert.equal(tda.flatten(simplices).scale, 'value');
    assert.deepEqual(tda.flatten(simplices, flat.scale), flat, 'flatten(materialize(x), x.scale) = x');
    // flatten() refuses what an Int32Array would silently truncate or wrap.
    refused(() => tda.flatten([{ vertices: [0], filtration: 0 }, { vertices: [1.5], filtration: 0 }]), { name: 'RangeError', message: /integer/ }, 'flatten: fractional id');
    refused(() => tda.flatten([{ vertices: [2 ** 31], filtration: 0 }]), { name: 'RangeError', message: /integer/ }, 'flatten: id beyond 32 bits');
    refused(() => tda.flatten([{ vertices: [0], filtration: 'x' }]), { name: 'TypeError', message: /number/ }, 'flatten: value not a number');
    // materialize(pairs) is removed: a diagram already lists the pairs of H_k in pairs[k]
    refused(() => tda.materialize(tda.persistence(flat)), { name: 'TypeError', message: /^materialize takes a complex, volume-optimal cycles or Rips representatives/ }, 'materialize(diagram)');
  });

  test('the merged Flat twins and computePersistenceFlat are gone', () => {
    for (const name of [
      'computeRipsComplexFlat', 'computeWeightedAlphaComplexFlat', 'computeKFoldCoverComplexFlat',
      'computeEllipsoidRipsComplexFlat', 'computeWingComplexFlat', 'computeBoxFiltrationFlat', 'computePersistenceFlat',
      // merged by the integration (the Čech builders were another branch's)
      'computeCechComplexFlat', 'computeDelaunayCechComplexFlat', 'computeEllipsoidCechComplexFlat',
    ]) {
      assert.equal(tda[name], undefined, `${name} is gone`);
    }
  });

  test('distances and representations take number[] pairs as they take Float64Array pairs', () => {
    const flat = tda.ripsComplex(cloud(Array.from({ length: 80 }, (_, i) => ((i * 0.6180339887) % 1)), 2), { maxEdgeLength: 0.5, maxSimplexDim: 2 });
    const a = tda.persistence(flat);
    const b = tda.persistence(tda.ripsComplex(cloud(Array.from({ length: 80 }, (_, i) => ((i * 0.41421356) % 1)), 2), { maxEdgeLength: 0.5, maxSimplexDim: 2 }));
    for (const k of [0, 1]) {
      const A = Array.from(a.pairs[k]), B = Array.from(b.pairs[k]);
      assert.deepEqual(tda.diagramBottleneck(a.pairs[k], b.pairs[k]), tda.diagramBottleneck(A, B), `H${k} bottleneck`);
      assert.deepEqual(tda.diagramWasserstein(a.pairs[k], b.pairs[k], { order: 2 }), tda.diagramWasserstein(A, B, { order: 2 }), `H${k} W_2`);
      assert.deepEqual(tda.diagramWasserstein(a.pairs[k], b.pairs[k], { order: 1 }), tda.diagramWasserstein(A, B, { order: 1 }), `H${k} W_1`);
    }
    // Every finite pair in one array, as the old check passed them
    const finite = Float64Array.from(a.pairs.flatMap((p) => Array.from(p)).filter((_, i, all) => Number.isFinite(all[i - (i % 2) + 1])));
    assert.ok(finite.length > 0 && finite.every(Number.isFinite), 'finite pairs');
    assert.deepEqual(tda.persistenceLandscape(finite, { grid: [0.1, 0.2, 0.3] }), tda.persistenceLandscape(Array.from(finite), { grid: Float64Array.of(0.1, 0.2, 0.3) }));
    assert.deepEqual(tda.persistenceImage(finite, { resolution: 5, sigma: 0.1, weightPower: 1 }), tda.persistenceImage(Array.from(finite), { resolution: 5, bounds: 'auto', sigma: 0.1, weightPower: 1 }));
    refused(() => tda.diagramBottleneck(Float64Array.of(1, 0.5, 2), b.pairs[1]), { name: 'RangeError', message: /^D: expected length/ }, 'pairs of an odd length');
  });

  test('persistence functions return per-dimension Float64Array pairs', () => {
    const pts = cloud(Array.from({ length: 60 }, (_, i) => ((i * 0.7548776662) % 1)), 2);
    assertDiagramShape(tda.ripsPersistence(pts), 1, 'edgeLength', 2, 'ripsPersistence');
    assertDiagramShape(tda.ripsPersistence({ distances: Float64Array.of(0, 1, 1, 0) }), 1, 'edgeLength', 2, 'ripsPersistence (matrix)');
    assertDiagramShape(tda.cubicalPersistence({ values: Float64Array.of(0, 1, 2, 3, 4, 5, 6, 7, 8), shape: [3, 3] }), 2, 'value', 2, 'cubicalPersistence');
    assertDiagramShape(tda.cubicalPersistence({ values: Float64Array.of(0, 1, 2, 3), shape: [2, 2] }), 2, 'value', 2, 'cubicalPersistence 2x2');
    assertDiagramShape(tda.cubicalPersistence({ values: Float64Array.of(0, 1, 2, 3), shape: [2, 2] }, { construction: 'V' }), 2, 'value', 2, 'cubicalPersistence V');
    // The old Rips Pipeline was persistence(ripsComplex); ripsPersistence has
    // the same multiset on the dimensions it reports.
    const D = tda.persistence(tda.ripsComplex(pts, { maxEdgeLength: 0.5, maxSimplexDim: 2 }));
    assertDiagramShape(D, 2, 'edgeLength', 2, 'persistence(ripsComplex)');
    const R = tda.ripsPersistence(pts, { maxDim: 1, maxEdgeLength: 0.5 });
    assert.deepEqual(diagramSummary(triplets(R)).byDim, restrictByDim(diagramSummary(triplets(D)).byDim, 1));
  });

  /**
   * B1 at t = +Infinity, apart: the recording (the object API's
   * computeBettiNumbers) has the Betti numbers of the whole complex there,
   * one per essential class, and so does bettiNumbers, which counts an
   * essential class at every t >= birth, t = +Infinity included. Last: it
   * runs after the tests that collect the cases.
   */
  test('Betti numbers at t = +Infinity: the whole complex (as recorded and documented)', () => {
    assert.ok(bettiAtInfinity.length > 0, 'no case collected');
    for (const [flat, p, want, what] of bettiAtInfinity) {
      assertBettiPadded(tda.bettiNumbers(tda.persistence(flat, { coeff: p }), Infinity), want, `${what}: Betti numbers at Infinity`);
    }
  });
});
