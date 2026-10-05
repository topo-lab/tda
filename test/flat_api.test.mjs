/**
 * The flat API, end to end through the public API, against the oracle recorded
 * from the object API BEFORE it (test/fixtures/flat_api/oracle.json, written
 * by record.mjs from a build of feat/engine-routing at 3580c3c8; inputs from
 * inputs.mjs).
 *
 * What changed, and what "the same" means here:
 *   computeRipsComplex(+FromDistanceMatrix), computeRipsPipeline,
 *       buildRipsComplexHandle  a flag-complex builder in the Rust core
 *       (clique enumeration over a sorted neighbour graph) instead of GUDHI's
 *       Rips_complex + simplex tree. Same SET of (vertex ids, value bits); the
 *       order is the documented one (value, dimension, colex), not GUDHI's.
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
 *       reduced by src/geom/twist_persistence.hpp: no simplex tree. Same
 *       diagram (multiset, every bit) as the old path on the same complex;
 *       the old implicit closure is gone (closed input is required).
 *   Every builder returns typed arrays; every persistence method returns
 *   Float64Array pairs; materialize() rebuilds the old objects.
 *
 * FAILURE LIST, written before the code. "how" names the check.
 * Rips complex builder
 *  R1  a simplex missing or extra against GUDHI's Rips_complex + expansion
 *      (caps 0 to 40, ties, duplicates, thresholds, 1D to 6D) .... set digests
 *  R2  a value off by one bit (distance summed in another order or with the
 *      operands swapped, the max over edges wrong) ............ set digests
 *  R3  not the documented order: values non-decreasing; equal values by
 *      dimension; equal (value, dimension) by colex order of the vertex ids
 *      (largest vertex first); the vertices of a simplex decreasing .. checked
 *      on every output
 *  R4  threshold: d <= t kept (equality included), +Infinity keeps every
 *      pair; 0, negative and NaN refused (NaN used to give vertices only) .. digests, errors
 *  R5  distance matrix: strict lower triangle read; a +Infinity entry is an
 *      edge valued +Infinity under the +Infinity threshold (GUDHI); zeros;
 *      negative entries now refused (GUDHI took them: the edge came before
 *      its vertices) ....................................... digests, errors
 *  R6  isolated vertices kept; a single point now accepted ...... digests
 *  R7  Float64Array input = plain array input, bit for bit ...... arrays equal
 *  R8  a complex too large for memory refused with a message, not a crash .. error
 *  R9  a fractional simplex-dimension cap refused (embind truncated it) .. error
 * Cubical complex builder
 *  C1  cells, values and order identical to GUDHI's bitmap (value,
 *      dimension, position) in 1D to 5D, ties, plateaus, signed zeros .... ordered digests
 *  C2  dimensions[i] is the number of odd bitmap coordinates of cells[i] .. checked
 *  C3  the 2D and 3D conveniences = the general builder; typed input =
 *      plain input ............................................ arrays equal
 *  C4  invalid grids refused with the old messages ............. errors
 * Persistence of an explicit flat complex
 *  P1  the old diagram (multiset, every bit) on every closed monotone
 *      complex: the builders' outputs, the simplex lists closed by hand,
 *      larger Rips complexes; fields 2 to 46337 ................ byDim digests
 *  P2  the pair order is a function of the complex, not of how it is
 *      listed: shuffled simplices and shuffled vertex lists give the same
 *      Float64Array ............................................ arrays equal
 *  P3  a missing face refused, naming the simplex and the face ... errors
 *  P4  a face valued above a coface refused, naming both; the Čech
 *      builder's one-ulp inversions included where it still has them
 *      (feat/delaunay-cech, merged, changed its values; see checkCechCase)
 *      ......................................................... errors, digests
 *  P5  duplicate simplices, a repeated vertex, an empty simplex refused .. errors
 *  P6  malformed CSR (offsets length, start, end, decreasing) refused .. errors
 *  P7  NaN refused; +/-Infinity, -0, negative and large vertex ids accepted .. digests, errors
 *  P8  invalid fields refused with the old messages; empty complex refused .. errors
 *  P9  torsion: RP^2 over Z/2 and Z/3 .......................... digests
 * Betti numbers and curve (one persistence computation each)
 *  B1  numbers at every distinct value, below and above = old (birth == t
 *      counts, death == t does not); length = top dimension of the
 *      subcomplex + 1 ........................................... values
 *  B2  curves on scrambled grids = old, one curve per dimension ... values
 *  B3  empty complex, empty grid, NaN refused as before .......... errors
 * Pipelines and handles
 *  H1  Pipeline pairs = computePersistence(builder output) for the builders
 *      in the documented order (same Float64Array), the old multiset for all .. arrays, digests
 *  H2  Handle persistence = Pipeline; Handle simplices = builder output;
 *      every handle freed ........................................ arrays, count
 *  H3  { withSimplices: true } complex = builder output ......... arrays equal
 * Weighted alpha
 *  A1  computeWeightedAlphaComplex = the old Flat arrays, order included;
 *      Float64Array [x, y, z, w]* input = Point3D[] input ........ ordered digests
 * API shape
 *  S1  builders return typed arrays, persistence returns Float64Array;
 *      materialize() rebuilds the old objects; flatten() turns a Simplex[]
 *      back into a complex ......................................... deep equal
 *  S2  the merged *Flat twins and computePersistenceFlat are gone ... typeof
 *  S3  distances and representations take Float64Array pairs and give the
 *      numbers they give for PersistencePair[] ................. values
 *
 * Each run writes a report (path printed at the end) with what it compared.
 */
import { after, before, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology, materialize, flatten } from '../dist/persistent_cohomology.js';
import {
  ripsComplexCases, ripsComplexErrorCases, ripsMatrixComplexCases, ripsMatrixComplexErrorCases,
  cubicalComplexCases, cubicalComplexErrorCases, simplexListCases, builderCases, largeComplexCases,
  bettiValues, bettiGrid, MAX_PRIME,
} from './fixtures/flat_api/inputs.mjs';
import { oracleCases as alphaCases } from './fixtures/alpha_oracle/inputs.mjs';
import {
  setDigest, countsByDimension, setListing, cellsDigest, simplicesToFlat, pairsToFlat,
  diagramSummary, complexDigest, bitsOf, closeLikeGudhi, closureAndMonotonicity, triples, sortTriples,
} from './fixtures/flat_api/digest.mjs';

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

/** Message of a throw (assert.throws with a regex, keeping the message for the report). */
function refused(run, pattern, what) {
  let message = null;
  try {
    run();
  } catch (error) {
    message = error instanceof Error ? error.message : String(error);
  }
  assert.ok(message !== null, `${what}: expected a refusal`);
  if (pattern) assert.match(message, pattern, `${what}: ${message}`);
  report.checks.refusals++;
  return message;
}

/**
 * R3: the documented order. Values non-decreasing (-0 equal to +0); equal
 * values by dimension; equal (value, dimension) by colex order of the vertex
 * ids, i.e. lexicographic order of the decreasing vertex lists; within a
 * simplex the vertices strictly decreasing.
 */
function assertDocumentedOrder(flat, what) {
  const { vertices, offsets, filtrations } = flat;
  const n = filtrations.length;
  for (let i = 0; i < n; i++) {
    const a = offsets[i], b = offsets[i + 1];
    for (let j = a + 1; j < b; j++) {
      if (!(vertices[j - 1] > vertices[j])) assert.fail(`${what}: simplex ${i} vertices not decreasing`);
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
    if (cmp >= 0) assert.fail(`${what}: simplices ${i - 1} and ${i} not in colex order`);
  }
  report.checks.orderChecks++;
}

/** Faces before cofaces and values non-decreasing (any valid filtration order). */
function assertFiltrationOrder(flat, what) {
  const seen = new Map();
  const n = flat.filtrations.length;
  for (let i = 0; i < n; i++) {
    const ids = Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])).sort((x, y) => x - y);
    if (i > 0) assert.ok(!(flat.filtrations[i] < flat.filtrations[i - 1]), `${what}: values decrease at ${i}`);
    if (ids.length > 1) {
      for (let skip = 0; skip < ids.length; skip++) {
        const face = ids.filter((_, j) => j !== skip).join(',');
        assert.ok(seen.has(face), `${what}: face ${face} of simplex ${i} not listed before it`);
      }
    }
    seen.set(ids.join(','), i);
  }
  report.checks.orderChecks++;
}

function assertTypedComplex(flat, what) {
  assert.ok(flat.vertices instanceof Int32Array, `${what}: vertices is an Int32Array`);
  assert.ok(flat.offsets instanceof Uint32Array, `${what}: offsets is a Uint32Array`);
  assert.ok(flat.filtrations instanceof Float64Array, `${what}: filtrations is a Float64Array`);
  assert.equal(flat.offsets.length, flat.filtrations.length + 1, `${what}: offsets length`);
  assert.equal(flat.offsets[0], 0);
  assert.equal(flat.offsets[flat.offsets.length - 1], flat.vertices.length);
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

/** The diagram's per-dimension multisets (every bit) must equal the recorded ones. */
function assertSameDiagram(pairs, recorded, what) {
  assert.ok(pairs instanceof Float64Array, `${what}: pairs is a Float64Array`);
  assert.equal(pairs.length % 3, 0);
  const got = diagramSummary(pairs);
  if (recorded.pairs) assert.deepEqual(diagramSummary(pairs, { full: true }).pairs, recorded.pairs, `${what}: pairs`);
  assert.deepEqual(got.byDim, recorded.byDim, `${what}: diagram differs from the recorded one`);
  assert.equal(got.multiset, recorded.multiset, `${what}: multiset`);
  report.checks.diagrams++;
}

/** Pairs grouped by dimension, in increasing dimension (the documented grouping). */
function assertGroupedByDimension(pairs, what) {
  for (let i = 3; i < pairs.length; i += 3) assert.ok(pairs[i] >= pairs[i - 3], `${what}: pairs not grouped by dimension`);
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
 * twice), then repeated simplices, then missing faces and inversions.
 */
function expectedRefusal(simplices) {
  if (simplices.length === 0) return /empty/;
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

let g;

before(async () => {
  g = new GudhiPersistentCohomology();
  await g.initialize();
});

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
      const typedPoints = Float64Array.from(c.points);
      for (const t of c.thresholds) {
        for (const k of c.ks) {
          const key = `t=${tk(t)},k=${k}`;
          const rec = recorded.runs[key];
          const what = `${c.name} ${key}`;
          if (rec.error) {
            if (c.name === 'single_point') {
              // R6: now accepted: the one vertex at 0.
              const flat = g.computeRipsComplex(c.points, c.dim, t, k);
              assert.deepEqual(Array.from(flat.vertices), [0]);
              assert.deepEqual(Array.from(flat.filtrations), [0]);
              report.nowAccepted.push(`computeRipsComplex ${what} (old: ${rec.error})`);
            } else {
              refused(() => g.computeRipsComplex(c.points, c.dim, t, k), null, what);
            }
            continue;
          }
          const flat = g.computeRipsComplex(c.points, c.dim, t, k);
          assertTypedComplex(flat, what);
          assertSameComplexSet(flat, rec, what);
          assertDocumentedOrder(flat, what);
          assertSameArrays(g.computeRipsComplex(typedPoints, c.dim, t, k), flat, `${what}: Float64Array input`);
          report.checks.ripsComplexes++;
        }
      }
    });
  }

  test('Rips complex: refusals, and what changed', () => {
    for (const e of ripsComplexErrorCases()) {
      const old = oracle.ripsComplexErrors[e.name];
      const message = refused(() => g.computeRipsComplex(e.points, e.dim, e.threshold, e.k), null, e.name);
      if (old === null) report.nowRefused.push(`computeRipsComplex ${e.name}: ${message}`);
    }
    // R9 and R4: the two inputs the old engine took without a word.
    refused(() => g.computeRipsComplex([0, 0, 1, 1], 2, NaN, 2), /threshold|edge length/i, 'NaN threshold');
    refused(() => g.computeRipsComplex([0, 0, 1, 1, 2, 2], 2, 5, 1.5), /integer/, 'fractional cap');
    // R8: a complex that cannot fit is refused, not a crash: the complete
    // 9-skeleton of 200 points has about 2.4e16 simplices.
    const pts = Array.from({ length: 400 }, (_, i) => (i * 0.618) % 1);
    refused(() => g.computeRipsComplex(pts, 2, Infinity, 9), /too large/, 'too large');
    // the module is still usable afterwards
    assert.equal(g.computeRipsComplex([0, 0, 1, 0], 2, 2, 1).filtrations.length, 3);
  });

  for (const c of ripsMatrixComplexCases()) {
    test(`Rips complex from a distance matrix ${c.name}`, () => {
      const recorded = oracle.ripsMatrixComplex[c.name];
      const typed = Float64Array.from(c.matrix);
      for (const t of c.thresholds) {
        for (const k of c.ks) {
          const key = `t=${tk(t)},k=${k}`;
          const rec = recorded.runs[key];
          const what = `${c.name} ${key}`;
          if (rec.error) {
            refused(() => g.computeRipsComplexFromDistanceMatrix(c.matrix, c.n, t, k), null, what);
            continue;
          }
          const flat = g.computeRipsComplexFromDistanceMatrix(c.matrix, c.n, t, k);
          assertTypedComplex(flat, what);
          assertSameComplexSet(flat, rec, what);
          assertDocumentedOrder(flat, what);
          assertSameArrays(g.computeRipsComplexFromDistanceMatrix(typed, c.n, t, k), flat, `${what}: Float64Array input`);
          report.checks.matrixComplexes++;
        }
      }
    });
  }

  test('Rips complex from a distance matrix: refusals, and what changed', () => {
    for (const e of ripsMatrixComplexErrorCases()) {
      const old = oracle.ripsMatrixComplexErrors[e.name];
      if (e.name === 'one_point') {
        // R6: a 1 x 1 matrix is one vertex now.
        const flat = g.computeRipsComplexFromDistanceMatrix(e.matrix, e.n, Infinity, 2);
        assert.deepEqual(Array.from(flat.vertices), [0]);
        report.nowAccepted.push(`computeRipsComplexFromDistanceMatrix one_point (old: ${old})`);
        continue;
      }
      if (e.name === 'negative_entry_upper_only') {
        // Only the strict lower triangle is read, so a negative upper entry is ignored, as before.
        const flat = g.computeRipsComplexFromDistanceMatrix(e.matrix, e.n, Infinity, 2);
        assert.deepEqual(Array.from(flat.filtrations), [0, 0, 2]);
        continue;
      }
      const message = refused(() => g.computeRipsComplexFromDistanceMatrix(e.matrix, e.n, Infinity, 2), null, e.name);
      if (old === null) report.nowRefused.push(`computeRipsComplexFromDistanceMatrix ${e.name}: ${message}`);
    }
    refused(() => g.computeRipsComplexFromDistanceMatrix([0, -1, -1, 0], 2, Infinity, 2), /negative/, 'negative entry');
  });

  // ---- Cubical complexes -----------------------------------------------------------------
  for (const c of cubicalComplexCases()) {
    test(`cubical complex ${c.name} (${c.dims.join('x')}): GUDHI's cells, values and order`, () => {
      const rec = oracle.cubicalComplex[c.name];
      const cc = g.computeCubicalComplex(c.dims, c.data);
      assert.ok(cc.cells instanceof Uint32Array && cc.dimensions instanceof Uint8Array && cc.filtrations instanceof Float64Array);
      assert.deepEqual(cc.shape, c.dims);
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
        if (odd !== cc.dimensions[i]) assert.fail(`${c.name}: cell ${cc.cells[i]} has dimension ${cc.dimensions[i]}, expected ${odd}`);
      }
      // C3
      const typed = g.computeCubicalComplex(c.dims, Float64Array.from(c.data));
      assert.deepEqual(Array.from(typed.cells), Array.from(cc.cells));
      if (c.dims.length === 2) {
        const two = g.computeCubicalComplex2D(c.data, c.dims[0], c.dims[1]);
        assert.deepEqual(Array.from(two.cells), Array.from(cc.cells));
        assert.deepEqual(Array.from(two.filtrations), Array.from(cc.filtrations));
      }
      if (c.dims.length === 3) {
        const three = g.computeCubicalComplex3D(c.data, c.dims[0], c.dims[1], c.dims[2]);
        assert.deepEqual(Array.from(three.cells), Array.from(cc.cells));
      }
      report.checks.cubicalComplexes++;
      report.cellsCompared += cc.cells.length;
    });
  }

  test('cubical complex: refusals keep their messages', () => {
    for (const e of cubicalComplexErrorCases()) {
      const old = oracle.cubicalComplexErrors[e.name];
      const message = refused(() => g.computeCubicalComplex(e.dims, e.data), null, e.name);
      assert.equal(message, old.general, `${e.name}: message`);
      if (old.twoD !== null) assert.equal(refused(() => g.computeCubicalComplex2D(e.data, e.dims[0], e.dims[1]), null, e.name), old.twoD);
    }
  });

  // ---- Persistence of explicit complexes ---------------------------------------------------
  for (const c of simplexListCases()) {
    test(`computePersistence ${c.name}: closed by hand = old implicit closure; raw list judged strictly`, () => {
      const rec = oracle.simplexLists[c.name];
      const closed = closeLikeGudhi(c.simplices);
      if (closed.filtrations.length === 0) {
        // Only empty simplices: the old path built an empty tree and returned
        // an empty diagram; an empty complex is refused, as an empty list was.
        const message = refused(() => g.computePersistence(closed, 2), /empty/, c.name);
        report.nowRefused.push(`computePersistence ${c.name} (old: ${rec.fields[2].count} pairs): ${message}`);
        return;
      }
      for (const p of c.fields) {
        const r = rec.fields[p];
        if (r.error) {
          refused(() => g.computePersistence(closed, p), null, `${c.name} Z/${p}`);
          continue;
        }
        const pairs = g.computePersistence(closed, p);
        assertSameDiagram(pairs, r, `${c.name} Z/${p} (closed by hand)`);
        assertGroupedByDimension(pairs, c.name);
        // P2: the order of the pairs depends on the complex only.
        assert.deepEqual(Array.from(g.computePersistence(shuffled(closed, 7 + p), p)), Array.from(pairs), `${c.name} Z/${p}: shuffled input`);
      }
      // P3-P7: the raw list is accepted only if it is a closed monotone complex.
      const raw = simplicesToFlat(c.simplices);
      const expected = expectedRefusal(c.simplices);
      if (expected === null) {
        if (rec.fields[2].error) refused(() => g.computePersistence(raw, 2), null, c.name);
        else assertSameDiagram(g.computePersistence(raw, 2), rec.fields[2], `${c.name} (raw)`);
      } else {
        const message = refused(() => g.computePersistence(raw, 2), expected, `${c.name} (raw)`);
        report.nowRefused.push(`computePersistence ${c.name}: ${message}`);
      }
    });
  }

  for (const c of simplexListCases()) {
    test(`Betti numbers and curve ${c.name}`, () => {
      const rec = oracle.simplexLists[c.name].betti;
      checkBetti(closeLikeGudhi(c.simplices), c.simplices.map((s) => s.filtration), rec, c.name);
    });
  }

  function checkBetti(flat, values, rec, what) {
    const ts = bettiValues(values);
    const grid = bettiGrid(values);
    assert.deepEqual(ts.map(bitsOf), rec.ts, `${what}: Betti values`);
    for (const [p, numbers] of Object.entries(rec.numbers)) {
      ts.forEach((t, i) => {
        const old = numbers[i];
        if (old.error) {
          refused(() => g.computeBettiNumbers(flat, t, Number(p)), null, `${what} betti t=${t}`);
          return;
        }
        const got = g.computeBettiNumbers(flat, t, Number(p));
        assert.ok(got instanceof Uint32Array, 'Betti numbers are a Uint32Array');
        assert.deepEqual(Array.from(got), old, `${what} Z/${p}: Betti numbers at ${t}`);
        report.checks.bettiNumbers++;
      });
      const oldCurve = rec.curve[p];
      if (flat.filtrations.length === 0) {
        // the old path returned one empty vector per grid value for a list of empty simplices
        const message = refused(() => g.computeBettiCurve(flat, grid, Number(p)), /empty/, `${what} curve`);
        report.nowRefused.push(`computeBettiCurve ${what}: ${message}`);
        continue;
      }
      if (oldCurve.error) {
        refused(() => g.computeBettiCurve(flat, grid, Number(p)), null, `${what} curve`);
        continue;
      }
      const curves = g.computeBettiCurve(flat, grid, Number(p));
      // One curve per dimension; the old result had one vector per grid value.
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
      const flat = g.computeRipsComplex(c.points, c.dim, c.threshold, c.k);
      assertSameComplexSet(flat, rec, c.name);
      for (const p of c.fields) {
        const pairs = g.computePersistence(flat, p);
        assertSameDiagram(pairs, rec.fields[p], `${c.name} Z/${p}`);
        assert.deepEqual(Array.from(g.computePersistence(shuffled(flat, p), p)), Array.from(pairs), `${c.name}: shuffled`);
      }
      checkBetti(flat, Array.from(flat.filtrations), rec.betti, c.name);
    });
  }

  test('computePersistence: malformed and non-filtration input is refused with a message', () => {
    const edge = { vertices: Int32Array.of(0, 1, 1, 0), offsets: Uint32Array.of(0, 1, 2, 4), filtrations: Float64Array.of(0, 0, 1) };
    assert.equal(g.computePersistence(edge, 2).length, 6);
    // P6: CSR shape
    refused(() => g.computePersistence({ ...edge, offsets: Uint32Array.of(0, 1, 2) }, 2), /offsets/, 'offsets too short');
    refused(() => g.computePersistence({ ...edge, offsets: Uint32Array.of(1, 1, 2, 4) }, 2), /offsets/, 'offsets start');
    refused(() => g.computePersistence({ ...edge, offsets: Uint32Array.of(0, 1, 2, 3) }, 2), /offsets/, 'offsets end');
    refused(() => g.computePersistence({ ...edge, offsets: Uint32Array.of(0, 2, 1, 4) }, 2), /offsets|empty/, 'offsets decreasing');
    // P3: a missing face, named
    // P5: the same edge twice, in two vertex orders
    refused(() => g.computePersistence({ vertices: Int32Array.of(0, 1, 0, 1, 1, 0), offsets: Uint32Array.of(0, 1, 2, 4, 6), filtrations: Float64Array.of(0, 0, 1, 1) }, 2), /same simplex/, 'duplicate');
    refused(() => g.computePersistence({ vertices: Int32Array.of(0, 1, 0, 0, 1), offsets: Uint32Array.of(0, 1, 2, 5), filtrations: Float64Array.of(0, 0, 1) }, 2), /twice/, 'repeated vertex');
    const m4 = refused(() => g.computePersistence({ vertices: Int32Array.of(0, 1, 2, 0, 1, 2), offsets: Uint32Array.of(0, 1, 2, 3, 6), filtrations: Float64Array.of(0, 0, 0, 1) }, 2), /not closed/, 'missing edges');
    assert.match(m4, /\[?2, 1, 0\]?|0, 1, 2|2,1,0/, 'the simplex is named');
    // P4: a face above a coface, named with both values
    const m5 = refused(() => g.computePersistence({ vertices: Int32Array.of(0, 1, 1, 0), offsets: Uint32Array.of(0, 1, 2, 4), filtrations: Float64Array.of(0, 2, 1) }, 2), /not monotone/, 'inversion');
    assert.match(m5, /2/, 'the values are named');
    // P7: NaN
    refused(() => g.computePersistence({ ...edge, filtrations: Float64Array.of(0, NaN, 1) }, 2), /NaN/, 'NaN');
    // P8: empty, fields
    refused(() => g.computePersistence({ vertices: new Int32Array(0), offsets: Uint32Array.of(0), filtrations: new Float64Array(0) }, 2), /empty/, 'empty complex');
    for (const p of [4, 2.5, 1, 0, -3, NaN, 46349]) refused(() => g.computePersistence(edge, p), /coeffField/, `field ${p}`);
    // B3
    assert.deepEqual(Array.from(g.computeBettiNumbers({ vertices: new Int32Array(0), offsets: Uint32Array.of(0), filtrations: new Float64Array(0) }, 1, 2)), []);
    refused(() => g.computeBettiNumbers(edge, NaN, 2), /NaN/, 'NaN Betti value');
    refused(() => g.computeBettiCurve(edge, [], 2), /at least one/, 'empty grid');
    refused(() => g.computeBettiCurve({ vertices: new Int32Array(0), offsets: Uint32Array.of(0), filtrations: new Float64Array(0) }, [1], 2), /empty/, 'empty complex curve');
    refused(() => g.computeBettiCurve(edge, [0, NaN], 2), /NaN/, 'NaN grid');
  });

  // ---- Builders: complex, two calls, Pipeline, Handle ------------------------------------------
  const FORMS = {
    rips: { arity: 4, build: 'computeRipsComplex', pipeline: 'computeRipsPipeline', handle: 'buildRipsComplexHandle', documentedOrder: true },
    cech: { arity: 4, build: 'computeCechComplex', pipeline: 'computeCechPipeline', handle: 'buildCechComplexHandle' },
    ellipsoidRips: { arity: 6, build: 'computeEllipsoidRipsComplex', pipeline: 'computeEllipsoidRipsPipeline', handle: 'buildEllipsoidRipsComplexHandle' },
    ellipsoidCech: { arity: 6, build: 'computeEllipsoidCechComplex', pipeline: 'computeEllipsoidCechPipeline', handle: 'buildEllipsoidCechComplexHandle' },
    wing: { arity: 6, build: 'computeWingComplex', pipeline: 'computeWingPipeline', handle: 'buildWingComplexHandle' },
    box: { arity: 7, build: 'computeBoxFiltration', pipeline: 'computeBoxFiltrationPipeline', handle: 'buildBoxFiltrationHandle' },
    kfold: { arity: 4, build: 'computeKFoldCoverComplex', pipeline: 'computeKFoldCoverPipeline', handle: 'buildKFoldCoverComplexHandle' },
    alpha: { arity: 2, build: 'computeWeightedAlphaComplex', pipeline: 'computeWeightedAlphaPipeline', handle: 'buildWeightedAlphaComplexHandle' },
    witness: { arity: 5, build: 'computeEuclideanWitnessComplex' },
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
   * still has a face above a coface; the Pipeline and Handle give the full
   * complex's diagram (closed as insert_simplex_and_subfaces closed it) in
   * every dimension below maxSimplexDimension, and nothing at or above the
   * point dimension; the Handle, the Pipeline and its complex agree.
   */
  function checkCechCase(c, rec, form, args) {
    const flat = g[form.build](...args);
    assertTypedComplex(flat, c.name);
    assert.deepEqual(countsByDimension(flat), rec.counts, `${c.name}: simplex counts per dimension`);
    const { missing, inversions } = closureAndMonotonicity(flat);
    assert.equal(missing, 0, `${c.name}: closed`);
    const [, dim, , k] = args;
    const below = (pairs) => sortTriples(triples(pairs).filter(([d]) => d < k));
    const closed = closeLikeGudhi(materialize(flat));
    for (const p of Object.keys(rec.fields).map(Number)) {
      const r = rec.fields[p];
      const twoCall = g.computePersistence(closed, p);
      if (inversions > 0) {
        const message = refused(() => g.computePersistence(flat, p), /not monotone/, `${c.name} Z/${p}`);
        if (p === 2) report.nowRefused.push(`computePersistence(${c.name}): ${message}`);
      } else {
        assert.equal(diagramSummary(g.computePersistence(flat, p)).multiset, diagramSummary(twoCall).multiset, `${c.name} Z/${p}: as given`);
      }
      assert.deepEqual(diagramSummary(twoCall).byDim['0'], r.twoCall.byDim['0'], `${c.name} Z/${p}: H0 as recorded`);
      report.checks.diagrams++;
      const pipe = g[form.pipeline](...args, p);
      assert.equal(pipe.complex, null);
      assert.deepEqual(below(pipe.pairs), below(twoCall), `${c.name} Z/${p}: Pipeline below dimension ${k}`);
      assert.ok(triples(pipe.pairs).every(([d]) => d < dim), `${c.name} Z/${p}: Pipeline has a class in dimension >= ${dim}`);
      const withSimplices = g[form.pipeline](...args, p, { withSimplices: true });
      assert.deepEqual(Array.from(withSimplices.pairs), Array.from(pipe.pairs));
      assertFiltrationOrder(withSimplices.complex, `${c.name}: Pipeline complex`);
      const handle = g[form.handle](...args);
      try {
        assert.equal(handle.numSimplices, withSimplices.complex.filtrations.length);
        assert.deepEqual(Array.from(handle.persistence(p)), Array.from(pipe.pairs), `${c.name} Z/${p}: Handle = Pipeline`);
        assertSameArrays(handle.simplices(), withSimplices.complex, `${c.name}: Handle simplices`);
      } finally {
        handle.dispose();
      }
    }
  }

  for (const c of builderCases()) {
    test(`builder ${c.name}: complex, two calls, Pipeline, Handle`, () => {
      const rec = oracle.builders[c.name];
      const form = FORMS[c.builder];
      const args = [...c.args];
      while (args.length < form.arity) args.push(undefined);
      if (c.builder === 'cech') {
        checkCechCase(c, rec, form, args);
        return;
      }
      const built = g[form.build](...args);
      // Every builder returns typed arrays (the witness builder since the integration).
      const flat = built;
      assertTypedComplex(flat, c.name);
      assertSameComplexSet(flat, rec, c.name);
      if (form.documentedOrder) assertDocumentedOrder(flat, c.name);
      else assertFiltrationOrder(flat, c.name);
      for (const p of Object.keys(rec.fields).map(Number)) {
        const r = rec.fields[p];
        const twoCall = g.computePersistence(flat, p);
        assertSameDiagram(twoCall, r.twoCall, `${c.name} Z/${p} two calls`);
        if (!form.pipeline) continue;
        const pipe = g[form.pipeline](...args, p);
        assert.equal(pipe.complex, null);
        assertSameDiagram(pipe.pairs, r.pipeline, `${c.name} Z/${p} Pipeline`);
        if (form.documentedOrder) assert.deepEqual(Array.from(pipe.pairs), Array.from(twoCall), `${c.name} Z/${p}: Pipeline = two calls, same order`);
        const handle = g[form.handle](...args);
        try {
          assert.equal(handle.numSimplices, flat.filtrations.length);
          assert.deepEqual(Array.from(handle.persistence(p)), Array.from(pipe.pairs), `${c.name} Z/${p}: Handle = Pipeline`);
          assertSameArrays(handle.simplices(), flat, `${c.name}: Handle simplices`);
        } finally {
          handle.dispose();
        }
        const withSimplices = g[form.pipeline](...args, p, { withSimplices: true });
        assertSameArrays(withSimplices.complex, flat, `${c.name}: Pipeline complex`);
        assert.deepEqual(Array.from(withSimplices.pairs), Array.from(pipe.pairs));
      }
      checkBetti(flat, Array.from(flat.filtrations), rec.betti, c.name);
    });
  }

  test('every complex handle is freed', () => {
    assert.equal(g.complexHandleCount(), 0);
  });

  // ---- Weighted alpha -------------------------------------------------------------------------
  test('weighted alpha: computeWeightedAlphaComplex returns the old Flat arrays, order included', () => {
    for (const c of alphaCases()) {
      const rec = oracle.alpha[c.name];
      if (rec.nondeterministic) continue;
      if (rec.error) {
        refused(() => g.computeWeightedAlphaComplex(c.points, c.maxSquaredRadius), null, c.name);
        continue;
      }
      const flat = g.computeWeightedAlphaComplex(c.points, c.maxSquaredRadius);
      assertTypedComplex(flat, c.name);
      assert.equal(complexDigest(flat), rec.ordered, `${c.name}: alpha arrays`);
      const coords = new Float64Array(4 * c.points.length);
      c.points.forEach((q, i) => coords.set([q.x, q.y, q.z, q.weight], 4 * i));
      assert.equal(complexDigest(g.computeWeightedAlphaComplex(coords, c.maxSquaredRadius)), rec.ordered, `${c.name}: Float64Array input`);
    }
  });

  // ---- API shape -------------------------------------------------------------------------------
  test('materialize() rebuilds the old objects; flatten() is its inverse', () => {
    const flat = g.computeRipsComplex([0, 0, 1, 0, 0, 1], 2, 2, 2);
    const simplices = materialize(flat);
    assert.deepEqual(simplices.map((s) => s.vertices.length), Array.from({ length: flat.filtrations.length }, (_, i) => flat.offsets[i + 1] - flat.offsets[i]));
    for (let i = 0; i < simplices.length; i++) {
      assert.deepEqual(simplices[i].vertices, Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])));
      assert.equal(simplices[i].filtration, flat.filtrations[i]);
    }
    assertSameArrays(flatten(simplices), flat, 'flatten(materialize(x)) = x');
    // flatten() refuses what an Int32Array would silently truncate or wrap.
    refused(() => flatten([{ vertices: [0], filtration: 0 }, { vertices: [1.5], filtration: 0 }]), /integer/, 'flatten: fractional id');
    refused(() => flatten([{ vertices: [2 ** 31], filtration: 0 }]), /integer/, 'flatten: id beyond 32 bits');
    refused(() => flatten([{ vertices: [0], filtration: 'x' }]), /number/, 'flatten: value not a number');
    const pairs = g.computePersistence(flat, 2);
    const objects = materialize(pairs);
    assert.equal(objects.length, pairs.length / 3);
    objects.forEach((o, i) => assert.deepEqual(o, { dimension: pairs[3 * i], birth: pairs[3 * i + 1], death: pairs[3 * i + 2] }));
    assert.deepEqual(Array.from(pairsToFlat(objects)), Array.from(pairs));
  });

  test('the merged Flat twins and computePersistenceFlat are gone', () => {
    for (const name of [
      'computeRipsComplexFlat', 'computeWeightedAlphaComplexFlat', 'computeKFoldCoverComplexFlat',
      'computeEllipsoidRipsComplexFlat', 'computeWingComplexFlat', 'computeBoxFiltrationFlat', 'computePersistenceFlat',
      // merged by the integration (the Čech builders were another branch's)
      'computeCechComplexFlat', 'computeDelaunayCechComplexFlat', 'computeEllipsoidCechComplexFlat',
    ]) {
      assert.equal(typeof g[name], 'undefined', `${name} is gone`);
    }
  });

  test('distances and representations take Float64Array pairs', () => {
    const flat = g.computeRipsComplex(Array.from({ length: 80 }, (_, i) => ((i * 0.6180339887) % 1)), 2, 0.5, 2);
    const a = g.computePersistence(flat, 2);
    const b = g.computePersistence(g.computeRipsComplex(Array.from({ length: 80 }, (_, i) => ((i * 0.41421356) % 1)), 2, 0.5, 2), 2);
    const A = materialize(a), B = materialize(b);
    assert.equal(g.computeBottleneckDistance(a, b), g.computeBottleneckDistance(A, B));
    assert.equal(g.computeBottleneckDistanceForDimension(a, b, 1), g.computeBottleneckDistanceForDimension(A, B, 1));
    assert.equal(g.computeWassersteinDistance(a, b, 2), g.computeWassersteinDistance(A, B, 2));
    assert.equal(g.computeWassersteinDistanceForDimension(a, b, 0, 1), g.computeWassersteinDistanceForDimension(A, B, 0, 1));
    assert.equal(g.computeWassersteinDistanceGreedy(a, b, 2), g.computeWassersteinDistanceGreedy(A, B, 2));
    assert.equal(g.computeWassersteinDistanceForDimensionGreedy(a, b, 1, 2), g.computeWassersteinDistanceForDimensionGreedy(A, B, 1, 2));
    const finite = A.filter((p) => Number.isFinite(p.death));
    const finiteFlat = pairsToFlat(finite);
    assert.deepEqual(g.computePersistenceLandscape(finiteFlat, 1, [0.1, 0.2, 0.3]), g.computePersistenceLandscape(finite, 1, [0.1, 0.2, 0.3]));
    assert.deepEqual(g.computePersistenceImage(finiteFlat, 5, 'auto', 0.1, 1), g.computePersistenceImage(finite, 5, 'auto', 0.1, 1));
    refused(() => g.computeBottleneckDistance(Float64Array.of(1, 0.5), b), /multiple of 3|triples/, 'flat pairs of the wrong length');
  });

  test('persistence methods return Float64Array pairs', () => {
    const pts = Array.from({ length: 60 }, (_, i) => ((i * 0.7548776662) % 1));
    assert.ok(g.computeRipsPersistence(pts, 2, 1) instanceof Float64Array);
    assert.ok(g.computeRipsPersistenceFromDistanceMatrix([0, 1, 1, 0], 2, 1) instanceof Float64Array);
    assert.ok(g.computeCubicalPersistence([3, 3], [0, 1, 2, 3, 4, 5, 6, 7, 8]) instanceof Float64Array);
    assert.ok(g.computeCubicalPersistence2D([0, 1, 2, 3], 2, 2) instanceof Float64Array);
    assert.ok(g.computeCubicalPersistenceFromVertices2D([0, 1, 2, 3], 2, 2) instanceof Float64Array);
    const pipe = g.computeRipsPipeline(pts, 2, 0.5, 2);
    assert.ok(pipe.pairs instanceof Float64Array);
    assert.deepEqual(Array.from(pipe.pairs), Array.from(g.computePersistence(g.computeRipsComplex(pts, 2, 0.5, 2), 2)));
  });
});
