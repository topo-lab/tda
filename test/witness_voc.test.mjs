/**
 * Euclidean witness complex and volume-optimal cycles, end to end through the
 * public API, against the oracle recorded from the engine BEFORE they were
 * rewritten for speed (test/fixtures/witness_voc/oracle.json, written by
 * record.mjs from a build of feat/engine-routing at 07d79435; inputs from
 * inputs.mjs).
 *
 * What changed, and what "the same" means here:
 *   witnessComplex (0.2: computeEuclideanWitnessComplex)  returns typed
 *       arrays (`materialize()` gives the objects; the statistics the removed
 *       flatComplexStats() gave are computed from `offsets` here) instead of
 *       embind objects; nearest landmarks come from the kd-tree (dims 2, 3)
 *       or a partial selection (other dims), only as far as the enumeration
 *       reads them; simplices live in a hash map instead of
 *       std::map<std::vector<int>, double>. The same set of simplices with
 *       the same value bits and the same statistics; the order is the
 *       documented one (see "No GUDHI" below).
 *   volumeOptimalCycles (0.2: computeVolumeOptimalCycle and
 *       computeVolumeOptimalCyclesMergeTree; `dim` is the old ambientDim
 *       minus one, `pair` the single pair)  takes a complex as typed arrays
 *       (a Simplex[] goes through flatten()) and returns typed arrays
 *       (`VolumeOptimalCycles`; `materialize()` gives the result objects);
 *       the merge tree runs on hash maps and flat arrays instead of
 *       std::map<std::vector<int>>. The same results: every field, every
 *       value bit, the same order of results, of volume simplices and of
 *       boundary simplices. The objects carry `dim` (was `dimension`) and no
 *       `method` (always "merge_tree"); they are compared with the recording
 *       under the recorded field names (`recorded()` below).
 *
 * FAILURE LIST, written before the code. "how" names the check.
 * Witness complex
 *  W1  nearest-landmark ties (grids, duplicate points, symmetric clouds)
 *      broken otherwise than the old stable sort (ascending landmark id) .... set
 *      digests on 2D/3D integer grids, duplicated clouds, identical points
 *  W2  a witness row cut too short: the enumeration reads past what was
 *      materialized (relaxation sweep 0 .. +Infinity, dimension cap sweep up to
 *      past the landmark count, landmark sweep 1 .. more than the points) ... set
 *      digests
 *  W3  squared distances computed with other rounding (landmark - witness vs
 *      witness - landmark, another summation order, a fused multiply-add) ... value
 *      bits on offset (1e6), tiny (1e-6) and negative clouds
 *  W4  dimensions without a kd-tree (1, 4, 5, 8) on the selection path .......... set
 *      digests
 *  W5  simplex store: lookup by vertex SET (the prefix comes in distance order,
 *      unsorted), insert lowers and never raises, the facet maximum read at
 *      insertion time ............................................... set digests on
 *      dense clouds where many witnesses re-witness one simplex
 *  W6  rounds by dimension and active-witness removal (a witness dropped early
 *      or kept too long) ............... set digests with dimension caps above 3
 *  W7  hash growth under tens of thousands of simplices ........ set digests of the
 *      10,000-point / 300-landmark cloud and a 2,000-point dimension-4 case
 *  W8  farthest-point sampling picks another landmark on a tie or rounds a
 *      distance differently (relabels the complex) .... set digests with every
 *      point a landmark, grids, duplicates
 *  W9  the typed-array result in another order than the old object list
 *      (GUDHI filtration order, vertex order inside a simplex) ......... ordered
 *      digests, every case
 *  W10 the objects and statistics differ from the eager ones (lazy `.simplices`,
 *      `vertices`, `dimension`, `dimensionCounts`; `materialize()` and the
 *      counts from `offsets`) ............................... compared with the oracle
 *  W11 coordinates other than a Float64Array (0.2 took a number[] as well;
 *      0.3 refuses one with a TypeError) ....................................... errors
 *  W12 refusals: points.d <= 0, length not a multiple, no point, landmarks
 *      < 1, maxSquaredRelaxation < 0, maxSimplexDim < 0, NaN/Infinity
 *      coordinate: RangeErrors naming the parameter (0.3's messages) ........ errors
 *  W13 degenerate clouds: one point, two points, identical points, collinear
 *      points in 3D (kd-tree splits on a constant axis), one landmark ........ set
 *      digests
 *  W14 NaN relaxation: the old engine returned an empty complex (every
 *      comparison false), and the raw engine still does; witnessComplex
 *      refuses NaN since 0.3 (a RangeError) ............ ordered digest, errors
 * Volume-optimal cycles
 *  V1  filtration order (value, dimension, vertex list) and deduplication (the
 *      earliest occurrence of a vertex set wins) ......... results on shuffled
 *      input, unsorted vertex lists, duplicates at equal and at later values
 *  V2  face lookup (closure check, incidence of (n-1)-faces) on a hash of sorted
 *      vertex tuples rejects valid input or accepts invalid input ... results and
 *      errors (missing face, face above a coface, repeated vertex, simplex above
 *      ambientDim, empty simplex, non-finite value, three cofaces)
 *  V3  merge tree: root comparison or the infinity node changed, so other
 *      (birth, death) pairs ........ results on alpha complexes (2D, 3D, lattice)
 *  V4  volume collection (the DFS order, membership) ......... volumeSimplices,
 *      in order
 *  V5  Z/2 boundary and its order (lexicographic) ...... cycleSimplices in order,
 *      cycleVertices
 *  V6  zero-persistence merges must stay silent; tied values ................ results
 *      on alpha complexes and on complexes with tied values
 *  V7  result order: (birth, death) with std::sort's order on exact ties must
 *      stay the old one .......... results on two congruent cavities (equal pairs)
 *  V8  single pair: tolerance 1e-9, longest persistence among matches, the
 *      first in sorted order on ties, the not-found shape (found false,
 *      target birth/death echoed) ... exact, inside and outside the
 *      tolerance, absent pairs, ties
 *  V9  flatten(Simplex[]), plain flat arrays, a builder's complex and the same
 *      complex in the recorded (simplex-tree) order give the same results
 *  V10 vertex ids embind used to truncate (1.5, 2^31) are refused with a
 *      message; a non-array vertex list too ............................... errors
 *  V11 malformed flat input (offsets too short, not ending at the vertex count,
 *      decreasing, values not finite) refused with a message ................. errors
 *  V12 dim 0 (ambientDim 1: H0 through edges) and 1 (H1) .................. results
 *  V13 nothing embind-allocated survives a call (no vector crosses) ... mock module
 *      in wrapper_error_paths.test.mjs (the handle count here went with the
 *      handles in 0.3)
 *  V14 the 5,000-point alpha complex (7,407 cycles) ............... result digest
 *
 * No GUDHI in the module (2026-10-05, test/no_gudhi.test.mjs): the witness
 * complex no longer goes through GUDHI's simplex tree; the Rust core puts it in
 * the documented order (value, dimension, lexicographic). W9 therefore compares the
 * typed arrays re-sorted into the recorded (simplex-tree) order, byte for
 * byte, and checks the documented order itself; `materialize()` lists the same
 * objects in the new order. The same holds of the alpha complexes the
 * volume-optimal-cycle cases are built on (`alphaComplex` lists the
 * documented order since 0.3): their recorded input digest is compared after
 * re-sorting into the simplex-tree order, and the cycles of both orders are
 * the recorded ones.
 *
 * Landmarks by the definition (2026-10-05): the farthest-point sampling is
 * the greedy permutation with an exact tie going to the smallest index
 * (rust/tda-core/src/geometry/sampling.rs); the recording was made with GUDHI's rule, which
 * broke a tie by a slot order of its own. Where the two rules part (exact
 * ties: the grids, the doubled clouds, identical points; the rules are
 * recomputed here, test/fixtures/witness_voc/reference.mjs), the case is
 * checked in two steps instead of against the recording directly: the
 * recording is the definition's complex (a brute force over landmark sets,
 * the same file) on the landmarks the old rule picks, and the engine's
 * complex is the definition's complex on the landmarks the new rule picks;
 * where both rules pick the same points in another order, the counts and
 * statistics are the recorded ones as well. Every other case is compared
 * with the recording as before, and every case small enough for the brute
 * force is also compared with the definition directly (W15).
 *  W15 the enumeration is not the definition (relaxation, first skipped
 *      position, facets present, smallest value over witnesses) ... set
 *      digests against the brute force
 *
 * Each run writes a report (path printed at the end) with every case, its
 * counts and digests and what was compared.
 */
import { after, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { load, alphaComplex, witnessComplex, volumeOptimalCycles, materialize, flatten } from '@topolab/tda-wasm';
import { module as loadedModule } from '../dist/load.js';
import { witnessCases, witnessErrorCases, vocCases, vocErrorCases } from './fixtures/witness_voc/inputs.mjs';
import {
  complexDigest, simplicesToFlat, setDigest, fullComplex, errorMessage, vocSummary, vocRecord,
} from './fixtures/witness_voc/digest.mjs';
import { simplexTreeOrder } from './fixtures/flat_api/digest.mjs';
import { farthestPointLandmarks, slotOrderLandmarks, witnessComplex as witnessComplexReference, samePoints } from './fixtures/witness_voc/reference.mjs';

await load();
const raw = loadedModule();

/** Arguments witnessComplex accepts (finite coordinates, a whole number of points, a landmark, a relaxation that is not negative or NaN). */
function acceptable([points, dim, numLandmarks, maxAlphaSquare]) {
  return dim > 0 && points.length > 0 && points.length % dim === 0 && numLandmarks >= 1 &&
    maxAlphaSquare >= 0 && Array.from(points).every(Number.isFinite);
}

/** A recorded argument list [points, dim, numLandmarks, maxAlphaSquare, maxSimplexDimension] as a witnessComplex call. */
const witness = ([points, d, landmarks, maxSquaredRelaxation, maxSimplexDim]) =>
  witnessComplex({ coords: Float64Array.from(points), d }, { landmarks, maxSquaredRelaxation, maxSimplexDim });

/** The statistics the removed flatComplexStats() gave: distinct vertex ids, top dimension, counts per dimension. */
function stats(flat) {
  const dimensionCounts = {};
  let dimension = -1;
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const d = flat.offsets[i + 1] - flat.offsets[i] - 1;
    dimensionCounts[d] = (dimensionCounts[d] ?? 0) + 1;
    dimension = Math.max(dimension, d);
  }
  return { vertices: new Set(flat.vertices).size, dimension, dimensionCounts };
}

/** A volume-optimal cycle object under the recorded field names: `dimension` (now `dim`), `method` (always "merge_tree", now removed). */
const recorded = (r) => ({ ...r, dimension: r.dim, method: 'merge_tree' });

/** The 0.2 wrapper's prefixes of the engine's messages, gone in 0.3. */
const engineText = (message) => message.replace(/^(Volume-optimal cycles \(merge-tree\) failed|Volume-optimal cycle computation failed): /, '');

/** Where the landmark rules part: both landmark lists, and whether they are the same points. */
function partedLandmarks(args) {
  if (!acceptable(args)) return null;
  const [points, dim, numLandmarks] = args;
  const ours = farthestPointLandmarks(points, dim, numLandmarks);
  const recorded = slotOrderLandmarks(points, dim, numLandmarks);
  if (ours.every((l, i) => l === recorded[i])) return null;
  return { ours, recorded, samePoints: samePoints(points, dim, ours, recorded) };
}

/** Brute-force cost of the definition: landmark sets x witnesses x landmarks. */
function bruteForceCost([points, dim, numLandmarks, , maxSimplexDimension]) {
  const n = points.length / dim;
  const L = Math.min(numLandmarks, n);
  let sets = 0;
  for (let k = 0, c = 1; k <= Math.min(maxSimplexDimension, L - 1); k++) {
    c = (c * (L - k)) / (k + 1);
    sets += c;
  }
  return sets * n * (L + maxSimplexDimension + 1);
}

/** The documented order: value (-0 = +0), then dimension, then lexicographic on the increasing vertex lists. */
function assertDocumentedOrder(flat, what) {
  const row = (i) => flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1]);
  for (let i = 1; i + 1 < flat.offsets.length; i++) {
    const a = flat.filtrations[i - 1], b = flat.filtrations[i];
    if (a < b) continue;
    assert.ok(a === b, `${what}: values out of order at simplex ${i}`);
    const x = row(i - 1), y = row(i);
    if (x.length !== y.length) {
      assert.ok(x.length < y.length, `${what}: dimension out of order at simplex ${i}`);
      continue;
    }
    let c = 0;
    for (let j = 0; j < x.length && c === 0; j++) c = x[j] - y[j];
    assert.ok(c < 0, `${what}: lexicographic order broken at simplex ${i}`);
  }
}

const here = dirname(fileURLToPath(import.meta.url));
const oracle = JSON.parse(readFileSync(join(here, 'fixtures', 'witness_voc', 'oracle.json'), 'utf8'));
const REPORT_PATH = process.env.TDA_WASM_WITNESS_VOC_REPORT ?? join(tmpdir(), 'tda-wasm-witness-voc-report.json');
const report = { oracle: oracle.recordedWith, ran: new Date().toISOString(), checks: 0, witness: {}, voc: {}, errors: {} };

/** The double whose IEEE-754 bits are the 16 hex digits `hex`. */
const fromBits = (hex) => new Float64Array(new BigUint64Array([BigInt(`0x${hex}`)]).buffer)[0];
const ms = (run) => {
  const t0 = performance.now();
  const value = run();
  return { value, ms: Math.round((performance.now() - t0) * 10) / 10 };
};

describe('witness complex and volume-optimal cycles against the recorded engine', () => {
  after(() => {
    writeFileSync(REPORT_PATH, JSON.stringify(report, null, 1) + '\n');
    console.log(`witness / volume-optimal-cycle report: ${REPORT_PATH} (${report.checks} checks)`);
  });

  // ---- witness complex (W1-W11, W13, W14) ------------------------------------
  for (const c of witnessCases()) {
    test(`witness ${c.name}: same complex, same order, same statistics`, () => {
      const rec = oracle.witness[c.name];
      assert.ok(rec, `no oracle entry for ${c.name}`);
      if (Number.isNaN(c.args[3])) {
        // W14: the engine still returns the recorded (empty) complex for a
        // NaN relaxation; the wrapper refuses NaN since 0.3.
        assert.throws(() => witness(c.args), { name: 'RangeError', message: 'maxSquaredRelaxation must be non-negative, got NaN' });
        const [points, dim, numLandmarks, a, maxDim] = c.args;
        const r = raw.euclideanWitnessComplexFlat(Float64Array.from(points), dim, numLandmarks, a, maxDim);
        assert.equal(setDigest(r), rec.set, `${c.name}: raw engine, set`);
        assert.equal(complexDigest(simplexTreeOrder(r)), rec.ordered, `${c.name}: raw engine, re-sorted into the recorded order`);
        assert.equal(r.filtrations.length, rec.count);
        assert.equal(setDigest(r), setDigest(simplicesToFlat(witnessComplexReference(points, dim, farthestPointLandmarks(points, dim, numLandmarks), a, maxDim))), `${c.name}: the definition`);
        if (rec.full) assert.deepEqual(fullComplex(simplexTreeOrder(r)), rec.full);
        report.checks += rec.full ? 6 : 5;
        report.witness[c.name] = { count: rec.count, set: rec.set, ordered: rec.ordered, refused: 'maxSquaredRelaxation must be non-negative, got NaN' };
        return;
      }
      const { value: r, ms: took } = ms(() => witness(c.args));
      const parted = partedLandmarks(c.args);
      if (parted) {
        // The landmark rules part on an exact tie (see the top of this file).
        const [points, dim, , a, maxDim] = c.args;
        const old = simplicesToFlat(witnessComplexReference(points, dim, parted.recorded, a, maxDim));
        assert.equal(setDigest(old), rec.set, `${c.name}: the recording is the definition on the old rule's landmarks`);
        const want = simplicesToFlat(witnessComplexReference(points, dim, parted.ours, a, maxDim));
        assert.equal(setDigest(r), setDigest(want), `${c.name}: the definition on the new rule's landmarks`);
        assertDocumentedOrder(r, c.name);
        const counts = stats(r);
        assert.deepEqual(counts, stats(want), `${c.name}: statistics`);
        if (parted.samePoints) {
          assert.equal(r.filtrations.length, rec.count);
          assert.equal(counts.vertices, rec.vertices);
          assert.equal(counts.dimension, rec.dimension);
          assert.deepEqual(counts.dimensionCounts, rec.dimensionCounts);
        }
        if (c.typed) {
          assert.throws(() => witnessComplex({ coords: Array.from(points), d: dim }, { landmarks: c.args[2], maxSquaredRelaxation: a, maxSimplexDim: maxDim }),
            { name: 'TypeError', message: /^points must be a point cloud \{ coords: Float64Array, d: number \}/ }, `${c.name}: number[] coordinates`);
        }
        report.checks += parted.samePoints ? 6 : 4;
        report.witness[c.name] = {
          landmarks: parted.samePoints ? 'tie: same points, other order' : 'tie: other points',
          count: r.filtrations.length, recordedCount: rec.count, set: setDigest(r), recordedSet: rec.set,
          beforeMs: rec.recordMs, afterMs: took,
        };
        return;
      }
      assert.equal(setDigest(r), rec.set, `${c.name}: set of (vertices, value bits)`);
      assert.equal(complexDigest(simplexTreeOrder(r)), rec.ordered, `${c.name}: typed arrays, re-sorted into the recorded order`);
      assertDocumentedOrder(r, c.name);
      assert.equal(r.filtrations.length, rec.count);
      assert.equal(r.scale, 'squaredRelaxation');
      const counts = stats(r);
      assert.equal(counts.vertices, rec.vertices);
      assert.equal(counts.dimension, rec.dimension);
      assert.deepEqual(counts.dimensionCounts, rec.dimensionCounts);
      assert.equal(complexDigest(simplexTreeOrder(simplicesToFlat(materialize(r)))), rec.ordered, `${c.name}: materialize() is the old list, re-sorted`);
      if (rec.full) assert.deepEqual(fullComplex(simplexTreeOrder(r)), rec.full);
      report.checks += rec.full ? 7 : 6;
      if (c.typed) {
        const [points, dim, numLandmarks, a, maxDim] = c.args;
        assert.throws(() => witnessComplex({ coords: Array.from(points), d: dim }, { landmarks: numLandmarks, maxSquaredRelaxation: a, maxSimplexDim: maxDim }),
          { name: 'TypeError', message: /^points must be a point cloud \{ coords: Float64Array, d: number \}/ }, `${c.name}: number[] coordinates`);
        report.checks++;
      }
      report.witness[c.name] = { count: rec.count, set: rec.set, ordered: rec.ordered, beforeMs: rec.recordMs, afterMs: took };
    });
  }

  test('witness complexes are the definition (W15: brute force over landmark sets)', () => {
    let compared = 0;
    for (const c of witnessCases()) {
      if (!acceptable(c.args) || bruteForceCost(c.args) > 1e9) continue;
      const [points, dim, numLandmarks, a, maxDim] = c.args;
      const want = simplicesToFlat(witnessComplexReference(points, dim, farthestPointLandmarks(points, dim, numLandmarks), a, maxDim));
      assert.equal(setDigest(witness(c.args)), setDigest(want), `${c.name}: the definition`);
      compared++;
    }
    report.definitionCompared = compared;
    report.checks += compared;
    assert.ok(compared >= 35, `${compared} cases compared with the definition`);
  });

  test('witness refusals name the parameter (W12)', () => {
    // 0.3's messages; the recorded ones are 0.2's wrapper's, for the same input
    const messages = {
      dimension_0: 'points.d must be an integer from 1 to 4294967295, got 0',
      dimension_negative: 'points.d must be an integer from 1 to 4294967295, got -1',
      length_not_multiple: 'points.coords must hold a positive whole number of points of 3 coordinates, got length 5',
      no_points: 'points.coords must hold a positive whole number of points of 3 coordinates, got length 0',
      landmarks_0: 'landmarks must be an integer from 1 to 2147483647, got 0',
      alpha_negative: 'maxSquaredRelaxation must be non-negative, got -1',
      max_dim_negative: 'maxSimplexDim must be an integer from 0 to 2147483647, got -1',
      nan_coordinate: 'points.coords[12] must be finite, got NaN',
      infinite_coordinate: 'points.coords[2] must be finite, got Infinity',
    };
    assert.deepEqual(Object.keys(messages), witnessErrorCases().map((c) => c.name));
    for (const c of witnessErrorCases()) {
      assert.ok(oracle.witnessErrors[c.name], `${c.name}: recorded as a refusal`);
      const want = messages[c.name];
      assert.throws(() => witness(c.args), { name: 'RangeError', message: want }, c.name);
      report.errors[`witness:${c.name}`] = want;
      report.checks++;
    }
  });

  // ---- volume-optimal cycles (V1, V3-V9, V12, V14) -----------------------------
  for (const c of vocCases()) {
    test(`volume-optimal cycles ${c.name}: every result, every bit, every order`, () => {
      const rec = oracle.voc[c.name];
      assert.ok(rec, `no oracle entry for ${c.name}`);
      // The input in its three forms (V9).
      const dim = c.ambientDim - 1;
      let forms;
      if (c.simplices) {
        // A Simplex[] goes in through flatten().
        forms = { objects: flatten(c.simplices), flat: simplicesToFlat(c.simplices) };
        assert.equal(complexDigest(forms.flat), rec.inputDigest, `${c.name}: input`);
      } else {
        // alphaComplex lists the documented order since 0.3: the recorded
        // input is its simplex-tree order, the same simplices and value bits.
        const built = alphaComplex({ coords: Float64Array.from(c.alpha.flatMap((p) => [p.x, p.y, p.z])), d: 3 });
        assert.ok(c.alpha.every((p) => p.weight === 0), `${c.name}: unweighted`);
        const recordedOrder = simplexTreeOrder(built);
        assert.equal(complexDigest(recordedOrder), rec.inputDigest,
          `${c.name}: the alpha complex itself changed (an alpha-builder change, not a volume-optimal-cycle one)`);
        assertDocumentedOrder(built, `${c.name}: alphaComplex`);
        const { vertices, offsets, filtrations } = built;
        forms = { builderResult: built, flat: { vertices, offsets, filtrations }, recordedOrder };
        if (!c.large) forms.objects = flatten(materialize(built));
      }
      const timings = {};
      for (const [form, complex] of Object.entries(forms)) {
        const { value: all, ms: took } = ms(() => volumeOptimalCycles(complex, { dim }));
        timings[form] = took;
        assert.equal(all.dim, dim, `${c.name} (${form}): dim`);
        const objects = materialize(all);
        for (const r of objects) {
          assert.equal(r.dim, dim, `${c.name} (${form}): dim of a result`);
          assert.equal('method' in r, false, `${c.name} (${form}): no method field`);
        }
        const summary = vocSummary(objects.map(recorded), { full: Boolean(rec.all.results) });
        assert.equal(summary.count, rec.all.count, `${c.name} (${form}): result count`);
        assert.equal(summary.set, rec.all.set, `${c.name} (${form}): results as sets`);
        assert.equal(summary.ordered, rec.all.ordered, `${c.name} (${form}): results in order`);
        if (rec.all.results) assert.deepEqual(summary.results, rec.all.results);
        for (const q of rec.single) {
          const [birth, death] = q.query.map(fromBits);
          const one = volumeOptimalCycles(complex, { dim, pair: [birth, death] });
          assert.equal(one.births.length, 1, `${c.name} (${form}): one result`);
          assert.deepEqual(vocRecord(recorded(materialize(one)[0])), q.result, `${c.name} (${form}): single pair ${birth}, ${death}`);
        }
        report.checks += 3 + rec.single.length;
      }
      report.voc[c.name] = {
        inputSimplices: rec.inputCount, cycles: rec.all.count, set: rec.all.set, ordered: rec.all.ordered,
        singleQueries: rec.single.length, beforeMs: rec.recordMs, afterMs: timings,
      };
    });
  }

  test('volume-optimal-cycle refusals keep the engine\'s messages (V2)', () => {
    // The engine's refusals are RangeErrors with the recorded message less
    // the 0.2 wrapper's prefix; the wrapper's own refusals are 0.3's, naming
    // the parameter (`dim` is the old ambientDim minus one).
    const wrapper = {
      ambient_0: { all: 'dim must be an integer from 0 to 2147483646, got -1', single: 'dim must be an integer from 0 to 2147483646, got -1' },
      ambient_fractional: { all: 'dim must be an integer from 0 to 2147483646, got 0.5', single: 'dim must be an integer from 0 to 2147483646, got 0.5' },
      empty_complex_single: { all: null, single: 'complex must hold at least one simplex to find the cycle of a pair' },
      infinite_death_single: { all: null, single: 'pair[1] must be finite, got Infinity' },
    };
    for (const c of vocErrorCases()) {
      const recordedMessages = oracle.vocErrors[c.name];
      const want = wrapper[c.name] ?? {
        all: recordedMessages.all === null ? null : engineText(recordedMessages.all),
        single: engineText(recordedMessages.single),
      };
      assert.equal(want.all === null, recordedMessages.all === null, `${c.name}: recorded forms`);
      if (!wrapper[c.name]) assert.equal(want.all ?? want.single, want.single, `${c.name}: the engine says the same in both forms`);
      const [birth, death] = c.single ?? [0, 1];
      const dim = c.ambientDim - 1;
      for (const [form, complex] of [['flatten', () => flatten(c.simplices)], ['flat', () => simplicesToFlat(c.simplices)]]) {
        if (form === 'flat' && c.simplices.length === 0) continue;
        // flatten refuses a repeated vertex itself, before the engine sees it.
        const own = form === 'flatten' && c.name === 'repeated_vertex'
          ? 'simplices[3].vertices lists the vertex 0 twice; a simplex is a set of distinct vertices'
          : null;
        if (want.all !== null) {
          assert.throws(() => volumeOptimalCycles(complex(), { dim }), { name: 'RangeError', message: own ?? want.all }, `${c.name}: all (${form})`);
        }
        assert.throws(() => volumeOptimalCycles(complex(), { dim, pair: [birth, death] }), { name: 'RangeError', message: own ?? want.single }, `${c.name}: single (${form})`);
        report.checks += 2;
      }
      report.errors[`voc:${c.name}`] = want;
    }
  });

  test('vertex ids embind used to truncate are refused (V10)', () => {
    const edge = (v) => [{ vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0 }, { vertices: v, filtration: 1 }];
    const cases = [
      [edge([0, 1.5]), 'simplices[2].vertices[1] must be an integer from -2147483648 to 2147483647, got 1.5'],
      [edge([0, 2 ** 31]), 'simplices[2].vertices[1] must be an integer from -2147483648 to 2147483647, got 2147483648'],
      [edge([NaN, 1]), 'simplices[2].vertices[0] must be an integer from -2147483648 to 2147483647, got NaN'],
      [[{ vertices: 'ab', filtration: 1 }], 'simplices[0].vertices must be an array of vertex ids, got string ab'],
    ];
    // A Simplex[] goes in through flatten(), which refuses these ids;
    // volumeOptimalCycles refuses a Simplex[] itself (it takes a complex).
    for (const [simplices, message] of cases) {
      assert.equal(errorMessage(raw, () => volumeOptimalCycles(flatten(simplices), { dim: 0 })), message);
      assert.equal(errorMessage(raw, () => volumeOptimalCycles(flatten(simplices), { dim: 0, pair: [0, 1] })), message);
      assert.throws(() => volumeOptimalCycles(simplices, { dim: 0 }), { name: 'TypeError', message: /^complex must be a complex \{ vertices, offsets, filtrations \}/ });
      report.checks += 3;
    }
    // -1 and other negative ids are ordinary vertex ids here (no simplex tree):
    // two vertices born at 0 and joined at 1 are one H0 pair, as with ids 0, 1.
    const negative = [{ vertices: [-1], filtration: 0 }, { vertices: [-2], filtration: 0 }, { vertices: [-2, -1], filtration: 1 }];
    const [only] = materialize(volumeOptimalCycles(flatten(negative), { dim: 0 }));
    assert.deepEqual([only.birth, only.death, only.volumeSimplices, only.cycleSimplices], [0, 1, [[-2, -1]], [[-2], [-1]]]);
  });

  test('malformed flat input is refused with a message (V11)', () => {
    // the engine's messages (RangeErrors), without the 0.2 wrapper's prefix
    const refused = (complex, message) =>
      assert.throws(() => volumeOptimalCycles(complex, { dim: 0 }), { name: 'RangeError', message });
    refused({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 1), filtrations: Float64Array.of(0, 0) },
      'flat simplices: offsets must have length n + 1, start at 0 and end at vertices.length');
    refused({ vertices: Int32Array.of(0, 1, 2), offsets: Uint32Array.of(0, 1, 2), filtrations: Float64Array.of(0, 0) },
      'flat simplices: offsets must have length n + 1, start at 0 and end at vertices.length');
    refused({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 2, 1, 2), filtrations: Float64Array.of(0, 0, 0) },
      'flat simplices: offsets must be non-decreasing');
    refused({ vertices: Int32Array.of(0, 1, 0, 1), offsets: Uint32Array.of(0, 1, 2, 4), filtrations: Float64Array.of(0, NaN, 1) },
      'volume_optimal_cycle: filtration values must be finite');
    assert.throws(() => volumeOptimalCycles({ vertices: new Int32Array(0), offsets: Uint32Array.of(0), filtrations: new Float64Array(0) }, { dim: 0, pair: [0, 1] }),
      { name: 'RangeError', message: 'complex must hold at least one simplex to find the cycle of a pair' });
    assert.deepEqual(materialize(volumeOptimalCycles({ vertices: new Int32Array(0), offsets: Uint32Array.of(0), filtrations: new Float64Array(0) }, { dim: 0 })), []);
    report.checks += 6;
  });
});
