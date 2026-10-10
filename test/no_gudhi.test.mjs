/**
 * GUDHI out of the WebAssembly module, end to end through the public API,
 * against the oracle recorded from the engine BEFORE the change
 * (test/fixtures/no_gudhi/oracle.json, written by record.mjs from a build of
 * integrate/engine-2026-10 at 33d94e62; inputs from inputs.mjs).
 *
 * What GUDHI served in that build, and what replaced it:
 *   Simplex_tree   held the k-fold, Rips-type ellipsoid, ellipsoidal Čech,
 *                  wing, box, full Čech and witness complexes, ordered them
 *                  and fed the reducer (simplex_tree_view.hpp), and was one of
 *                  the three kinds of complex a handle held. Now: the Rust
 *                  core's flag builder from edges (ellipsoid-Rips, wing, box)
 *                  and its explicit-complex path (k-fold, ellipsoidal Čech,
 *                  full Čech, witness), in the documented order (value,
 *                  dimension, colex); a handle holds a Rust complex or the
 *                  bulk (alpha, Delaunay–Čech) complex.
 *   Persistent_cohomology  getPersistentPairs, computePersistentBettiNumbers
 *                  and cubical grids other than 2D and 3D. Now: the reducer
 *                  of src/geom/twist_persistence.hpp (with simplex
 *                  identities), on the Rust explicit complex or the Rust cubical
 *                  cells.
 *   Zigzag_persistence  computeZigzagPersistence and
 *                  computeFilteredZigzagPersistence. Now: the FastZigzag
 *                  conversion (src/geom/zigzag_fast.hpp), the only zigzag
 *                  path; the *Fast methods are folded into these two.
 *   transcriptions the reducer's dimension-0 pass (GUDHI's union-find and its
 *                  pair order), the weak witness enumeration and the
 *                  enclosing-ball value rule are rewritten from their
 *                  definitions.
 *
 * What "the same" means: complexes are compared as SETS (vertex ids, value
 * bits); the simplex order of the builders that went through the simplex tree
 * is now the documented one. Diagrams are compared as MULTISETS of (dimension,
 * birth, death) with every value bit; their order is now documented (per
 * dimension, finite pairs by death simplex, then essential classes by birth
 * simplex, dimension 0 included). Zigzag barcodes are compared as sorted lists.
 * Refusals keep their messages. Three differences are expected and checked
 * as such, nothing else:
 *   - computePersistence's refusal of a full Čech complex with an inversion
 *     names the simplices by their position in the list it was given, and
 *     that list (the builder's output) is in the documented order now: the
 *     same message with other positions (normalizeIndices).
 *   - a birth or death at a zero where the input holds both -0 and +0: the
 *     elder rule takes the older of two equal values by filtration order,
 *     GUDHI's union-find by the edge's endpoint labels, and a cubical cell
 *     whose smallest top cells carry both signs is now at -0 (the IEEE
 *     total-order minimum, rust/tda-core/src/complex/cubical.rs) where
 *     GUDHI's propagation order could leave +0, so such a value can carry
 *     the other sign of zero. Accepted only where the input holds both signs
 *     of zero, and the diagrams must then agree with -0 read as +0.
 *   - a witness complex whose farthest-point sampling meets an exact tie
 *     (witness_grid_ties): the landmarks are now the greedy permutation with
 *     a tie going to the smallest index (src/geom/sampling.hpp, the edited
 *     port of GUDHI's sampler), the recorded build broke it by GUDHI's slot
 *     order, so other landmarks. Checked instead: the recording is the definition's
 *     complex on the old rule's landmarks, the engine's complex is the
 *     definition's complex on the new rule's landmarks (brute force,
 *     test/fixtures/witness_voc/reference.mjs), and its diagrams are those of
 *     the plain column reduction of that complex (pairing.mjs), every field.
 *
 * FAILURE LIST, written before the code. "how" names the check.
 * Builders without the simplex tree
 *  B1  a simplex lost, gained or duplicated, or a value bit moved: the flag
 *      builder's value (largest edge, vertices at 0, a repeated edge at its
 *      smallest value), the explicit path (k-fold, ellipsoidal Čech, full Čech,
 *      witness), the dimension caps 0 and 1 ............ set digests, counts
 *  B2  the full Čech complex's one-ulp facet/coface inversions refused or
 *      lowered in the complex itself (36 to 38 recorded) ... set digest, count
 *  B3  the Čech Pipeline / Handle above dimension 3 no longer lowering those
 *      inversions before reducing ................ multisets on the 4D grids
 *  B4  any builder's Pipeline, Handle or two-call diagram moved, in any field
 *      (top-dimension and essential classes, zero-length pairs) ... multisets
 *  B5  the extras (k-fold mosaic and diagnostics, box grid, extents and
 *      diagnostics) moved .......................................... digests
 *  B6  Pipeline with simplices or Handle.simplices() not the builder's
 *      complex ................................................... set digests
 *  B7  handle life cycle: numSimplices, repeated persistence(), invalid
 *      fields, dispose(), count back to 0 ............. recorded, live checks
 *  B8  builder refusals change text or leak a handle ........... messages
 *  B9  output not in the documented order or not a filtration order where
 *      the input was one (face before coface, values non-decreasing) ... live
 * Reducer, dimension 0 (elder rule, rewritten)
 *  R1  H0 pairs moved on ties (tied vertex values, tied edge values, signed
 *      zeros, infinities) ......................... multisets, every field
 *  R2  essential H0 classes miscounted or misvalued with many components ... multisets
 *  R3  pairs not in the documented order ........................ live order check
 *  R4  Betti numbers and curves moved .............................. arrays
 * Raw exports getPersistentPairs, computePersistentBettiNumbers(+Number)
 *  X1  the insert_simplex_and_subfaces reading lost (missing faces at the
 *      smallest listed coface value, repeats, repeated vertices, unsorted
 *      lists) ............................... diagram multisets per field
 *  X2  simplex pairs not THE persistence pairing of the documented index
 *      filtration (birth/death simplices, dimensions, no reuse) ... a separate
 *      JS column reduction of the same filtration, every field
 *  X3  persistent Betti numbers moved ............................ arrays
 *  X4  invalid fields and empty input .................. messages, results
 * Cubical persistence of any dimension
 *  C1  1D, 4D, 5D and 6D grids (random, ties, plateaus, extents of 1, signed
 *      zeros) not GUDHI's multiset, any field up to 46337 ....... multisets
 *  C2  the 2D and 3D controls moved .............................. multisets
 *  C3  refusals change text ...................................... messages
 * Zigzag (one method each)
 *  Z1  index barcode not the recorded one (GUDHI's = FastZigzag's) . sorted lists
 *  Z2  filtered barcode not the recorded one (bits of the values) .. sorted lists
 *  Z3  numOperations, refusals ...................................... values, messages
 *  Z4  the *Fast twins still exported .......................... API check
 *  Z5  input that is not a zigzag of cell complexes read some way instead of
 *      refused (a face not in the complex, a cell inserted twice, a face
 *      removed before its coface, non-monotone or NaN filtered values;
 *      test/native/test_zigzag_fast.cpp pins the engine's side) ...... messages
 * Rips representatives (not touched; the task asks that they stay valid)
 *  P1  a representative cycle with a non-zero boundary, a cocycle with a
 *      non-zero coboundary, or pairs other than computeRipsPersistence's ... live checks
 *
 * Each run writes a report (path printed at the end): what was compared, and
 * how many getPersistentPairs pairings are the recorded GUDHI pairing as well.
 */
import { after, before, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology, flatten, materialize } from '../dist/persistent_cohomology.js';
import {
  FIELDS, INVALID_FIELDS, builderCases, builderErrorCases, explicitComplexCases, BETTI_VALUES,
  rawListCases, PERSISTENT_BETTI_WINDOWS, cubicalCases, cubicalErrorCases, zigzagCases, zigzagErrorCases,
  representativeCases,
} from './fixtures/no_gudhi/inputs.mjs';
import { diagramSummary, bitsOf, errorMessage, triples } from './fixtures/engine_routing/digest.mjs';
import { setDigest, setListing, countsByDimension, closureAndMonotonicity, closeLikeGudhi } from './fixtures/flat_api/digest.mjs';
import { createHash } from 'node:crypto';
import { referencePairing } from './fixtures/no_gudhi/pairing.mjs';
import { farthestPointLandmarks, slotOrderLandmarks, witnessComplex } from './fixtures/witness_voc/reference.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const oracle = JSON.parse(readFileSync(join(here, 'fixtures', 'no_gudhi', 'oracle.json'), 'utf8'));
const REPORT_PATH = process.env.TDA_WASM_NO_GUDHI_REPORT ?? join(tmpdir(), 'tda-wasm-no-gudhi-report.json');
const report = { oracle: oracle.recordedWith, ran: new Date().toISOString(), checks: 0, rawPairings: { cases: 0, sameAsGudhi: 0, differ: [] } };

const sha = (text) => createHash('sha256').update(text).digest('hex');

const FAMILIES = {
  kfold: { arity: 4, flat: 'computeKFoldCoverComplex', pipeline: 'computeKFoldCoverPipeline', handle: 'buildKFoldCoverComplexHandle' },
  ellipsoidRips: { arity: 6, flat: 'computeEllipsoidRipsComplex', pipeline: 'computeEllipsoidRipsPipeline', handle: 'buildEllipsoidRipsComplexHandle' },
  ellipsoidCech: { arity: 6, flat: 'computeEllipsoidCechComplex', pipeline: 'computeEllipsoidCechPipeline', handle: 'buildEllipsoidCechComplexHandle' },
  wing: { arity: 6, flat: 'computeWingComplex', pipeline: 'computeWingPipeline', handle: 'buildWingComplexHandle' },
  box: { arity: 7, flat: 'computeBoxFiltration', pipeline: 'computeBoxFiltrationPipeline', handle: 'buildBoxFiltrationHandle' },
  cech: { arity: 4, flat: 'computeCechComplex', pipeline: 'computeCechPipeline', handle: 'buildCechComplexHandle' },
  witness: { arity: 5, flat: 'computeEuclideanWitnessComplex' },
  alpha: { arity: 2, flat: 'computeWeightedAlphaComplex', pipeline: 'computeWeightedAlphaPipeline', handle: 'buildWeightedAlphaComplexHandle' },
  delaunayCech: { arity: 4, flat: 'computeDelaunayCechComplex', pipeline: 'computeDelaunayCechPipeline', handle: 'buildDelaunayCechComplexHandle' },
  rips: { arity: 4, flat: 'computeRipsComplex', pipeline: 'computeRipsPipeline', handle: 'buildRipsComplexHandle' },
};
const padded = (fam, args) => Array.from({ length: fam.arity }, (_, i) => args[i]);
/** Families whose complexes went through GUDHI's simplex tree, so their simplex order changed. */
const TREE_FAMILIES = new Set(['kfold', 'ellipsoidRips', 'ellipsoidCech', 'wing', 'box', 'cech', 'witness']);

let g;
let module;

/** { error } or { value } of a call. */
function attempt(run) {
  let value;
  const error = errorMessage(module, () => {
    value = run();
  });
  return error === null ? { value } : { error };
}

/** Every -0 read as +0 (pairs flat). */
function positiveZeros(flatPairs) {
  return Float64Array.from(flatPairs, (x) => (x === 0 ? 0 : x));
}

/** Whether an input holds both -0 and +0. */
function bothZeros(values) {
  let neg = false, pos = false;
  for (const x of values) {
    if (x === 0) {
      if (Object.is(x, -0)) neg = true;
      else pos = true;
    }
  }
  return neg && pos;
}

/** The diagram (flat pairs) of the plain column reduction of a complex. */
function referenceDiagram(flat, p) {
  const value = new Map();
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    value.set(Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])).sort((a, b) => a - b).join(','), flat.filtrations[i]);
  }
  const out = [];
  for (const q of referencePairing(flat, p)) {
    out.push(q.dimension, value.get(q.birth.join(',')), q.death.length ? value.get(q.death.join(',')) : Infinity);
  }
  return Float64Array.from(out);
}

/**
 * The record of a witness case to compare with, when the farthest-point
 * rules part on a tie (see the top of this file); the recording otherwise.
 */
function witnessRecord(c, rec) {
  const [points, dim, numLandmarks, a, maxDim] = c.args;
  const ours = farthestPointLandmarks(points, dim, numLandmarks);
  const old = slotOrderLandmarks(points, dim, numLandmarks);
  if (ours.every((l, i) => l === old[i])) return rec;
  const flatOf = (list) => {
    const vertices = [], offsets = [0], filtrations = [];
    for (const s of list) {
      vertices.push(...s.vertices);
      offsets.push(vertices.length);
      filtrations.push(s.filtration);
    }
    return { vertices: Int32Array.from(vertices), offsets: Uint32Array.from(offsets), filtrations: Float64Array.from(filtrations) };
  };
  assert.equal(setDigest(flatOf(witnessComplex(points, dim, old, a, maxDim))), rec.complex.set,
    `${c.name}: the recording is the definition on the old rule's landmarks`);
  const want = flatOf(witnessComplex(points, dim, ours, a, maxDim));
  const cm = closureAndMonotonicity(want);
  report.witnessTies = [...(report.witnessTies ?? []), c.name];
  return {
    ...rec,
    complex: { set: setDigest(want), count: want.filtrations.length, byDim: countsByDimension(want), listing: setListing(want), missingFacets: cm.missing, inversions: cm.inversions },
    twoCall: Object.fromEntries(c.fields.map((p) => [p, diagramSummary(referenceDiagram(want, p), { full: true })])),
  };
}

/** Positions of simplices in a message, which follow the order of the list given. */
const normalizeIndices = (message) => message?.replace(/simplex \d+/g, 'simplex #');

/**
 * A diagram (flat pairs) against a recorded summary: same multiset, every
 * bit; with `signedZeroInput` the input holds both -0 and +0, and a birth or
 * death at a zero may carry the other sign (see the top of this file).
 */
function assertDiagram(flatPairs, recorded, what, { signedZeroInput = false } = {}) {
  report.checks++;
  assert.ok(recorded && !recorded.error, `${what}: the recording holds an error (${recorded?.error}), got pairs`);
  const got = diagramSummary(flatPairs, { full: true });
  if (got.multiset === recorded.multiset) {
    assert.equal(got.count, recorded.count, what);
    assert.deepEqual(got.byDim, recorded.byDim, what);
    return;
  }
  if (signedZeroInput && recorded.pairs) {
    const want = recorded.pairs.map(([d, b, e]) => [d, b === '8000000000000000' ? '0000000000000000' : b, e === '8000000000000000' ? '0000000000000000' : e].join(':')).sort();
    const have = diagramSummary(positiveZeros(flatPairs), { full: true }).pairs.map((p) => p.join(':')).sort();
    if (JSON.stringify(want) === JSON.stringify(have)) {
      report.signedZeroTies = (report.signedZeroTies ?? 0) + 1;
      return;
    }
  }
  let detail = `${got.count} pairs, recorded ${recorded.count}`;
  for (const d of new Set([...Object.keys(got.byDim), ...Object.keys(recorded.byDim)])) {
    const a = got.byDim[d], b = recorded.byDim[d];
    if (!a || !b || a.multiset !== b.multiset) detail += `; H${d}: ${a?.count ?? 0} vs ${b?.count ?? 0}`;
  }
  if (recorded.pairs) {
    const want = new Set(recorded.pairs.map((p) => p.join(':')));
    const have = got.pairs.map((p) => p.join(':'));
    const extra = have.filter((p) => !want.has(p)).slice(0, 3);
    const lost = recorded.pairs.map((p) => p.join(':')).filter((p) => !have.includes(p)).slice(0, 3);
    detail += `; extra ${JSON.stringify(extra)} lost ${JSON.stringify(lost)}`;
  }
  assert.fail(`${what}: diagram differs from the recording (${detail})`);
}

/** The same error, or the same diagram. */
function assertDiagramOrError(run, recorded, what, { signedZeroInput = false, positionsMoved = false } = {}) {
  const r = attempt(run);
  if (recorded.error !== undefined) {
    report.checks++;
    if (positionsMoved) assert.equal(normalizeIndices(r.error), normalizeIndices(recorded.error), `${what}: refusal`);
    else assert.equal(r.error, recorded.error, `${what}: refusal`);
    return null;
  }
  assert.equal(r.error, undefined, `${what}: unexpected refusal ${r.error}`);
  assertDiagram(r.value, recorded, what, { signedZeroInput });
  return r.value;
}

/** A complex against a recorded summary: the same set of (simplex, value bits). */
function assertComplexSet(flat, recorded, what) {
  report.checks++;
  const n = flat.filtrations.length;
  if (setDigest(flat) !== recorded.set) {
    let detail = `${n} simplices, recorded ${recorded.count}; per dimension ${JSON.stringify(countsByDimension(flat))} vs ${JSON.stringify(recorded.byDim)}`;
    if (recorded.listing) {
      const have = setListing(flat);
      const want = new Set(recorded.listing);
      detail += `; extra ${JSON.stringify(have.filter((s) => !want.has(s)).slice(0, 3))} lost ${JSON.stringify(recorded.listing.filter((s) => !have.includes(s)).slice(0, 3))}`;
    }
    assert.fail(`${what}: complex differs from the recording (${detail})`);
  }
  assert.equal(n, recorded.count, what);
}

/** Values non-decreasing, and every face before its cofaces (a filtration order). */
function assertFiltrationOrder(flat, what, { allowInversions = false } = {}) {
  report.checks++;
  const n = flat.filtrations.length;
  const pos = new Map();
  for (let i = 0; i < n; i++) {
    const ids = Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1]));
    for (let j = 1; j < ids.length; j++) assert.ok(ids[j - 1] > ids[j], `${what}: vertices of simplex ${i} not decreasing`);
    pos.set(ids.join(','), i);
  }
  for (let i = 1; i < n; i++) {
    const a = flat.filtrations[i - 1], b = flat.filtrations[i];
    if (a < b || a === b) continue;
    assert.fail(`${what}: values decrease at simplex ${i} (${a} then ${b})`);
  }
  if (allowInversions) return;
  for (let i = 0; i < n; i++) {
    const ids = Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1]));
    if (ids.length < 2) continue;
    for (let skip = 0; skip < ids.length; skip++) {
      const face = ids.filter((_, j) => j !== skip).join(',');
      const at = pos.get(face);
      assert.ok(at !== undefined && at < i, `${what}: face [${face}] not before simplex ${i}`);
    }
  }
}

/**
 * The documented order exactly: by value (-0 equal to +0), then dimension,
 * then colex order of the decreasing vertex lists.
 */
function assertDocumentedOrder(flat, what) {
  report.checks++;
  const n = flat.filtrations.length;
  const row = (i) => flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1]);
  for (let i = 1; i < n; i++) {
    const a = flat.filtrations[i - 1], b = flat.filtrations[i];
    if (a < b) continue;
    assert.ok(a === b, `${what}: values out of order at simplex ${i}`);
    const x = row(i - 1), y = row(i);
    if (x.length !== y.length) {
      assert.ok(x.length < y.length, `${what}: at value ${b}, a ${x.length - 1}-simplex after a ${y.length - 1}-simplex (simplex ${i})`);
      continue;
    }
    let c = 0;
    for (let j = 0; j < x.length && c === 0; j++) c = x[j] - y[j];
    assert.ok(c < 0, `${what}: at value ${b}, [${Array.from(x)}] not before [${Array.from(y)}] in colex order (simplex ${i})`);
  }
}

/** Per dimension: finite pairs (deaths non-decreasing), then essential (births non-decreasing). */
function assertPairOrder(flatPairs, what) {
  report.checks++;
  const list = triples(flatPairs);
  let dim = -1, phase = 0, last = -Infinity;
  for (const [d, b, e] of list) {
    if (d !== dim) {
      assert.ok(d > dim, `${what}: dimensions not ascending (${dim} then ${d})`);
      dim = d; phase = 0; last = -Infinity;
    }
    if (e === Infinity) {
      if (phase === 0) { phase = 1; last = -Infinity; }
      assert.ok(!(b < last), `${what}: essential H${d} births not in order`);
      last = b;
    } else {
      assert.equal(phase, 0, `${what}: a finite H${d} pair after an essential one`);
      assert.ok(!(e < last), `${what}: finite H${d} deaths not in order`);
      last = e;
    }
  }
}

before(async () => {
  g = new GudhiPersistentCohomology();
  await g.initialize();
  module = g.module;
});
after(() => {
  writeFileSync(REPORT_PATH, `${JSON.stringify(report, null, 1)}\n`);
  console.log(`# no-GUDHI oracle report: ${REPORT_PATH} (${report.checks} checks)`);
});

describe('the oracle and the generators describe the same cases', () => {
  test('case lists', () => {
    assert.deepEqual(Object.keys(oracle.builders), builderCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.builderErrors), builderErrorCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.explicit), explicitComplexCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.raw), rawListCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.cubical), cubicalCases().map((c) => c.name));
    assert.deepEqual(Object.keys(oracle.zigzag), zigzagCases().map((c) => c.name));
    assert.deepEqual(oracle.fields, FIELDS);
  });
});

// ---------------------------------------------------------------------------
// B1-B9: builders
// ---------------------------------------------------------------------------
describe('builders without the simplex tree (B1-B9)', () => {
  for (const c of builderCases()) {
    test(`${c.name}: complex, two-call, Pipeline and Handle reproduce the recording`, () => {
      const fam = FAMILIES[c.builder];
      const args = padded(fam, c.args);
      const rec = c.builder === 'witness' ? witnessRecord(c, oracle.builders[c.name]) : oracle.builders[c.name];
      const flat = attempt(() => g[fam.flat](...args));
      if (rec.complexError !== undefined) {
        assert.equal(flat.error, rec.complexError, 'complex refusal');
        return;
      }
      assert.equal(flat.error, undefined, `complex: ${flat.error}`);
      const complex = flat.value;
      // B1, B2: the same set of simplices and value bits; inversions kept as built.
      assertComplexSet(complex, rec.complex, `${c.name} complex`);
      const cm = closureAndMonotonicity(complex);
      assert.equal(cm.missing, rec.complex.missingFacets, `${c.name}: closed`);
      assert.equal(cm.inversions, rec.complex.inversions, `${c.name}: inversions as built`);
      // B9: the documented order (a filtration order where the values allow one).
      assertFiltrationOrder(complex, `${c.name} complex`, { allowInversions: cm.inversions > 0 });
      if (TREE_FAMILIES.has(c.builder) || c.builder === 'rips') assertDocumentedOrder(complex, `${c.name} complex`);
      // B5: extras.
      const extras = {};
      for (const [k, v] of Object.entries(complex)) {
        if (k === 'vertices' || k === 'offsets' || k === 'filtrations') continue;
        extras[k] = sha(JSON.stringify(v, (_key, x) => (ArrayBuffer.isView(x) ? Array.from(x) : typeof x === 'number' && !Number.isFinite(x) ? String(x) : x)));
      }
      assert.deepEqual(extras, rec.extras, `${c.name}: extras`);
      // B4: the two-call diagram (or its refusal: a complex with inversions).
      for (const p of c.fields) {
        const pairs = assertDiagramOrError(() => g.computePersistence(complex, p), rec.twoCall[p], `${c.name} two-call Z/${p}`,
          { positionsMoved: TREE_FAMILIES.has(c.builder) });
        if (pairs) assertPairOrder(pairs, `${c.name} two-call Z/${p}`);
      }
      if (!fam.pipeline) return;
      // B3, B4: Pipeline per field.
      for (const p of c.fields) {
        const r = attempt(() => g[fam.pipeline](...args, p, {}));
        const want = rec.pipeline[p];
        if (want.error !== undefined) {
          assert.equal(r.error, want.error, `${c.name} Pipeline Z/${p} refusal`);
          continue;
        }
        assert.equal(r.error, undefined, `${c.name} Pipeline Z/${p}: ${r.error}`);
        assertDiagram(r.value.pairs, want.pairs, `${c.name} Pipeline Z/${p}`);
        assertPairOrder(r.value.pairs, `${c.name} Pipeline Z/${p}`);
      }
      // B6: Pipeline with simplices.
      const w = attempt(() => g[fam.pipeline](...args, 2, { withSimplices: true }));
      if (rec.pipelineWithSimplices.error !== undefined) {
        assert.equal(w.error, rec.pipelineWithSimplices.error);
      } else {
        assert.equal(w.error, undefined, `${c.name} Pipeline withSimplices: ${w.error}`);
        report.checks++;
        assert.equal(setDigest(w.value.complex), rec.pipelineWithSimplices.complexSet, `${c.name} Pipeline complex`);
        assertDiagram(w.value.pairs, rec.pipelineWithSimplices.pairs, `${c.name} Pipeline withSimplices`);
      }
      // B6, B7: Handle.
      const before = g.complexHandleCount();
      const h = attempt(() => g[fam.handle](...args));
      if (rec.handle.error !== undefined) {
        assert.equal(h.error, rec.handle.error);
        assert.equal(g.complexHandleCount(), before);
        return;
      }
      assert.equal(h.error, undefined, `${c.name} Handle: ${h.error}`);
      const handle = h.value;
      try {
        assert.equal(handle.numSimplices, rec.handle.numSimplices, `${c.name} Handle numSimplices`);
        report.checks++;
        assert.equal(setDigest(handle.simplices()), rec.handle.simplicesSet, `${c.name} Handle simplices`);
        for (const p of c.fields) {
          const pairs = assertDiagramOrError(() => handle.persistence(p), rec.handle.persistence[p], `${c.name} Handle Z/${p}`);
          if (pairs) assertPairOrder(pairs, `${c.name} Handle Z/${p}`);
        }
        const once = handle.persistence(2);
        const twice = handle.persistence(2);
        assert.deepEqual(Array.from(twice), Array.from(once), `${c.name} Handle persistence repeated`);
      } finally {
        handle.dispose();
      }
      assert.equal(g.complexHandleCount(), before, `${c.name}: handle freed`);
      for (const p of INVALID_FIELDS.slice(0, 2)) {
        const h2 = g[fam.handle](...args);
        try {
          assert.equal(attempt(() => h2.persistence(p)).error ?? null, rec.handle[`invalidField_${p}`], `${c.name} Handle field ${p}`);
        } finally {
          h2.dispose();
        }
      }
      assert.equal(g.complexHandleCount(), before);
    });
  }

  test('B8: builder refusals keep their text on every form, and leak no handle', () => {
    for (const e of builderErrorCases()) {
      const fam = FAMILIES[e.builder];
      const args = padded(fam, e.args);
      const rec = oracle.builderErrors[e.name];
      const before = fam.handle ? g.complexHandleCount() : 0;
      assert.equal(attempt(() => g[fam.flat](...args)).error ?? null, rec.flat, `${e.name} complex`);
      if (fam.pipeline) assert.equal(attempt(() => g[fam.pipeline](...args, 2, {})).error ?? null, rec.pipeline, `${e.name} Pipeline`);
      if (fam.handle) {
        assert.equal(attempt(() => { const h = g[fam.handle](...args); h.dispose(); }).error ?? null, rec.handle, `${e.name} Handle`);
        assert.equal(g.complexHandleCount(), before, `${e.name}: no handle leaked`);
      }
      report.checks++;
    }
  });

  test('B8: invalid fields on every Pipeline keep their text', () => {
    const small = {
      kfold: [[0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1], 1, undefined, 3],
      ellipsoidRips: [[0, 0, 1, 0, 0, 1, 1, 1], 2, 3, 2, 2, undefined],
      ellipsoidCech: [[0, 0, 1, 0, 0, 1, 1, 1], 2, 3, 2, 2, undefined],
      wing: [[1, 0, 0, 1, -1, 0, 0, -1], 0.5, 1, 3, 2, Infinity],
      box: [[0, 0, 1, 0, 0, 1, 1, 1], 2, 0.25, 0.5, undefined, 2, false],
      cech: [[0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1, 1], 4, 1, 3],
    };
    for (const [name, a] of Object.entries(small)) {
      const fam = FAMILIES[name];
      const args = padded(fam, a);
      for (const p of INVALID_FIELDS) {
        assert.equal(attempt(() => g[fam.pipeline](...args, p, {})).error ?? null, oracle.builderInvalidFields[name][String(p)], `${name} field ${p}`);
        report.checks++;
      }
    }
  });
});

// ---------------------------------------------------------------------------
// R1-R4: explicit complexes (the dimension-0 pass and the pair order)
// ---------------------------------------------------------------------------
describe('explicit complexes: dimension 0 by the elder rule (R1-R4)', () => {
  for (const c of explicitComplexCases()) {
    test(`${c.name}: persistence, Betti numbers and Betti curves reproduce the recording`, () => {
      const rec = oracle.explicit[c.name];
      const flat = flatten(c.simplices);
      for (const p of c.fields) {
        const pairs = assertDiagramOrError(() => g.computePersistence(flat, p), rec.persistence[p], `${c.name} Z/${p}`,
          { signedZeroInput: bothZeros(c.simplices.map((s) => s.filtration)) });
        if (pairs) assertPairOrder(pairs, `${c.name} Z/${p}`);
      }
      for (const p of [2, 3]) {
        const betti = BETTI_VALUES.map((t) => {
          const r = attempt(() => Array.from(g.computeBettiNumbers(flat, t, p)));
          return r.error !== undefined ? { error: r.error } : r.value;
        });
        assert.deepEqual(betti, rec.betti[p], `${c.name} Betti Z/${p}`);
        const r = attempt(() => g.computeBettiCurve(flat, BETTI_VALUES, p).map((u) => Array.from(u)));
        assert.deepEqual(r.error !== undefined ? { error: r.error } : r.value, rec.curve[p], `${c.name} curve Z/${p}`);
        report.checks += 2;
      }
    });
  }
});

// ---------------------------------------------------------------------------
// X1-X4: raw exports
// ---------------------------------------------------------------------------

function simplexPairsOf(vector) {
  const out = [];
  try {
    for (let i = 0; i < vector.size(); i++) {
      const p = vector.get(i);
      const take = (v) => { try { return Array.from({ length: v.size() }, (_, j) => v.get(j)).sort((a, b) => a - b); } finally { v.delete(); } };
      try {
        out.push({ dimension: p.dimension, birth_simplex: take(p.birth_simplex), death_simplex: take(p.death_simplex), birth: bitsOf(p.birth_time), death: bitsOf(p.death_time), birthTime: p.birth_time, deathTime: p.death_time });
      } finally { p.delete(); }
    }
  } finally { vector.delete(); }
  return out;
}
function intVector(v) {
  try { return Array.from({ length: v.size() }, (_, i) => v.get(i)); } finally { v.delete(); }
}
const pairKey = (p) => `${p.dimension}|${p.birth_simplex.join(',')}|${p.death_simplex.join(',')}|${p.birth}|${p.death}`;

describe('raw exports by the reducer (X1-X4)', () => {
  for (const c of rawListCases()) {
    test(`${c.name}: getPersistentPairs and persistent Betti numbers`, () => {
      const rec = oracle.raw[c.name];
      let vec;
      try {
        vec = g.buildVectorSimplexData(c.simplices);
      } catch (error) {
        assert.equal(String(error.message ?? error), rec.buildError);
        return;
      }
      try {
        // The complex as insert_simplex_and_subfaces read the list.
        const closed = closeLikeGudhi(c.simplices);
        for (const p of c.fields) {
          const r = attempt(() => simplexPairsOf(module.getPersistentPairs(vec, p)));
          if (rec.pairs[p]?.error !== undefined) {
            assert.equal(r.error, rec.pairs[p].error, `${c.name} Z/${p} refusal`);
            continue;
          }
          assert.equal(r.error, undefined, `${c.name} Z/${p}: ${r.error}`);
          const got = r.value;
          // X1: the diagram is the recorded one, every bit.
          const flat = new Float64Array(3 * got.length);
          got.forEach((q, i) => { flat[3 * i] = q.dimension; flat[3 * i + 1] = q.birthTime; flat[3 * i + 2] = q.deathTime; });
          assertDiagram(flat, rec.diagram[p], `${c.name} getPersistentPairs Z/${p}`,
            { signedZeroInput: bothZeros(c.simplices.map((s) => s.filtration)) });
          // X2: the pairing is THE pairing of the documented index filtration.
          const want = referencePairing(closed, p).map((q) => `${q.dimension}|${q.birth.join(',')}|${q.death.join(',')}`).sort();
          const have = got.map((q) => `${q.dimension}|${q.birth_simplex.join(',')}|${q.death_simplex.join(',')}`).sort();
          assert.deepEqual(have, want, `${c.name} Z/${p}: simplex pairs`);
          for (const q of got) {
            assert.equal(q.birth_simplex.length, q.dimension + 1);
            if (q.deathTime === Infinity) assert.deepEqual(q.death_simplex, []);
            else { assert.equal(q.death_simplex.length, q.dimension + 2); assert.ok(q.deathTime > q.birthTime); }
          }
          for (let i = 1; i < got.length; i++) assert.ok(got[i - 1].dimension <= got[i].dimension, `${c.name}: grouped by dimension`);
          report.checks += 2;
          // How often the pairing is also the recorded GUDHI pairing (ties may differ).
          if (Array.isArray(rec.pairs[p])) {
            report.rawPairings.cases++;
            const gudhi = rec.pairs[p].map(pairKey).sort();
            const ours = got.map(pairKey).sort();
            if (JSON.stringify(gudhi) === JSON.stringify(ours)) report.rawPairings.sameAsGudhi++;
            else report.rawPairings.differ.push(`${c.name} Z/${p}`);
          }
        }
        // X3: persistent Betti numbers.
        for (const p of [2, 3]) {
          const betti = PERSISTENT_BETTI_WINDOWS.map(([b, d]) => {
            const r = attempt(() => intVector(module.computePersistentBettiNumbers(vec, b, d, p)));
            return r.error !== undefined ? { error: r.error } : r.value;
          });
          assert.deepEqual(betti, rec.persistentBetti[p], `${c.name} persistent Betti Z/${p}`);
          const one = PERSISTENT_BETTI_WINDOWS.map(([b, d]) =>
            [-1, 0, 1, 2, 3, 7].map((dim) => {
              const r = attempt(() => module.computePersistentBettiNumber(vec, dim, b, d, p));
              return r.error !== undefined ? { error: r.error } : r.value;
            })
          );
          assert.deepEqual(one, rec.persistentBettiNumber[p], `${c.name} persistent Betti number Z/${p}`);
          report.checks += 2;
        }
      } finally {
        vec.delete();
      }
    });
  }

  test('X4: empty input and invalid fields', () => {
    const vec = g.buildVectorSimplexData([]);
    try {
      assert.deepEqual(attempt(() => simplexPairsOf(module.getPersistentPairs(vec, 2))).value, oracle.rawErrors.emptyPairs.value);
      assert.deepEqual(attempt(() => intVector(module.computePersistentBettiNumbers(vec, 0, 1, 2))).value, oracle.rawErrors.emptyBetti.value);
    } finally { vec.delete(); }
    const tri = g.buildVectorSimplexData([{ vertices: [0, 1, 2], filtration: 1 }]);
    try {
      for (const p of [4, 1, 0, -3, 46349]) {
        assert.equal(attempt(() => simplexPairsOf(module.getPersistentPairs(tri, p))).error ?? null, oracle.rawErrors[`pairs_field_${p}`], `pairs field ${p}`);
        assert.equal(attempt(() => intVector(module.computePersistentBettiNumbers(tri, 0, 1, p))).error ?? null, oracle.rawErrors[`betti_field_${p}`], `Betti field ${p}`);
        report.checks += 2;
      }
    } finally { tri.delete(); }
  });
});

// ---------------------------------------------------------------------------
// C1-C3: cubical persistence of any dimension
// ---------------------------------------------------------------------------
describe('cubical persistence of any dimension (C1-C3)', () => {
  for (const c of cubicalCases()) {
    test(`${c.name} (${c.dims.join('x')}): the recorded multiset, every field`, () => {
      const rec = oracle.cubical[c.name];
      for (const p of c.fields) {
        const pairs = assertDiagramOrError(() => g.computeCubicalPersistence(c.dims, c.data, p), rec.fields[p], `${c.name} Z/${p}`,
          { signedZeroInput: bothZeros(c.data) });
        if (pairs) {
          const typed = g.computeCubicalPersistence(c.dims, Float64Array.from(c.data), p);
          assert.deepEqual(Array.from(typed), Array.from(pairs), `${c.name}: typed input`);
        }
      }
    });
  }
  test('C3: refusals keep their text', () => {
    for (const e of cubicalErrorCases()) {
      assert.equal(attempt(() => g.computeCubicalPersistence(e.dims, e.data, 2)).error ?? null, oracle.cubicalErrors[e.name], e.name);
      report.checks++;
    }
    for (const p of INVALID_FIELDS) {
      assert.equal(attempt(() => g.computeCubicalPersistence([5], [1, 0, 2, 0, 1], p)).error ?? null, oracle.cubicalErrors[`field_${p}_1d`], `1D field ${p}`);
      assert.equal(attempt(() => g.computeCubicalPersistence([2, 2, 2, 2], new Array(16).fill(0).map((_, i) => i % 3), p)).error ?? null, oracle.cubicalErrors[`field_${p}_4d`], `4D field ${p}`);
      report.checks += 2;
    }
  });
});

// ---------------------------------------------------------------------------
// Z1-Z4: zigzag, one method each
// ---------------------------------------------------------------------------
const indexForm = (bars) => bars.map((b) => [b.dimension, b.birth_index, b.death_index]).sort((x, y) => x[0] - y[0] || x[1] - y[1] || x[2] - y[2]);
const valueForm = (bars) =>
  bars.map((b) => [b.dimension, b.birth_value, b.death_value])
    .sort((x, y) => x[0] - y[0] || x[1] - y[1] || x[2] - y[2])
    .map(([d, b, e]) => [d, bitsOf(b), bitsOf(e)]);
const listOrDigest = (list) => (list.length <= 60 ? list : { count: list.length, digest: sha(JSON.stringify(list)) });

describe('zigzag persistence, one method each (Z1-Z4)', () => {
  test('Z4: the *Fast twins are folded into computeZigzagPersistence and computeFilteredZigzagPersistence', () => {
    assert.equal(typeof g.computeZigzagPersistence, 'function');
    assert.equal(typeof g.computeFilteredZigzagPersistence, 'function');
    assert.equal(g.computeZigzagPersistenceFast, undefined);
    assert.equal(g.computeFilteredZigzagPersistenceFast, undefined);
  });
  for (const c of zigzagCases()) {
    test(`${c.name}: the recorded barcodes`, () => {
      const rec = oracle.zigzag[c.name];
      const idx = g.computeZigzagPersistence(c.ops);
      const fil = g.computeFilteredZigzagPersistence(c.ops);
      assert.deepEqual(listOrDigest(indexForm(idx.bars)), rec.index, `${c.name} index barcode`);
      assert.deepEqual(listOrDigest(valueForm(fil.bars)), rec.filtered, `${c.name} filtered barcode`);
      assert.deepEqual([idx.numOperations, fil.numOperations], rec.numOperationsReported);
      report.checks += 3;
    });
  }
  test('Z5: input that is not a zigzag of cell complexes is refused, naming the operation', () => {
    const ins = (cell, boundary, dimension, filtration = 0) => ({ op_type: 0, cell_id: cell, boundary, dimension, filtration });
    const rem = (cell, filtration = 0) => ({ op_type: 1, cell_id: cell, boundary: [], dimension: 0, filtration });
    const refused = [
      [[ins(0, [], 0), ins(1, [], 0), rem(1), ins(2, [0, 1], 1)], /operation 3 inserts cell 2 with the face 1, which is not in the complex/],
      [[ins(0, [], 0), ins(0, [], 0)], /operation 1 inserts cell 0, which is already in the complex/],
      [[ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 1), rem(0)], /operation 3 removes cell 0 while its coface 2 is still in the complex/],
      [[ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 2)], /cell 2 of dimension 2 with the face 0 of dimension 0/],
    ];
    for (const [ops, message] of refused) {
      assert.throws(() => g.computeZigzagPersistence(ops), message);
      assert.throws(() => g.computeFilteredZigzagPersistence(ops), message);
      report.checks += 2;
    }
    const wiggle = [ins(0, [], 0, 0), ins(1, [], 0, 2), ins(2, [0, 1], 1, 1)];
    assert.throws(() => g.computeFilteredZigzagPersistence(wiggle), /filtration values must be monotone/);
    assert.ok(g.computeZigzagPersistence(wiggle).bars.length > 0, 'the index form ignores the values');
    assert.throws(() => g.computeFilteredZigzagPersistence([ins(0, [], 0, NaN)]), /NaN filtration value/);
    const down = [ins(0, [], 0, 3), ins(1, [], 0, 2), ins(2, [0, 1], 1, 1)];
    assert.deepEqual(g.computeFilteredZigzagPersistence(down).bars.map((b) => [b.dimension, b.birth_value, b.death_value]).sort(),
      [[0, 1, 2], [0, 3, Infinity]].sort(), 'non-increasing values: endpoints swapped');
    report.checks += 4;
  });

  test('Z3: refusals keep their text', () => {
    for (const e of zigzagErrorCases()) {
      const rec = oracle.zigzagErrors[e.name];
      assert.equal(attempt(() => g.computeZigzagPersistence(e.ops)).error ?? null, rec.index, `${e.name} index`);
      assert.equal(attempt(() => g.computeFilteredZigzagPersistence(e.ops)).error ?? null, rec.filtered, `${e.name} filtered`);
      report.checks += 2;
    }
  });
});

// ---------------------------------------------------------------------------
// P1: Rips representatives stay valid
// ---------------------------------------------------------------------------
describe('Rips representatives stay valid (P1)', () => {
  for (const c of representativeCases()) {
    test(`${c.name}: pairs = computeRipsPersistence, every ${c.kind === 'cycles' ? 'cycle has zero boundary' : 'cocycle is supported in its bar'}`, () => {
      const dist = (a, b) => {
        let s = 0;
        for (let d = 0; d < c.dim; d++) { const t = c.points[a * c.dim + d] - c.points[b * c.dim + d]; s += t * t; }
        return Math.sqrt(s);
      };
      const diameter = (ids) => {
        let m = 0;
        for (let i = 0; i < ids.length; i++) for (let j = i + 1; j < ids.length; j++) m = Math.max(m, dist(ids[i], ids[j]));
        return m;
      };
      for (const p of c.fields) {
        const r = g.computeRipsPersistenceWithRepresentatives(c.points, c.dim, c.maxDim, c.threshold, p, { kind: c.kind });
        const plain = g.computeRipsPersistence(c.points, c.dim, c.maxDim, c.threshold, p);
        assert.equal(diagramSummary(r.pairs).multiset, diagramSummary(plain).multiset, `${c.name} Z/${p}: pairs`);
        const reps = materialize(r);
        assert.ok(reps.length > 0, `${c.name}: some representatives`);
        for (const rep of reps) {
          assert.ok(rep.simplices.every((ids) => ids.length === rep.dimension + 1), `${c.name}: simplex sizes`);
          if (c.kind === 'cycles') {
            const bd = new Map();
            rep.simplices.forEach((ids, i) => {
              if (ids.length < 2) return;
              const coef = ((rep.coefficients[i] % p) + p) % p;
              for (let j = 0; j < ids.length; j++) {
                const face = ids.filter((_, t) => t !== j).join(',');
                bd.set(face, ((bd.get(face) ?? 0) + (j % 2 === 0 ? 1 : p - 1) * coef) % p);
              }
            });
            for (const [face, v] of bd) assert.equal(v, 0, `${c.name} Z/${p}: boundary of the [${rep.birth}, ${rep.death}) cycle has ${face}`);
            const top = Math.max(...rep.simplices.map(diameter));
            assert.equal(top, rep.birth, `${c.name}: a cycle of the bar born at ${rep.birth}`);
          } else {
            for (const ids of rep.simplices) {
              const d = diameter(ids);
              assert.ok(d >= rep.birth && (rep.death === Infinity || d <= rep.death), `${c.name}: cocycle simplex of diameter ${d} outside [${rep.birth}, ${rep.death}]`);
            }
          }
        }
        report.checks++;
      }
    });
  }
});
