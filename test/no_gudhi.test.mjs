/**
 * GUDHI out of the WebAssembly module, end to end through the public API,
 * against the oracle recorded from the engine BEFORE the change
 * (test/fixtures/no_gudhi/oracle.json, written by record.mjs from a build of
 * integrate/engine-2026-10 at f99fed34 through the 0.2 API; inputs from
 * inputs.mjs). The calls are the 0.3 API's; the recorded values are compared
 * as recorded.
 *
 * What GUDHI served in that build, and what replaced it:
 *   Simplex_tree   held the k-fold, Rips-type ellipsoid, ellipsoidal Čech,
 *                  wing, box, full Čech and witness complexes, ordered them
 *                  and fed the reducer (simplex_tree_view.hpp). Now: the Rust
 *                  core's flag builder from edges (ellipsoid-Rips, wing, box)
 *                  and its explicit-complex path (k-fold, ellipsoidal Čech,
 *                  full Čech, witness), in the documented order (value,
 *                  dimension, lexicographic).
 *   Persistent_cohomology  getPersistentPairs, computePersistentBettiNumbers
 *                  and cubical grids other than 2D and 3D. Now: the reducer
 *                  of src/geom/twist_persistence.hpp (with simplex
 *                  identities), on the Rust explicit complex or the Rust cubical
 *                  cells; since 2026-10-11 its Rust port,
 *                  rust/tda-core/src/persistence.
 *   Zigzag_persistence  computeZigzagPersistence and
 *                  computeFilteredZigzagPersistence. Now: the FastZigzag
 *                  conversion (src/geom/zigzag_fast.hpp; since 2026-10-11 its
 *                  Rust port, rust/tda-core/src/zigzag.rs) behind the one
 *                  zigzagPersistence.
 *   transcriptions the reducer's dimension-0 pass (GUDHI's union-find and its
 *                  pair order), the weak witness enumeration and the
 *                  enclosing-ball value rule are rewritten from their
 *                  definitions.
 *
 * The 0.3 calls of the 0.2 forms: a builder's complex is xComplex(points,
 * opts); its "Pipeline" is xPersistence(points, { ...opts, coeff }), with
 * `complex: true` for the old Pipeline with simplices; the "two-call" form is
 * persistence(xComplex(...), { coeff }). The Rips Pipeline is
 * ripsPersistence(points, { maxDim: maxSimplexDim - 1 }), which does not
 * report the classes the truncated complex has in dimension maxSimplexDim:
 * its diagram is compared on dimensions 0 to maxDim (the two-call form still
 * compares every dimension). The ellipsoidal Čech values are the radius now,
 * half the recorded ones (the cutoff is maxRadius = maxFiltration / 2):
 * complexes and diagrams of that family are doubled (exact) before they are
 * compared. Diagrams { pairs } are turned back into the recorded
 * [dimension, birth, death] form (triplesOf). The handles are gone, and with
 * them the Handle leg of every builder case (B6, B7).
 *
 * What "the same" means: complexes are compared as SETS (vertex ids, value
 * bits); the simplex order of every builder is the documented one (B9).
 * Diagrams are compared as MULTISETS of (dimension, birth, death) with every
 * value bit; their order is documented (per dimension, finite pairs by death
 * simplex, then essential classes by birth simplex, dimension 0 included).
 * Zigzag barcodes are compared as sorted lists. Three differences are
 * expected and checked as such, nothing else:
 *   - persistence()'s refusal of a full Čech complex with an inversion names
 *     the simplices by their position in the list it was given, and that list
 *     (the builder's output) is in the documented order now: the same message
 *     with other positions (normalizeIndices), without the 0.2 wrapper's
 *     "Persistence computation failed: " prefix. Since 2026-10-13 no builder
 *     complex carries such an inversion (B2), so no recording holds this
 *     refusal any longer; the normalization stays for the refusal checks.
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
 *     a tie going to the smallest index (rust/tda-core/src/geometry/sampling.rs, the edited
 *     port of GUDHI's sampler), the recorded build broke it by GUDHI's slot
 *     order, so other landmarks. Checked instead: the recording is the definition's
 *     complex on the old rule's landmarks, the engine's complex is the
 *     definition's complex on the new rule's landmarks (brute force,
 *     test/fixtures/witness_voc/reference.mjs), and its diagrams are those of
 *     the plain column reduction of that complex (pairing.mjs), every field.
 *
 * Coefficient fields: every case runs over its recorded fields; where they
 * include 46337 (the 0.2 maximum) it also runs over 2147483647 (the 0.3
 * maximum), against the recording over 46337, provided the recordings over
 * 11 and 46337 agree (so no torsion of the inputs separates two large
 * primes; a case where they differ is listed in the report instead). The
 * plain column reduction of pairing.mjs computes in doubles, exact while
 * p² < 2^53, so the pairing over 2147483647 is checked against its pairing
 * over 46337 on the same condition.
 *
 * Refusals: an input the engine refuses keeps the engine's text (the
 * recording without the 0.2 wrapper's prefix such as "k-fold cover complex
 * computation failed: ") and is a RangeError; an argument the 0.3 API checks
 * itself is a TypeError or RangeError naming the parameter, with the 0.3
 * text written here (the recorded 0.2 wrapper texts no longer exist).
 *
 * FAILURE LIST, written before the code. "how" names the check.
 * Builders without the simplex tree
 *  B1  a simplex lost, gained or duplicated, or a value bit moved: the flag
 *      builder's value (largest edge, vertices at 0, a repeated edge at its
 *      smallest value), the explicit path (k-fold, ellipsoidal Čech, full Čech,
 *      witness), the dimension caps 0 and 1 ............ set digests, counts
 *  B2  the full Čech complex's one-ulp facet/coface inversions (36 to 38 on
 *      the recorded build): since 2026-10-13 the builder raises such a
 *      coface to its faces' values instead, so none remain and the three
 *      affected entries are re-recorded ......... set digest, count
 *  B3  cechPersistence above dimension 3 computed on the raised complex: the
 *      diagram is the lowered complex's (the classes between a face and its
 *      coface are shorter than one ulp and drop out), re-recorded ...
 *      .......................................... multisets on the 4D grids
 *  B4  any builder's xPersistence or persistence(xComplex) diagram moved, in
 *      any field (top-dimension and essential classes, zero-length pairs) ... multisets
 *  B5  the extras (k-fold mosaic and diagnostics, box grid, extents and
 *      diagnostics) moved, on xComplex or on xPersistence's complex ... digests
 *  B6  xPersistence's `complex` not the builder's complex (set digest, and
 *      the builder's result itself), or present without `complex: true` ... set digests
 *  B7  (handle life cycle: gone with the handles, which 0.3 does not have)
 *  B8  builder refusals change class or text, on xComplex or xPersistence;
 *      a field refused that 0.3 accepts (46349, 2147483647) or accepted that
 *      it refuses ................................................. messages
 *  B9  output not in the documented order or not a filtration order where
 *      the input was one (face before coface, values non-decreasing), alpha
 *      and Delaunay–Čech included now; the wrong scale ............... live
 * Reducer, dimension 0 (elder rule, rewritten)
 *  R1  H0 pairs moved on ties (tied vertex values, tied edge values, signed
 *      zeros, infinities) ......................... multisets, every field
 *  R2  essential H0 classes miscounted or misvalued with many components ... multisets
 *  R3  pairs not in the documented order ........................ live order check
 *  R4  Betti numbers and curves moved (read off the diagram now, one entry
 *      per dimension of the diagram: the recorded arrays plus zeros), at
 *      t = +Infinity too (the essential classes) and on a diagram with a
 *      class born at +Infinity ..................................... arrays
 * Raw export getPersistentPairs (the oracle hook, not the API)
 *  X1  the insert_simplex_and_subfaces reading lost (missing faces at the
 *      smallest listed coface value, repeats, repeated vertices, unsorted
 *      lists) ............................... diagram multisets per field
 *  X2  simplex pairs not THE persistence pairing of the documented index
 *      filtration (birth/death simplices, dimensions, no reuse) ... a separate
 *      JS column reduction of the same filtration, every field
 *  X3  (persistent Betti numbers: gone with computePersistentBettiNumbers,
 *      a function of the diagram X1 compares)
 *  X4  invalid fields and empty input .................. messages, results
 * Cubical persistence of any dimension
 *  C1  1D, 4D, 5D and 6D grids (random, ties, plateaus, extents of 1, signed
 *      zeros) not GUDHI's multiset, any field up to 2147483647 ... multisets
 *  C2  the 2D and 3D controls moved .............................. multisets
 *  C3  refusals change class or text ............................. messages
 * Zigzag (one function)
 *  Z1  index barcode not the recorded one (GUDHI's = FastZigzag's) . sorted lists
 *  Z2  value barcode not the recorded one (bits of the values) ..... sorted lists
 *  Z3  refusals ........................................... class, messages
 *  Z4  more than the one zigzag function exported ................ API check
 *  Z5  input that is not a zigzag of cell complexes read some way instead of
 *      refused (a face not in the complex, a cell inserted twice, a face
 *      removed before its coface, non-monotone or NaN values;
 *      test/native/test_zigzag_fast.cpp pins the engine's side) ...... messages
 * Rips representatives (not touched; the task asks that they stay valid)
 *  P1  a representative cycle with a non-zero boundary, a cocycle with a
 *      non-zero coboundary, a representative off its pair, or pairs other
 *      than ripsPersistence's without representatives ......... live checks
 *
 * Each run writes a report (path printed at the end): what was compared, and
 * how many getPersistentPairs pairings are the recorded GUDHI pairing as well.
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
  FIELDS, INVALID_FIELDS, builderCases, builderErrorCases, explicitComplexCases, BETTI_VALUES,
  rawListCases, cubicalCases, cubicalErrorCases, zigzagCases, zigzagErrorCases,
  representativeCases,
} from './fixtures/no_gudhi/inputs.mjs';
import { diagramSummary, bitsOf, errorMessage, triples, restrictByDim } from './fixtures/engine_routing/digest.mjs';
import { setDigest, setListing, countsByDimension, closureAndMonotonicity, closeLikeGudhi } from './fixtures/flat_api/digest.mjs';
import { createHash } from 'node:crypto';
import { referencePairing } from './fixtures/no_gudhi/pairing.mjs';
import { farthestPointLandmarks, slotOrderLandmarks, witnessComplex } from './fixtures/witness_voc/reference.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const oracle = JSON.parse(readFileSync(join(here, 'fixtures', 'no_gudhi', 'oracle.json'), 'utf8'));
const REPORT_PATH = process.env.TDA_WASM_NO_GUDHI_REPORT ?? join(tmpdir(), 'tda-wasm-no-gudhi-report.json');
const report = { oracle: oracle.recordedWith, ran: new Date().toISOString(), checks: 0, rawPairings: { cases: 0, sameAsGudhi: 0, differ: [] }, largestField: { checked: 0, skipped: [] } };

const sha = (text) => createHash('sha256').update(text).digest('hex');

await tda.load();

/** The 0.3 maximum field, checked against the recording over the 0.2 maximum. */
const P_MAX = 2147483647;
const P_RECORDED = 46337;

/** A diagram { pairs } as the recorded flat [dimension, birth, death] * m (dimension after dimension). */
function triplesOf(D, factor = 1) {
  const out = [];
  D.pairs.forEach((p, k) => {
    for (let i = 0; i < p.length; i += 2) out.push(k, factor * p[i], factor * p[i + 1]);
  });
  return Float64Array.from(out);
}

/** A complex with every value multiplied by `factor` (2 for the ellipsoidal Čech radius: exact). */
const scaled = (c, factor) => (factor === 1 ? c : { ...c, filtrations: c.filtrations.map((v) => factor * v) });

/** Coordinates as a point cloud. */
const pc = (flat, d) => ({ coords: Float64Array.from(flat), d });
/** An options object without its undefined entries (the defaults apply). */
const defined = (o) => Object.fromEntries(Object.entries(o).filter(([, v]) => v !== undefined));

/**
 * The builder families: the 0.3 complex and persistence functions, the 0.2
 * positional arguments (inputs.mjs) as their (points, options), the scale of
 * their values, and the factor that brings them to the recorded values.
 */
const FAMILIES = {
  kfold: {
    complex: tda.kFoldCoverComplex, persistence: tda.kFoldCoverPersistence, scale: 'squaredRadius',
    args: ([p, k, r2, dim]) => [pc(p, 3), defined({ k, maxSquaredRadius: r2, maxSimplexDim: dim })],
  },
  ellipsoidRips: {
    complex: tda.ellipsoidRipsComplex, persistence: tda.ellipsoidRipsPersistence, scale: 'edgeLength',
    args: ([p, d, neighbors, axes, dim, f]) => [pc(p, d), defined({ neighbors, axes, maxSimplexDim: dim, maxEdgeLength: f })],
  },
  ellipsoidCech: {
    complex: tda.ellipsoidCechComplex, persistence: tda.ellipsoidCechPersistence, scale: 'radius', factor: 2,
    args: ([p, d, neighbors, axes, dim, f]) => [pc(p, d), defined({ neighbors, axes, maxSimplexDim: dim, maxRadius: f === undefined ? undefined : f / 2 })],
  },
  wing: {
    complex: tda.wingComplex, persistence: tda.wingPersistence, scale: 'epsilon',
    args: ([p, q, theta, normals, dim, eps]) => [pc(p, 2), defined({ q, theta, normals, maxSimplexDim: dim, maxEpsilon: eps })],
  },
  box: {
    complex: tda.boxFiltration, persistence: tda.boxFiltrationPersistence, scale: 'growthRadius',
    args: ([p, d, stepSize, growth, maxSteps, dim, boxes]) => [pc(p, d), defined({ stepSize, growth, maxSteps, maxSimplexDim: dim, boxes })],
  },
  cech: {
    complex: tda.cechComplex, persistence: tda.cechPersistence, scale: 'radius',
    args: ([p, d, maxRadius, dim]) => [pc(p, d), defined({ maxRadius, maxSimplexDim: dim })],
  },
  witness: {
    complex: tda.witnessComplex, scale: 'squaredRelaxation',
    args: ([p, d, landmarks, a, dim]) => [pc(p, d), defined({ landmarks, maxSquaredRelaxation: a, maxSimplexDim: dim })],
  },
  alpha: {
    complex: tda.alphaComplex, persistence: tda.alphaPersistence, scale: 'squaredRadius',
    args: ([pts, r2]) => [pc(pts.flatMap((q) => [q.x, q.y, q.z]), 3), defined({ weights: pts.map((q) => q.weight), maxSquaredRadius: r2 })],
  },
  delaunayCech: {
    // The 0.2 Delaunay–Čech Pipeline is cechPersistence (computed on this complex for points in dimension 1 to 3).
    complex: tda.delaunayCechComplex, persistence: tda.cechPersistence, scale: 'radius',
    args: ([p, d, maxRadius, dim]) => [pc(p, d), defined({ maxRadius, maxSimplexDim: dim })],
  },
  rips: {
    complex: tda.ripsComplex, scale: 'edgeLength', ripsPipeline: true,
    args: ([p, d, maxEdgeLength, dim]) => [pc(p, d), defined({ maxEdgeLength, maxSimplexDim: dim })],
  },
};
/** Families whose complexes went through GUDHI's simplex tree, so their simplex order changed. */
const TREE_FAMILIES = new Set(['kfold', 'ellipsoidRips', 'ellipsoidCech', 'wing', 'box', 'cech', 'witness']);

/** { value } or { error: { name, message } } of a call (a raw C++ exception decoded and freed). */
function attempt(run) {
  try {
    return { value: run() };
  } catch (error) {
    if (error instanceof Error) return { error: { name: error.name, message: error.message } };
    return { error: { name: 'C++', message: errorMessage(engine(), () => { throw error; }) } };
  }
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

/**
 * The fields a case runs over: its recorded ones, and 2147483647 where they
 * include 46337 and the recordings over 11 and 46337 agree (see the top of
 * this file). `summaries[p]` are the recorded diagram summaries.
 */
function fieldsOf(name, fields, summaries) {
  if (!fields.includes(P_RECORDED)) return fields;
  const a = summaries[11], b = summaries[P_RECORDED];
  const agree = a && b && (a.error !== undefined ? a.error === b.error : a.multiset === b.multiset);
  if (!agree) {
    report.largestField.skipped.push(name);
    return fields;
  }
  report.largestField.checked++;
  return [...fields, P_MAX];
}
/** The recorded field standing for `p`. */
const recordedField = (p) => (p === P_MAX ? P_RECORDED : p);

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
 * A recorded 0.2 refusal without the wrapper's prefix: the engine's own
 * text, with every vertex list in it increasing (0.2 listed a simplex's
 * vertices decreasing; since 0.3 the messages list them as the complexes
 * do).
 */
function engineText(recorded, prefix) {
  assert.ok(recorded.startsWith(prefix), `the recording "${recorded}" starts with "${prefix}"`);
  return recorded
    .slice(prefix.length)
    .replace(/\[(-?\d+(?:, -?\d+)+)\]/g, (_, list) => `[${list.split(', ').map(Number).sort((a, b) => a - b).join(', ')}]`);
}

/**
 * A diagram (flat pairs) against a recorded summary: same multiset, every
 * bit; with `signedZeroInput` the input holds both -0 and +0, and a birth or
 * death at a zero may carry the other sign (see the top of this file). With
 * `upTo`, only dimensions 0 to upTo are compared (and none above may appear).
 */
function assertDiagram(flatPairs, recorded, what, { signedZeroInput = false, upTo } = {}) {
  report.checks++;
  assert.ok(recorded && !recorded.error, `${what}: the recording holds an error (${recorded?.error}), got pairs`);
  const got = diagramSummary(flatPairs, { full: true });
  if (upTo !== undefined) {
    assert.deepEqual(got.byDim, restrictByDim(recorded.byDim, upTo), `${what}: dimensions 0 to ${upTo}`);
    return;
  }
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

/**
 * The same refusal, or the same diagram. `run` returns a diagram; a
 * recorded refusal is that of the 0.2 persistence call, "Persistence
 * computation failed: " and the engine's text, now a RangeError with the
 * engine's text.
 */
function assertDiagramOrError(run, recorded, what, { signedZeroInput = false, positionsMoved = false, factor = 1, coeff } = {}) {
  const r = attempt(run);
  if (recorded.error !== undefined) {
    report.checks++;
    assert.equal(r.error?.name, 'RangeError', `${what}: refusal class (${r.error?.message})`);
    const want = engineText(recorded.error, 'Persistence computation failed: ');
    if (positionsMoved) assert.equal(normalizeIndices(r.error.message), normalizeIndices(want), `${what}: refusal`);
    else assert.equal(r.error.message, want, `${what}: refusal`);
    return null;
  }
  assert.equal(r.error, undefined, `${what}: unexpected refusal ${r.error?.message}`);
  if (coeff !== undefined) assert.equal(r.value.coeff, coeff, `${what}: coeff`);
  const flat = triplesOf(r.value, factor);
  assertDiagram(flat, recorded, what, { signedZeroInput });
  return flat;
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
    for (let j = 1; j < ids.length; j++) assert.ok(ids[j - 1] < ids[j], `${what}: vertices of simplex ${i} not increasing`);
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
 * then lexicographic order of the increasing vertex lists.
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
    assert.ok(c < 0, `${what}: at value ${b}, [${Array.from(x)}] not before [${Array.from(y)}] in lexicographic order (simplex ${i})`);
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

/**
 * The extras of a builder's result as recorded: every field beside the
 * complex arrays hashed (the 0.2 names: the box filtration's `growth` was
 * `alpha`; `scale` is new and checked on its own).
 */
function extrasOf(result) {
  const out = {};
  for (const [k, v] of Object.entries(result)) {
    if (k === 'vertices' || k === 'offsets' || k === 'filtrations' || k === 'scale') continue;
    out[k === 'growth' ? 'alpha' : k] = sha(JSON.stringify(v, (_key, x) => (ArrayBuffer.isView(x) ? Array.from(x) : typeof x === 'number' && !Number.isFinite(x) ? String(x) : x)));
  }
  return out;
}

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
    test(`${c.name}: complex, persistence of the complex, xPersistence and its complex reproduce the recording`, () => {
      const fam = FAMILIES[c.builder];
      const factor = fam.factor ?? 1;
      const [points, opts] = fam.args(c.args);
      const rec = c.builder === 'witness' ? witnessRecord(c, oracle.builders[c.name]) : oracle.builders[c.name];
      assert.equal(rec.complexError, undefined, 'every recorded builder case has a complex');
      const built = attempt(() => fam.complex(points, opts));
      assert.equal(built.error, undefined, `complex: ${built.error?.message}`);
      const complex = built.value;
      assert.equal(complex.scale, fam.scale, `${c.name}: scale`);
      const recordedScale = scaled(complex, factor);
      // B1, B2: the same set of simplices and value bits; inversions kept as built.
      assertComplexSet(recordedScale, rec.complex, `${c.name} complex`);
      const cm = closureAndMonotonicity(complex);
      assert.equal(cm.missing, rec.complex.missingFacets, `${c.name}: closed`);
      assert.equal(cm.inversions, rec.complex.inversions, `${c.name}: inversions as built`);
      // B9: the documented order (a filtration order where the values allow one), every family.
      assertFiltrationOrder(complex, `${c.name} complex`, { allowInversions: cm.inversions > 0 });
      assertDocumentedOrder(complex, `${c.name} complex`);
      // B5: extras.
      assert.deepEqual(extrasOf(complex), rec.extras, `${c.name}: extras`);
      // B4: the diagram of the complex (or its refusal: a complex with inversions).
      const fields = fieldsOf(c.name, c.fields, rec.twoCall);
      for (const p of fields) {
        const pairs = assertDiagramOrError(() => tda.persistence(complex, { coeff: p }), rec.twoCall[recordedField(p)], `${c.name} persistence(complex) Z/${p}`,
          { positionsMoved: TREE_FAMILIES.has(c.builder), factor, coeff: p });
        if (pairs) assertPairOrder(pairs, `${c.name} persistence(complex) Z/${p}`);
      }
      if (fam.ripsPipeline) {
        // B4: the 0.2 Rips Pipeline is ripsPersistence with maxDim =
        // maxSimplexDim - 1, compared on dimensions 0 to maxDim (its order
        // within a dimension is the Rust engine's, not the reducer's).
        const maxDim = opts.maxSimplexDim - 1;
        for (const p of fieldsOf(`${c.name} ripsPersistence`, c.fields, Object.fromEntries(Object.entries(rec.pipeline).map(([k, v]) => [k, v.pairs])))) {
          const D = tda.ripsPersistence(points, { maxDim, maxEdgeLength: opts.maxEdgeLength, coeff: p });
          assert.equal(D.pairs.length, maxDim + 1, `${c.name} ripsPersistence Z/${p}: dimensions 0 to maxDim`);
          assertDiagram(triplesOf(D), rec.pipeline[recordedField(p)].pairs, `${c.name} ripsPersistence Z/${p}`, { upTo: maxDim });
        }
        // B6: the complex the Pipeline held is the builder's.
        report.checks++;
        assert.equal(setDigest(complex), rec.pipelineWithSimplices.complexSet, `${c.name} Pipeline complex`);
        return;
      }
      if (!fam.persistence) return;
      // B3, B4: xPersistence per field.
      const pipelineFields = fieldsOf(`${c.name} xPersistence`, c.fields, Object.fromEntries(Object.entries(rec.pipeline).map(([k, v]) => [k, v.error !== undefined ? v : v.pairs])));
      for (const p of pipelineFields) {
        const want = rec.pipeline[recordedField(p)];
        assert.equal(want.error, undefined, `${c.name}: the recorded Pipeline Z/${p} has pairs`);
        const r = attempt(() => fam.persistence(points, { ...opts, coeff: p }));
        assert.equal(r.error, undefined, `${c.name} xPersistence Z/${p}: ${r.error?.message}`);
        assert.equal('complex' in r.value, false, `${c.name} xPersistence Z/${p}: no complex unless asked for`);
        assert.equal(r.value.coeff, p);
        assert.equal(r.value.scale, fam.scale);
        const flat = triplesOf(r.value, factor);
        assertDiagram(flat, want.pairs, `${c.name} xPersistence Z/${p}`);
        assertPairOrder(flat, `${c.name} xPersistence Z/${p}`);
      }
      // B6: xPersistence with complex: true.
      const w = attempt(() => fam.persistence(points, { ...opts, coeff: 2, complex: true }));
      assert.equal(rec.pipelineWithSimplices.error, undefined, `${c.name}: the recorded Pipeline with simplices has pairs`);
      assert.equal(w.error, undefined, `${c.name} xPersistence complex: true: ${w.error?.message}`);
      report.checks++;
      assert.equal(setDigest(scaled(w.value.complex, factor)), rec.pipelineWithSimplices.complexSet, `${c.name} xPersistence complex`);
      assertDiagram(triplesOf(w.value, factor), rec.pipelineWithSimplices.pairs, `${c.name} xPersistence complex: true`);
      // The complex is exactly what the builder returns: for the Čech
      // complex of points in dimension 1 to 3, the Delaunay–Čech complex's.
      const same = c.builder === 'cech' && points.d <= 3 ? tda.delaunayCechComplex(points, opts) : complex;
      assert.deepEqual(w.value.complex, same, `${c.name}: xPersistence's complex is the builder's`);
      assert.deepEqual(extrasOf(w.value.complex), c.builder === 'cech' ? {} : rec.extras, `${c.name}: xPersistence's extras`);
    });
  }

  /**
   * B8: the 0.3 refusal of each recorded refusal. `engine(prefix)`: the
   * engine's own text, the recording without the 0.2 prefix; a string: the
   * 0.3 argument check's text.
   */
  const engineRefusal = (prefix) => ({ prefix });
  const REFUSALS = {
    kfold_coplanar: engineRefusal('k-fold cover complex computation failed: '),
    kfold_duplicate_point: engineRefusal('k-fold cover complex computation failed: '),
    kfold_negative_dim: 'maxSimplexDim must be an integer from 0 to 2147483647, got -1',
    kfold_too_few_points: 'points must hold at least k + 3 points (k = 2), got 4',
    kfold_bad_k: 'k must be an integer from 1 to 2147483647, got 0',
    ellipsoid_rips_bad_dimension: 'points.d must be 2 or 3, got 4',
    ellipsoid_rips_bad_k: 'neighbors must be an integer from 2 to 2147483647, got 1',
    ellipsoid_rips_bad_ratio: "axes must be a finite ratio >= 1 or 'pca', got 0.5",
    ellipsoid_cech_negative_dim: 'maxSimplexDim must be an integer from 0 to 2147483647, got -1',
    ellipsoid_cech_bad_cutoff: 'maxRadius must be positive, got -0.5',
    wing_odd_length: 'points.coords must hold a positive whole number of points of 2 coordinates, got length 3',
    wing_bad_q: 'q must lie in [0, 1], got 2',
    wing_bad_normals_length: 'normals must have two coordinates per point (16), got length 3',
    wing_bad_max_eps: 'maxEpsilon must be positive, got -1',
    box_bad_dimension: 'points.d must be 2 or 3, got 4',
    box_bad_step: 'stepSize must be positive, got 0',
    box_bad_alpha: 'growth must lie in [0, 1], got 1.5',
    box_tiny_step: engineRefusal('Box filtration computation failed: '),
    cech_one_point: 'points must hold at least 2 points, got 1',
    cech_bad_radius: 'maxRadius must be positive, got 0',
    cech_4d_negative_dim: 'maxSimplexDim must be an integer from 0 to 2147483647, got -1',
    witness_zero_landmarks: 'landmarks must be an integer from 1 to 2147483647, got 0',
    witness_negative_alpha: 'maxSquaredRelaxation must be non-negative, got -1',
    witness_negative_dim: 'maxSimplexDim must be an integer from 0 to 2147483647, got -1',
    witness_nan: 'points.coords[2] must be finite, got NaN',
  };

  test('B8: builder refusals: the engine keeps its text, the argument checks name the parameter, on xComplex and xPersistence', () => {
    assert.deepEqual(Object.keys(REFUSALS), builderErrorCases().map((e) => e.name));
    for (const e of builderErrorCases()) {
      const fam = FAMILIES[e.builder];
      const [points, opts] = fam.args(e.args);
      const rec = oracle.builderErrors[e.name];
      assert.ok(typeof rec.flat === 'string', `${e.name}: refused in the recording`);
      if (fam.persistence) assert.equal(rec.pipeline, rec.flat, `${e.name}: the recorded Pipeline refusal is the complex's`);
      const want = REFUSALS[e.name];
      const message = typeof want === 'string' ? want : engineText(rec.flat, want.prefix);
      assert.throws(() => fam.complex(points, opts), { name: 'RangeError', message }, `${e.name} complex`);
      if (fam.persistence) assert.throws(() => fam.persistence(points, { ...opts, coeff: 2 }), { name: 'RangeError', message }, `${e.name} xPersistence`);
      report.checks++;
    }
  });

  test('B8: fields on every xPersistence: the 0.3 range (46349 and 2147483647 accepted, 2147483659 and non-primes refused)', () => {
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
      const [points, opts] = fam.args(a);
      for (const p of [...INVALID_FIELDS, 2147483659, P_MAX]) {
        assert.ok(p === P_MAX || p === 2147483659 || typeof oracle.builderInvalidFields[name][String(p)] === 'string', `${name} field ${p}: refused in the recording`);
        if (p === 46349 || p === P_MAX) {
          const D = fam.persistence(points, { ...opts, coeff: p });
          assert.equal(D.coeff, p, `${name} field ${p} accepted`);
          assert.deepEqual(triplesOf(D), triplesOf(fam.persistence(points, { ...opts, coeff: 3 })), `${name} field ${p}: the diagram over Z/3 (no torsion)`);
        } else {
          assert.throws(() => fam.persistence(points, { ...opts, coeff: p }), { name: 'RangeError', message: `coeff must be a prime from 2 to 2147483647, got ${p}` }, `${name} field ${p}`);
        }
        report.checks++;
      }
    }
  });
});

// ---------------------------------------------------------------------------
// R1-R4: explicit complexes (the dimension-0 pass and the pair order)
// ---------------------------------------------------------------------------

/** Betti numbers read off a diagram against a recorded 0.2 array: the same entries, then zeros (one entry per dimension of the diagram). */
function assertBetti(got, recorded, what) {
  assert.ok(Array.isArray(recorded), `${what}: the recording holds numbers (${JSON.stringify(recorded)})`);
  assert.ok(got.length >= recorded.length, `${what}: ${got.length} entries, recorded ${recorded.length}`);
  assert.deepEqual(got.slice(0, recorded.length), recorded, what);
  assert.ok(got.slice(recorded.length).every((b) => b === 0), `${what}: entries past the recorded ones are 0, got ${JSON.stringify(got)}`);
}

/**
 * Betti numbers and curves of a case at the BETTI_VALUES positions `at`
 * against the recording (the curves restricted to those positions).
 */
function assertBettiAt(c, rec, at) {
  const flat = tda.flatten(c.simplices);
  for (const p of [2, 3]) {
    const D = tda.persistence(flat, { coeff: p });
    for (const i of at) assertBetti(Array.from(tda.bettiNumbers(D, BETTI_VALUES[i])), rec.betti[p][i], `${c.name} Betti Z/${p} at ${BETTI_VALUES[i]}`);
    const curves = tda.bettiCurve(D, BETTI_VALUES).map((u) => at.map((i) => u[i]));
    const want = rec.curve[p];
    assert.ok(Array.isArray(want) && curves.length >= want.length, `${c.name} curve Z/${p}: ${curves.length} curves, recorded ${want.length}`);
    assert.deepEqual(curves.slice(0, want.length), want.map((u) => at.map((i) => u[i])), `${c.name} curve Z/${p}`);
    assert.ok(curves.slice(want.length).every((u) => u.every((b) => b === 0)), `${c.name} curve Z/${p}: curves past the recorded ones are 0`);
    report.checks += 2;
  }
}
const AT_PLUS_INFINITY = BETTI_VALUES.flatMap((t, i) => (t === Infinity ? [i] : []));
const BELOW_PLUS_INFINITY = BETTI_VALUES.flatMap((t, i) => (t === Infinity ? [] : [i]));

/** Whether persistence() of the case gives a class born at +Infinity (a vertex valued +Infinity). */
const bornAtInfinity = (c) => tda.persistence(tda.flatten(c.simplices)).pairs.some((p) => p.some((x, i) => i % 2 === 0 && x === Infinity));

describe('explicit complexes: dimension 0 by the elder rule (R1-R4)', () => {
  for (const c of explicitComplexCases()) {
    test(`${c.name}: persistence reproduces the recording`, () => {
      const rec = oracle.explicit[c.name];
      const flat = tda.flatten(c.simplices);
      for (const p of fieldsOf(c.name, c.fields, rec.persistence)) {
        const pairs = assertDiagramOrError(() => tda.persistence(flat, { coeff: p }), rec.persistence[recordedField(p)], `${c.name} Z/${p}`,
          { signedZeroInput: bothZeros(c.simplices.map((s) => s.filtration)), coeff: p });
        if (pairs) assertPairOrder(pairs, `${c.name} Z/${p}`);
      }
    });
    // R4 at every recorded value below +Infinity; +Infinity in the test after
    // these. persistence() gives the pair (+Infinity, +Infinity) for a vertex
    // valued +Infinity (infinite_values_components), a pair bettiNumbers and
    // bettiCurve read like any other.
    test(`${c.name}: Betti numbers and Betti curves reproduce the recording`, () => {
      assertBettiAt(c, oracle.explicit[c.name], BELOW_PLUS_INFINITY);
    });
  }
  // The recorded 0.2 Betti numbers at t = +Infinity are the ranks of the
  // homology of the whole complex: the essential classes, which bettiNumbers
  // and bettiCurve count at every t >= birth, t = +Infinity included
  // (ten_components_tied_vertices: [4, 0]).
  test('R4 at t = +Infinity: the Betti numbers and curves count the essential classes', () => {
    for (const c of explicitComplexCases()) assertBettiAt(c, oracle.explicit[c.name], AT_PLUS_INFINITY);
  });
});

// ---------------------------------------------------------------------------
// X1, X2, X4: the raw export getPersistentPairs
// ---------------------------------------------------------------------------

/** An embind VectorSimplexData of `{ vertices, filtration }[]` (the raw export's input). */
function vectorSimplexData(simplices) {
  const m = engine();
  const out = new m.VectorSimplexData();
  try {
    for (const s of simplices) {
      const data = new m.SimplexData();
      try {
        const vertices = new m.VectorInt();
        try {
          for (const v of s.vertices) vertices.push_back(v);
          data.vertices = vertices;
        } finally {
          vertices.delete();
        }
        data.filtration = s.filtration;
        out.push_back(data);
      } finally {
        data.delete();
      }
    }
    return out;
  } catch (error) {
    out.delete();
    throw error;
  }
}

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
const pairKey = (p) => `${p.dimension}|${p.birth_simplex.join(',')}|${p.death_simplex.join(',')}|${p.birth}|${p.death}`;

describe('the raw export getPersistentPairs by the reducer (X1, X2, X4)', () => {
  for (const c of rawListCases()) {
    test(`${c.name}: getPersistentPairs`, () => {
      const rec = oracle.raw[c.name];
      assert.equal(rec.buildError, undefined, 'every recorded raw list was built');
      const vec = vectorSimplexData(c.simplices);
      try {
        // The complex as insert_simplex_and_subfaces read the list.
        const closed = closeLikeGudhi(c.simplices);
        for (const p of fieldsOf(c.name, c.fields, rec.diagram)) {
          const q = recordedField(p);
          assert.equal(rec.pairs[q]?.error, undefined, `${c.name} Z/${q}: the recording has pairs`);
          const r = attempt(() => simplexPairsOf(engine().getPersistentPairs(vec, p)));
          assert.equal(r.error, undefined, `${c.name} Z/${p}: ${r.error?.message}`);
          const got = r.value;
          // X1: the diagram is the recorded one, every bit.
          const flat = new Float64Array(3 * got.length);
          got.forEach((s, i) => { flat[3 * i] = s.dimension; flat[3 * i + 1] = s.birthTime; flat[3 * i + 2] = s.deathTime; });
          assertDiagram(flat, rec.diagram[q], `${c.name} getPersistentPairs Z/${p}`,
            { signedZeroInput: bothZeros(c.simplices.map((s) => s.filtration)) });
          // X2: the pairing is THE pairing of the documented index filtration
          // (the reference reduction is exact in doubles up to Z/46337).
          const want = referencePairing(closed, q).map((s) => `${s.dimension}|${s.birth.join(',')}|${s.death.join(',')}`).sort();
          const have = got.map((s) => `${s.dimension}|${s.birth_simplex.join(',')}|${s.death_simplex.join(',')}`).sort();
          assert.deepEqual(have, want, `${c.name} Z/${p}: simplex pairs`);
          for (const s of got) {
            assert.equal(s.birth_simplex.length, s.dimension + 1);
            if (s.deathTime === Infinity) assert.deepEqual(s.death_simplex, []);
            else { assert.equal(s.death_simplex.length, s.dimension + 2); assert.ok(s.deathTime > s.birthTime); }
          }
          for (let i = 1; i < got.length; i++) assert.ok(got[i - 1].dimension <= got[i].dimension, `${c.name}: grouped by dimension`);
          report.checks += 2;
          // How often the pairing is also the recorded GUDHI pairing (ties may differ).
          if (Array.isArray(rec.pairs[q]) && p === q) {
            report.rawPairings.cases++;
            const gudhi = rec.pairs[q].map(pairKey).sort();
            const ours = got.map(pairKey).sort();
            if (JSON.stringify(gudhi) === JSON.stringify(ours)) report.rawPairings.sameAsGudhi++;
            else report.rawPairings.differ.push(`${c.name} Z/${p}`);
          }
        }
      } finally {
        vec.delete();
      }
    });
  }

  test('X4: empty input and invalid fields', () => {
    const vec = vectorSimplexData([]);
    try {
      assert.deepEqual(attempt(() => simplexPairsOf(engine().getPersistentPairs(vec, 2))).value, oracle.rawErrors.emptyPairs.value);
    } finally { vec.delete(); }
    const tri = vectorSimplexData([{ vertices: [0, 1, 2], filtration: 1 }]);
    try {
      for (const p of [4, 1, 0, -3]) {
        assert.equal(typeof oracle.rawErrors[`pairs_field_${p}`], 'string', `field ${p}: refused in the recording`);
        assert.deepEqual(attempt(() => simplexPairsOf(engine().getPersistentPairs(tri, p))).error,
          { name: 'C++', message: `coefficient field must be a prime, got ${p}` }, `pairs field ${p}`);
        report.checks++;
      }
      // Refused by the 0.2 build (its maximum was 46337), accepted now.
      for (const p of [46349, P_MAX]) {
        const got = attempt(() => simplexPairsOf(engine().getPersistentPairs(tri, p)));
        assert.equal(got.error, undefined, `pairs field ${p}: ${got.error?.message}`);
        assert.deepEqual(got.value.map((s) => [s.dimension, s.birthTime, s.deathTime]), [[0, 1, Infinity]], `pairs field ${p}`);
        report.checks++;
      }
    } finally { tri.delete(); }
  });
});

// ---------------------------------------------------------------------------
// C1-C3: cubical persistence of any dimension
// ---------------------------------------------------------------------------

/** The 0.2 (dims fastest axis first, data) as a 0.3 image (shape in NumPy's order). */
const image = (dims, data) => ({ values: Float64Array.from(data), shape: [...dims].reverse() });

describe('cubical persistence of any dimension (C1-C3)', () => {
  for (const c of cubicalCases()) {
    test(`${c.name} (${c.dims.join('x')}): the recorded multiset, every field`, () => {
      const rec = oracle.cubical[c.name];
      for (const p of fieldsOf(c.name, c.fields, rec.fields)) {
        const pairs = assertDiagramOrError(() => tda.cubicalPersistence(image(c.dims, c.data), { coeff: p }), rec.fields[recordedField(p)], `${c.name} Z/${p}`,
          { signedZeroInput: bothZeros(c.data), coeff: p });
        if (pairs) assert.equal(tda.cubicalPersistence(image(c.dims, c.data), { coeff: p }).pairs.length, c.dims.length + 1, `${c.name}: H0 to H${c.dims.length}`);
      }
    });
  }
  const CUBICAL_REFUSALS = {
    empty_dims: 'image.shape must have from 1 to 16 axes, got 0',
    zero_extent_4d: 'image.shape[2] must be an integer from 1 to 4294967295, got 0',
    size_mismatch_1d: 'image.values must have one value per cell of the shape (5), got length 3',
    size_mismatch_4d: 'image.values must have one value per cell of the shape (16), got length 15',
    nan_1d: 'image.values[1] must be finite, got NaN',
    nan_4d: 'image.values[15] must be finite, got NaN',
    fractional_extent: 'image.shape[1] must be an integer from 1 to 4294967295, got 2.5',
  };
  test('C3: refusals name the parameter', () => {
    assert.deepEqual(Object.keys(CUBICAL_REFUSALS), cubicalErrorCases().map((e) => e.name));
    for (const e of cubicalErrorCases()) {
      assert.equal(typeof oracle.cubicalErrors[e.name], 'string', `${e.name}: refused in the recording`);
      assert.throws(() => tda.cubicalPersistence(image(e.dims, e.data), { coeff: 2 }), { name: 'RangeError', message: CUBICAL_REFUSALS[e.name] }, e.name);
      report.checks++;
    }
    const line = image([5], [1, 0, 2, 0, 1]);
    const hyper = image([2, 2, 2, 2], new Array(16).fill(0).map((_, i) => i % 3));
    for (const p of [...INVALID_FIELDS, 2147483659, P_MAX]) {
      for (const [name, grid] of [['1d', line], ['4d', hyper]]) {
        if (p === 46349 || p === P_MAX) {
          // Refused by the 0.2 build, accepted now: the diagram over Z/3 (cubical grids of these sizes have no torsion).
          assert.deepEqual(triplesOf(tda.cubicalPersistence(grid, { coeff: p })), triplesOf(tda.cubicalPersistence(grid, { coeff: 3 })), `${name} field ${p}`);
        } else {
          if (p !== 2147483659) assert.equal(typeof oracle.cubicalErrors[`field_${p}_${name}`], 'string', `${name} field ${p}: refused in the recording`);
          assert.throws(() => tda.cubicalPersistence(grid, { coeff: p }), { name: 'RangeError', message: `coeff must be a prime from 2 to 2147483647, got ${p}` }, `${name} field ${p}`);
        }
        report.checks++;
      }
    }
  });
});

// ---------------------------------------------------------------------------
// Z1-Z5: zigzag, one function
// ---------------------------------------------------------------------------

/** The 0.2 operations ({ op_type, cell_id, boundary, dimension, filtration }) as 0.3 ones, with or without their values. */
function opsOf(ops, withValues) {
  return ops.map((o) => {
    const value = withValues ? o.filtration : undefined;
    if (o.op_type === 0) return tda.insertOp(o.cell_id, o.boundary, o.dimension, value);
    if (o.op_type === 1) return tda.removeOp(o.cell_id, value);
    // Neither an insertion nor a removal (the 0.2 op_type 2).
    return withValues ? { type: 'replace', cell: o.cell_id, value } : { type: 'replace', cell: o.cell_id };
  });
}
/** Per-dimension bars as the recorded sorted [dimension, birth, death] lists (index form: -1 for a bar alive at the end). */
const indexForm = (indexPairs) => indexPairs.flatMap((p, k) => {
  const out = [];
  for (let i = 0; i < p.length; i += 2) out.push([k, p[i], p[i + 1] === Infinity ? -1 : p[i + 1]]);
  return out;
}).sort((x, y) => x[0] - y[0] || x[1] - y[1] || x[2] - y[2]);
const valueForm = (pairs) => pairs.flatMap((p, k) => {
  const out = [];
  for (let i = 0; i < p.length; i += 2) out.push([k, p[i], p[i + 1]]);
  return out;
}).sort((x, y) => x[0] - y[0] || x[1] - y[1] || x[2] - y[2]).map(([d, b, e]) => [d, bitsOf(b), bitsOf(e)]);
const listOrDigest = (list) => (list.length <= 60 ? list : { count: list.length, digest: sha(JSON.stringify(list)) });

describe('zigzag persistence, one function (Z1-Z5)', () => {
  test('Z4: one zigzag function is exported', () => {
    assert.deepEqual(Object.keys(tda).filter((k) => /zigzag/i.test(k)), ['zigzagPersistence']);
  });
  for (const c of zigzagCases()) {
    test(`${c.name}: the recorded barcodes`, () => {
      const rec = oracle.zigzag[c.name];
      const idx = tda.zigzagPersistence(opsOf(c.ops, false));
      const fil = tda.zigzagPersistence(opsOf(c.ops, true));
      assert.equal(idx.pairs, undefined, `${c.name}: no value pairs without values`);
      assert.deepEqual(listOrDigest(indexForm(idx.indexPairs)), rec.index, `${c.name} index barcode`);
      assert.deepEqual(fil.indexPairs, idx.indexPairs, `${c.name}: the index barcode does not depend on the values`);
      assert.deepEqual(listOrDigest(valueForm(fil.pairs)), rec.filtered, `${c.name} value barcode`);
      report.checks += 3;
    });
  }
  test('Z5: input that is not a zigzag of cell complexes is refused, naming the operation', () => {
    const ins = (cell, boundary, dimension, filtration = 0) => ({ op_type: 0, cell_id: cell, boundary, dimension, filtration });
    const rem = (cell, filtration = 0) => ({ op_type: 1, cell_id: cell, boundary: [], dimension: 0, filtration });
    const refused = [
      [[ins(0, [], 0), ins(1, [], 0), rem(1), ins(2, [0, 1], 1)], 'zigzag: operation 3 inserts cell 2 with the face 1, which is not in the complex'],
      [[ins(0, [], 0), ins(0, [], 0)], 'zigzag: operation 1 inserts cell 0, which is already in the complex'],
      [[ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 1), rem(0)], 'zigzag: operation 3 removes cell 0 while its coface 2 is still in the complex'],
      [[ins(0, [], 0), ins(1, [], 0), ins(2, [0, 1], 2)], 'zigzag: operation 2 inserts cell 2 of dimension 2 with the face 0 of dimension 0'],
    ];
    for (const [ops, message] of refused) {
      assert.throws(() => tda.zigzagPersistence(opsOf(ops, false)), { name: 'RangeError', message });
      assert.throws(() => tda.zigzagPersistence(opsOf(ops, true)), { name: 'RangeError', message });
      report.checks += 2;
    }
    const wiggle = [ins(0, [], 0, 0), ins(1, [], 0, 2), ins(2, [0, 1], 1, 1)];
    assert.throws(() => tda.zigzagPersistence(opsOf(wiggle, true)), {
      name: 'RangeError',
      message: 'zigzag: filtration values must be monotone (all non-decreasing or all non-increasing); operation 2 goes from 2.000000 to 1.000000 after the values went the other way',
    });
    assert.ok(tda.zigzagPersistence(opsOf(wiggle, false)).indexPairs[0].length > 0, 'the index form ignores the values');
    assert.throws(() => tda.zigzagPersistence(opsOf([ins(0, [], 0, NaN)], true)), { name: 'RangeError', message: 'zigzag: operation 0 has a NaN filtration value' });
    const down = [ins(0, [], 0, 3), ins(1, [], 0, 2), ins(2, [0, 1], 1, 1)];
    assert.deepEqual(valueForm(tda.zigzagPersistence(opsOf(down, true)).pairs).map(([d, b, e]) => [d, b, e]),
      valueForm([Float64Array.of(1, 2, 3, Infinity)]), 'non-increasing values: endpoints swapped');
    report.checks += 4;
  });

  const ZIGZAG_REFUSALS = {
    empty: 'ops must hold at least one operation',
    bad_op_type: 'ops[0].type must be "insert" or "remove", got "replace"',
    unknown_face: 'zigzag: operation 1 inserts the edge 1 with 1 face; an edge has two vertices',
    remove_unknown: 'zigzag: operation 1 removes cell 3, which is not in the complex',
    negative_dimension: 'ops[0].dim must be an integer from 0 to 2147483647, got -1',
    fractional_cell_id: 'ops[0].cell must be an integer from -2147483648 to 2147483647, got 0.5',
  };
  test('Z3: refusals, with and without values', () => {
    assert.deepEqual(Object.keys(ZIGZAG_REFUSALS), zigzagErrorCases().map((e) => e.name));
    for (const e of zigzagErrorCases()) {
      const rec = oracle.zigzagErrors[e.name];
      assert.ok(typeof rec.index === 'string' && typeof rec.filtered === 'string', `${e.name}: refused in the recording`);
      const want = { name: 'RangeError', message: ZIGZAG_REFUSALS[e.name] };
      assert.throws(() => tda.zigzagPersistence(opsOf(e.ops, false)), want, `${e.name} index`);
      assert.throws(() => tda.zigzagPersistence(opsOf(e.ops, true)), want, `${e.name} values`);
      report.checks += 2;
    }
  });
});

// ---------------------------------------------------------------------------
// P1: Rips representatives stay valid
// ---------------------------------------------------------------------------
describe('Rips representatives stay valid (P1)', () => {
  for (const c of representativeCases()) {
    const fields = [...c.fields, P_MAX];
    test(`${c.name}: pairs = ripsPersistence's, every ${c.kind === 'cycles' ? 'cycle has zero boundary' : 'cocycle is supported in its bar'}, Z/${fields.join(', Z/')}`, () => {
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
      const points = pc(c.points, c.dim);
      for (const p of fields) {
        const r = tda.ripsPersistence(points, { maxDim: c.maxDim, maxEdgeLength: c.threshold, coeff: p, representatives: { kind: c.kind } });
        const plain = tda.ripsPersistence(points, { maxDim: c.maxDim, maxEdgeLength: c.threshold, coeff: p });
        assert.equal(diagramSummary(triplesOf(r)).multiset, diagramSummary(triplesOf(plain)).multiset, `${c.name} Z/${p}: pairs`);
        assert.equal(r.representatives.kind, c.kind);
        const reps = tda.materialize(r.representatives);
        assert.ok(reps.length > 0, `${c.name}: some representatives`);
        const P = BigInt(p);
        for (const rep of reps) {
          assert.equal(rep.birth, r.pairs[rep.dim][2 * rep.pairIndex], `${c.name} Z/${p}: the representative's birth is its pair's`);
          assert.equal(rep.death, r.pairs[rep.dim][2 * rep.pairIndex + 1], `${c.name} Z/${p}: the representative's death is its pair's`);
          assert.ok(rep.simplices.every((ids) => ids.length === rep.dim + 1), `${c.name}: simplex sizes`);
          if (c.kind === 'cycles') {
            // The boundary over Z/p, in BigInt (products reach 2^62 at p = 2147483647).
            const bd = new Map();
            rep.simplices.forEach((ids, i) => {
              if (ids.length < 2) return;
              const coef = BigInt(((rep.coefficients[i] % p) + p) % p);
              for (let j = 0; j < ids.length; j++) {
                const face = ids.filter((_, t) => t !== j).join(',');
                bd.set(face, ((bd.get(face) ?? 0n) + (j % 2 === 0 ? 1n : P - 1n) * coef) % P);
              }
            });
            for (const [face, v] of bd) assert.equal(v, 0n, `${c.name} Z/${p}: boundary of the [${rep.birth}, ${rep.death}) cycle has ${face}`);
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
