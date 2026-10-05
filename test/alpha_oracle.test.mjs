/**
 * Weighted alpha, end to end through the built wasm and the public API,
 * against an oracle recorded from the engine BEFORE the bulk builder
 * (src/geom/alpha_complex.hpp) and the direct reducer
 * (src/geom/twist_persistence.hpp) replaced the per-simplex builder, the
 * GUDHI simplex tree and GUDHI's annotation-matrix cohomology on the alpha
 * paths.
 *
 * Oracle: test/fixtures/alpha_oracle/oracle.json, written by record.mjs from
 * a build of feat/flat-abi at 683055fd; inputs from inputs.mjs (seeded,
 * platform-independent). For every case it holds the sha256 of the full
 * simplex stream (every simplex, its position, its vertex order, every value
 * bit) and of the diagram (every pair, its position, every bit) per field.
 * Each run writes a report of what it compared (path printed at the end).
 *
 * FAILURE LIST, written before the code. "how" says what catches it:
 *   oracle  = this file's recorded digests (legacy object method, Flat,
 *             Pipeline with and without simplices, Handle)
 *   native  = test/native/test_alpha_fast.cpp (bulk builder against a frozen
 *             copy of the old one, both fed ONE triangulation) or
 *             test/native/test_alpha_persistence.cpp (against GUDHI itself)
 *   live    = this file, pipeline pairs against computePersistence (GUDHI) on
 *             the same complex in the same build
 *
 * Builder
 *  F1  a face missing, duplicated or invented (enumeration, dedupe, hidden or
 *      isolated vertices, vertex ids past 2^16) .................. oracle, native
 *  F2  one dimension swept in a different order than lexicographic: the
 *      Gabriel propagation assigns differently at near-ties ........ oracle, native
 *  F3  a facet-table entry naming the wrong facet, or the wrong vertex as
 *      the one opposite it (wrong Gabriel test) ...................... oracle, native
 *  F4  value bits moved: power spheres from a different vertex order,
 *      memoized for the wrong simplex, min/max operands swapped (NaN-
 *      sensitive), far-from-origin or two-scale input ............... oracle, native
 *  F5  -0 turned into +0 (unweighted vertex values are exactly -0) .... oracle
 *  F6  the cutoff: drop f > bound, keep NaN, keep a value equal to the
 *      bound, a non-positive raw bound means unbounded, a bound below
 *      every edge leaves the vertices ................................ oracle, native
 *  F7  lower-rank input: coincident (max weight, first index on a tie,
 *      value -w), collinear (1D regular triangulation), coplanar (2D) .. oracle, native
 *  F8  hidden (redundant) weighted points and non-Gabriel vertices .... oracle, native
 *  F9  weights: zero and positive accepted, negative refused with
 *      today's message ............................................. oracle, native
 *  F10 1 to 6 points .............................................. oracle, native
 *  F11 exact duplicate points: Geogram picks the surviving site with a
 *      randomized insertion order, so today's output moves between calls
 *      (simplices, values and diagram); the new builder must give the same
 *      output for the same triangulation ............ native (shared
 *      triangulation); here counts, invariants and live pairs only
 *  F12 cospherical lattices (cubic, FCC, BCC, 2D grid): mass value ties .. oracle, native
 *  F13 order among equal values: GUDHI's (value, then reverse
 *      lexicographic on decreasing vertex lists), -0 equal to +0 ....... oracle, native
 *  F14 size: 10,000 points here, 100,000 in the benchmark; memory ...... oracle, benchmark
 *  F15 NaN/Infinity/missing input refused at the boundary, same text .. oracle
 *  F16 non-finite VALUES from finite input: +Infinity orders like GUDHI;
 *      NaN has no order (the old path ran it through std::stable_sort with
 *      a comparator that is then not a strict weak order: undefined
 *      behaviour) and is now refused on every path ......... oracle (inf), this file (NaN)
 *  F17 builder errors (Geogram returning no tetrahedra) keep their text
 *      on every path ................................................ oracle, native
 * Emission (src/persistent_cohomology.cpp)
 *  F18 legacy object method: same stream, same vertices/dimension/counts . oracle
 *  F19 Flat: same typed arrays, lazy .simplices the same ............. oracle
 *  F20 Pipeline with and without simplices; the empty-complex refusal .. oracle
 *  F21 Handle: numSimplices, simplices(), persistence() per field and
 *      repeated, dispose(), count back to 0, freed-id messages ........ oracle
 * Reducer (src/geom/twist_persistence.hpp)
 *  F22 Z/2 pairs: same values, same order as GUDHI's cohomology, zero-
 *      length pairs dropped by GUDHI's rule (death - birth > 0) ...... oracle, native, live
 *  F23 Z/3, Z/5, Z/11 and Z/46337 the same; torsion (RP^2) ........... oracle, native, live
 *  F24 essential classes when a cutoff leaves several components and
 *      open H1/H2 classes, in GUDHI's order (H0: union-find roots in
 *      filtration order, then GUDHI's unordered_map; higher: creator
 *      order) ...................................................... oracle, native, live
 *  F25 top-dimensional classes (persistence_dim_max semantics) ........ oracle, native
 *  F26 vertex-only complexes and single vertices ..................... oracle, native
 *  F27 invalid fields: wrapper messages unchanged; raw exports keep
 *      GUDHI's Field_Zp messages under "[persistence] " .............. oracle, native
 *  F28 monotonicity: the fused and handle paths lowered faces valued
 *      above a coface before reducing; alpha values are monotone by
 *      construction (ascending repair sweep), so that lowering is the
 *      identity and is not needed ................................... native
 *  F29 peak wasm memory must not grow ................................ benchmark
 *
 * Flat API (feat/flat-api): the legacy object method and its Flat twin are
 * one method now. computeWeightedAlphaComplex returns the Flat arrays (same
 * order: GUDHI's), so F18 and F19 check those arrays against the recording,
 * flatComplexStats() against the recorded vertices/dimension/counts, and
 * materialize() against the old objects; both recorded error messages (legacy
 * and Flat, identical) are what the merged method says. Pipelines return
 * { pairs, complex, extras } and Handle.persistence() a Float64Array. The
 * live two-call check compares the diagram as a MULTISET: computePersistence
 * now puts the complex in the documented order (value, dimension, colex) and
 * lists its pairs in that order, while the pipeline reduces in the builder's
 * (GUDHI's) order and keeps the recorded pair order.
 *
 * No GUDHI in the module (2026-10-05, test/no_gudhi.test.mjs): the reducer's
 * dimension-0 pass is the elder rule, written from its definition, and lists
 * its pairs in the documented order (finite pairs by death edge, then the
 * essential classes by birth vertex) instead of GUDHI's union-find order (F24:
 * roots in vertex order, then GUDHI's unordered_map). The pipeline still
 * reduces in the builder's order, so a diagram whose dimension-0 classes moved
 * (a cutoff leaving several components) is compared as a MULTISET: every
 * recorded diagram now carries one (`multiset`, added by add_multisets.mjs
 * from the integration build at 33d94e62, whose ordered digests are the
 * recording), and the pairs must be in the documented order. A diagram whose
 * order did not move still matches its ordered digest; the report counts both.
 */
import { before, after, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology, materialize, flatComplexStats } from '../dist/persistent_cohomology.js';
import { oracleCases, errorCases, nanValueCases, INVALID_FIELDS } from './fixtures/alpha_oracle/inputs.mjs';
import {
  complexDigest, simplicesToFlat, pairsDigest, dimensionCounts, hexBits,
  errorMessage, coordsOf,
} from './fixtures/alpha_oracle/digest.mjs';
import { multisetDigest } from './fixtures/engine_routing/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const oracle = JSON.parse(readFileSync(join(here, 'fixtures', 'alpha_oracle', 'oracle.json'), 'utf8'));
const MAX_PRIME = 46337;
const REPORT_PATH = process.env.TDA_WASM_ALPHA_ORACLE_REPORT ?? join(tmpdir(), 'tda-wasm-alpha-oracle-report.json');
const report = { oracle: oracle.recordedWith, ran: new Date().toISOString(), cases: {}, checks: 0 };

/** Equal digests, or a message that says where a small stream first differs. */
function assertComplex(flat, recorded, what) {
  report.checks++;
  const got = complexDigest(flat);
  if (got === recorded.sha256) return got;
  let where = '';
  if (recorded.full) {
    const bits = hexBits(flat.filtrations);
    const n = Math.max(bits.length, recorded.full.filtrationBits.length);
    for (let i = 0; i < n; i++) {
      const a = Array.from(flat.vertices.slice(flat.offsets[i], flat.offsets[i + 1])).join(',');
      const b = recorded.full.vertices.slice(recorded.full.offsets[i], recorded.full.offsets[i + 1]).join(',');
      if (a !== b || bits[i] !== recorded.full.filtrationBits[i]) {
        where = ` (first difference at simplex ${i}: [${a}] ${bits[i]} vs [${b}] ${recorded.full.filtrationBits[i]})`;
        break;
      }
    }
  }
  assert.fail(`${what}: simplex stream differs from the recording${where}`);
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

describe('weighted alpha against the recorded oracle', () => {
  let g;
  let module;
  before(async () => {
    g = new GudhiPersistentCohomology();
    await g.initialize();
    module = g.module;
  });
  after(() => {
    writeFileSync(REPORT_PATH, JSON.stringify(report, null, 1) + '\n');
    console.log(`# alpha oracle report: ${REPORT_PATH} (${report.checks} digest checks)`);
  });

  test('the oracle file and the input generator describe the same cases', () => {
    assert.deepEqual(Object.keys(oracle.cases), oracleCases().map((c) => c.name));
  });

  for (const c of oracleCases()) {
    test(`${c.name}: legacy, Flat, Pipeline and Handle reproduce the recording`, () => {
      const rec = oracle.cases[c.name];
      const r = c.maxSquaredRadius;
      const row = (report.cases[c.name] = { n: c.points.length, maxSquaredRadius: r ?? null });

      if (rec.error) {
        // legacy and Flat (one method now) recorded the same message
        assert.equal(rec.error.flat, rec.error.legacy);
        assert.equal(errorMessage(module, () => g.computeWeightedAlphaComplex(c.points, r)), rec.error.legacy);
        assert.equal(errorMessage(module, () => g.computeWeightedAlphaPipeline(c.points, r, 2)), rec.error.pipeline);
        assert.equal(errorMessage(module, () => g.buildWeightedAlphaComplexHandle(c.points, r).dispose()), rec.error.handle);
        assert.equal(g.complexHandleCount(), 0);
        row.error = rec.error.legacy;
        return;
      }

      if (rec.deterministic === false) {
        // F11: today's output moves between calls; pin what does not.
        const pipe = g.computeWeightedAlphaPipeline(c.points, r, 2, { withSimplices: true });
        assert.deepEqual(dimensionCounts(pipe.complex), rec.dimensionCounts);
        assertFiltration(pipe.complex, c.name);
        for (const field of c.fields) {
          const p = g.computeWeightedAlphaPipeline(c.points, r, field, { withSimplices: true });
          const twoCall = g.computePersistence(p.complex, field);
          // same diagram; computePersistence lists it in the documented order
          assert.equal(multisetDigest(p.pairs), multisetDigest(twoCall), `${c.name}: live Z/${field}`);
          report.checks++;
        }
        row.deterministic = false;
        row.dimensionCounts = rec.dimensionCounts;
        return;
      }

      // F18, F19 (one method now): the typed arrays the Flat method returned,
      // the legacy object's vertices/dimension/counts, and its objects.
      const legacy = g.computeWeightedAlphaComplex(c.points, r);
      const digest = assertComplex(legacy, rec.complex, `${c.name} legacy (typed arrays)`);
      const stats = flatComplexStats(legacy);
      assert.equal(stats.vertices, rec.complex.vertices);
      assert.equal(stats.dimension, rec.complex.dimension);
      assert.deepEqual(stats.dimensionCounts, rec.complex.dimensionCounts);
      row.complex = digest;
      assertComplex(simplicesToFlat(materialize(legacy)), rec.complex, `${c.name} materialize()`);
      // the same complex from Float64Array [x, y, z, weight] * n input
      assertComplex(g.computeWeightedAlphaComplex(Float64Array.from(coordsOf(c.points)), r), rec.complex, `${c.name} Float64Array input`);

      // F21: Handle, every field, persistence asked twice.
      const handle = g.buildWeightedAlphaComplexHandle(c.points, r);
      try {
        assert.equal(handle.numSimplices, rec.complex.count);
        assertComplex(handle.simplices(), rec.complex, `${c.name} Handle.simplices()`);
        for (const [field, recPairs] of Object.entries(rec.pairs)) {
          if (recPairs.error) {
            assert.equal(errorMessage(module, () => handle.persistence(Number(field))), recPairs.error);
            continue;
          }
          assertPairs(handle.persistence(Number(field)), recPairs, `${c.name} Handle Z/${field}`);
        }
        if (rec.pairs[2] && !rec.pairs[2].error) {
          assertPairs(handle.persistence(2), rec.pairs[2], `${c.name} Handle Z/2 again`);
        }
      } finally {
        handle.dispose();
      }
      assert.equal(g.complexHandleCount(), 0);

      // F20, F22-F26: Pipeline, every field; with simplices on Z/2.
      row.pairs = {};
      for (const [field, recPairs] of Object.entries(rec.pairs)) {
        const f = Number(field);
        if (recPairs.error) {
          assert.equal(errorMessage(module, () => g.computeWeightedAlphaPipeline(c.points, r, f)), recPairs.error);
          row.pairs[field] = recPairs.error;
          continue;
        }
        const pipe = g.computeWeightedAlphaPipeline(c.points, r, f, { withSimplices: f === 2 });
        row.pairs[field] = assertPairs(pipe.pairs, recPairs, `${c.name} Pipeline Z/${field}`);
        if (f === 2) {
          assertComplex(pipe.complex, rec.complex, `${c.name} Pipeline complex`);
        } else {
          assert.equal(pipe.complex, null);
        }
        // live: the explicit-complex path on the same complex, same build. The
        // pipeline's pairs are the recording's, in its order; computePersistence
        // lists the same multiset in the documented order.
        if (f !== MAX_PRIME) {
          const twoCall = g.computePersistence(legacy, f);
          assert.equal(multisetDigest(twoCall), multisetDigest(pipe.pairs), `${c.name} two-call Z/${field}`);
          report.checks++;
        }
      }
    });
  }

  test('F6: an infinite bound and a non-positive raw bound both mean unbounded', () => {
    const c = oracleCases().find((x) => x.name === 'uniform_weighted_300');
    const rec = oracle.cases[c.name];
    assertComplex(g.computeWeightedAlphaComplex(c.points, Infinity), rec.complex, 'Infinity bound');
    for (const sentinel of [0, -5]) {
      assertComplex(module.weightedAlphaComplexFlat(coordsOf(c.points), sentinel), rec.complex, `raw bound ${sentinel}`);
      assertPairs(module.weightedAlphaPipeline(coordsOf(c.points), sentinel, 2, false).pairs, rec.pairs[2], `raw pipeline bound ${sentinel}`);
    }
  });

  test('F15, F9, F6: invalid input is refused on every path with the recorded message', () => {
    for (const e of errorCases()) {
      const rec = oracle.errors[e.name];
      // legacy and Flat (one method now) recorded the same message
      assert.equal(rec.flat, rec.legacy, `${e.name}: recorded legacy = Flat`);
      assert.equal(errorMessage(module, () => g.computeWeightedAlphaComplex(e.points, e.maxSquaredRadius)), rec.legacy, `${e.name} legacy`);
      assert.equal(errorMessage(module, () => g.computeWeightedAlphaPipeline(e.points, e.maxSquaredRadius, 2)), rec.pipeline, `${e.name} Pipeline`);
      assert.equal(errorMessage(module, () => g.buildWeightedAlphaComplexHandle(e.points, e.maxSquaredRadius).dispose()), rec.handle, `${e.name} Handle`);
    }
    assert.equal(g.complexHandleCount(), 0);
  });

  test('F27: invalid coefficient fields keep their messages, wrapper and raw', () => {
    const valid = oracleCases().find((c) => c.name === 'tetra_4_weighted').points;
    for (const [field, rec] of Object.entries(oracle.fieldErrors)) {
      const f = Number(field);
      const handle = g.buildWeightedAlphaComplexHandle(valid);
      try {
        if ('pipeline' in rec) {
          assert.equal(errorMessage(module, () => g.computeWeightedAlphaPipeline(valid, undefined, f)), rec.pipeline);
          assert.equal(errorMessage(module, () => handle.persistence(f)), rec.handle);
          assert.equal(errorMessage(module, () => g.computePersistence(g.computeWeightedAlphaComplex(valid), f)), rec.twoCall);
        }
        assert.equal(errorMessage(module, () => module.weightedAlphaPipeline(coordsOf(valid), 0, f, false)), rec.rawPipeline, `raw pipeline field ${field}`);
        assert.equal(errorMessage(module, () => module.complexHandlePersistence(handle.id, f)), rec.rawHandle, `raw handle field ${field}`);
      } finally {
        handle.dispose();
      }
    }
    assert.deepEqual(Object.keys(oracle.fieldErrors).map(Number).filter((f) => INVALID_FIELDS.includes(f)).sort(), [...INVALID_FIELDS].sort());
    assert.equal(g.complexHandleCount(), 0);
  });

  test('F21: handles count up and back down; freed ids keep their messages', () => {
    const valid = oracleCases().find((c) => c.name === 'tetra_4_weighted').points;
    const handles = [0, 1, 2].map(() => g.buildWeightedAlphaComplexHandle(valid));
    assert.equal(g.complexHandleCount(), 3);
    const id = handles[1].id;
    handles[1].dispose();
    handles[1].dispose();
    assert.equal(g.complexHandleCount(), 2);
    const rec = oracle.handleErrors;
    const withoutId = (m) => (m === null ? null : m.split(String(id)).join('<id>'));
    assert.equal(withoutId(errorMessage(module, () => module.complexHandleSimplices(id))), rec.rawSimplicesOfFreedHandle);
    assert.equal(withoutId(errorMessage(module, () => module.complexHandlePersistence(id, 2))), rec.rawPersistenceOfFreedHandle);
    assert.equal(module.complexHandleFree(id), rec.rawFreeOfFreedHandle);
    assert.equal(withoutId(errorMessage(module, () => handles[1].persistence())), rec.persistenceAfterDispose);
    // the others still answer
    assertPairs(handles[0].persistence(2), oracle.cases.tetra_4_weighted.pairs[2], 'tetra_4_weighted Handle after another was freed');
    handles[0].dispose();
    handles[2].dispose();
    assert.equal(g.complexHandleCount(), 0);
  });

  test('F16: a filtration with NaN values is refused on every path', () => {
    for (const c of nanValueCases()) {
      const pattern = /^Alpha complex computation failed: .*NaN/;
      assert.match(errorMessage(module, () => g.computeWeightedAlphaComplex(c.points)), pattern);
      assert.match(errorMessage(module, () => g.computeWeightedAlphaPipeline(c.points)), pattern);
      assert.match(errorMessage(module, () => g.buildWeightedAlphaComplexHandle(c.points).dispose()), pattern);
      assert.equal(g.complexHandleCount(), 0);
      report.cases[c.name] = { refused: errorMessage(module, () => g.computeWeightedAlphaPipeline(c.points)) };
    }
  });
});
