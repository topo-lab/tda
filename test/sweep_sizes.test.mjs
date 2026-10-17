/**
 * The builders the size sweep found slower than Python on small inputs
 * (benchmarks/python_comparison/SWEEP.md: the weighted alpha complex at 10
 * and 30 points, the Delaunay–Čech complex and the Čech handle and Pipeline
 * at 10 to 50), end to end through the public API, against the oracle
 * recorded from the engine BEFORE they were made faster
 * (test/fixtures/sweep_sizes/oracle.json, written by record.mjs from a build
 * of feat/no-gudhi at a0addb98; inputs from inputs.mjs). The oracle's calls
 * are the 0.2 API's (fixtures/sweep_sizes/run.mjs, kept for record.mjs);
 * the 0.3 calls that stand for them are below, in runAlpha and
 * runDelaunayCech.
 *
 * What "the same" means here: every complex the same SET (vertex ids, every
 * value bit), every diagram the same MULTISET of pairs with every value bit,
 * in every dimension, and in the same order. The complexes' order changed in
 * 0.3 (documented: value, then dimension, then lexicographic on the
 * increasing vertex lists; the 0.2 order was GUDHI's simplex tree's), so
 * each complex is checked to be in the documented order, and the recorded
 * ordered digest is reproduced from it re-sorted into the 0.2 order
 * (simplexTreeOrder of fixtures/flat_api/digest.mjs). The diagrams' order is
 * unchanged and compared as recorded.
 *
 * FAILURE LIST, written before the changes: F1 the filtration-order sort
 * giving another permutation in one of its size classes: up to 64 keys, the
 * comparison range, 8-bit passes, 16-bit passes; equal values (the
 * cospherical grid ties many) ......... documented-order check and the 0.2
 * ordered digests, 15 to 7,843 simplices F2 faces and facet tables
 * (faces_from_cells) losing, duplicating or misindexing a simplex once its
 * buffers are reused or reserved ........ set digests, and the persistence
 * multisets the facet tables drive F3 the Čech ball of a simplex whose
 * vertices tie in a coordinate (repeated points, a grid) found from another
 * vertex order ... values of the repeated-points and grid cases F4 the
 * triangulation stage (archive/cpp:test/native/regular_triangulation.hpp)
 * dropping a cell or a hidden flag on the paths it branches on: weighted,
 * coplanar, collinear, repeated, one point; 1D and 2D Delaunay–Čech
 * .......... sets F5 the complex and its persistence in two calls (0.2: a
 * handle's numSimplices, simplices() and persistence() over Z/2 and Z/3;
 * handles and complexHandleCount are removed in 0.3, so the leg is now
 * xComplex then persistence(complex, { coeff: 2 and 3 }), recorded values
 * unchanged) ............................... the handle forms F6 the cutoffs:
 * the alpha squared radius, the Delaunay–Čech radius and dimension cap
 * .............................. cutoff and dim-cap cases
 *
 * Writes a report to $TDA_WASM_SWEEP_SIZES_REPORT or
 * <tmpdir>/tda-wasm-sweep-sizes-report.json.
 */
import { describe, test, after } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import * as tda from '@topolab/tda-wasm';
import { GENERATOR_VERSION, alphaCases, delaunayCechCases } from './fixtures/sweep_sizes/inputs.mjs';
import { complexDigest, setDigest, countsByDimension, simplexTreeOrder, diagramSummary } from './fixtures/flat_api/digest.mjs';

await tda.load();

const oracle = JSON.parse(readFileSync(new URL('./fixtures/sweep_sizes/oracle.json', import.meta.url), 'utf8'));
const REPORT_PATH = process.env.TDA_WASM_SWEEP_SIZES_REPORT ?? join(tmpdir(), 'tda-wasm-sweep-sizes-report.json');
const report = { oracle: oracle.builtFrom, generator: GENERATOR_VERSION, checks: 0, cases: [] };

after(() => {
  writeFileSync(REPORT_PATH, `${JSON.stringify(report, null, 1)}\n`);
  console.log(`# size-sweep oracle report: ${REPORT_PATH} (${report.checks} checks)`);
});

/** A diagram as the 0.2 flat [dimension, birth, death] * m, dimension after dimension. */
const triplets = (D) => Float64Array.from(D.pairs.flatMap((p, k) => {
  const o = [];
  for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  return o;
}));

/** Lexicographic comparison of two vertex lists. */
function lex(a, b) {
  for (let j = 0; j < Math.min(a.length, b.length); j++) if (a[j] !== b[j]) return a[j] - b[j];
  return a.length - b.length;
}

/**
 * Whether a complex is in the documented order: vertex ids increasing within
 * a simplex; simplices by value (-0 equal to +0), then dimension, then
 * lexicographically on the vertex lists, no simplex twice. Returns the first
 * violation, or null.
 */
function documentedOrderViolation(flat) {
  let prev = null;
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const ids = Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1]));
    for (let j = 1; j < ids.length; j++) if (!(ids[j - 1] < ids[j])) return `simplex ${i} [${ids}] is not in increasing vertex order`;
    const value = flat.filtrations[i];
    if (prev !== null) {
      const c = prev.value < value ? -1 : prev.value > value ? 1 : prev.ids.length - ids.length || lex(prev.ids, ids);
      if (!(c < 0)) return `simplex ${i} [${ids}] at ${value} comes after [${prev.ids}] at ${prev.value}`;
    }
    prev = { ids, value };
  }
  return null;
}

/**
 * A complex as the oracle keeps it: counts, set digest, counts per dimension,
 * and the ordered digest of the complex re-sorted into the 0.2 simplex-tree
 * order; with the documented-order check of the complex as returned.
 */
function complexSummary(flat) {
  return {
    count: flat.filtrations.length,
    ordered: complexDigest(simplexTreeOrder(flat)),
    set: setDigest(flat),
    byDim: countsByDimension(flat),
    documentedOrder: documentedOrderViolation(flat),
  };
}

/** A diagram as the oracle keeps it (as recorded: full pairs up to 30). */
function diagram(D) {
  const flat = triplets(D);
  return diagramSummary(flat, { full: flat.length <= 3 * 30 });
}

/** The 0.2 Pipeline's summary: the pairs, and the complex when it came back. */
function pipelineSummary(r) {
  const out = { pairs: diagram(r) };
  if (r.complex) out.complex = complexSummary(r.complex);
  return out;
}

/** The 0.2 handle's summary, from the complex and its persistence in two calls. */
function twoCallSummary(complex) {
  return {
    numSimplices: complex.filtrations.length,
    simplices: complexSummary(complex),
    persistence: diagram(tda.persistence(complex, { coeff: 2 })),
    persistence3: diagram(tda.persistence(complex, { coeff: 3 })),
  };
}

/** { error } or the summary of a call. */
function one(run, shape) {
  let value;
  try {
    value = run();
  } catch (error) {
    return { error: error.message };
  }
  return shape(value);
}

/** The alpha cases' [x, y, z, weight] per point as a point cloud and the weights. */
function alphaInput(c) {
  const n = c.points.length / 4;
  const coords = new Float64Array(3 * n);
  const weights = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    coords[3 * i] = c.points[4 * i];
    coords[3 * i + 1] = c.points[4 * i + 1];
    coords[3 * i + 2] = c.points[4 * i + 2];
    weights[i] = c.points[4 * i + 3];
  }
  return { points: { coords, d: 3 }, weights };
}

/**
 * The 0.2 calls of runAlpha (fixtures/sweep_sizes/run.mjs), in 0.3:
 * computeWeightedAlphaComplex → alphaComplex; computeWeightedAlphaPipeline →
 * alphaPersistence (withSimplices → complex: true); the handle → alphaComplex
 * then persistence.
 */
function runAlpha(c) {
  const { points, weights } = alphaInput(c);
  return {
    complex: one(() => tda.alphaComplex(points, { weights }), complexSummary),
    pipeline: one(() => tda.alphaPersistence(points, { weights, coeff: 2 }), pipelineSummary),
    pipelineWithSimplices: one(() => tda.alphaPersistence(points, { weights, coeff: 2, complex: true }), pipelineSummary),
    pipelineZ3: one(() => tda.alphaPersistence(points, { weights, coeff: 3 }), pipelineSummary),
    cutoff: one(() => tda.alphaComplex(points, { weights, maxSquaredRadius: 0.05 }), complexSummary),
    handle: one(() => tda.alphaComplex(points, { weights }), twoCallSummary),
  };
}

/**
 * The 0.2 calls of runDelaunayCech, in 0.3: computeDelaunayCechComplex →
 * delaunayCechComplex; computeDelaunayCechPipeline and computeCechPipeline →
 * cechPersistence (for points in dimension 1 to 3 computed on the
 * Delaunay–Čech complex, as both were); the Delaunay–Čech handle →
 * delaunayCechComplex then persistence; the Čech handle (which held the
 * Delaunay–Čech complex) → the complex cechPersistence returns with
 * complex: true, then persistence.
 */
function runDelaunayCech(c) {
  const points = { coords: Float64Array.from(c.points), d: c.dimension };
  const opts = { maxRadius: c.maxRadius, maxSimplexDim: c.maxSimplexDim ?? 3 };
  return {
    complex: one(() => tda.delaunayCechComplex(points, opts), complexSummary),
    pipeline: one(() => tda.cechPersistence(points, { ...opts, coeff: 2 }), pipelineSummary),
    pipelineWithSimplices: one(() => tda.cechPersistence(points, { ...opts, coeff: 2, complex: true }), pipelineSummary),
    handle: one(() => tda.delaunayCechComplex(points, opts), twoCallSummary),
    cechHandle: one(() => tda.cechPersistence(points, { ...opts, coeff: 2, complex: true }).complex, twoCallSummary),
    cechPipeline: one(() => tda.cechPersistence(points, { ...opts, coeff: 2 }), pipelineSummary),
  };
}

describe('the oracle and the generators describe the same cases', () => {
  test('case lists and generator version', () => {
    assert.equal(oracle.generator, GENERATOR_VERSION);
    assert.deepEqual(oracle.alpha.map((c) => c.name), alphaCases().map((c) => c.name));
    assert.deepEqual(oracle.delaunayCech.map((c) => c.name), delaunayCechCases().map((c) => c.name));
  });
});

/** Every complex summary in a form, with where it sits. */
function complexesOf(form, path = []) {
  if (form === null || typeof form !== 'object') return [];
  if ('documentedOrder' in form) return [[path.join('.'), form]];
  return Object.entries(form).flatMap(([k, v]) => complexesOf(v, [...path, k]));
}

/** Drops the documented-order results, which the oracle does not hold. */
function withoutOrderChecks(form) {
  if (form === null || typeof form !== 'object' || Array.isArray(form)) return form;
  const out = {};
  for (const [k, v] of Object.entries(form)) if (k !== 'documentedOrder') out[k] = withoutOrderChecks(v);
  return out;
}

/** Keys of an oracle entry that are not forms: its name, and since
 * 2026-10-17 the deliberate re-records' `rerecorded` and `before` (report
 * 33: the alpha values changed with the power sphere's accuracy contract;
 * report 35: the Delaunay–Čech values with the smallest ball's). */
const NOT_FORMS = new Set(['name', 'rerecorded', 'before']);

function compareForms(name, got, want) {
  for (const form of Object.keys(want)) {
    if (NOT_FORMS.has(form)) continue;
    for (const [where, summary] of complexesOf(got[form], [form])) {
      assert.equal(summary.documentedOrder, null, `${name}: ${where} is not in the documented order`);
      report.checks++;
    }
    assert.deepEqual(withoutOrderChecks(got[form]), want[form], `${name}: ${form}`);
    report.checks++;
  }
  assert.deepEqual(Object.keys(got).sort(), Object.keys(want).filter((k) => !NOT_FORMS.has(k)).sort(), `${name}: forms`);
  report.cases.push({ name, forms: Object.keys(got) });
}

describe('weighted alpha (F1-F6)', () => {
  const cases = alphaCases();
  for (let i = 0; i < cases.length; i++) {
    test(cases[i].name, () => compareForms(cases[i].name, runAlpha(cases[i]), oracle.alpha[i]));
  }
});

describe('Delaunay–Čech, and the Čech handle and Pipeline (F1-F6)', () => {
  const cases = delaunayCechCases();
  for (let i = 0; i < cases.length; i++) {
    test(cases[i].name, () => compareForms(cases[i].name, runDelaunayCech(cases[i]), oracle.delaunayCech[i]));
  }
});
