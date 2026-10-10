/**
 * The builders the size sweep found slower than Python on small inputs
 * (benchmarks/python_comparison/SWEEP.md: the weighted alpha complex at 10
 * and 30 points, the Delaunay–Čech complex and the Čech handle and Pipeline
 * at 10 to 50), end to end through the public API, against the oracle
 * recorded from the engine BEFORE they were made faster
 * (test/fixtures/sweep_sizes/oracle.json, written by record.mjs from a build
 * of feat/no-gudhi at b880a127; inputs from inputs.mjs, calls in run.mjs).
 *
 * What "the same" means here: every complex the same SET (vertex ids, every
 * value bit) and in the same ORDER (no order change is intended; one would
 * have to be documented and this test changed with it), every diagram the
 * same MULTISET of pairs with every value bit, in every dimension.
 *
 * FAILURE LIST, written before the changes:
 *  F1 the filtration-order sort (alpha_complex.hpp, radix_sort_by_key) giving
 *     another permutation in one of its size classes: up to 64 keys, the
 *     comparison range, 8-bit passes, 16-bit passes; equal values (the
 *     cospherical grid ties many) ......... ordered digests, 15 to 7,843 simplices
 *  F2 faces and facet tables (faces_from_cells) losing, duplicating or
 *     misindexing a simplex once its buffers are reused or reserved ........
 *     set digests, and the persistence multisets the facet tables drive
 *  F3 the Čech ball of a simplex whose vertices tie in a coordinate
 *     (repeated points, a grid) found from another vertex order ... values of
 *     the repeated-points and grid cases
 *  F4 the triangulation stage (regular_triangulation.hpp) dropping a cell or
 *     a hidden flag on the paths it branches on: weighted, coplanar,
 *     collinear, repeated, one point; 1D and 2D Delaunay–Čech .......... sets
 *  F5 handles: numSimplices, simplices(), persistence() over Z/2 and Z/3, and
 *     every handle released ............................. complexHandleCount
 *  F6 the cutoffs: the alpha squared radius, the Delaunay–Čech radius and
 *     dimension cap .............................. cutoff and dim-cap cases
 *
 * Writes a report to $TDA_WASM_SWEEP_SIZES_REPORT or
 * <tmpdir>/tda-wasm-sweep-sizes-report.json.
 */
import { describe, test, before, after } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';
import { GENERATOR_VERSION, alphaCases, delaunayCechCases } from './fixtures/sweep_sizes/inputs.mjs';
import { runAlpha, runDelaunayCech } from './fixtures/sweep_sizes/run.mjs';

const oracle = JSON.parse(readFileSync(new URL('./fixtures/sweep_sizes/oracle.json', import.meta.url), 'utf8'));
const REPORT_PATH = process.env.TDA_WASM_SWEEP_SIZES_REPORT ?? join(tmpdir(), 'tda-wasm-sweep-sizes-report.json');
const report = { oracle: oracle.builtFrom, generator: GENERATOR_VERSION, checks: 0, cases: [] };
let g;

before(async () => {
  g = new GudhiPersistentCohomology();
  await g.initialize();
});
after(() => {
  writeFileSync(REPORT_PATH, `${JSON.stringify(report, null, 1)}\n`);
  console.log(`# size-sweep oracle report: ${REPORT_PATH} (${report.checks} checks)`);
});

describe('the oracle and the generators describe the same cases', () => {
  test('case lists and generator version', () => {
    assert.equal(oracle.generator, GENERATOR_VERSION);
    assert.deepEqual(oracle.alpha.map((c) => c.name), alphaCases().map((c) => c.name));
    assert.deepEqual(oracle.delaunayCech.map((c) => c.name), delaunayCechCases().map((c) => c.name));
  });
});

function compareForms(name, got, want) {
  for (const form of Object.keys(want)) {
    if (form === 'name') continue;
    assert.deepEqual(got[form], want[form], `${name}: ${form}`);
    report.checks++;
  }
  report.cases.push({ name, forms: Object.keys(got) });
}

describe('weighted alpha (F1-F6)', () => {
  const cases = alphaCases();
  for (let i = 0; i < cases.length; i++) {
    test(cases[i].name, () => compareForms(cases[i].name, runAlpha(g, cases[i]), oracle.alpha[i]));
  }
});

describe('Delaunay–Čech, and the Čech handle and Pipeline (F1-F6)', () => {
  const cases = delaunayCechCases();
  for (let i = 0; i < cases.length; i++) {
    test(cases[i].name, () => compareForms(cases[i].name, runDelaunayCech(g, cases[i]), oracle.delaunayCech[i]));
  }
});

describe('handles are released (F5)', () => {
  test('complexHandleCount is back to 0', () => {
    assert.equal(g.complexHandleCount(), 0);
    report.checks++;
  });
});
