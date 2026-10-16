/**
 * ellipsoidCechComplex and ellipsoidCechPersistence against the oracle
 * recorded from the C++ builders (archive/cpp:test/native/ellipsoid_cech.hpp
 * over archive/cpp:test/native/ellipsoid_complex.hpp) through the public API
 * BEFORE their Rust port: test/fixtures/ellipsoid_rust/cech.txt, written by
 * record.mjs there. Each case is replayed from the points and options stored
 * in the file and compared line by line: every field of the result in its
 * order, every number by its bits, and each refusal by class and message. The
 * builder is the Rips-type fit and pair solver (bit for bit, see
 * ellipsoid_oracle.test.mjs) and, for each clique candidate, the projected
 * Newton / Frank-Wolfe dual solve with its branch decisions; a port that
 * keeps the operation order keeps the bits, so nothing is compared up to a
 * tolerance.
 *
 * FAILURE LIST, written before the port (the case groups of record.mjs):
 *  C1  the 1-skeleton: the Rips-type edges verbatim, halved to radii
 *  C2  clique candidates: common neighbours above the last vertex, in order
 *  C3  witness inheritance from the parent (not for edges), 0.5 * value
 *  C4  the MIR solve: translation to the first centre, mir_eval, the
 *      support, Newton with the purge and ridge retries, the projection snap,
 *      the backtracking, Frank-Wolfe, the enclosure; the LP-type reduction
 *      over (d+1)-subsets for larger families (dimension 4 and 5 caps)
 *  C5  closure, repair against every facet, the cutoff at 2 * maxRadius
 *  C6  the order of the explicit complex
 *  C7  the persistence entry point; the Cholesky refusal; TypeScript refusals
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { load } from '@topolab/tda-wasm';
import * as pkg from '@topolab/tda-wasm';
import { call, outcome, readCases } from './fixtures/geometric_rust/common.mjs';

await load();
const cases = readCases(new URL('./fixtures/ellipsoid_rust/cech.txt', import.meta.url));

test('the oracle has its cases', () => {
  assert.ok(cases.length >= 60, `${cases.length} cases`);
  assert.ok(cases.some((c) => c.lines[0].startsWith('error Error ellipsoid_complex: fitted shape matrix')));
});

for (const c of cases) {
  test(c.name, () => {
    assert.deepEqual(outcome(() => call(pkg, c.api, c.coords, c.d, c.options)), c.lines);
  });
}
