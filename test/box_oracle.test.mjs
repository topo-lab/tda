/**
 * boxFiltration and boxFiltrationPersistence against the oracle recorded from
 * the C++ builder (archive/cpp:test/native/box_filtration.hpp) through the
 * public API BEFORE its Rust port: test/fixtures/box_rust/cases.txt, written
 * by record.mjs there. Each case is replayed from the points and options
 * stored in the file and compared line by line: every field of the result in
 * its order, every number by its bits (equal shortest decimals are equal
 * doubles), the grown boxes of every step when asked for, the diagnostics,
 * and each refusal by class and message. The builder's arithmetic is + - * /
 * and comparisons in a fixed order on integer steps, so nothing is compared
 * up to a tolerance.
 *
 * FAILURE LIST, written before the port (the case groups of record.mjs):
 *  B1  the step count m (the open neighbourhood: floor + 1), the cap
 *  B2  the growth subproblem: excess and caps, the line search (breakpoint
 *      snap, the slope guard at growth 1/3, 0.6, 2/3), the descent order
 *      (ties to the lowest mask, +1 before -1), the widening phase, the face
 *      snaps; the boxes at every step show any change
 *  B3  edge births (first step where every axis overlaps), the flag
 *      expansion up to maxSimplexDim, its order
 *  B4  numSteps, stepSize, growth, maxBirthStep, numEdges, diagnostics
 *  B5  degenerate clouds: duplicates, collinear, coincident, 0/1/2 points,
 *      far from the origin, 1e-200 and 1e150 scales
 *  B6  the persistence entry point, with complex, boxes, coeff and
 *      minPersistence
 *  B7  every refusal with its class and message, and which check wins
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { load } from '@topolab/tda-wasm';
import * as pkg from '@topolab/tda-wasm';
import { call, outcome, readCases } from './fixtures/geometric_rust/common.mjs';

await load();
const cases = readCases(new URL('./fixtures/box_rust/cases.txt', import.meta.url));

test('the oracle has its cases', () => {
  assert.ok(cases.length >= 70, `${cases.length} cases`);
  assert.ok(cases.some((c) => c.lines[0].startsWith('error RangeError box_filtration: step size too small')));
});

for (const c of cases) {
  test(c.name, () => {
    assert.deepEqual(outcome(() => call(pkg, c.api, c.coords, c.d, c.options)), c.lines);
  });
}
