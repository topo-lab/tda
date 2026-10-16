/**
 * wings, wingComplex and wingPersistence against the oracle recorded from the
 * C++ builder (archive/cpp:test/native/wing_complex.hpp, tied neighbours
 * chosen by index) through the public API BEFORE its Rust port:
 * test/fixtures/wing_rust/cases.txt, written by record.mjs there. Each case
 * is replayed from the points and options stored in the file and compared
 * line by line: every field of the result in its order, every number by its
 * bits (equal shortest decimals are equal doubles), and each refusal by class
 * and message. The builder is + - * /, sqrt, comparisons with fixed
 * thresholds and musl's sin and cos (which the module links and the Rust port
 * takes from the libm crate), in a fixed order, so nothing is compared up to
 * a tolerance.
 *
 * FAILURE LIST, written before the port (the case groups of record.mjs):
 *  W1  the k nearest neighbours by (squared distance, index), ties on grids
 *  W2  the Kåsa circle fit (sums in neighbour order, the singularity guard),
 *      the curvature clamp, the PCA fallback and its side rule
 *  W3  supplied normals: the length check, the normalisation
 *  W4  the unit wing: rot by ±theta (sin, cos), the spine ±q·alpha, the
 *      outline order A, B, C, D, C', B'
 *  W5  pair births: the q = 0 ray formula (parallel and collinear rays), the
 *      general vertex-edge solves with their guards and the parallelogram
 *      filter, the min over the 32 vertex-quad pairs, coincident points at 0
 *  W6  the maxEpsilon cutoff, infinite births dropped, the flag expansion up
 *      to maxSimplexDim and its order
 *  W7  the geometry record (19 numbers a point, the provenance codes)
 *  W8  the persistence entry point with complex, coeff and minPersistence
 *  W9  the engine's refusal of a normal that is not finite and nonzero,
 *      overflowing estimates at the 1e150 scale, and the TypeScript refusals
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { load } from '@topolab/tda-wasm';
import * as pkg from '@topolab/tda-wasm';
import { call, outcome, readCases } from './fixtures/geometric_rust/common.mjs';

await load();
const cases = readCases(new URL('./fixtures/wing_rust/cases.txt', import.meta.url));

test('the oracle has its cases', () => {
  assert.ok(cases.length >= 180, `${cases.length} cases`);
  assert.ok(cases.some((c) => c.lines[0] === 'error RangeError resolve_wing_normals: normal must be a finite nonzero vector'));
});

for (const c of cases) {
  test(c.name, () => {
    assert.deepEqual(outcome(() => call(pkg, c.api, c.coords, c.d, c.options)), c.lines);
  });
}
