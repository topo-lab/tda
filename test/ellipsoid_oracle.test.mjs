/**
 * ellipsoids, ellipsoidRipsComplex and ellipsoidRipsPersistence against the
 * oracle recorded from the C++ builders
 * (archive/cpp:test/native/ellipsoid_complex.hpp) through the public API
 * BEFORE their Rust port: test/fixtures/ellipsoid_rust/rips.txt, written by
 * record.mjs there. Each case is replayed from the points and options stored
 * in the file and compared line by line: every field of the result in its
 * order, every number by its bits (equal shortest decimals are equal
 * doubles), and each refusal by class and message. The fit and the pair
 * solver are + - * /, sqrt and (in 2D) hypot in a fixed order, so nothing is
 * compared up to a tolerance; the 2D fits take musl's hypot, which the module
 * links and the Rust port takes from the libm crate.
 *
 * FAILURE LIST, written before the port (the case groups of record.mjs):
 *  E1  the k nearest neighbours by (squared distance, index), ties on grids
 *  E2  the PCA: mean and covariance in neighbour order, the 2x2 closed form
 *      (hypot), the 3x3 cyclic Jacobi, the sort and sign convention
 *  E3  the semi-axes: fixed ratio (1 gives exact balls), 'pca' with its
 *      floor and the degenerate neighbourhood
 *  E4  Sigma, its inverse, the symmetrisation, the Cholesky refusal at ratio
 *      1e8 (an Error with the engine's text)
 *  E5  the pair solver: warm start, Illinois steps, the enclosure, the value
 *      2 * radius_lower; coincident centres at 0
 *  E6  the cutoff: the pruning bound and the value test
 *  E7  the flag expansion up to maxSimplexDim, its order
 *  E8  the persistence entry point with complex, coeff and minPersistence
 *  E9  the TypeScript refusals with class and message
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { load } from '@topolab/tda-wasm';
import * as pkg from '@topolab/tda-wasm';
import { call, outcome, readCases } from './fixtures/geometric_rust/common.mjs';

await load();
const cases = readCases(new URL('./fixtures/ellipsoid_rust/rips.txt', import.meta.url));

test('the oracle has its cases', () => {
  assert.ok(cases.length >= 100, `${cases.length} cases`);
  assert.ok(cases.some((c) => c.lines[0].startsWith('error Error ellipsoid_complex: fitted shape matrix')));
});

for (const c of cases) {
  test(c.name, () => {
    assert.deepEqual(outcome(() => call(pkg, c.api, c.coords, c.d, c.options)), c.lines);
  });
}
