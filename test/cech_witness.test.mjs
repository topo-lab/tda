/**
 * The Čech / witness port to Rust (2026-10-15), against the engine before it.
 *
 * test/fixtures/cech_witness/oracle.json was recorded through the public API
 * of a build of main at c1dc2de7, when the enclosing ball, the full Čech
 * complex and its value rule, the kd-tree, farthest-point sampling, the
 * witness complex and the power sphere were C++ (src/geom). They are Rust now
 * (rust/tda-core/src/geometry; the C++ was test/native's oracle until
 * 2026-10-16 and is on the branch archive/cpp since, with its outputs
 * recorded in rust/tda-core/tests/fixtures/geometry_witness/ and cech_dcech/). Every entry must be the same, bit for bit:
 *
 *   - cechComplex in dimensions 1 to 8 (seeded clouds, cospherical, lattice,
 *     repeated, collinear, coplanar, rescaled, offset and overflowing input):
 *     the flat arrays as returned, every value bit, and for the small ones
 *     every simplex written out;
 *   - cechPersistence (dimensions 4 to 6: the full Čech complex; 1 to 3: the
 *     Delaunay–Čech complex, whose values the Rust value rule now computes)
 *     and delaunayCechComplex;
 *   - alphaPersistence and kFoldCoverPersistence, whose C++ builders now call
 *     the Rust power sphere;
 *   - witnessComplex in dimensions 1 to 8, the kd-tree path (dimension 2 and 3,
 *     more than 64 landmarks), ties, repeated and identical points, infinite
 *     relaxation;
 *   - the refusals of the module's entry points, class and message, in the
 *     order the C++ checked them.
 *
 * The one deliberate difference is not exercised here: a complex above the
 * size limit is refused while it is built (docs/DEVELOPMENT_HISTORY.md).
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as tda from '@topolab/tda-wasm';
import { call } from '../dist/load.js';
import { summarize } from './fixtures/cech_witness/summary.mjs';

await tda.load();

const here = dirname(fileURLToPath(import.meta.url));
const ORACLE = JSON.parse(readFileSync(join(here, 'fixtures', 'cech_witness', 'oracle.json'), 'utf8'));
const now = summarize(tda, call);

for (const group of ['cech', 'cechErrors', 'raw', 'rawErrors', 'cechPersistence', 'delaunayCech', 'alpha', 'kFold', 'witness']) {
  test(`${group}: the same as before the port, bit for bit`, () => {
    const want = ORACLE[group];
    const got = now[group];
    assert.deepEqual(Object.keys(got).sort(), Object.keys(want).sort(), `${group}: the case list changed; re-record`);
    // A deliberately re-recorded entry keeps its old value under `before` and
    // the reason under `rerecorded` (2026-10-17: alpha and k-fold, report 33).
    for (const name of Object.keys(want)) {
      const entry = want[name];
      const recorded = entry && typeof entry === 'object' && 'rerecorded' in entry
        ? Object.fromEntries(Object.entries(entry).filter(([k]) => k !== 'before' && k !== 'rerecorded'))
        : entry;
      assert.deepEqual(got[name], recorded, `${group}/${name}`);
    }
  });
}
