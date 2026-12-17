/**
 * Čech and witness complexes against test/fixtures/cech_witness/oracle.json.
 * Every entry must be the same, bit for bit:
 *
 *   - cechComplex in dimensions 1 to 8 (seeded clouds, cospherical, lattice,
 *     repeated, collinear, coplanar, rescaled, offset and overflowing input):
 *     the flat arrays as returned, every value bit, and for the small ones
 *     every simplex written out;
 *   - cechPersistence (dimensions 4 to 6: the full Čech complex; 1 to 3: the
 *     Delaunay–Čech complex)
 *     and delaunayCechComplex;
 *   - alphaPersistence and orderKDelaunayMosaicPersistence;
 *   - witnessComplex in dimensions 1 to 8, the kd-tree path (dimension 2 and 3,
 *     more than 64 landmarks), ties, repeated and identical points, infinite
 *     relaxation;
 *   - the refusals of the module's entry points, class and message, in the
 *     documented check order.
 *
 * Not exercised here: a complex above the
 * size limit is refused while it is built.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as tda from '@topolab/tda';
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
    // the reason under `rerecorded` .
    for (const name of Object.keys(want)) {
      const entry = want[name];
      const recorded = entry && typeof entry === 'object' && 'rerecorded' in entry
        ? Object.fromEntries(Object.entries(entry).filter(([k]) => k !== 'before' && k !== 'rerecorded'))
        : entry;
      assert.deepEqual(got[name], recorded, `${group}/${name}`);
    }
  });
}
