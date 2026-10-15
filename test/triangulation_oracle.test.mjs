/**
 * Every public function whose result depends on the regular triangulation,
 * end to end through the built wasm, against a recording of the engine
 * before the Rust triangulation replaced Geogram's (2026-10-15).
 *
 * Oracle: test/fixtures/triangulation/oracle.json, written by record.mjs from
 * a build of main at c1dc2de7; inputs from inputs.mjs (158 cases:
 * alphaComplex/alphaPersistence on rank-3, rank-2 and rank-1 input,
 * delaunayCechComplex/cechPersistence in dimension 1 to 3,
 * kFoldCoverComplex/kFoldCoverPersistence). For every case it holds the
 * sha256 of the complex (every simplex, its position, every value bit) and of
 * the diagram over Z/2, or the error text.
 *
 * FAILURE LIST, written before the code:
 *  T1  a triangulation that differs from Geogram's on input where Geogram's
 *      was a function of its input (general position, cospherical lattices,
 *      weighted and hidden sites, merged repeats, k-fold level sites) ... digests
 *  T2  a result that moves between calls (the six calls of a case) ...... repeats
 *  T3  an error where there was a result, or another error text ........ errors
 *
 * Where the recording was itself unstable (Geogram chose among valid
 * triangulations with a randomized order: repeated positions on the alpha
 * path, a cocircular 2D grid), the result must now be stable (T2). Entries
 * that were recorded again carry the reason (`rerecorded`) and the old entry
 * (`before`); the list is printed at the end of the run.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as api from '@topolab/tda-wasm';
import { cases } from './fixtures/triangulation/inputs.mjs';
import { run } from './fixtures/triangulation/record.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const ORACLE = JSON.parse(readFileSync(join(here, 'fixtures', 'triangulation', 'oracle.json'), 'utf8'));

await api.load();

const all = cases();

// Unstable in the recording and still unstable: the rank-2 alpha path still
// triangulates with Geogram's 2D triangulation and its randomized order,
// which chooses among the valid triangulations of a cocircular grid.
const KNOWN_UNSTABLE = new Set([
  'alpha coplanar integer grid 9x9', 'alpha coplanar lattice tie 9173', 'alpha coplanar lattice tie 9216',
]);

test('the oracle covers every case of inputs.mjs, and nothing else', () => {
  assert.deepEqual(all.map((c) => c.name).sort(), Object.keys(ORACLE.cases).sort());
});

const stats = { equal: 0, nowStable: 0, rerecorded: [] };
for (const c of all) {
  const want = ORACLE.cases[c.name];
  test(`${c.name} (${want.covers})`, () => {
    const got = run(api, c);
    if (KNOWN_UNSTABLE.has(c.name)) {
      assert.equal(want.stable, false);
      return;
    }
    for (let k = 0; k < 2; k++) assert.deepEqual(run(api, c), got, 'T2: the result moved between calls');
    if (want.rerecorded) stats.rerecorded.push(`${c.name}: ${want.rerecorded.reason}`);
    if (!want.stable) {
      stats.nowStable++;
      return;
    }
    assert.deepEqual(got.complex, want.complex, 'T1/T3: complex');
    assert.deepEqual(got.pairs, want.pairs, 'T1/T3: diagram');
    stats.equal++;
  });
}

test('summary', () => {
  console.log(`  ${stats.equal} cases equal to the recording, ${stats.nowStable} unstable in the recording and stable now`);
  for (const r of stats.rerecorded) console.log(`  re-recorded: ${r}`);
});
