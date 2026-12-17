/**
 * Every public function whose result depends on the regular triangulation,
 * end to end through the built wasm, against recorded fixtures.
 *
 * Oracle: test/fixtures/triangulation/oracle.json, written by record.mjs;
 * inputs from inputs.mjs (158 cases:
 * alphaComplex/alphaPersistence on rank-3, rank-2 and rank-1 input,
 * delaunayCechComplex/cechPersistence in dimension 1 to 3,
 * orderKDelaunayMosaic/orderKDelaunayMosaicPersistence). For every case it holds the
 * sha256 of the complex (every simplex, its position, every value bit) and of
 * the diagram over Z/2, or the error text.
 *
 * Checks:
 *  T1  a triangulation that differs from Geogram's on input where Geogram's
 *      was a function of its input (general position, cospherical lattices,
 *      weighted and hidden sites, merged repeats, k-fold level sites) ... digests
 *  T2  a result that moves between calls (the six calls of a case) ...... repeats
 *  T3  an error where there was a result, or another error text ........ errors
 *  T4  a re-recorded case whose complex changed and whose diagram must not
 *      have (the 2D tie rule): another diagram ......... digests
 *
 * Where the recording is unstable (repeated positions on the alpha path,
 * cocircular planar input), the result must still be stable (T2).
 * Entries that were recorded again carry the reason (`rerecorded`) and the
 * old entry (`before`); the list is printed at the end of the run.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as api from '@topolab/tda';
import { cases } from './fixtures/triangulation/inputs.mjs';
import { run } from './fixtures/triangulation/record.mjs';
import { apiMessage } from './api_messages.mjs';

/** The API's names of the two calls of each family, as `run` makes them. */
const NAMES = { alpha: ['alphaComplex', 'alphaPersistence'], dcech: ['delaunayCechComplex', 'cechPersistence'], kfold: ['orderKDelaunayMosaic', 'orderKDelaunayMosaicPersistence'] };

/** A recorded refusal as the API reports it. */
const asApi = (part, fn) => {
  const m = /^(\w+): (.*)$/s.exec(part?.error ?? '');
  return m ? { ...part, error: `${m[1]}: ${apiMessage(fn, m[2])}` } : part;
};

const here = dirname(fileURLToPath(import.meta.url));
const ORACLE = JSON.parse(readFileSync(join(here, 'fixtures', 'triangulation', 'oracle.json'), 'utf8'));

await api.load();

const all = cases();


test('the oracle covers every case of inputs.mjs, and nothing else', () => {
  assert.deepEqual(all.map((c) => c.name).sort(), Object.keys(ORACLE.cases).sort());
});

const stats = { equal: 0, nowStable: 0, rerecorded: [] };
for (const c of all) {
  const want = ORACLE.cases[c.name];
  test(`${c.name} (${want.covers})`, () => {
    const got = run(api, c);
    for (let k = 0; k < 2; k++) assert.deepEqual(run(api, c), got, 'T2: the result moved between calls');
    if (want.rerecorded) stats.rerecorded.push(`${c.name}: ${want.rerecorded.reason}`);
    if (!want.stable) {
      stats.nowStable++;
      return;
    }
    assert.deepEqual(got.complex, asApi(want.complex, NAMES[c.fn][0]), 'T1/T3: complex');
    assert.deepEqual(got.pairs, asApi(want.pairs, NAMES[c.fn][1]), 'T1/T3: diagram');
    if (want.rerecorded?.diagramUnchanged) assert.deepEqual(got.pairs, want.before.pairs, 'T4: the diagram is the old one');
    stats.equal++;
  });
}

test('summary', () => {
  console.log(`  ${stats.equal} cases equal to the recording, ${stats.nowStable} unstable in the recording and stable now`);
  for (const r of stats.rerecorded) console.log(`  re-recorded: ${r}`);
});
