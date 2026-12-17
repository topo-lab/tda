/**
 * orderKDelaunayMosaic and orderKDelaunayMosaicPersistence, end to end through the built
 * wasm, against recorded fixtures.
 *
 * Oracle: test/fixtures/kfold_port/oracle.json, written by record.mjs;
 * inputs from inputs.mjs (174 cases: k = 1 to 6, n = 4
 * to 500, general position, input order, anisotropic axes, cutoffs and
 * dimension caps, lattices, exactly and nearly cospherical input through the
 * exact fallback, tied coordinates, coplanar quadruples, coincident and flat
 * input, extreme scales and offsets, and 27 calls of the module's own entry
 * points below the TypeScript checks). Per case it holds the sha256 of the
 * complex (every simplex, its position, every value bit, -0 included), of
 * the mosaic's k-subsets, the diagnostics, and the diagram over Z/2 (and Z/3
 * for n = 40, k <= 3), or the error class and text.
 *
 * Checks:
 *  K1  another simplex, vertex id, value bit or simplex order ........ complex digest
 *  K2  another mosaic labelling or diagnostic (fallback path, exact-sign
 *      count, clamped cells, bound) ................................... mosaic, diagnostics
 *  K3  another diagram, over Z/2 or Z/3 .............................. pairs digests
 *  K4  an error where there was a result, another error class or text,
 *      or the checks in another order ................................. errors
 *  K5  a result that moves between calls ............................. repeats
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as api from '@topolab/tda';
import { call } from '../dist/load.js';
import { cases } from './fixtures/kfold_port/inputs.mjs';
import { run, ORACLE } from './fixtures/kfold_port/record.mjs';
import { apiMessage } from './api_messages.mjs';

const oracle = JSON.parse(readFileSync(ORACLE, 'utf8'));

await api.load();

const all = cases();

/** A recording made through the API, its refusals as the API reports them (the function's name, not the routine's). */
function asApi(recorded) {
  const out = { ...recorded };
  for (const [key, fn] of [['complex', 'orderKDelaunayMosaic'], ['pairs', 'orderKDelaunayMosaicPersistence'], ['pairs3', 'orderKDelaunayMosaicPersistence']]) {
    const m = /^(\w+): (.*)$/s.exec(out[key]?.error ?? '');
    if (m) out[key] = { ...out[key], error: `${m[1]}: ${apiMessage(fn, m[2])}` };
  }
  return out;
}

test('the oracle covers every case of inputs.mjs, and nothing else', () => {
  assert.deepEqual(all.map((c) => c.name).sort(), Object.keys(oracle.cases).sort());
});

for (const c of all) {
  const want = oracle.cases[c.name];
  test(`${c.name} (${want.covers})`, () => {
    assert.ok(want.stable, 'every recorded case was stable');
    const got = run(api, call, c);
    // The recording called every case twice; here the smaller ones only.
    if ((want.complex?.count ?? 0) <= 20000 && !(want.complex?.diagnostics?.usedExactFallback)) {
      assert.deepEqual(run(api, call, c), got, 'K5: the result moved between calls');
    }
    const { kind, covers, n, opts, stable, addedFrom, rerecorded, before, ...recorded } = want;
    assert.deepEqual(got, c.kind === 'raw' ? recorded : asApi(recorded), 'K1-K4');
  });
}
