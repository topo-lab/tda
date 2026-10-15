/**
 * The weighted alpha and Delaunay–Čech builders end to end through the built
 * wasm, against a recording of the engine before they moved from C++ to Rust
 * (2026-10-15).
 *
 * Oracle: test/fixtures/alpha_dcech/oracle.json, written by record.mjs from a
 * build of 0cc7cf3e (the Rust triangulations, the C++ builders); inputs from
 * inputs.mjs: 167 public cases (alphaComplex/alphaPersistence on rank 3, 2, 1
 * and 0 input, weighted with hidden sites, one weight from 2^64 to 2^1022,
 * lattices, repeated positions, extreme scales and cutoffs;
 * delaunayCechComplex/cechPersistence in dimension 1 to 3, with cutoffs and
 * dimension caps) and 83 calls of the module's own entry points below the
 * TypeScript checks (49 refusals with their class and message, the cutoff
 * sentinels, NaN values, infinite radii, the coefficient field). Cases
 * added later carry `addedFrom` (the build they were recorded from).
 *
 * FAILURE LIST, written before the port:
 *  A1  a simplex, its position in the documented order, or a value bit that
 *      differs (complex digests; full hex lists up to 60 simplices)
 *  A2  another diagram over Z/2 or Z/3, through the API or the module's
 *      pipeline (zero-length pairs included) .......................... digests
 *  A3  a persistence call whose complex is not the builder's ......... flag
 *  A4  an error where there was a result, a result where there was an
 *      error, or another class or message ............................. errors
 *  A5  a result that moves between calls ............................ repeats
 *
 * Entries re-recorded for a deliberate behaviour change carry the reason
 * (`rerecorded`) and the old entry (`before`).
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as api from '@topolab/tda-wasm';
import { call } from '../dist/load.js';
import { cases, rawCases } from './fixtures/alpha_dcech/inputs.mjs';
import { runCase, runRaw } from './fixtures/alpha_dcech/record.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const ORACLE = JSON.parse(readFileSync(join(here, 'fixtures', 'alpha_dcech', 'oracle.json'), 'utf8'));

await api.load();

const all = cases();
const raw = rawCases();

test('the oracle covers every case of inputs.mjs, and nothing else', () => {
  assert.deepEqual(all.map((c) => c.name).sort(), Object.keys(ORACLE.cases).sort());
  assert.deepEqual(raw.map((c) => c.name).sort(), Object.keys(ORACLE.raw).sort());
});

for (const c of all) {
  const { fn, d, n, covers, rerecorded, before, addedFrom, ...want } = ORACLE.cases[c.name];
  test(`${c.name} (${covers})`, () => {
    const got = runCase(api, call, c);
    assert.deepEqual(runCase(api, call, c), got, 'A5: the result moved between calls');
    assert.deepEqual(got.complex, want.complex, 'A1/A4: complex');
    assert.deepEqual(got.z2, want.z2, 'A2/A3/A4: diagram over Z/2');
    assert.deepEqual(got.z3, want.z3, 'A2/A4: diagram over Z/3');
    assert.deepEqual(got.raw, want.raw, 'A2/A4: the module pipeline');
  });
}

for (const c of raw) {
  const { fn, covers, rerecorded, before, addedFrom, ...want } = ORACLE.raw[c.name];
  test(`module ${c.name} (${covers})`, () => {
    const got = runRaw(call, c);
    assert.deepEqual(runRaw(call, c), got, 'A5: the result moved between calls');
    assert.deepEqual(got, want, 'A1/A2/A4');
  });
}
