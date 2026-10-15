/**
 * minPersistence on every function that takes it, end to end, against the
 * oracle recorded from the TypeScript filters BEFORE their Rust port
 * (test/fixtures/min_persistence_rust/oracle.json, written by record.mjs;
 * inputs from inputs.mjs): persistence of a complex (Z/2 and Z/3), Rips
 * persistence of points and of a matrix with and without representatives
 * (cycles, cocycles, some dimensions), alpha and Čech persistence, cubical
 * persistence (T and V), zigzag persistence on indices and on values, and a
 * prepared complex, each at 0, 1e-12, 0.01, the median finite persistence
 * and above the largest. Every output array is compared byte for byte.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as tda from '@topolab/tda-wasm';
import * as experimental from '@topolab/tda-wasm/experimental';
import { GENERATOR_VERSION, allCases, calls } from './fixtures/min_persistence_rust/inputs.mjs';

const oracle = JSON.parse(readFileSync(new URL('./fixtures/min_persistence_rust/oracle.json', import.meta.url), 'utf8'));
await tda.load();

test('the oracle and the generators describe the same cases', () => {
  assert.equal(oracle.generator, GENERATOR_VERSION);
  assert.deepEqual(oracle.cases.map((c) => c.name), allCases().map((c) => c.name));
});

const cases = allCases();
for (let i = 0; i < cases.length; i++) {
  test(cases[i].name, () => {
    assert.equal(oracle.cases[i].name, cases[i].name);
    assert.deepEqual(calls(tda, experimental, cases[i]), oracle.cases[i].calls);
  });
}
