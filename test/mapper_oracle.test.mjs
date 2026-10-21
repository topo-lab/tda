/**
 * mapper (@topolab/tda-wasm/mapper) end to end, against the oracle recorded
 * from the TypeScript Mapper BEFORE its Rust port
 * (test/fixtures/mapper_rust/oracle.json, written by record.mjs from a build
 * of main at c1dc2de7; inputs from inputs.mjs).
 *
 * Each record is compared twice, by SHA-256: as JSON.stringify writes it (what
 * a consumer stores) and with every number written as its IEEE bits (so a
 * -0, a NaN or a last-bit difference in a cover endpoint counts); small
 * records are also compared field by field. Every refusal is compared by
 * class and message. The pipeline's outputs are uniquely defined (components
 * do not depend on the order of the unions, every order is by integer keys,
 * the floating-point steps are + - * / and comparisons in a fixed order), so
 * nothing is compared up to a tolerance.
 *
 * FAILURE LIST, written before the port (the case groups of inputs.mjs):
 *  M1  cover endpoints: lo_0 = min and hi_(N-1) = max exactly, lo_i = min +
 *      i*s, hi_i = lo_(i+1) + g*l, in that operation order (overlaps 0 to 0.9,
 *      1 to 40 intervals, huge and tiny ranges)
 *  M2  pull-back: closed intervals, a value on a shared endpoint in both sets
 *      (user lenses on the endpoints and 1e-12 either side, signed zeros)
 *  M3  clustering: squared distances summed in axis order, the threshold
 *      inclusive (integer grids at epsilon = 1 and sqrt 2), repeated points,
 *      overflow to Infinity, clusters by smallest member, members ascending
 *  M4  nerve: node ids by (cover set, cluster), edges by (source, target),
 *      weights the shared-point counts
 *  M5  record: field order, lens values copied, provenance strings
 *  M6  every refusal with its class and message, and which check wins
 */
import { describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { load } from '@topolab/tda-wasm';
import { mapper } from '@topolab/tda-wasm/mapper';
import { GENERATOR_VERSION, allCases, errorCases, outcome, summary } from './fixtures/mapper_rust/inputs.mjs';

const oracle = JSON.parse(readFileSync(new URL('./fixtures/mapper_rust/oracle.json', import.meta.url), 'utf8'));
await load();

test('the oracle and the generators describe the same cases', () => {
  assert.equal(oracle.generator, GENERATOR_VERSION);
  assert.deepEqual(oracle.cases.map((c) => c.name), allCases().map((c) => c.name));
  assert.deepEqual(oracle.errors.map((e) => e.name), errorCases().map(([name]) => name));
});

describe('records, bit for bit (M1-M5)', () => {
  const cases = allCases();
  for (let i = 0; i < cases.length; i++) {
    const c = cases[i];
    test(c.name, () => {
      const { name, before, ...want } = oracle.cases[i]; // `before`: the summary before the 2026-10-21 re-record
      assert.equal(name, c.name);
      assert.deepEqual(summary(mapper(c.points(), c.options())), want);
    });
  }
});

describe('refusals (M6)', () => {
  const cases = errorCases();
  for (let i = 0; i < cases.length; i++) {
    const [name, run] = cases[i];
    test(name, () => {
      assert.equal(oracle.errors[i].name, name);
      assert.deepEqual(outcome(() => run(mapper)).error, oracle.errors[i].error);
    });
  }
});
