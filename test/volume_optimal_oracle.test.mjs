/**
 * volumeOptimalCycles against test/fixtures/volume_optimal_rust/oracle.json
 * (record.mjs; inputs from inputs.mjs).
 *
 * Every output array is compared byte for byte (a SHA-256 of all nine, plus
 * the births, deaths and cycle vertices themselves when there are at most 12
 * results), every refusal by class and message. The engine's results are
 * defined uniquely, ties included (results with equal (birth, death) in the
 * merge tree's creation order), so nothing is compared up to a tolerance.
 *
 * Checks (the case groups of inputs.mjs):
 *  V1  the filtration order: value with -0 equal to +0, dimension, sorted
 *      vertex list, input index (shuffled and vertex-reversed inputs)
 *  V2  a vertex set listed twice: the first in that order kept, its sign of
 *      zero in the output (dup_minus_plus_zero, dup_plus_minus_zero)
 *  V3  the union direction of the merge tree, the zero-persistence filter,
 *      the volume's depth-first order, the boundary's lexicographic order,
 *      the cycle vertices ascending and distinct (alpha, 3D and planar,
 *      weighted, 4 to 2,000 points)
 *  V4  the order of results with equal (birth, death) (grid triangulations
 *      with values on a 1/8 grid, alpha values rounded to 1/8, 80 and 200
 *      tied cavities)
 *  V5  single pairs: the tolerance |x - target| <= 1e-9 at its boundary, the
 *      longest persistence among matches and the first on ties, an absent
 *      pair echoed with found = 0
 *  V6  minPersistence: death - birth > minPersistence, at the median and
 *      above the largest; with pair it is not applied
 *  V7  every refusal with its class and message, the first fault winning
 *      when there are several (CSR shape, target, ambient dimension, per
 *      simplex, closure, three cofaces)
 */
import { describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as tda from '@topolab/tda';
import { apiMessage } from './api_messages.mjs';
import { GENERATOR_VERSION, allCases, calls, errorCases, outcome } from './fixtures/volume_optimal_rust/inputs.mjs';

const oracle = JSON.parse(readFileSync(new URL('./fixtures/volume_optimal_rust/oracle.json', import.meta.url), 'utf8'));
await tda.load();

test('the oracle and the generators describe the same cases', () => {
  assert.equal(oracle.generator, GENERATOR_VERSION);
  assert.deepEqual(oracle.cases.map((c) => c.name), allCases().map((c) => c.name));
  assert.deepEqual(oracle.errors.map((e) => e.name), errorCases().map(([name]) => name));
});

for (const group of ['alpha', 'grid', 'edge']) {
  describe(`${group}: every call, byte for byte (V1-V6)`, () => {
    const cases = allCases();
    for (let i = 0; i < cases.length; i++) {
      const c = cases[i];
      if (c.group !== group) continue;
      test(c.name, () => {
        const want = oracle.cases[i];
        assert.equal(want.name, c.name);
        const got = calls(tda, c);
        assert.deepEqual(got[0], want.calls[0], `${c.name}: the input changed (a builder change, not a volume-optimal-cycle one)`);
        // A recorded refusal names the Rust routine; the API names itself.
        const asApi = ([label, r]) => [label, r?.error ? { error: { ...r.error, message: apiMessage('volumeOptimalCycles', r.error.message) } } : r];
        assert.deepEqual(got, want.calls.map(asApi));
      });
    }
  });
}

describe('refusals (V7)', () => {
  const cases = errorCases();
  for (let i = 0; i < cases.length; i++) {
    const [name, run] = cases[i];
    test(name, () => {
      assert.equal(oracle.errors[i].name, name);
      const want = oracle.errors[i].error;
      assert.deepEqual(outcome(() => run(tda)).error, { ...want, message: apiMessage('volumeOptimalCycles', want.message) });
    });
  }
});
