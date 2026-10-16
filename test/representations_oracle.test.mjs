/**
 * persistenceLandscape, persistenceImage, bettiNumbers and bettiCurve, end to
 * end through the public API, against the oracle recorded from the engines
 * BEFORE their Rust port (test/fixtures/representations/oracle.json, written
 * by record.mjs from a build of main at 0657e6e6: the C++ landscape kernel
 * (archive/cpp:test/native/representations_reference.hpp at that commit), the
 * C++ image loop (persistenceImageFlat of the glue, historical
 * src/persistent_cohomology.cpp at that commit), the Betti numbers and curves
 * of src/diagram.ts; inputs from inputs.mjs; the Rust engines are
 * rust/tda-core/src/representations, bound in rust/tda-wasm/src/api.rs).
 *
 * Every value is compared bit for bit (NaN canonical: wasm leaves a computed
 * NaN's sign to the host), every count exactly, every refusal by class and
 * message. The landscape is a set of order statistics of tents
 * min(t - b, d - t) and a Betti number a count, so their values do not depend
 * on the order of the work. An image pixel is a sum over the pairs, so it
 * does: the port adds the pairs in the order the C++ did (input order), and
 * this test with the native differential of benchmarks/rust_representations
 * holds it to that.
 *
 * FAILURE LIST, written before the port (the case groups of inputs.mjs):
 *  R1  landscape: a level wrong at 1..4 or past the per-point buffers (layers
 *      20, 33, 40), the number of layers or their type wrong
 *  R2  landscape: a tent counted at t = birth or t = death, or missed inside
 *      (grids on the 1/16 ties of the tied diagrams), a grid assumed sorted or
 *      distinct (shuffled, descending, repeated grids)
 *  R3  landscape: essential or zero-length pairs given a tent; -0 where the
 *      recording has +0; overflow and subnormal magnitudes
 *  R4  image: the pairs summed in another order (any pixel off by an ulp),
 *      the pixel centres placed differently (1x65, 65x1, non-square), the
 *      weight or the Gaussian evaluated differently (weightPower 0, 0.5, 2,
 *      -1, 3; sigma 1e-300 to 10; a weight that overflows to Infinity)
 *  R5  image: 'auto' bounds computed differently (a birth range below 1e-10,
 *      zero persistence only, signed-zero and negative births)
 *  R6  Betti: a pair counted at the wrong end (t at every birth and death),
 *      essential pairs (born at -Infinity, at Infinity) or t = +-Infinity,
 *      +-0 read differently, empty diagrams and dimensions, unsorted or
 *      repeated grids
 *  R7  any refusal with another class or message, or another check winning
 *      when two arguments are wrong
 */
import { describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as tda from '@topolab/tda-wasm';
import { GENERATOR_VERSION, allCases, errorCases, outcome, record } from './fixtures/representations/inputs.mjs';

const oracle = JSON.parse(readFileSync(new URL('./fixtures/representations/oracle.json', import.meta.url), 'utf8'));
await tda.load();

test('the oracle and the generators describe the same cases', () => {
  assert.equal(oracle.generator, GENERATOR_VERSION);
  assert.deepEqual(oracle.cases.map((c) => `${c.kind}: ${c.name}`), allCases().map(([kind, c]) => `${kind}: ${c.name}`));
  assert.deepEqual(oracle.errors.map((e) => e.name), errorCases().map(([name]) => name));
});

describe('values, bit for bit (R1-R6)', () => {
  const cases = allCases();
  for (let i = 0; i < cases.length; i++) {
    const [kind, c] = cases[i];
    test(`${kind}: ${c.name}`, () => {
      const { kind: k, name, ...want } = oracle.cases[i];
      assert.equal(`${k}: ${name}`, `${kind}: ${c.name}`);
      assert.deepEqual(record[kind](tda, c), want);
    });
  }
});

describe('refusals (R7)', () => {
  const cases = errorCases();
  for (let i = 0; i < cases.length; i++) {
    const [name, run] = cases[i];
    test(name, () => {
      assert.equal(oracle.errors[i].name, name);
      assert.deepEqual(outcome(() => run(tda)), oracle.errors[i].error);
    });
  }
});
