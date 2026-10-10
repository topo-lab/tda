/**
 * Exact Wasserstein and bottleneck distances (@topolab/ot-wasm's code,
 * rust/ot-diagram: network simplex on the diagonal-augmented transport
 * problem, exact bottleneck) against exact SciPy values
 * (scripts/generate_python_oracles.py: linear_sum_assignment on the
 * diagonal-augmented cost matrix), per dimension and all dimensions
 * together, q = 1, 2, 3. The functions take one flat [birth, death, ...]
 * array per side: per dimension that is D.pairs[k]; the oracle's
 * "all dimensions" values (the 0.2 calls without a dimension, which matched
 * the points of every dimension together as one diagram) are the distance
 * between the concatenations of every dimension's pairs. Tolerances are the
 * Rust oracle test's (rust/ot-diagram/tests/diagram_distances.rs): 1e-12
 * relative for W_q, 4 ulp for the bottleneck. Until 2026-10-05 these methods ran Hera's auction with
 * a relative error bound (default 1%), and this file checked that bound;
 * until 0.3, q = Infinity was the bottleneck distance (now refused: order is
 * finite, diagramBottleneck is the bottleneck).
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const fixture = JSON.parse(readFileSync(new URL('./fixtures/python_oracles.json', import.meta.url), 'utf8'));

/** The fixture's pairs as one [birth, death, ...] array per dimension 0..2. */
const perDimension = (list) => [0, 1, 2].map((k) =>
  Float64Array.from(list.filter((p) => p.dimension === k).flatMap((p) => [p.birth, p.death === null ? Infinity : p.death])));
/** Every dimension's pairs as one array (the points of every dimension matched together). */
const pooled = (arrays) => Float64Array.from(arrays.flatMap((p) => Array.from(p)));
const ULP4 = 4 * Number.EPSILON;
const close = (actual, exact, rel) =>
  (actual === Infinity && exact === Infinity) || Math.abs(actual - exact) <= rel * Math.max(1, Math.abs(exact));

fixture.distances.forEach((c, i) => {
  test(`exact Wasserstein and bottleneck vs exact SciPy #${i}`, () => {
    const a = perDimension(c.a), b = perDimension(c.b);
    // Every pair of the fixture is in dimensions 0..2.
    assert.equal(a.reduce((s, p) => s + p.length / 2, 0), c.a.length);
    assert.equal(b.reduce((s, p) => s + p.length / 2, 0), c.b.length);
    for (const expected of c.expected) {
      const [x, y] = expected.dimension === null ? [pooled(a), pooled(b)] : [a[expected.dimension], b[expected.dimension]];
      for (const [j, q] of [1, 2, 3].entries()) {
        const actual = tda.diagramWasserstein(x, y, { order: q }).distance;
        const exact = expected.wasserstein[j] === null ? Infinity : expected.wasserstein[j];
        if (exact === Infinity) assert.equal(actual, exact);
        else assert.ok(close(actual, exact, 1e-12), `${actual} vs ${exact}, q=${q}, dimension ${expected.dimension}`);
      }
      const bottleneck = tda.diagramBottleneck(x, y).distance;
      const exactB = expected.bottleneck === null ? Infinity : expected.bottleneck;
      assert.ok(close(bottleneck, exactB, ULP4), `bottleneck ${bottleneck} vs ${exactB}, dimension ${expected.dimension}`);
    }
    assert.throws(() => tda.diagramWasserstein(a[0], b[0], { order: Infinity }),
      { name: 'RangeError', message: 'invalid parameter order=Infinity' });
  });
});
