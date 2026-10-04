/**
 * Exact Wasserstein distances (rust/tda-core/src/diagram, network simplex on
 * the diagonal-augmented transport problem) against exact SciPy values
 * (scripts/generate_python_oracles.py: linear_sum_assignment on the
 * diagonal-augmented cost matrix), all dimensions and per dimension, q = 1,
 * 2, 3; q = Infinity is the bottleneck distance. Until 2026-10-05 these
 * methods ran Hera's auction with a relative error bound (default 1%), and
 * this file checked that bound.
 */
import { before, after, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { GudhiPersistentCohomology } from '../dist/index.js';

const fixture = JSON.parse(readFileSync(new URL('./fixtures/python_oracles.json', import.meta.url), 'utf8'));
let engine;
before(async () => { engine = new GudhiPersistentCohomology(); await engine.initialize(); });
after(() => engine.dispose());
const decode = a => a.map(p=>({...p,death:p.death===null?Infinity:p.death}));

fixture.distances.forEach((c,i) => {
  test(`exact Wasserstein vs exact SciPy #${i}`, () => {
    const a = decode(c.a), b = decode(c.b);
    for (const expected of c.expected) {
      for (const [j,q] of [1,2,3].entries()) {
        const actual = expected.dimension===null
          ? engine.computeWassersteinDistance(a,b,q)
          : engine.computeWassersteinDistanceForDimension(a,b,expected.dimension,q);
        const exact = expected.wasserstein[j]===null?Infinity:expected.wasserstein[j];
        if (exact===Infinity) assert.equal(actual,exact);
        else assert.ok(Math.abs(actual-exact) <= 1e-12*Math.max(1,exact), `${actual} vs ${exact}, q=${q}`);
      }
    }
    assert.equal(engine.computeWassersteinDistance(a,b,Infinity),engine.computeBottleneckDistance(a,b));
  });
});
