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
  for (const relativeError of [.01, .001, .00001]) test(`Hera relative distance bound ${relativeError} vs exact SciPy #${i}`, () => {
    const a = decode(c.a), b = decode(c.b);
    for (const expected of c.expected) {
      for (const [j,q] of [1,2,3].entries()) {
        const actual = expected.dimension===null
          ? engine.computeWassersteinDistance(a,b,q,{relativeError})
          : engine.computeWassersteinDistanceForDimension(a,b,expected.dimension,q,{relativeError});
        const exact = expected.wasserstein[j]===null?Infinity:expected.wasserstein[j];
        if (exact===Infinity) assert.equal(actual,exact);
        else assert.ok(actual>=exact-1e-10 && actual<=(1+relativeError)*exact+1e-10, `${actual} vs ${exact}, q=${q}`);
      }
    }
    assert.equal(engine.computeWassersteinDistance(a,b,Infinity,{relativeError}),engine.computeBottleneckDistance(a,b));
  });
});

test('Hera rejects invalid tolerance in JS and low-level WASM', () => {
  const a = new engine.module.VectorPersistencePair();
  try {
    for (const relativeError of [0,-1,2,NaN,Infinity,-Infinity]) {
      assert.throws(()=>engine.computeWassersteinDistance([],[],2,{relativeError}),/relativeError/);
      assert.throws(()=>engine.computeWassersteinDistanceForDimension([],[],1,2,{relativeError}),/relativeError/);
      // C++ exceptions arrive as numeric exception pointers at the Embind boundary.
      assert.throws(()=>engine.module.computeWassersteinDistanceWithTolerance(a,a,2,relativeError));
      assert.throws(()=>engine.module.computeWassersteinDistanceForDimensionWithTolerance(a,a,1,2,relativeError));
    }
  } finally { a.delete(); }
});
