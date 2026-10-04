import { before, after, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { GudhiPersistentCohomology } from '../dist/index.js';

const fixture = JSON.parse(readFileSync(process.env.TDA_PAIR_ORACLE_FILE || new URL('./fixtures/python_pairs.json', import.meta.url), 'utf8'));
let engine;
before(async () => { engine = new GudhiPersistentCohomology(); await engine.initialize(); });
after(() => engine.dispose());
const take = v => { try { return Array.from({length:v.size()}, (_,i)=>v.get(i)).sort((a,b)=>a-b); } finally { v.delete(); } };
const sort = pairs => pairs.sort((a,b) => a.dimension-b.dimension || JSON.stringify(a.birth_simplex).localeCompare(JSON.stringify(b.birth_simplex)) || JSON.stringify(a.death_simplex).localeCompare(JSON.stringify(b.death_simplex)));
function extract(input, field) {
  const simplices = engine.buildVectorSimplexData(input);
  let result;
  try {
    result = engine.module.getPersistentPairs(simplices, field);
    return sort(Array.from({length:result.size()}, (_,i) => {
      const p = result.get(i);
      try { return {dimension:p.dimension, birth_simplex:take(p.birth_simplex), death_simplex:take(p.death_simplex), birth_time:p.birth_time, death_time:p.death_time}; }
      finally { p.delete(); }
    }));
  } finally { result?.delete(); simplices.delete(); }
}

for (const c of fixture.cases) test(`exact GUDHI simplex pairs ${c.name}`, () => {
  const expected = sort(c.pairs.map(p=>({...p,death_time:p.death_time===null?Infinity:p.death_time})));
  for (const input of [c.simplices, [...c.simplices].reverse().map(s=>({...s,vertices:[...s.vertices].reverse()}))]) {
    const actual = extract(input,c.field);
    assert.deepEqual(actual,expected);
    const births = new Set(), deaths = new Set();
    for (const p of actual) {
      assert.equal(p.birth_simplex.length,p.dimension+1);
      assert.ok(!births.has(p.birth_simplex.join(',')), 'a birth simplex cannot be reused');
      births.add(p.birth_simplex.join(','));
      if (p.death_time===Infinity) assert.deepEqual(p.death_simplex,[]);
      else {
        assert.equal(p.death_simplex.length,p.dimension+2);
        assert.ok(!deaths.has(p.death_simplex.join(',')), 'a death simplex cannot be reused');
        deaths.add(p.death_simplex.join(','));
        assert.ok(p.death_time>p.birth_time);
      }
    }
  }
});
