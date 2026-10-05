import { before, after, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { GudhiPersistentCohomology } from '../dist/index.js';
const fixture=JSON.parse(readFileSync(process.env.TDA_ZIGZAG_ORACLE_FILE || new URL('./fixtures/python_zigzag.json',import.meta.url),'utf8'));
let engine;
before(async()=>{engine=new GudhiPersistentCohomology();await engine.initialize();});
after(()=>engine.dispose());
const sort=bars=>bars.sort((a,b)=>a.dimension-b.dimension||a.birth_index-b.birth_index||a.death_index-b.death_index);
for(const c of fixture.cases) test(`Dionysus true removals and reinsertions ${c.name}`,()=>{
  assert.ok(c.operations.some(op=>op.op_type===1));
  // One zigzag method each since 2026-10-05 (the FastZigzag conversion); Dionysus 2 is the oracle.
  for(const method of ['computeZigzagPersistence']) assert.deepEqual(sort(engine[method](c.operations).bars),c.bars,method);
  const operations=c.operations.map((op,i)=>({...op,filtration:i*i+.25}));
  const expected=c.bars.map(b=>({dimension:b.dimension,birth_value:operations[b.birth_index].filtration,death_value:b.death_index<0?Infinity:operations[b.death_index].filtration}));
  const valuesSort=a=>a.sort((a,b)=>a.dimension-b.dimension||a.birth_value-b.birth_value||a.death_value-b.death_value);
  for(const method of ['computeFilteredZigzagPersistence']) assert.deepEqual(valuesSort(engine[method](operations).bars),valuesSort([...expected]),method);
});
