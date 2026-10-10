import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { load, insertOp, removeOp, zigzagPersistence } from '@topolab/tda-wasm';
const fixture=JSON.parse(readFileSync(process.env.TDA_ZIGZAG_ORACLE_FILE || new URL('./fixtures/python_zigzag.json',import.meta.url),'utf8'));
await load();
// The fixture keeps the 0.2 records: { op_type (0 insert, 1 remove), cell_id, dimension, filtration, boundary }
// and bars { dimension, birth_index, death_index (-1: alive after the last operation) }.
const toOp=(op,value)=>op.op_type===0?insertOp(op.cell_id,op.boundary,op.dimension,value):removeOp(op.cell_id,value);
// Per-dimension [birth, death, …] arrays as { dimension, birth, death } bars, sorted.
const barsOf=perDim=>perDim.flatMap((p,dimension)=>{const out=[];for(let i=0;i<p.length;i+=2)out.push({dimension,birth:p[i],death:p[i+1]});return out;});
const sort=bars=>bars.sort((a,b)=>a.dimension-b.dimension||a.birth-b.birth||a.death-b.death);
for(const c of fixture.cases) test(`Dionysus true removals and reinsertions ${c.name}`,()=>{
  assert.ok(c.operations.some(op=>op.op_type===1));
  const expectedIndex=c.bars.map(b=>({dimension:b.dimension,birth:b.birth_index,death:b.death_index<0?Infinity:b.death_index}));
  // One zigzag method since 2026-10-05 (the FastZigzag conversion); Dionysus 2 is the oracle.
  const byIndex=zigzagPersistence(c.operations.map(op=>toOp(op)));
  assert.equal(byIndex.pairs,undefined);
  assert.deepEqual(sort(barsOf(byIndex.indexPairs)),sort([...expectedIndex]),'indexPairs');
  const values=c.operations.map((_,i)=>i*i+.25);
  const expected=expectedIndex.map(b=>({dimension:b.dimension,birth:values[b.birth],death:b.death===Infinity?Infinity:values[b.death]}));
  const byValue=zigzagPersistence(c.operations.map((op,i)=>toOp(op,values[i])));
  assert.deepEqual(sort(barsOf(byValue.indexPairs)),sort([...expectedIndex]),'indexPairs with values');
  assert.deepEqual(sort(barsOf(byValue.pairs)),sort([...expected]),'pairs');
});
