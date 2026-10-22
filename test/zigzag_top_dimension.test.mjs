import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as tda from '@topolab/tda-wasm';
import { evaluateObservation, checkObservation } from './oracle_cases_helpers.mjs';
await tda.load();
// A generated 3x3x3x3 vertex grid whose 80 shell vertices bound a 3-sphere; the
// centre vertex fills it (scripts/generate_oracle_inputs.py, suite cripser).
const c = JSON.parse(readFileSync(new URL('./fixtures/oracle_inputs/cripser/cases.json', import.meta.url)))
  .find(c => c.id === 'shell_3sphere_3x3x3x3');
// The same 81 values read as top cells (T construction).
const pixels = JSON.parse(readFileSync(new URL('./fixtures/oracle_inputs/cripser/cases.json', import.meta.url)))
  .find(c => c.id === 'shell_3sphere_pixels_3x3x3x3');
test('4D harvest adapter preserves the exact H3 certificate', () => {
  checkObservation(c, evaluateObservation(c));
});
test('raw public zigzag and cubical APIs recover the 4D H3 bar', () => {
  const expected = c.expected[3][0];
  assert.deepEqual(Array.from(tda.zigzagPersistence(c.input.ops).pairs[3]), expected);
  const grid = c.input.originalGrid;
  assert.deepEqual(Array.from(tda.cubicalPersistence({shape:grid.shape,values:Float64Array.from(grid.values)}).pairs[3]), pixels.expected[3][0]);
});
// Independent column reduction over F2. No production persistence routines.
function betti(cells, d) {
  const rank = dim => {
    const pivots = new Map();
    for (const cell of cells.values()) if(cell.dim === dim) {
      let col = new Set(cell.boundary);
      while(col.size) {
        const pivot = Math.max(...col), previous = pivots.get(pivot);
        if(!previous) { pivots.set(pivot,col); break; }
        for(const x of previous) { if(col.has(x)) col.delete(x); else col.add(x); }
      }
    }
    return pivots.size;
  };
  return [...cells.values()].filter(c=>c.dim===d).length-rank(d)-rank(d+1);
}
for(const d of [2,3,4,5]) for(const filled of [false,true]) for(const removals of [false,true]) {
  test(`H${d} simplex boundary, filled=${filled}, insert-only=${!removals}, independent F2 reduction`,()=>{
    const full = (1 << (d+2))-1;
    const masks = Array.from({length:full-(filled?0:1)},(_,i)=>i+1).sort((a,b)=>pop(a)-pop(b)||a-b);
    const ops = masks.map(cell=>({type:'insert',cell,dim:pop(cell)-1,
      boundary:pop(cell)===1?[]:Array.from({length:d+2},(_,i)=>cell^(1<<i)).filter(x=>x<cell)}));
    if(removals) ops.push(...[...masks].reverse().map(cell=>({type:'remove',cell})));
    const result=tda.zigzagPersistence(ops), cells=new Map(), expected=[];
    let start;
    ops.forEach((op,i)=>{
      if(op.type==='insert')cells.set(op.cell,op);else cells.delete(op.cell);
      const b=betti(cells,d);
      assert.ok(b===0||b===1);
      if(b && start===undefined)start=i;
      if(!b && start!==undefined){expected.push(start,i);start=undefined;}
    });
    if(start!==undefined)expected.push(start,Infinity);
    assert.deepEqual(Array.from(result.indexPairs[d]),expected);
  });
}
function pop(n){return n.toString(2).replaceAll('0','').length;}

for(const axes of [3,4,5]) test(`${axes}D cubical shell retains H${axes-1}`,()=>{
  const values=new Float64Array(3**axes);
  values[(values.length-1)/2]=1;
  const result=tda.cubicalPersistence({shape:Array(axes).fill(3),values});
  assert.deepEqual(Array.from(result.pairs[axes-1]),[0,1]);
});
