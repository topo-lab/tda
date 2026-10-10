import { before, after, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { GudhiPersistentCohomology, materialize } from '../dist/index.js';
const fixture=JSON.parse(readFileSync(process.env.TDA_KFOLD_ORACLE_FILE || new URL('./fixtures/python_kfold_live.json',import.meta.url),'utf8'));
let engine;
before(async()=>{engine=new GudhiPersistentCohomology();await engine.initialize();});
after(()=>engine.dispose());
function key(vertices) {
  const intersection=vertices[0].filter(v=>vertices.every(s=>s.includes(v)));
  const union=[...new Set(vertices.flat())].sort((a,b)=>a-b);
  return JSON.stringify([intersection.sort((a,b)=>a-b),union.filter(v=>!intersection.includes(v))]);
}
fixture.cases.forEach((c,i)=>test(`fresh rhomboidtiling mosaic cells k=${c.k} #${i}`,()=>{
  const result=engine.computeKFoldCoverComplex(c.points.flat(),c.k,c.cutoff);
  const expected=new Map(c.cells.map(cell=>[key(cell.vertices),cell.filtration]));
  const represented=new Set();
  for(const simplex of materialize(result)) {
    const cell=key(simplex.vertices.map(v=>result.mosaicVertices[v]));
    assert.ok(expected.has(cell),`unrecognized cell ${cell}`);
    const value=expected.get(cell);
    assert.ok(Math.abs(simplex.filtration-value)<=1e-8*Math.max(1,value),`${simplex.filtration} vs ${value}`);
    represented.add(cell);
  }
  assert.deepEqual(represented,new Set(expected.keys()),'every oracle mosaic cell must be represented');
  assert.equal(result.diagnostics.intervalAnomalies,0);
}));
