import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {tda,run,expected,compare,revive,pairs} from '../research/rust-port-2026-10/37-upstream-tests/codex-gudhi/adapter.mjs';
const root=new URL('./fixtures/upstream/gudhi/',import.meta.url);
const cases=JSON.parse(readFileSync(new URL('cases.json',root)));
const manifest=JSON.parse(readFileSync(new URL('MANIFEST.json',root)));
await tda.load();
test('GUDHI manifest covers every runnable case exactly once',()=>{
 assert.equal(new Set(manifest.cases.map(e=>e.id)).size,manifest.cases.length);
 assert.deepEqual(cases.map(c=>c.id).sort(),manifest.cases.filter(e=>e.status!=='out of scope').map(e=>e.id).sort());
 for(const e of manifest.cases){assert.ok(e.sources.length);assert.ok(e.sources.every(s=>s.url&&s.commit&&s.path&&s.test));assert.ok(e.expectedObtained);assert.ok(e.tolerance.reason);}
});
for(const c of cases){
 const entry=manifest.cases.find(e=>e.id===c.id);
 test(`GUDHI 3.13 ${c.id}${entry.status==='known disagreement'?' — explicit known disagreement':''}`,()=>{
  const got=run(c);
  if(entry.status==='known disagreement'){
   // Exact triangulation analysis and both full outputs: fixtures/upstream/gudhi/DISAGREEMENTS.md#delaunaycech-001
   assert.deepEqual(got,revive(c.ourCurrentOutput));
   const diagram=rows=>pairs(tda.persistence(tda.flatten(rows.map(([vertices,filtration])=>({vertices,filtration})))).pairs);
   assert.deepEqual(diagram(got),diagram(expected(c)));
   return;
  }
  const want=expected(c),r=entry.tolerance.relative;
  if(['alpha','rips','cech','delaunayCech','witness'].includes(c.kind)){
   assert.deepEqual(got.map(s=>s[0]),want.map(s=>s[0]));
   compare(got.map(s=>s[1]),want.map(s=>s[1]),r);
  }else if(['persistence','cubical','zigzag'].includes(c.kind)){
   assert.deepEqual(got.map(p=>p[0]),want.map(p=>p[0]));
   compare(got.map(p=>p[1]),want.map(p=>p[1]),c.kind==='zigzag'?0:r);
  }else if(c.kind==='betti') assert.deepEqual(got,want);
  else compare(got,want,r);
 });
}
