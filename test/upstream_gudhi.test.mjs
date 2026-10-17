import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import * as tda from '@topolab/tda-wasm';

const revive = x => Array.isArray(x) ? x.map(revive) : x && typeof x === 'object' ? Object.fromEntries(Object.entries(x).map(([k,v])=>[k,revive(v)])) : x === 'inf' ? Infinity : x === '-inf' ? -Infinity : x === 'nan' ? NaN : x;
const simplices = c => tda.materialize(c).map(s=>[s.vertices.sort((a,b)=>a-b),s.filtration]).sort((a,b)=>JSON.stringify(a[0]).localeCompare(JSON.stringify(b[0])));
const sortComplex = c => c.map(([s,v])=>[[...s].sort((a,b)=>a-b),v]).sort((a,b)=>JSON.stringify(a[0]).localeCompare(JSON.stringify(b[0])));
const pairs = rows => rows.flatMap((flat,k)=>Array.from({length:flat.length/2},(_,j)=>[k,[flat[2*j],flat[2*j+1]]])).sort((a,b)=>a[0]-b[0]||a[1][0]-b[1][0]||a[1][1]-b[1][1]);
const sortPairs = rows => [...rows].sort((a,b)=>a[0]-b[0]||a[1][0]-b[1][0]||a[1][1]-b[1][1]);
function run(c) {
 const i=revive(c.input),f=a=>Float64Array.from(a.flat());
 switch(c.kind) {
 case 'rips': { const p=i.points ? tda.pointCloud(i.points) : {distances:Float64Array.from(i.matrix.flatMap((row,k)=>Array.from({length:i.matrix.length},(_,j)=>row[j]??0)))};return simplices(tda.ripsComplex(p,i)); }
 case 'alpha':return simplices(tda.alphaComplex(tda.pointCloud(i.points),i));
 case 'delaunayCech':return simplices(tda.delaunayCechComplex(tda.pointCloud(i.points),{...i,maxSimplexDim:3}));
 case 'cech':return simplices(tda.cechComplex(tda.pointCloud(i.points),i));
 case 'witness':return simplices(tda.witnessComplex(tda.pointCloud(i.points),i));
 case 'persistence':return pairs(tda.persistence(tda.flatten(i.simplices.map(([vertices,filtration])=>({vertices,filtration}))),i).pairs);
 case 'cubical':return pairs(tda.cubicalPersistence({values:f(i.values),shape:i.shape},{coeff:2}).pairs);
 case 'bottleneck':return tda.diagramBottleneck(f(i.a),f(i.b)).distance;
 case 'wasserstein':return tda.diagramWasserstein(f(i.a),f(i.b),i).distance;
 case 'landscape':return tda.persistenceLandscape(f(i.pairs),i).map(a=>Array.from(a));
 case 'betti': {const d={pairs:[f(i.pairs)],coeff:2,scale:'value'};const curve=Array.from(tda.bettiCurve(d,i.grid)[0]);for(let j=0;j<i.grid.length;j++)if(tda.bettiNumbers(d,i.grid[j])[0]!==curve[j])throw Error('Betti number/curve mismatch');return curve;}
 case 'image':return Array.from(tda.persistenceImage(f(i.pairs),i).values);
 case 'zigzag':return pairs(tda.zigzagPersistence(i.ops).indexPairs);
 default:throw Error(c.kind);
 }
}
function expected(c) {
 const e=revive(c.expected);
 if(['alpha','rips','cech','delaunayCech','witness'].includes(c.kind))return sortComplex(e);
 if(['persistence','cubical','zigzag'].includes(c.kind))return sortPairs(e);
 return e;
}
function compare(a,b,relative,path='') {
 if(Array.isArray(b)) {
  if(!Array.isArray(a)||a.length!==b.length)throw Error(`${path} length ${a?.length} != ${b.length}`);
  b.forEach((v,j)=>compare(a[j],v,relative,`${path}/${j}`));return;
 }
 if(a===b)return;
 if(typeof a==='number'&&typeof b==='number'&&Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=relative*Math.abs(b))return;
 throw Error(`${path}: ${a} != ${b}`);
}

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
