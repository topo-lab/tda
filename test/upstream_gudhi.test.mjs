import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {gunzipSync} from 'node:zlib';
import {createHash} from 'node:crypto';
import { referenceImage } from './fixtures/representations/integral.mjs';
import * as tda from '@topolab/tda';

const revive = x => Array.isArray(x) ? x.map(revive) : x && typeof x === 'object' ? Object.fromEntries(Object.entries(x).map(([k,v])=>[k,revive(v)])) : x === 'inf' ? Infinity : x === '-inf' ? -Infinity : x === 'nan' ? NaN : x;
const simplices = c => tda.materialize(c).map(s=>[s.vertices.sort((a,b)=>a-b),s.filtration]).sort((a,b)=>JSON.stringify(a[0]).localeCompare(JSON.stringify(b[0])));
const sortComplex = c => c.map(([s,v])=>[[...s].sort((a,b)=>a-b),v]).sort((a,b)=>JSON.stringify(a[0]).localeCompare(JSON.stringify(b[0])));
const pairs = rows => rows.flatMap((flat,k)=>Array.from({length:flat.length/2},(_,j)=>[k,[flat[2*j],flat[2*j+1]]])).sort((a,b)=>a[0]-b[0]||a[1][0]-b[1][0]||a[1][1]-b[1][1]);
/** The options of a call out of a case's input (the input also holds the data). */
const pick = (i, keys) => Object.fromEntries(keys.filter(k => i[k] !== undefined).map(k => [k, i[k]]));
const sortPairs = rows => [...rows].sort((a,b)=>a[0]-b[0]||a[1][0]-b[1][0]||a[1][1]-b[1][1]);
function run(c) {
 const i=revive(c.input),f=a=>Float64Array.from(a.flat());
 switch(c.kind) {
 case 'rips': { const p=i.points ? tda.pointCloud(i.points) : {distances:Float64Array.from(i.matrix.flatMap((row,k)=>Array.from({length:i.matrix.length},(_,j)=>row[j]??0)))};return simplices(tda.ripsComplex(p,pick(i,['maxEdgeLength','maxSimplexDim']))); }
 case 'alpha':return simplices(tda.alphaComplex(tda.pointCloud(i.points),{...pick(i,['weights','maxSquaredRadius']), ...('flatTolerance' in i ? {relativeProjectionTolerance:i.flatTolerance} : {})}));
 case 'delaunayCech':return simplices(tda.delaunayCechComplex(tda.pointCloud(i.points),{...pick(i,['maxRadius','relativeProjectionTolerance']),maxSimplexDim:3}));
 case 'cech':return simplices(tda.cechComplex(tda.pointCloud(i.points),pick(i,['maxRadius','maxSimplexDim'])));
 case 'witness':return simplices(tda.witnessComplex(tda.pointCloud(i.points),{numLandmarks:i.landmarks,...pick(i,['maxAlphaSquare','maxSimplexDim'])}));
 case 'persistence':return pairs(tda.persistence(tda.flatten(i.simplices.map(([vertices,filtration])=>({vertices,filtration}))),pick(i,['coeff','minPersistence'])).pairs);
 case 'cubical':return pairs(tda.cubicalPersistence({values:f(i.values),shape:i.shape},{coeff:2}).pairs);
 case 'bottleneck':return tda.diagramBottleneck(f(i.a),f(i.b)).distance;
 case 'wasserstein':return tda.diagramWasserstein(f(i.a),f(i.b),pick(i,['order','internalP'])).distance;
 case 'landscape':return tda.persistenceLandscape(f(i.pairs),pick(i,['grid','layers'])).map(a=>Array.from(a));
 case 'betti': {const d={pairs:[f(i.pairs)],coeff:2,scale:'value'};const curve=Array.from(tda.bettiCurve(d,i.grid)[0]);for(let j=0;j<i.grid.length;j++)if(tda.bettiNumbers(d,i.grid[j])[0]!==curve[j])throw Error('Betti number/curve mismatch');return curve;}
 case 'image':return Array.from(tda.persistenceImage(f(i.pairs),pick(i,['resolution','bounds','sigma','weightPower'])).values);
 case 'zigzag': {const d=tda.zigzagPersistence(i.ops);return pairs(i.output==='values'?d.pairs:d.indexPairs);}
 default:throw Error(c.kind);
 }
}
function expected(c) {
 const e=revive(c.expected);
 if(['alpha','rips','cech','delaunayCech','witness'].includes(c.kind))return sortComplex(e);
 if(['persistence','cubical','zigzag'].includes(c.kind))return sortPairs(e);
 return e;
}
function compare(a,b,relative,path='',absolute=0) {
 if(Array.isArray(b)) {
  if(!Array.isArray(a)||a.length!==b.length)throw Error(`${path} length ${a?.length} != ${b.length}`);
  b.forEach((v,j)=>compare(a[j],v,relative,`${path}/${j}`,absolute));return;
 }
 if(a===b)return;
 if(typeof a==='number'&&typeof b==='number'&&Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=relative*Math.abs(b)+absolute)return;
 throw Error(`${path}: ${a} != ${b}`);
}

const root=new URL('./fixtures/upstream/gudhi/',import.meta.url);
const manifest=JSON.parse(readFileSync(new URL('MANIFEST.json',root)));
const readGzip = file => JSON.parse(gunzipSync(readFileSync(new URL(file,root))),(_key,value)=>value==='__negative_zero__'?-0:value);
const inputPool=readGzip(manifest.inputPoolFile);
const cases=manifest.caseFiles.flatMap(file=>{
 const {columns,rows,present}=readGzip(file);
 return rows.map((row,j)=>{
  const c={};
  columns.forEach((key,k)=>{
   if(present[j][k])c[key]=key==='input'
    ? Object.fromEntries(row[k].map(([name,index])=>[name,inputPool[index]])) : row[k];
  });
  return c;
 });
});
function checkSourceAssertions(c,got){
 const a=revive(c.assertions);
 if(!a)return;
 if(a.simplexCount!==undefined)assert.equal(got.length,a.simplexCount);
 if(a.vertices!==undefined)assert.equal(got.filter(([s])=>s.length===1).length,a.vertices);
 if(a.dimension!==undefined)assert.equal(Math.max(...got.map(([s])=>s.length-1)),a.dimension);
 const value=s=>got.find(([v])=>JSON.stringify(v)===JSON.stringify(s))?.[1];
 for(const [s,v] of a.simplexValues??[])compare(value(s),v,2**-44);
 for(const [s,v] of a.simplexLowerBounds??[])assert.ok(value(s)>v);
 if(a.filtrationByDimension)for(const [s,v] of got)assert.equal(v,a.filtrationByDimension[s.length-1]);
 if(a.approximateFiltrationByDimension)for(const [s,v] of got)compare(v,a.approximateFiltrationByDimension[s.length-1],a.sourceRelativeTolerance);
 if(a.distanceBounds)assert.ok(got>a.distanceBounds[0]&&got<a.distanceBounds[1]);
 if(a.distanceUpperBound!==undefined)assert.ok(got<=a.distanceUpperBound);
 if(a.exact!==undefined)assert.equal(got,a.exact);
 for(const [dim,interval] of a.containsPairs??[])assert.ok(got.some(([k,p])=>k===dim&&p.every((v,j)=>v===interval[j]||Math.abs(v-interval[j])<=1e-14*Math.abs(interval[j]))));
 for(const {layer,values} of a.samples??[])values.forEach((v,j)=>assert.ok(Math.abs(got[layer][j]-v)<=a.sampleAbsoluteTolerance));
}
await tda.load();
test('GUDHI manifest covers every runnable case exactly once',()=>{
 assert.equal(new Set(manifest.cases.map(e=>e.id)).size,manifest.cases.length);
 const observations=new Map((manifest.round3ObservationFiles??[]).map(f=>[f.path,f]));
 for(const file of manifest.fixtureFiles){
  const bytes=readFileSync(new URL(file.path,root));
  assert.equal(createHash('sha256').update(bytes).digest('hex'),file.sha256,`${file.path}: compact fixture data changed`);
 }
 // Runtime needs only compact fixtures.
 for(const file of observations.values())assert.ok(manifest.externalAudit.files.some(f=>f.path===file.path&&f.sha256===file.sha256));
 const recorded=cases.filter(c=>c.observation);
 assert.equal(recorded.length,[...observations.values()].reduce((n,f)=>n+f.count,0));
 for(const c of recorded){assert.equal(c.observation.id,c.id);assert.ok(observations.has(c.observation.file));}
 assert.deepEqual(cases.map(c=>c.id).sort(),manifest.cases.filter(e=>e.status!=='out of scope').map(e=>e.id).sort());
 for(const e of manifest.cases){assert.ok(e.sources.length);assert.ok(e.sources.every(s=>s.url&&s.commit&&s.path&&s.test));assert.ok(e.expectedObtained);assert.ok(e.tolerance.reason);}
 for(const e of manifest.cases.filter(e=>e.status==='out of scope'))assert.ok(e.reason);
 const ids=new Set(manifest.cases.map(e=>e.id));
 for(const s of manifest.sourceCoverage){assert.ok(s.reason);for(const id of s.caseIds)assert.ok(ids.has(id));}
});
for(const c of cases){
 const entry=manifest.cases.find(e=>e.id===c.id);
 test(`GUDHI 3.13 ${c.id}${entry.status==='known disagreement'?' — explicit known disagreement':''}`,()=>{
  const got=run(c);
  checkSourceAssertions(c,got);
  if(entry.status==='known disagreement'){
   // Exact analysis and both outputs for every known difference: fixtures/upstream/gudhi/DISAGREEMENTS.md
   // JSON fixtures identify +0 and -0; all other values and combinatorics are exact.
   compare(got,revive(c.ourCurrentOutput),0);
   if(c.id==='delaunayCech-001'){
    const diagram=rows=>pairs(tda.persistence(tda.flatten(rows.map(([vertices,filtration])=>({vertices,filtration})))).pairs);
    assert.deepEqual(diagram(got),diagram(expected(c)));
   }
   return;
  }
  const want=expected(c),r=entry.tolerance.relative;
  if(['alpha','rips','cech','delaunayCech','witness'].includes(c.kind)){
   assert.deepEqual(got.map(s=>s[0]),want.map(s=>s[0]));
   compare(got.map(s=>s[1]),want.map(s=>s[1]),r);
  }else if(['persistence','cubical','zigzag'].includes(c.kind)){
   assert.deepEqual(got.map(p=>p[0]),want.map(p=>p[0]));
   compare(got.map(p=>p[1]),want.map(p=>p[1]),c.kind==='zigzag'?0:r);
  }else if(c.kind==='image'){
   const i=revive(c.input);
   const shape=Array.isArray(i.resolution)?i.resolution:[i.resolution,i.resolution];
   const ref=referenceImage(i.pairs,i.bounds,shape,i.sigma,i.weightPower??1);
   compare(ref.before,want,r,'',entry.tolerance.absolute);
   compare(got,ref.values,r,'',entry.tolerance.absolute);
  }else if(c.kind==='betti') assert.deepEqual(got,want);
  else compare(got,want,r,'',entry.tolerance.absolute);
 });
}
