import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import * as tda from '@topolab/tda-wasm';

const revive = x => Array.isArray(x) ? x.map(revive) : x && typeof x === 'object' ? Object.fromEntries(Object.entries(x).map(([k,v]) => [k,revive(v)])) : x === 'inf' ? Infinity : x === '-inf' ? -Infinity : x;
const flat = x => Float64Array.from(x.flat());
export function evaluateObservation(c) {
  const i = revive(c.input);
  switch (c.kind) {
    case 'bottleneck': return tda.diagramBottleneck(flat(i.a), flat(i.b)).distance;
    case 'wasserstein': return tda.diagramWasserstein(flat(i.a), flat(i.b), i).distance;
    case 'image': return Array.from(tda.persistenceImage(flat(i.pairs),i).values);
    case 'betti': return Array.from(tda.bettiCurve({pairs:[flat(i.pairs)],coeff:2,scale:'value'},i.grid)[0]);
    case 'landscape': return tda.persistenceLandscape(flat(i.pairs), i).map(a => Array.from(a));
    case 'alpha': return tda.materialize(tda.alphaComplex(tda.pointCloud(i.points), i)).map(s => [s.vertices.sort((a,b)=>a-b),s.filtration]).sort((a,b)=>JSON.stringify(a[0]).localeCompare(JSON.stringify(b[0])));
    case 'ripsPersistence': {
      const p = i.points ? tda.pointCloud(i.points) : { distances: flat(i.matrix), n: i.matrix.length };
      return normalizeDiagram(diagram(tda.ripsPersistence(p, i)),i);
    }
    case 'persistence': return diagram(tda.persistence(tda.flatten(i.simplices.map(([vertices,filtration])=>({vertices,filtration}))),i));
    case 'cubical': return normalizeDiagram(diagram(tda.cubicalPersistence({values:flat(i.values),shape:i.shape},{construction:i.construction ?? 'T'})),i);
    case 'zigzag': return diagram(tda.zigzagPersistence(i.ops));
    case 'kfoldCells': {
      const result = tda.kFoldCoverComplex(tda.pointCloud(i.points), {k:i.k});
      return tda.materialize(result).map(s=>[s.vertices.map(v=>result.mosaicVertices[v]).sort((a,b)=>JSON.stringify(a).localeCompare(JSON.stringify(b))),s.filtration]);
    }
    default: throw Error(`Unadapted observation kind ${c.kind}`);
  }
}
function normalizeDiagram(rows,i) {
  if(i.reducedHomology && rows[0]) {
    const at=rows[0].findIndex(p=>p[1]===Infinity);
    if(at>=0)rows[0].splice(at,1);
  }
  if(i.infinityValues!==undefined)rows=rows.map(d=>d.map(([b,d])=>[b,d===Infinity?i.infinityValues:d]));
  if(i.dropNonpositive)rows=rows.map(d=>d.filter(([b,d])=>b<d));
  if(i.selectedDimensions)rows=rows.map((d,k)=>i.selectedDimensions.includes(k)?d:[]);
  return rows;
}
function diagram(r) {
  return r.pairs.map(a=>Array.from({length:a.length/2},(_,j)=>[a[2*j],a[2*j+1]]));
}
function compare(a,b,t,path='') {
  if (Array.isArray(b)) {
    assert.ok(Array.isArray(a),path);
    assert.equal(a.length,b.length,`${path}: length`);
    b.forEach((v,j)=>compare(a[j],v,t,`${path}/${j}`));
  } else if (a!==b) {
    assert.ok(typeof a==='number' && typeof b==='number' && Number.isFinite(a) && Number.isFinite(b) && Math.abs(a-b)<=(t.relative??0)*Math.abs(b)+(t.absolute??0),`${path}: ${a} versus ${b}`);
  }
}
export function checkObservation(c, actual) {
  const expected=revive(c.ourCurrentOutput ?? c.expected),t=c.tolerance;
  if(c.ourCurrentOutput){compare(actual,expected,{relative:0,absolute:0});return;}
  if (['persistence','cubical','ripsPersistence','zigzag'].includes(c.kind)) {
    const n=Math.max(actual.length,expected.length);
    for(let dim=0;dim<n;dim++) {
      const a=actual[dim]??[],b=expected[dim]??[];
      // Matched diagram pairs avoid imposing an upstream interval enumeration order.
      const scale=Math.max(0,...b.flat().filter(Number.isFinite).map(Math.abs));
      const distance=tda.diagramBottleneck(flat(a),flat(b)).distance;
      assert.ok(distance<=(t.relative??0)*scale+(t.absolute??0),`H${dim} bottleneck ${distance}`);
      if(!(t.relative || t.absolute))assert.equal(a.length,b.length,`H${dim} positive interval multiplicity`);
    }
  } else if(c.kind==='kfoldCells') {
    const key=v=>JSON.stringify(v),vertexSet=rows=>[...new Set(rows.flatMap(([vs])=>vs.map(key)))].sort();
    assert.deepEqual(vertexSet(actual),vertexSet(expected),'all mosaic vertex labels');
    for(const [vertices,value] of actual) {
      const keys=vertices.map(key);
      const containing=expected.filter(([vs])=>keys.every(k=>vs.some(v=>key(v)===k)));
      assert.ok(containing.length,`simplex ${JSON.stringify(vertices)} lies in an upstream mosaic cell`);
      compare(value,Math.min(...containing.map(c=>c[1])),t,JSON.stringify(vertices));
    }
  } else compare(actual,expected,t);
}
export function registerObservations(packageName) {
  const root=new URL(`./fixtures/upstream/${packageName}/`,import.meta.url);
  const manifest=JSON.parse(readFileSync(new URL('MANIFEST.json',root)));
  const cases=JSON.parse(readFileSync(new URL('observed.json',root)));
  test(`${packageName}: manifest and observation integrity`,()=>{
    assert.equal(new Set(manifest.cases.map(c=>c.id)).size,manifest.cases.length);
    for(const c of manifest.cases) {
      assert.ok(c.sources.length && c.licence && c.expectedObtained && c.tolerance.reason,c.id);
      for(const s of c.sources) assert.ok(s.url && s.repository && s.commit && s.path && s.test,c.id);
      let fixture=JSON.parse(readFileSync(new URL(c.fixture,root)));
      for(const key of c.selector??[])fixture=fixture[key];
      assert.ok(fixture,c.id);
      assert.ok(Number.isFinite(c.tolerance.relative) && c.tolerance.relative>=0,c.id);
      assert.ok(Number.isFinite(c.tolerance.absolute) && c.tolerance.absolute>=0,c.id);
    }
    for(const c of cases){
      assert.ok(manifest.cases.some(m=>m.id===c.id),c.id);
      if(c.ourCurrentOutput)assert.ok(c.analysis && c.upstreamObserved,c.id);
    }
    assert.ok(Array.isArray(manifest.sourceCoverage));
  });
  for(const c of cases) test(`${packageName}: ${c.id}${c.ourCurrentOutput ? ' (known disagreement)' : ''}`,()=>{
    // Known disagreements assert our recorded output, linked by c.analysis to
    // test/fixtures/upstream/<package>/DISAGREEMENTS.md.
    checkObservation(c,evaluateObservation(c));
  });
}
