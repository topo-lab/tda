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
    case 'ripsComplex': {
      const p=i.points ? tda.pointCloud(i.points) : {distances:flat(i.matrix),n:i.matrix.length};
      return tda.materialize(tda.ripsComplex(p,i)).map(s=>[s.vertices,s.filtration])
        .sort((a,b)=>JSON.stringify(a[0]).localeCompare(JSON.stringify(b[0])));
    }
    case 'cechPersistence': return normalizeDiagram(diagram(tda.persistence(
      tda.cechComplex(tda.pointCloud(i.points),i),i)),i);
    case 'persistence': return normalizeDiagram(diagram(tda.persistence(tda.flatten(i.simplices.map(([vertices,filtration])=>({vertices,filtration}))),i)),i);
    case 'cubical': return normalizeDiagram(diagram(tda.cubicalPersistence({values:flat(i.values),shape:i.shape},{construction:i.construction ?? 'T'})),i);
    case 'zigzag': return normalizeDiagram(diagram(tda.zigzagPersistence(i.ops)),i);
    case 'cubicalZigzag': {
      const result = tda.zigzagPersistence(i.ops);
      return Array.from({length:c.expected.length}, (_,dim) => {
        if(i.selectedDimensions && !i.selectedDimensions.includes(dim))return [];
        const pairs = result.indexPairs[dim] ?? [];
        const rows = [];
        for(let j=0;j<pairs.length;j+=2) {
          const alive = i.sampleIndices.flatMap((index,s) =>
            pairs[j]<=index && index<pairs[j+1] ? [s/2] : []);
          if(alive.length)rows.push([alive[0],alive.at(-1)]);
        }
        return rows.sort((a,b)=>a[0]-b[0] || a[1]-b[1]);
      });
    }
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
  if(c.exactReference)checkObservation({...c,expected:c.exactReference,ourCurrentOutput:undefined,exactReference:undefined},actual);
  if(c.ourCurrentOutput){compare(actual,expected,{relative:0,absolute:0});return;}
  if (['persistence','cubical','ripsPersistence','cechPersistence','zigzag'].includes(c.kind)) {
    const n=Math.max(actual.length,expected.length);
    for(let dim=0;dim<n;dim++) {
      const a=actual[dim]??[],b=expected[dim]??[];
      // Matched diagram pairs avoid imposing an upstream interval enumeration order.
      const scale=b.reduce((scale,p)=>p.reduce((scale,x)=>Number.isFinite(x)?Math.max(scale,Math.abs(x)):scale,scale),0);
      const bound=(t.relative??0)*scale+(t.absolute??0);
      const order=(a,b)=>a[0]-b[0] || a[1]-b[1];
      const sortedA=[...a].sort(order),sortedB=[...b].sort(order);
      const close=(a,b)=>a===b || (Number.isFinite(a) && Number.isFinite(b) && Math.abs(a-b)<=bound);
      if(a.length===b.length && sortedA.every((p,j)=>p.every((v,k)=>close(v,sortedB[j][k]))))continue;
      const distance=tda.diagramBottleneck(flat(a),flat(b)).distance;
      assert.ok(distance<=bound,`H${dim} bottleneck ${distance}`);
      if(!(t.relative || t.absolute))assert.equal(a.length,b.length,`H${dim} positive interval multiplicity`);
    }
  } else if(['alpha','ripsComplex'].includes(c.kind)) {
    const values=new Map(actual.map(([vertices,value])=>[JSON.stringify(vertices),value]));
    assert.equal(values.size,actual.length,'unique simplex labels');
    assert.equal(values.size,expected.length,'simplex count');
    for(const [vertices,value] of expected) {
      const key=JSON.stringify(vertices);
      assert.ok(values.has(key),`simplex ${key}`);
      compare(values.get(key),value,t,key);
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
/**
 * Registers the cases of test/fixtures/oracle_inputs/<suite>/ (written by
 * scripts/generate_oracle_inputs.py): an integrity test, then one test per case.
 * A case with `ourCurrentOutput` is a known disagreement between the oracle
 * tool and the independent reference: it asserts this package's output.
 */
export function registerOracleSuite(suite) {
  const root = new URL(`./fixtures/oracle_inputs/${suite}/`, import.meta.url);
  const manifest = JSON.parse(readFileSync(new URL('MANIFEST.json', root)));
  const cases = JSON.parse(readFileSync(new URL('cases.json', root)));
  test(`${suite}: manifest and case integrity`, () => {
    assert.equal(manifest.suite, suite);
    assert.equal(manifest.inputsCopiedFromOtherProjects, false);
    assert.equal(manifest.generator, 'scripts/generate_oracle_inputs.py');
    assert.equal(new Set(cases.map(c => c.id)).size, cases.length, 'unique ids');
    assert.deepEqual(manifest.cases.map(c => c.id), cases.map(c => c.id), 'the manifest lists every case');
    for (const c of cases) {
      assert.ok(c.oracle && c.tolerance.reason && c.expected !== undefined, c.id);
      assert.ok(Number.isFinite(c.tolerance.relative) && c.tolerance.relative >= 0, c.id);
      assert.ok(Number.isFinite(c.tolerance.absolute) && c.tolerance.absolute >= 0, c.id);
      if (c.ourCurrentOutput) assert.ok(c.analysis && Object.hasOwn(c, 'upstreamObserved') && c.exactReference, c.id);
      if (c.input.selectedDimensions) for (const field of ['expected', 'upstreamObserved', 'exactReference']) {
        if (Array.isArray(c[field])) c[field].forEach((rows, dim) => {
          assert.ok(!rows.length || c.input.selectedDimensions.includes(dim),
            `${c.id}: selectedDimensions hides nonempty ${field} H${dim}`);
        });
      }
    }
  });
  for (const c of cases) test(`${suite}: ${c.id}${c.ourCurrentOutput ? ' (known disagreement)' : ''}`, () => {
    checkObservation(c, evaluateObservation(c));
  });
}
