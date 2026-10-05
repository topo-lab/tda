import { before, after, test } from 'node:test';
import assert from 'node:assert/strict';
import { GudhiPersistentCohomology, materialize, flatten } from '../dist/index.js';

// Since the integration of the flat API the volume-optimal-cycle methods take
// the complex as typed arrays and return typed arrays (VolumeOptimalCycles);
// these checks were written for Simplex[] in and objects out, so the calls go
// through flatten() and materialize(). Expected values are unchanged.
const asComplex = (simplices) => (Array.isArray(simplices) ? flatten(simplices) : simplices);
const mergeTree = (g, simplices, ambientDim) =>
  materialize(g.computeVolumeOptimalCyclesMergeTree(asComplex(simplices), ambientDim));
const singleCycle = (g, simplices, ambientDim, birth, death) =>
  materialize(g.computeVolumeOptimalCycle(asComplex(simplices), ambientDim, birth, death))[0];
let engine;
before(async()=>{engine=new GudhiPersistentCohomology();await engine.initialize();});
after(()=>engine.dispose());
const key=s=>[...s].sort((a,b)=>a-b).join(',');
test('volume scope rejects fractional ambient dimensions and incomplete filtrations',()=>{
  const input=[{vertices:[0],filtration:0},{vertices:[1],filtration:0},{vertices:[0,1],filtration:1}];
  for(const ambient of [1.5,NaN,Infinity,2**31]) for(const complex of [input,[]]) assert.throws(()=>mergeTree(engine, complex,ambient),/positive integer/);
  assert.deepEqual(mergeTree(engine, [],2),[]);
  assert.throws(()=>mergeTree(engine, [{vertices:[0,1,2],filtration:1}],2),/face-closed/);
  assert.throws(()=>mergeTree(engine, input,0),/positive integer/);
  assert.throws(()=>mergeTree(engine, [...input,{vertices:[0,1,2],filtration:2}],1),/exceeds/);
  const descending=[{vertices:[0],filtration:2},{vertices:[1],filtration:0},{vertices:[0,1],filtration:1}];
  assert.throws(()=>mergeTree(engine, descending,1),/nondecreasing/);
  // Same vertex set at a later filtration must not create a second dual node.
  const duplicate=[...input,{vertices:[0,1],filtration:2},{vertices:[2],filtration:.5}];
  assert.deepEqual(mergeTree(engine, duplicate,1),mergeTree(engine, [...input,{vertices:[2],filtration:.5}],1));
});
function boundary(cells) {
  const out=new Set();
  for(const cell of cells) for(let i=0;i<cell.length;i++) {const face=key(cell.filter((_,j)=>i!==j));if(out.has(face))out.delete(face);else out.add(face);}
  return out;
}
for(let trial=0;trial<12;trial++) test(`merge-tree volume optimality vs exhaustive F2 filling chains #${trial}`,()=>{
  // Fan triangulation of a convex regular polygon: boundary vertices 0..n-1,
  // centre vertex n. This satisfies the geometric ball/duality hypothesis.
  const n=4+trial%4, triangles=Array.from({length:n},(_,i)=>[i,(i+1)%n,n].sort((a,b)=>a-b));
  const edges=[...new Set(triangles.flatMap(t=>t.map((_,i)=>key(t.filter((_,j)=>i!==j)))))].sort();
  const simplices=[...Array.from({length:n+1},(_,i)=>({vertices:[i],filtration:0})),
    ...edges.map((edge,i)=>({vertices:edge.split(',').map(Number),filtration:1+((i*5+trial) % edges.length)/edges.length})),
    ...triangles.map((vertices,i)=>({vertices,filtration:3+((i+trial)%n)/n}))];
  // 5 and 2*n may share a factor: assign strictly distinct edge times instead
  // by rotating their order. Unique H1 endpoints remove pairing ambiguities.
  simplices.filter(s=>s.vertices.length===2).forEach((s,i)=>s.filtration=1+((i+trial)%edges.length)/edges.length);
  const filtration=new Map(simplices.map(s=>[key(s.vertices),s.filtration]));
  const actual=mergeTree(engine, simplices,2);
  const pairs=materialize(engine.computePersistence(flatten(simplices))).filter(p=>p.dimension===1 && Number.isFinite(p.death));
  assert.equal(actual.length,pairs.length);
  for(const p of pairs) {
    const result=actual.find(r=>r.birth===p.birth && r.death===p.death);
    assert.ok(result?.found);
    const deathCell=triangles.find(t=>filtration.get(key(t))===p.death);
    const birthFace=edges.find(e=>filtration.get(e)===p.birth);
    const available=triangles.filter(t=>filtration.get(key(t))>p.birth && filtration.get(key(t))<=p.death);
    let minimum=Infinity;
    for(let mask=1;mask<2**available.length;mask++) {
      const cells=available.filter((_,i)=>mask&(1<<i));
      if(!cells.some(t=>key(t)===key(deathCell)))continue;
      const faces=boundary(cells);
      if(faces.has(birthFace) && [...faces].every(f=>filtration.get(f)<=p.birth))minimum=Math.min(minimum,cells.length);
    }
    assert.ok(Number.isFinite(minimum));
    assert.equal(result.volumeSimplices.length,minimum,'minimum chain support, independently enumerated');
    assert.deepEqual(new Set(result.cycleSimplices.map(key)),boundary(result.volumeSimplices));
    assert.ok(result.volumeSimplices.every(t=>filtration.get(key(t))<=p.death));
  }
});
