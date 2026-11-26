import { test } from 'node:test';
import assert from 'node:assert/strict';
import { load, persistence, volumeOptimalCycles, materialize, flatten } from '@topolab/tda';

// volumeOptimalCycles takes the complex as typed arrays and returns typed
// arrays (VolumeOptimalCycles); these checks were written for Simplex[] in
// and objects out, so the calls go through flatten() and materialize(). The
// 0.2 ambientDim n is `dim: n - 1`. Expected values are unchanged.
await load();
const asComplex = (simplices) => (Array.isArray(simplices) ? flatten(simplices) : simplices);
const mergeTree = (simplices, ambientDim) =>
  materialize(volumeOptimalCycles(asComplex(simplices), { dim: ambientDim - 1 }));
const key=s=>[...s].sort((a,b)=>a-b).join(',');
const range = (message) => ({ name: 'RangeError', message });
test('volume scope rejects fractional ambient dimensions and incomplete filtrations',()=>{
  const input=[{vertices:[0],filtration:0},{vertices:[1],filtration:0},{vertices:[0,1],filtration:1}];
  // ambientDim 1.5, NaN, Infinity, 2^31: dim 0.5, NaN, Infinity, 2^31 - 1
  for(const ambient of [1.5,NaN,Infinity,2**31]) for(const complex of [input,[]])
    assert.throws(()=>mergeTree(complex,ambient),range(`dim must be an integer from 0 to 2147483646, got ${ambient-1}`));
  assert.deepEqual(mergeTree([],2),[]);
  assert.throws(()=>mergeTree([{vertices:[0,1,2],filtration:1}],2),range('volumeOptimalCycles: input must be face-closed with nondecreasing filtration'));
  assert.throws(()=>mergeTree(input,0),range('dim must be an integer from 0 to 2147483646, got -1'));
  assert.throws(()=>mergeTree([...input,{vertices:[0,1,2],filtration:2}],1),range('volumeOptimalCycles: simplex dimension exceeds dim + 1, the ambient dimension'));
  const descending=[{vertices:[0],filtration:2},{vertices:[1],filtration:0},{vertices:[0,1],filtration:1}];
  assert.throws(()=>mergeTree(descending,1),range('volumeOptimalCycles: input must be face-closed with nondecreasing filtration'));
  // Same vertex set at a later filtration must not create a second dual node.
  const duplicate=[...input,{vertices:[0,1],filtration:2},{vertices:[2],filtration:.5}];
  assert.deepEqual(mergeTree(duplicate,1),mergeTree([...input,{vertices:[2],filtration:.5}],1));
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
  const actual=mergeTree(simplices,2);
  const h1=persistence(flatten(simplices)).pairs[1];
  const pairs=[];
  for(let i=0;i<h1.length;i+=2) if(Number.isFinite(h1[i+1])) pairs.push({birth:h1[i],death:h1[i+1]});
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
