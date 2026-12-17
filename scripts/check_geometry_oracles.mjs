import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { load, ellipsoids, ellipsoidalCechComplex, ripsTypeEllipsoidComplex, wings, wingComplex, materialize } from '@topolab/tda';
await load();
let seed=20261004;
const rnd=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)/2**32);
const cases=[];
// The verifier checks ellipsoid Čech births on the diameter scale (twice the
// radius) it shares with the flag complex; ellipsoidalCechComplex values are
// radii, so they are sent doubled (exact in binary floating point).
const diameterScale=simplices=>simplices.map(s=>({vertices:s.vertices,filtration:2*s.filtration}));
for(const dimension of [2,3]) for(const axes of [1,3,'pca']) {
  const points={coords:Float64Array.from({length:6*dimension},()=>rnd()*2-1),d:dimension};
  cases.push({kind:'ellipsoid',k:5,mode:axes,geometry:ellipsoids(points,{neighbors:5,axes}),simplices:diameterScale(materialize(ellipsoidalCechComplex(points,{neighbors:5,axes,maxSimplexDim:3,maxRadius:50}))),rips_simplices:materialize(ripsTypeEllipsoidComplex(points,{neighbors:5,axes,maxSimplexDim:3,maxFiltration:100}))});
}
for(const q of [.3,.8]) for(const theta of [.4,.8]) {
  const points={coords:Float64Array.from({length:12},()=>rnd()*2-1),d:2}, normals=Array.from({length:6},()=>{const a=rnd()*2*Math.PI;return [Math.cos(a),Math.sin(a)];}).flat();
  cases.push({kind:'wing',geometry:wings(points,{q,theta,normals}),simplices:materialize(wingComplex(points,{q,theta,normals,maxSimplexDim:3,maxEpsilon:1e6}))});
}
const python=process.env.ORACLE_PYTHON || 'python3';
const run=payload=>spawnSync(python,[fileURLToPath(new URL('./verify_geometry_oracles.py',import.meta.url))],{input:JSON.stringify(payload),encoding:'utf8',maxBuffer:4*1024*1024});
const result=run({cases});
assert.equal(result.status,0,result.stderr);
console.log(result.stdout.trim());
const corrupted=structuredClone(cases);
corrupted[0].simplices.find(s=>s.vertices.length===3).filtration+=.1;
assert.notEqual(run({cases:corrupted}).status,0,'a corrupted higher-simplex birth must fail');
const corruptedFlag=structuredClone(cases);
corruptedFlag[0].rips_simplices.find(s=>s.vertices.length===3).filtration+=.1;
assert.notEqual(run({cases:corruptedFlag}).status,0,'a corrupted flag birth must fail');
assert.notEqual(run({cases:[]}).status,0,'empty verification must fail');
console.log('geometry negative controls passed');
