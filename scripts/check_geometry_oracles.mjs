import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology, materialize } from '../dist/index.js';
const engine=new GudhiPersistentCohomology(); await engine.initialize();
let seed=20261004;
const rnd=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)/2**32);
const cases=[];
try {
  for(const dimension of [2,3]) for(const mode of [1,3,'pca']) {
    const points=Array.from({length:6*dimension},()=>rnd()*2-1);
    cases.push({kind:'ellipsoid',k:5,mode,geometry:engine.computeEllipsoidGeometry(points,dimension,5,mode),simplices:materialize(engine.computeEllipsoidCechComplex(points,dimension,5,mode,3,100)),rips_simplices:materialize(engine.computeEllipsoidRipsComplex(points,dimension,5,mode,3,100))});
  }
  for(const q of [.3,.8]) for(const theta of [.4,.8]) {
    const points=Array.from({length:12},()=>rnd()*2-1), normals=Array.from({length:6},()=>{const a=rnd()*2*Math.PI;return [Math.cos(a),Math.sin(a)];}).flat();
    cases.push({kind:'wing',geometry:engine.computeWingGeometry(points,q,theta,normals),simplices:materialize(engine.computeWingComplex(points,q,theta,normals,3,1e6))});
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
} finally { engine.dispose(); }
