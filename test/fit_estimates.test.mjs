import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {smallMemory} from './small-memory.mjs';
function failure(invoke) {
 let error; try {invoke();} catch(e) {error=e;}
 assert.equal(error?.code,'TOO_LARGE');
 assert.match(error.message,/\d+\.\d{2} (?:MiB|GiB) requested/);
 assert.match(error.message,/committed.*maximum/);
 assert.notEqual(error.details.phase,'allocator');
 assert.equal(error.details.inUseBytes,null);
 return error;
}
function estimate(error) {
 console.log('FIT '+JSON.stringify({message:error.message,details:error.details}));
 const n=Math.floor(error.details.estimatedMaxInput);
 assert.ok(n>0,JSON.stringify(error.details));
 assert.ok(error.details.estimateMethod);
 assert.match(error.message,/About .* should fit with these parameters/);
 return n;
}
import * as api from '../dist/index.js';
const bytes=smallMemory(await readFile(new URL('../dist/tda.wasm',import.meta.url)));
function uniform(n,seed=42) {
 const x=new Float64Array(n);let state=seed>>>0;
 for(let j=0;j<n;j++){state=(Math.imul(state,1664525)+1013904223)>>>0;x[j]=state/4294967296;}
 return x;
}
function diagrams(n) {const x=uniform(2*n);for(let j=0;j<n;j++)x[2*j+1]=x[2*j]+0.05+0.95*x[2*j+1];return x;}
for(const matrix of [false,true]) test('Rips '+(matrix?'matrix':'points')+' rounded fit succeeds at 64 MiB',async()=>{
 await api.load(bytes);
 const invoke=n=>api.ripsPersistence(matrix ? {distances:new Float64Array(n*n)} : {coords:uniform(n*3),d:3});
 const error=failure(()=>invoke(4096));
 assert.equal(error.details.phase,matrix?'input-copy':'edge list');
 const n=estimate(error); assert.ok(n<4096);
 assert.ok(invoke(n)); api.unload();
});
for(const d of [2,3]) test('cubical '+d+'D rounded fit succeeds at 64 MiB',async()=>{
 await api.load(bytes);
 const side=d===2?2048:128;
 const invoke=shape=>api.cubicalPersistence({values:uniform(shape.reduce((a,b)=>a*b,1)),shape});
 const error=failure(()=>invoke(Array(d).fill(side)));
 estimate(error);
 const shape=error.details.estimatedInputShape;
 assert.equal(shape.length,d);
 assert.ok(invoke(shape)); api.unload();
});

for(const d of [2,3]) test('cubicalComplex '+d+'D rounded fit succeeds at 64 MiB',async()=>{
 await api.load(bytes);
 const invoke=shape=>api.cubicalComplex({values:uniform(shape.reduce((a,b)=>a*b,1)),shape});
 const error=failure(()=>invoke(Array(d).fill(d===2?1024:96)));
 estimate(error);assert.ok(invoke(error.details.estimatedInputShape));api.unload();
});
test('cubical V rounded fit succeeds at 64 MiB',async()=>{
 await api.load(bytes);
 const invoke=shape=>api.cubicalPersistence({values:uniform(shape[0]*shape[1]),shape},{construction:'V'});
 const error=failure(()=>invoke([2048,2048]));estimate(error);
 assert.ok(invoke(error.details.estimatedInputShape));api.unload();
});
for(const matrix of [false,true]) test('ripsComplex '+(matrix?'matrix':'points')+' rounded fit succeeds at 64 MiB',async()=>{
 await api.load(bytes);
 const invoke=n=>api.ripsComplex(matrix?{distances:new Float64Array(n*n)}:{coords:uniform(n*3),d:3},{maxEdgeLength:Infinity,maxSimplexDim:1});
 const error=failure(()=>invoke(4096));const n=estimate(error);assert.ok(invoke(n));api.unload();
});
test('diagramWasserstein rounded fit succeeds at 64 MiB',async()=>{
 await api.load(bytes);
 const invoke=n=>api.diagramWasserstein(diagrams(n),diagrams(n),{order:2});
 const error=failure(()=>invoke(3000));const n=estimate(error);assert.ok(invoke(n));api.unload();
});
test('landscape grid rounded fit succeeds at 64 MiB',async()=>{
 await api.load(bytes);
 const invoke=n=>api.persistenceLandscape(Float64Array.of(0,1),{first:1,last:2,grid:new Float64Array(n)});
 const error=failure(()=>invoke(4*1024*1024));const n=estimate(error);assert.ok(invoke(n));api.unload();
});
test('image pixel rounded fit succeeds at 64 MiB',async()=>{
 await api.load(bytes);
 const invoke=shape=>api.persistenceImage(Float64Array.of(0,1),{resolution:shape,sigma:0.1});
 const error=failure(()=>invoke([4096,4096]));estimate(error);assert.ok(invoke(error.details.estimatedInputShape));api.unload();
});
test('finite-threshold Rips omits a whole-input estimate',async()=>{
 await api.load(bytes);
 const e=failure(()=>api.ripsPersistence({coords:new Float64Array(4096*3),d:3},{maxEdgeLength:1}));
 assert.equal(e.details.estimatedMaxInput,undefined);assert.match(e.details.estimateMethod,/data-dependent/);api.unload();
});
