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
 const n=Math.floor(error.details.estimatedMaxInput);
 assert.ok(n>0,JSON.stringify(error.details));
 assert.ok(error.details.estimateMethod);
 assert.match(error.message,/About .* should fit with these parameters/);
 return n;
}
import * as api from '../dist/index.js';
const bytes=smallMemory(await readFile(new URL('../dist/tda.wasm',import.meta.url)));
for(const matrix of [false,true]) test('Rips '+(matrix?'matrix':'points')+' rounded fit succeeds at 64 MiB',async()=>{
 await api.load(bytes);
 const invoke=n=>api.ripsPersistence(matrix ? {distances:new Float64Array(n*n)} : {coords:new Float64Array(n*3),d:3});
 const error=failure(()=>invoke(4096));
 assert.equal(error.details.phase,matrix?'input-copy':'edge list');
 const n=estimate(error); assert.ok(n<4096);
 assert.ok(invoke(n)); api.unload();
});
for(const d of [2,3]) test('cubical '+d+'D rounded fit succeeds at 64 MiB',async()=>{
 await api.load(bytes);
 const side=d===2?2048:128;
 const invoke=shape=>api.cubicalPersistence({values:new Float64Array(shape.reduce((a,b)=>a*b,1)),shape});
 const error=failure(()=>invoke(Array(d).fill(side)));
 estimate(error);
 const shape=error.details.estimatedInputShape;
 assert.equal(shape.length,d);
 assert.ok(invoke(shape)); api.unload();
});
