import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {smallMemory} from './small-memory.mjs';
import * as api from '../dist/index.js';
import {module} from '../dist/load.js';
const bytes=await readFile(new URL('../dist/tda.wasm',import.meta.url));
function memoryMaximum(bytes) {
 const read=at=>{let value=0,shift=0,b;do{b=bytes[at++];value+=(b&127)*2**shift;shift+=7;}while(b&128);return [value,at];};
 let at=8;
 while(at<bytes.length) {
  const id=bytes[at++];let size;[size,at]=read(at);const end=at+size;
  if(id===5) {
   let count,flags,min,max;[count,at]=read(at);[flags,at]=read(at);[min,at]=read(at);[max,at]=read(at);
   assert.equal(count,1);assert.equal(flags,1);assert.equal(at,end);assert.ok(min<max);
   return max*65536;
  }
  at=end;
 }
 throw new Error('missing memory section');
}
test('production main and ladder declare 4 GiB',async()=>{
 for(const file of ['../dist/tda.wasm','../dist/ladder/tda_ladder_bg.wasm']) {
  const binary=await readFile(new URL(file,import.meta.url));
  assert.equal(memoryMaximum(binary),4294967296);
  const compiled=await WebAssembly.compile(binary);
  assert.equal(new TextDecoder().decode(WebAssembly.Module.customSections(compiled,'topolab.memory-limit').at(-1)),'4294967296');
 }
});
test('real 64 MiB growth refusal with 4 GiB declared metadata uses reached size and recovers',async()=>{
 // Same real memory.grow refusal technique as small-memory tests. The VM
 // enforces 64 MiB; product metadata retains 4 GiB, modelling a host cap.
 await api.load(smallMemory(bytes,1024,4294967296));
 try {
  const memory=module().__oom_status().memory;
  memory.grow(1024-memory.buffer.byteLength/65536);
  let error;
  try {api.cubicalPersistence({values:new Float64Array(2048*2048),shape:[2048,2048]});}catch(e){error=e;}
  assert.equal(error?.code,'TOO_LARGE');
  assert.equal(error.details.limitBytes,64*1024*1024);
  assert.equal(error.details.declaredMaxBytes,4294967296);
  assert.equal(error.details.memoryBytes,64*1024*1024);
  assert.equal(error.details.committedBytes,error.details.memoryBytes);
  assert.match(error.message,/this browser refused to grow WebAssembly memory beyond 64.00 MiB \(declared maximum 4.00 GiB\)/);
  assert.ok(error.details.estimatedMaxInput>0 && error.details.estimatedMaxInput<200000);
  assert.ok(api.cubicalPersistence({values:Float64Array.of(0),shape:[1,1]}));
  // Estimates explicitly describe a fresh allocator: external grow() pages
  // in this test are not registered as free chunks in Rust's allocator.
  const shape=error.details.estimatedInputShape;
  api.unload(); await api.load(smallMemory(bytes,1024,4294967296));
  assert.ok(api.cubicalPersistence({values:new Float64Array(shape[0]*shape[1]),shape}));
 } finally {api.unload();}
});

test('ladder uses the reached-memory diagnostic contract too',async()=>{
 const raw=await import('../dist/ladder/tda_ladder.js');
 const binary=await readFile(new URL('../dist/ladder/tda_ladder_bg.wasm',import.meta.url));
 raw.initSync({module:smallMemory(binary,1024,4294967296)});
 try {
  assert.ok(raw.version());
  const memory=raw.__oom_status().memory;
  memory.grow(1024-memory.buffer.byteLength/65536);
  const {exerciseInputCopies}=await import('./input-copy-contract.mjs');
  const reachedAssert={...assert,throws(invoke,verify){return assert.throws(invoke,e=>{
   assert.equal(e.details.declaredMaxBytes,4294967296);
   assert.equal(e.details.limitBytes,e.details.memoryBytes);
   return verify(e);
  });}};
  assert.equal(exerciseInputCopies(reachedAssert,raw,()=>assert.ok(raw.version())),4);
 } finally {raw.__ladder_unload();}
});
