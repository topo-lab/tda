import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {smallMemory} from './small-memory.mjs';
import * as api from '../dist/index.js';
import {module} from '../dist/load.js';
const bytes=await readFile(new URL('../dist/tda.wasm',import.meta.url));
test('production main and ladder declare 4 GiB',async()=>{
 for(const file of ['../dist/tda.wasm','../dist/ladder/tda_ladder_bg.wasm']) {
  const compiled=await WebAssembly.compile(await readFile(new URL(file,import.meta.url)));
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
