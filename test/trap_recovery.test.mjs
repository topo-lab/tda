import {test} from 'node:test';
import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {smallMemory,checkCapacityError} from './small-memory.mjs';
import * as api from '../dist/index.js';
const bytes=await readFile(new URL('../dist/tda.wasm',import.meta.url));
test('allocator trap replaces the instance synchronously without fetching or load',async()=>{
 await api.load(await WebAssembly.compile(smallMemory(bytes)));
 const raw=await import('../dist/load.js');
 const before=raw.module().__oom_status();
 let error;
 const fetchBefore=globalThis.fetch;
 globalThis.fetch=()=>{throw Error('recovery must not fetch');};
 try { checkCapacityError(assert,()=>{try {api.ripsPersistence({coords:new Float64Array(4096*3),d:3});} catch(e){error=e;throw e;}}); }
 finally {globalThis.fetch=fetchBefore;}
 const after=raw.module().__oom_status();
 assert.notEqual(after.memory,before.memory);
 assert.equal(after.epoch,before.epoch+1);
 assert.ok(error.details.memoryBytes<=error.details.limitBytes);
 assert.ok(error.details.alignment>0);
 assert.ok(error.details.functionId>0);
 assert.ok(error.details.recoveryMilliseconds>=0);
 assert.equal(api.isLoaded(),true);
 assert.ok(api.ripsPersistence({coords:Float64Array.of(0,0),d:2}).pairs[0].length);
 api.unload();
});

import {prepareComplex} from '../dist/experimental.js';
test('prepared handles become invalid after allocator trap recovery',async()=>{
 await api.load(smallMemory(bytes));
 const handle=prepareComplex(api.ripsComplex({coords:Float64Array.of(0,0),d:2},{maxEdgeLength:1}));
 checkCapacityError(assert,()=>api.ripsPersistence({coords:new Float64Array(4096*3),d:3}));
 assert.equal(handle.disposed,true);
 assert.throws(()=>handle.persistence(),/invalid|disposed/);
 handle.dispose();
 assert.ok(api.ripsPersistence({coords:Float64Array.of(0,0),d:2}));
 api.unload();
});

import * as tda from '../dist/index.js';
import {module,onUnload} from '../dist/load.js';
// Every finalizer the glue arms: wasm-bindgen registers each object of an
// exported class (register(object, pointer, object)) and unregisters it when
// the object is freed or abandoned. Installed before any load, so that each
// glue instance's registry is one of these.
const armed = new Map();
const NativeRegistry = globalThis.FinalizationRegistry;
globalThis.FinalizationRegistry = class extends NativeRegistry {
  register(target, held, token) {
    if (token !== undefined) armed.set(token, held);
    return super.register(target, held, token);
  }
  unregister(token) {
    armed.delete(token);
    return super.unregister(token);
  }
};

// The instance's own exports (memory, __wbindgen_malloc), read from each
// instance load() creates.
let exports;
const instantiate = WebAssembly.instantiate;
WebAssembly.instantiate = async (...args) => {
  const result = await instantiate.apply(WebAssembly, args);
  const instance = result instanceof WebAssembly.Instance ? result : result.instance;
  exports = instance.exports;
  return result;
};

const square = () => tda.pointCloud([[0, 0], [1, 0], [1, 1], [0, 1]]);
const notLoaded = { name: 'Error', message: '@topolab/tda-wasm is not loaded: await load() first' };

test('T1: unload() clears the loader state although a cleanup throws, runs the others, then reports the error', async () => {
  await tda.load(smallMemory(bytes));
  const before = module();
  let ran = 0;
  onUnload(() => { throw new Error('cleanup failed'); });
  onUnload(() => { ran++; });
  assert.throws(() => tda.unload(), { name: 'Error', message: 'cleanup failed' });
  assert.equal(ran, 1, 'every cleanup runs');
  assert.equal(tda.isLoaded(), false);
  assert.throws(() => module(), notLoaded);
  await tda.load(smallMemory(bytes));
  assert.notEqual(module(), before, 'load() instantiates afresh');
  assert.deepEqual(Array.from(tda.ripsPersistence(square()).pairs[1]), [1, Math.SQRT2]);
});

test('T2, T3: out of memory inside a prepared complex\'s persistence: the trap is reported, the instance dropped, the handle disposed and its finalizer disarmed', async () => {
  await tda.load(smallMemory(bytes));
  const n = 50000;
  const handle = prepareComplex({
    vertices: Int32Array.from({ length: n }, (_, i) => i),
    offsets: Uint32Array.from({ length: n + 1 }, (_, i) => i),
    filtrations: new Float64Array(n)
  });
  const damaged = module().__oom_status().memory;
  assert.equal(armed.size, 1, 'the handle\'s finalizer is armed');
  // Reserve all but 1 MiB of the module's 2 GiB, so that the reduction runs
  // out of memory and the module aborts mid-call.
  exports.__wbindgen_malloc(64*1024*1024 - exports.memory.buffer.byteLength - (1 << 20), 8);
  assert.throws(() => handle.persistence(), (e) => {
    assert.equal(e.code, "TOO_LARGE");
    assert.ok(e.details.requestedBytes>0);
    return true;
  });
  assert.equal(tda.isLoaded(), true);
  assert.equal(handle.disposed, true);
  assert.throws(() => handle.persistence(), /disposed/);
  handle.dispose(); // idempotent, and no call into the dropped instance
  assert.equal(armed.size, 0, 'T3: no finalizer of the trapped instance is still armed');
  await tda.load(smallMemory(bytes));
  assert.notEqual(module().__oom_status().memory, damaged, 'trap re-instantiated afresh');
  assert.deepEqual(Array.from(tda.ripsPersistence(square()).pairs[1]), [1, Math.SQRT2]);
  const fresh = prepareComplex({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 1, 2), filtrations: Float64Array.of(0, 0) });
  assert.deepEqual(Array.from(fresh.persistence().pairs[0]), [0, Infinity, 0, Infinity]);
  assert.equal(armed.size, 1);
  fresh.dispose();
  assert.equal(armed.size, 0);
});

import {trappingExport} from './trapping-export.mjs';
test('an empty allocation record is an internal trap, then an unaffected call works',async()=>{
 api.unload();
 await api.load(trappingExport(smallMemory(bytes),'ripsPersistenceFlat'));
 assert.throws(()=>api.ripsPersistence({coords:Float64Array.of(0,0),d:2}),error=>{
  assert.notEqual(error.code,'TOO_LARGE');
  assert.match(error.message,/internal WebAssembly trap/);
  assert.ok(error.cause instanceof WebAssembly.RuntimeError);
  return true;
 });
 assert.equal(api.isLoaded(),true);
 assert.ok(api.cubicalPersistence({values:Float64Array.of(0),shape:[1,1]}));
 api.unload();
});

test('a swallowed nested allocation trap cannot leave the outer wasm frame usable',async()=>{
 api.unload();
 await api.load(smallMemory(bytes));
 const before=module().__oom_status().epoch;
 let nested;
 Object.defineProperty(Object.prototype,'vertices',{configurable:true,set(value){
  delete Object.prototype.vertices;
  try {api.ripsPersistence({coords:new Float64Array(4096*3),d:3});}catch(error){nested=error;}
  Object.defineProperty(this,'vertices',{value,writable:true,enumerable:true,configurable:true});
 }});
 try {assert.throws(()=>api.ripsComplex({coords:Float64Array.of(0,0),d:2},{maxEdgeLength:1}),error=>{
  assert.equal(error.code,'TOO_LARGE');
  assert.equal(error.details.function,'ripsPersistence');
  return true;
 });}finally{delete Object.prototype.vertices;}
 assert.ok(nested instanceof WebAssembly.RuntimeError);
 assert.equal(module().__oom_status().epoch,before+1);
 assert.ok(api.ripsComplex({coords:Float64Array.of(0,0),d:2},{maxEdgeLength:1}));
 api.unload();
});
