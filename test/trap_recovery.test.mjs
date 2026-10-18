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
