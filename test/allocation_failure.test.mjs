import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { smallMemory, checkCapacityError } from './small-memory.mjs';
import * as api from '../dist/index.js';
const bytes = await readFile(new URL('../dist/tda.wasm', import.meta.url));
test('cubical working allocation fails without poisoning the instance', async () => {
  await api.load(smallMemory(bytes));
  const values = new Float64Array(2048*2048);
  checkCapacityError(assert, () => api.cubicalPersistence({ values, shape: [2048,2048] }));
  assert.equal(api.isLoaded(), true);
  assert.ok(api.cubicalPersistence({ values: Float64Array.of(0), shape: [1,1] }).pairs[0].length);
  api.unload();
});
test('Rips edge construction fails without poisoning the instance', async () => {
  await api.load(smallMemory(bytes));
  const points = {coords: new Float64Array(4096*3), d:3};
  checkCapacityError(assert, () => api.ripsPersistence(points));
  assert.equal(api.isLoaded(), true);
  assert.ok(api.ripsPersistence({coords: Float64Array.of(0,0,0), d:3}).pairs[0].length);
  api.unload();
});

test('input-copy failures are structured and repeated failures do not leak', async () => {
  await api.load(smallMemory(bytes));
  const values = new Float64Array(9*1024*1024);
  for (let i=0;i<12;i++) checkCapacityError(assert, () => api.cubicalPersistence({values, shape:[1,values.length]}));
  assert.ok(api.cubicalPersistence({ values: Float64Array.of(0), shape: [1,1] }));
  api.unload();
});

test('a refused JS result copy frees its Rust result', async () => {
  await api.load(smallMemory(bytes));
  const NativeArray = globalThis.Float64Array;
  globalThis.Float64Array = new Proxy(NativeArray, {
    construct(target, args, newTarget) {
      if (args[0] instanceof NativeArray) throw new RangeError('injected JS allocation failure');
      return Reflect.construct(target, args, newTarget);
    }
  });
  try { checkCapacityError(assert, () => api.cubicalPersistence({ values: Float64Array.of(0), shape: [1,1] })); }
  finally { globalThis.Float64Array = NativeArray; }
  assert.ok(api.cubicalPersistence({ values: Float64Array.of(0), shape: [1,1] }));
  api.unload();
});
test('a refused array constructor inside a Rust object result unwinds normally', async () => {
  await api.load(smallMemory(bytes));
  const NativeArray = globalThis.Int32Array;
  globalThis.Int32Array = new Proxy(NativeArray, {
    construct(target, args, newTarget) {
      if (args[0] instanceof NativeArray) throw new RangeError('injected JS object-result allocation failure');
      return Reflect.construct(target,args,newTarget);
    }
  });
  const points = {coords: Float64Array.of(0,0), d:2};
  try {checkCapacityError(assert, () => api.ripsComplex(points, {maxEdgeLength:1, maxSimplexDim:0}));}
  finally {globalThis.Int32Array = NativeArray;}
  assert.ok(api.ripsComplex(points, {maxEdgeLength:1,maxSimplexDim:0}).vertices.length);
  api.unload();
});

import {exerciseInputCopies} from './input-copy-contract.mjs';

test('every array-taking main wasm binding refuses an oversized input copy and recovers',async()=>{
 const {__tda_create}=await import('../dist/pkg/tda_wasm.js');
 const factory=__tda_create();
 const result=await WebAssembly.instantiate(smallMemory(bytes),factory.imports());
 factory.finalize(result.instance,result.module);
 const count=exerciseInputCopies(assert,factory.exports,()=>assert.equal(factory.exports.cubicalPersistenceFlat(Uint32Array.of(1,1),Float64Array.of(0),2).length,3));
 assert.equal(count,56);
});

test('every ladder input boundary refuses oversized copies and recovers',async()=>{
 const raw=await import('../dist/ladder/tda_ladder.js');
 const ladderBytes=await readFile(new URL('../dist/ladder/tda_ladder_bg.wasm',import.meta.url));
 raw.initSync({module:smallMemory(ladderBytes)});
 const count=exerciseInputCopies(assert,raw,()=>assert.ok(raw.version()));
 assert.equal(count,4);
 raw.__ladder_unload();
});

for (const [routine, args] of [
  ['ripsComplexFlat', [3, Infinity, 2]],
  ['boxFiltrationFlat', [3, 1, 0.5, 1, 2, false]],
  ['ripsPersistenceFlat', [3, 2, Infinity, 2]],
]) test(routine + ' capacity distinguishes the skeleton and homology limits', async () => {
  const {__tda_create} = await import('../dist/pkg/tda_wasm.js');
  const factory = __tda_create();
  const result = await WebAssembly.instantiate(smallMemory(bytes), factory.imports());
  factory.finalize(result.instance, result.module);
  assert.throws(() => factory.exports[routine](new Float64Array(9*1024*1024), ...args), e => {
    assert.equal(e.code, 'TOO_LARGE');
    assert.equal(e.details.phase, 'input-copy');
    const homology = routine === 'ripsPersistenceFlat';
    assert.equal(e.details.parameters.maxSimplexDim, homology ? undefined : 2);
    assert.equal(e.details.parameters.maxDim, homology ? 2 : undefined);
    return true;
  });
});

import { diagramOf } from '../dist/diagram_of.js';
for (const phase of ['input-copy','output-copy']) test('shared filter reports its caller on '+phase, async () => {
  await api.load(smallMemory(bytes));
  const Real = globalThis.Float64Array;
  const pairs = phase === 'input-copy' ? new Real(9*1024*1024) : Real.of(0,0,2);
  if (phase === 'output-copy') globalThis.Float64Array = new Proxy(Real, {
    construct(target, args, newTarget) {
      if (args[0] instanceof Real) throw new RangeError('refused filtered pairs');
      return Reflect.construct(target, args, newTarget);
    }
  });
  try {
    assert.throws(() => diagramOf(pairs, 1, 'value', 2, 1, 'cubicalPersistence'), e => {
      assert.equal(e.code,'TOO_LARGE');
      assert.equal(e.details.phase,phase);
      assert.equal(e.details.function,'cubicalPersistence');
      assert.match(e.message,/^cubicalPersistence:/);
      assert.equal(e.details.estimatedMaxInput, undefined);
      return true;
    });
  } finally { globalThis.Float64Array = Real; api.unload(); }
});

for (const matrix of [false,true]) test('Rips representatives report ripsPersistence for '+(matrix?'matrix':'points'), async () => {
  const {__tda_create} = await import('../dist/pkg/tda_wasm.js');
  const factory = __tda_create();
  const result = await WebAssembly.instantiate(smallMemory(bytes),factory.imports());
  factory.finalize(result.instance,result.module);
  const solve = matrix ? factory.exports.ripsRepresentativesFromDistanceMatrixFlat : factory.exports.ripsRepresentativesFlat;
  assert.throws(() => solve(new Float64Array(9*1024*1024), matrix ? 3072 : 3, 1, Infinity, 2, 1, 1, 0), e => {
    assert.equal(e.details.phase,'input-copy');
    assert.equal(e.details.function,'ripsPersistence');
    assert.equal(e.details.estimatedMaxInput, undefined);
    return true;
  });
});
