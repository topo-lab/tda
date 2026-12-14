// A worker gets its own registry globals and its own wasm-bindgen instance.
import { workerData, parentPort } from 'node:worker_threads';
import { readFileSync } from 'node:fs';
import assert from 'node:assert/strict';
// Initialize Node’s lazy fetch implementation before simulating a host
// without finalizers. The loader consults Request on async reload.
void globalThis.Request;
void globalThis.Response;
if (!workerData.finalization) globalThis.FinalizationRegistry = undefined;
const m = await import('../../dist/ladder/tda_ladder.js');
const bytes = readFileSync(new URL('../../dist/ladder/tda_ladder_bg.wasm', import.meta.url));
const u = (...xs) => Uint32Array.from(xs);
const filtration = [4, u(0,1), u(0), u(1), u(1), 0, 2];
const objects = () => [
  m.cl4Catalogue(), m.clnCatalogue(4), m.intervalApproximation(...filtration),
  m.decomposeCL4(...filtration),
  m.ripsThinningLadder(new Float64Array([0,2]), 1, new Uint8Array([1,0]), new Float64Array([1,2]), 1)
];
const check = ([cat, cln, approx, decomposition, flat]) => {
  assert.equal(cln.names, cat.names);
  assert.deepEqual(cln.dimensionVectors, cat.dimensionVectors);
  assert.deepEqual([...cln.cl4Indices], Array.from({length:76}, (_,i) => i));
  // A single vertex present throughout gives one copy of the full
  // interval. All restrictions along connected courses have rank one.
  assert.deepEqual([...decomposition.courseRanks], Array(76).fill(1));
  const mult = decomposition.multiplicities;
  assert.equal(mult.reduce((a,b) => a+b), 1);
  const index = mult.indexOf(1);
  assert.deepEqual([...cat.dimensionVectors.slice(8*index,8*index+8)], Array(8).fill(1));
  assert.deepEqual([...approx.compressed], Array(55).fill(1));
  const delta = [...approx.delta];
  const full = delta.indexOf(1);
  assert.ok(full >= 0 && delta.every((x, i) => x === Number(i === full)));
  assert.deepEqual([...approx.intervals.slice(4*full,4*full+4)], [1,4,1,4]);
  assert.deepEqual([...flat.vertices], [0,1,0,1]);
  assert.deepEqual([...flat.offsets], [0,1,2,4]);
  assert.deepEqual([...flat.lower], [1,0,0]);
  assert.deepEqual([...flat.upper], [1,1,2]);
};
m.initSync({module:bytes});
assert.throws(() => m.clnCatalogue(0), /invalid input/);
assert.throws(() => m.decomposeCL4(5,...filtration.slice(1)), /invalid input/);
assert.throws(() => m.intervalApproximation(...filtration.slice(0,-1),4), /prime/);
assert.throws(() => m.courseRank(...filtration.slice(0,5),u(1),0,2), /column, row/);
const current = objects();
check(current);
for (const obj of current) {
  // Inject a constructor refusal exactly while copying a real result
  // from Wasm. A retry must still see the same live handle.
  const fields = Object.entries(Object.getOwnPropertyDescriptors(Object.getPrototypeOf(obj)));
  for (const [name, desc] of fields) {
    if (!desc.get) continue;
    const value = obj[name];
    if (!ArrayBuffer.isView(value)) continue;
    const type = value.constructor, key = type.name;
    let caught;
    try {
      globalThis[key] = new Proxy(type, {construct(target,args) {
        if (args.length === 1 && args[0] instanceof type) throw new RangeError('copy refused');
        return Reflect.construct(target,args);
      }});
      void obj[name];
    } catch (error) { caught = error; }
    finally { globalThis[key] = type; }
    assert.equal(caught?.code, 'TOO_LARGE', name);
    assert.equal(caught.details.phase, 'output-copy');
    assert.equal(caught.details.requestedBytes, value.byteLength);
    assert.deepEqual(obj[name], value);
  }
}
check(current);
for (const obj of current) {
  assert.equal(obj[Symbol.dispose], obj.free);
  obj[Symbol.dispose]();
  assert.throws(() => obj.free(), /null pointer/);
}
const stale = objects();
m.__ladder_unload();
await m.default({module_or_path:bytes});
for (const obj of stale) {
  for (const [name, desc] of Object.entries(Object.getOwnPropertyDescriptors(Object.getPrototypeOf(obj)))) {
    if (desc.get) assert.throws(() => obj[name], /invalid after instance recovery or unload/);
  }
  assert.throws(() => obj.free(), /invalid after instance recovery or unload/);
}
const reloaded = objects();
check(reloaded);
for (const obj of reloaded) obj.free();
m.__ladder_unload();
parentPort.postMessage({registry:typeof FinalizationRegistry, classes:current.length});
