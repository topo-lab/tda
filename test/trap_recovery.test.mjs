/**
 * Recovery from a trap (a Rust panic or an allocation failure aborts the
 * module: WebAssembly.RuntimeError). call() must drop the damaged instance
 * and report the trap, whatever the unload cleanups do.
 *
 * FAILURE LIST, written before the fix (Codex review of
 * feat/switch-to-bindgen, 2026-10-16):
 *  T1 an onUnload cleanup that throws stops unload() before it clears the
 *     loader's state, so the module stays loaded and the next load() keeps it
 *  T2 out of memory inside PreparedComplex.persistence: the abort skips the
 *     release of wasm-bindgen's borrow, the handle's cleanup then calls
 *     delete() on the damaged instance ("attempted to take ownership of Rust
 *     value while it was borrowed"), that error replaces the trap, the
 *     module stays loaded, the handle is not disposed, and load() reuses the
 *     damaged instance
 *  T3 after the trap the handle's wasm-bindgen finalizer stays registered,
 *     so a later garbage collection calls __wbg_preparedcomplex_free in the
 *     trapped instance (and in Node an error thrown from a finalization
 *     callback can surface as an uncaught exception)
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as tda from '@topolab/tda-wasm';
import { prepareComplex } from '@topolab/tda-wasm/experimental';
import { module, onUnload } from '../dist/load.js';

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
  await tda.load();
  const before = module();
  let ran = 0;
  onUnload(() => { throw new Error('cleanup failed'); });
  onUnload(() => { ran++; });
  assert.throws(() => tda.unload(), { name: 'Error', message: 'cleanup failed' });
  assert.equal(ran, 1, 'every cleanup runs');
  assert.equal(tda.isLoaded(), false);
  assert.throws(() => module(), notLoaded);
  await tda.load();
  assert.notEqual(module(), before, 'load() instantiates afresh');
  assert.deepEqual(Array.from(tda.ripsPersistence(square()).pairs[1]), [1, Math.SQRT2]);
});

test('T2, T3: out of memory inside a prepared complex\'s persistence: the trap is reported, the instance dropped, the handle disposed and its finalizer disarmed', async () => {
  await tda.load();
  const n = 50000;
  const handle = prepareComplex({
    vertices: Int32Array.from({ length: n }, (_, i) => i),
    offsets: Uint32Array.from({ length: n + 1 }, (_, i) => i),
    filtrations: new Float64Array(n)
  });
  const damaged = module();
  assert.equal(armed.size, 1, 'the handle\'s finalizer is armed');
  // Reserve all but 1 MiB of the module's 2 GiB, so that the reduction runs
  // out of memory and the module aborts mid-call.
  exports.__wbindgen_malloc(2 ** 31 - exports.memory.buffer.byteLength - (1 << 20), 8);
  assert.throws(() => handle.persistence(), (e) => {
    assert.equal(e.constructor, Error);
    assert.match(e.message, /^@topolab\/tda-wasm: the engine trapped \(.+\); the module was unloaded, call load\(\) again$/);
    return true;
  });
  assert.equal(tda.isLoaded(), false);
  assert.equal(handle.disposed, true);
  assert.throws(() => handle.persistence(), /disposed/);
  handle.dispose(); // idempotent, and no call into the dropped instance
  assert.equal(armed.size, 0, 'T3: no finalizer of the trapped instance is still armed');
  await tda.load();
  assert.notEqual(module(), damaged, 'load() instantiates afresh');
  assert.deepEqual(Array.from(tda.ripsPersistence(square()).pairs[1]), [1, Math.SQRT2]);
  const fresh = prepareComplex({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 1, 2), filtrations: Float64Array.of(0, 0) });
  assert.deepEqual(Array.from(fresh.persistence().pairs[0]), [0, Infinity, 0, Infinity]);
  assert.equal(armed.size, 1);
  fresh.dispose();
  assert.equal(armed.size, 0);
});
