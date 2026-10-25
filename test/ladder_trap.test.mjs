/**
 * Recovery from a trap of the ladder engine (@topolab/tda-wasm/ladder): an
 * allocation failure or a Rust panic aborts the module
 * (WebAssembly.RuntimeError). The engine must then be dropped, the trap be
 * what the caller is told, nothing run in the trapped instance (no free(),
 * no finalizer), and the next load() instantiate afresh.
 *
 * FAILURE LIST, written before the fix (report 19, open risk 8):
 *  R1 a trap inside an engine call reaches the caller as a bare
 *     RuntimeError and the engine stays loaded, so later calls run in the
 *     damaged instance
 *  R2 a trap while a result object is read (its getters copy out of the
 *     instance): the wrapper's finally calls free() in the trapped instance,
 *     whose borrow of the object the abort left set, so the caller gets
 *     "attempted to take ownership of Rust value while it was borrowed"
 *     instead of the trap, and the engine stays loaded
 *  R3 an object of the trapped instance keeps its finalizer armed (a later
 *     garbage collection would free it in whatever instance the glue holds
 *     then)
 *
 * The traps are real: allocation pressure through the instance's own
 * __wbindgen_malloc (the allocator's free memory used up while the heap can
 * still grow, then all but 2 MiB of the 4 GiB reserved), as for the tda
 * module (test/trap_recovery.test.mjs).
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';

// Every finalizer the glue arms (wasm-bindgen: register(object, pointer,
// object), unregister(object)); installed before the glue is imported,
// which creates its registries at module evaluation.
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

// The ladder instance's own exports: the glue instantiates synchronously
// (initSync, new WebAssembly.Instance).
let exports;
const NativeInstance = WebAssembly.Instance;
WebAssembly.Instance = class extends NativeInstance {
  constructor(module, imports) {
    super(module, imports);
    if (this.exports.__wbindgen_malloc) exports = this.exports;
  }
};

import {readFile} from 'node:fs/promises';
import {smallMemory} from './small-memory.mjs';
const bytes=await readFile(new URL('../dist/ladder/tda_ladder_bg.wasm',import.meta.url));
const ladder = await import('@topolab/tda-wasm/ladder');
const glue = await import('../dist/ladder/tda_ladder.js');
const tda = await import('@topolab/tda-wasm');
const { exampleXa } = await import('./fixtures/ladder_filtrations.mjs');

const TRAPPED = /input too large for WebAssembly memory/;
const notLoaded = { name: 'Error', message: '@topolab/tda-wasm/ladder is not loaded: await load() first' };

/** Leaves the instance about 2 MiB of its 4 GiB to allocate. */
function reserve(leave=2<<20) {
  const memory = exports.memory;
  const start = memory.buffer.byteLength;
  // The allocator's free memory, while the heap can still grow (no failure).
  while (memory.buffer.byteLength === start) exports.__wbindgen_malloc(1 << 20, 8);
  // A Rust allocation is at most 2^31 - 1 bytes: the rest in two.
  exports.__wbindgen_malloc(64*1024*1024 - memory.buffer.byteLength - leave, 8);
  if (!leave) while (exports.oom_reserve(65536,1)) {}
}

/** n deterministic points in the unit square (no Math.random). */
function cloud(n) {
  return tda.pointCloud(Array.from({ length: n }, (_, i) => [((i * 7919) % n) / n, ((i * 104729) % (n - 1)) / (n - 1)]));
}
const thinning = (n, lengths) => ladder.ripsThinningLadder(cloud(n), {
  keep: Array.from({ length: n }, (_, i) => i % 2 === 0), edgeLengths: lengths, maxSimplexDim: 2
});

test('R1: a trap inside an engine call drops the engine and is reported; load() instantiates afresh', async () => {
  await ladder.load(smallMemory(bytes));
  const expected = ladder.decomposeCL4(exampleXa(), { dim: 1 });
  const damaged = exports;
  reserve();
  assert.throws(() => thinning(300, [0.2, 0.3]), (e) => {
    assert.equal(e.code, "TOO_LARGE", `${e.constructor.name}: ${e.message}`);
    assert.match(e.message, TRAPPED);
    return true;
  });
  assert.equal(ladder.isLoaded(), true);
  assert.deepEqual(ladder.decomposeCL4(exampleXa(), { dim: 1 }), expected);
  await ladder.load(smallMemory(bytes));
  assert.notEqual(exports, damaged, 'a fresh instance');
  assert.deepEqual(ladder.decomposeCL4(exampleXa(), { dim: 1 }), expected);
  assert.equal(armed.size, 0, 'every result object was freed');
});

test('R2, R3: a trap while a result is read: reported, no free() and no finalizer left in the trapped instance', async () => {
  await ladder.load(smallMemory(bytes));
  const expected = thinning(600, [0.1, 0.12]);
  assert.ok(expected.vertices.length > 16_384, 'a result whose copy-out cannot fit in 2 MiB');
  const damaged = exports;
  // The trap at the copy of `vertices` out of the instance: the getter of
  // wasm-bindgen's FlatFiltration, after the reservation.
  const proto = glue.FlatFiltration.prototype;
  const getter = Object.getOwnPropertyDescriptor(proto, 'vertices');
  const free = proto.free;
  let frees = 0;
  Object.defineProperty(proto, 'vertices', { configurable: true, get() { reserve(65536); while(exports.oom_reserve(65536,1)) {} return getter.get.call(this); } });
  proto.free = function () { frees++; return free.call(this); };
  try {
    assert.throws(() => thinning(600, [0.1, 0.12]), (e) => {
      assert.equal(e.code, "TOO_LARGE", `${e.constructor.name}: ${e.message}`);
      assert.match(e.message, TRAPPED);
      return true;
    });
  } finally {
    Object.defineProperty(proto, 'vertices', getter);
    proto.free = free;
  }
  assert.equal(frees, 0, 'R2: no free() in the trapped instance');
  assert.equal(armed.size, 0, 'R3: no finalizer of the trapped instance is still armed');
  assert.equal(ladder.isLoaded(), true);
  await ladder.load(smallMemory(bytes));
  assert.notEqual(exports, damaged, 'a fresh instance');
  assert.deepEqual(thinning(600, [0.1, 0.12]), expected);
  assert.equal(armed.size, 0);
});
