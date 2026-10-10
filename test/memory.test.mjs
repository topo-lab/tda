/**
 * Heap-growth regression test.
 *
 * Repeatedly runs a computation and asserts that process memory does not
 * grow without bound. Guards against reintroducing Emscripten vector leaks
 * in the TypeScript wrapper: ellipsoids() and wings() still pass embind
 * vectors (VectorDouble in, a VectorDouble out) and must delete them; the
 * alpha and cubical paths pass typed arrays and must not leak either.
 *
 * Two measures per test, each after a full garbage collection: the live
 * JavaScript memory (V8's used heap and the array buffers it holds; the
 * limit is generous: the goal is to catch unbounded per-iteration growth, a
 * leak, not micro-regressions) and the WebAssembly memory itself, which only
 * grows when the module's allocator runs out of room, so after the warm-up
 * it must not grow at all. The ellipsoid and wing inputs (1000 points) are
 * sized so that a leaked input or output vector (about 150 KB a call) would
 * outgrow the module's initial memory within the measured iterations.
 *
 * The process RSS is not a measure: it keeps V8's high-water mark (150 calls
 * of wings() raise it by about 16 MB with nothing retained) and, with the
 * other test files running in parallel, it rose by 65 MB once.
 */

import { describe, test } from 'node:test';
import assert from 'node:assert';
import v8 from 'node:v8';
import vm from 'node:vm';
import * as tda from '@topolab/tda-wasm';

// A full garbage collection before each reading, so that the results'
// garbage (wings() returns 1000 objects a call) is not counted as growth:
// the test runner gives no --expose-gc, so the flag is set at run time.
v8.setFlagsFromString('--expose-gc');
const gc = vm.runInNewContext('gc');

// The module's WebAssembly.Memory, read from the instance load() creates.
let wasmMemory;
const instantiate = WebAssembly.instantiate;
WebAssembly.instantiate = async (...args) => {
  const result = await instantiate.apply(WebAssembly, args);
  const instance = result instanceof WebAssembly.Instance ? result : result.instance;
  wasmMemory = Object.values(instance.exports).find((e) => e instanceof WebAssembly.Memory);
  return result;
};
try {
  await tda.load();
} finally {
  WebAssembly.instantiate = instantiate;
}

const FIVE_POINTS = { coords: Float64Array.of(1, -1, -1, -1, 1, -1, -1, -1, 1, 1, 1, 1, 2, 2, 2), d: 3 };
const FIVE_WEIGHTS = [4.0, 4.0, 4.0, 4.0, 1.0];

const WARMUP_ITERATIONS = 50;
const MEASURED_ITERATIONS = 150;
const MAX_GROWTH_BYTES = 8 * 1024 * 1024; // 8 MB of live JavaScript memory across 150 iterations

/** Live JavaScript memory: V8's used heap and the array buffers it holds. */
const live = () => {
  const m = process.memoryUsage();
  return m.heapUsed + m.arrayBuffers;
};

/** Runs `runOnce` WARMUP + MEASURED times and checks both measures over the measured part. */
function assertNoGrowth(runOnce, what) {
  // Warm up: let the WASM heap, caches, and JIT reach steady state.
  for (let i = 0; i < WARMUP_ITERATIONS; i++) runOnce();

  gc();
  const baseline = live();
  const heapBaseline = wasmMemory.buffer.byteLength;

  for (let i = 0; i < MEASURED_ITERATIONS; i++) runOnce();

  gc();
  const growth = live() - baseline;

  assert.ok(
    growth < MAX_GROWTH_BYTES,
    `the live JavaScript memory grew by ${(growth / 1024 / 1024).toFixed(1)} MB over ${MEASURED_ITERATIONS} iterations ` +
      `(limit ${(MAX_GROWTH_BYTES / 1024 / 1024).toFixed(0)} MB) — possible ${what} leak`
  );
  assert.strictEqual(
    wasmMemory.buffer.byteLength, heapBaseline,
    `the WebAssembly memory grew from ${heapBaseline} to ${wasmMemory.buffer.byteLength} bytes over ${MEASURED_ITERATIONS} iterations — possible ${what} leak`
  );
}

/** n points on a wavy circle: `d = 3` for the ellipsoids, `d = 2` for the wings. */
function circle(n, d) {
  const coords = new Float64Array(d * n);
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    coords[d * i] = Math.cos(t);
    coords[d * i + 1] = Math.sin(t);
    if (d === 3) coords[d * i + 2] = 0.1 * Math.sin(5 * t);
  }
  return { coords, d };
}

describe('WASM heap growth under repeated computation', () => {
  test('the WebAssembly memory is found', () => {
    assert.ok(wasmMemory instanceof WebAssembly.Memory);
  });

  test('repeated alpha complex + persistence does not grow memory unboundedly', () => {
    assertNoGrowth(() => {
      const complex = tda.alphaComplex(FIVE_POINTS, { weights: FIVE_WEIGHTS });
      const diagram = tda.persistence(complex);
      assert.ok(diagram.pairs[0].length > 0, 'computation should produce persistence pairs');
      const fused = tda.alphaPersistence(FIVE_POINTS, { weights: FIVE_WEIGHTS, complex: true });
      assert.ok(fused.pairs[0].length > 0 && fused.complex.filtrations.length > 0, 'alphaPersistence should produce pairs and the complex');
    }, 'Emscripten vector');
  });

  test('repeated cubical persistence does not grow memory unboundedly', () => {
    const width = 16;
    const height = 16;
    const values = Float64Array.from({ length: width * height }, (_, index) => {
      const x = index % width;
      const y = Math.floor(index / width);
      return Math.min(x, y, width - 1 - x, height - 1 - y);
    });
    assertNoGrowth(() => {
      const diagram = tda.cubicalPersistence({ values, shape: [height, width] });
      assert.ok(diagram.pairs[0].length > 0, 'computation should produce persistence pairs');
      assert.ok(tda.cubicalComplex({ values, shape: [height, width] }).cells.length > 0);
    }, 'cubical vector');
  });

  test('repeated vertex cubical persistence does not grow memory unboundedly', () => {
    const width = 16;
    const height = 16;
    const values = Float64Array.from(
      { length: width * height },
      (_, index) => ((index * 17 + Math.floor(index / width) * 11) % 23)
    );
    assertNoGrowth(() => {
      const diagram = tda.cubicalPersistence({ values, shape: [height, width] }, { construction: 'V' });
      assert.ok(diagram.pairs[0].length > 0, 'computation should produce persistence pairs');
    }, 'vertex cubical vector');
  });

  test('repeated ellipsoids() does not grow memory unboundedly (embind vectors in and out)', () => {
    const points = circle(1000, 3);
    assertNoGrowth(() => {
      const shapes = tda.ellipsoids(points, { neighbors: 8, axes: 2 });
      assert.strictEqual(shapes.length, 1000);
    }, 'ellipsoid geometry vector');
  });

  test('repeated wings() does not grow memory unboundedly (embind vectors in and out)', () => {
    const points = circle(1000, 2);
    assertNoGrowth(() => {
      const shapes = tda.wings(points, { q: 0.5, theta: 1, normals: 6 });
      assert.strictEqual(shapes.length, 1000);
    }, 'wing geometry vector');
  });
});
