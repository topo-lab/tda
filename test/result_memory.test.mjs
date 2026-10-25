/**
 * The wasm memory a returned complex costs. The module copies a builder's
 * complex into the JavaScript typed arrays of the result; no second copy of
 * it may be made inside wasm memory (the deleted C++ glue copied straight
 * from the complex's own arrays, `flatabi::simplicesOf`). an external review of
 * feat/switch-to-bindgen found one: `simplices_in` cloned the vertex lists,
 * offsets and values into new vectors (4V + 12N + 4 bytes for V vertex
 * entries and N simplices) before the copy out, and the fused builders kept
 * that clone alive while persistence ran.
 *
 * Measure: on a fresh instance each time, how much the module's memory grows
 * during a fused builder with `complex: true` beyond the same call with
 * `complex: false`. The vertex lists the result needs are part of that
 * difference; a further copy of the result is not. Bound: less than one
 * copy's size (4V + 12N + 4); for weighted alpha, whose flat arrays need not
 * exist during the reduction, half of it. With the clone, the difference
 * was 1.50 (the ellipsoid complex), 2.05 (the full Čech complex in 4D),
 * 1.40 (the wing complex) and 0.86 (weighted alpha) times that size.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as tda from '@topolab/tda-wasm';

let memory;
const instantiate = WebAssembly.instantiate;
WebAssembly.instantiate = async (...args) => {
  const result = await instantiate.apply(WebAssembly, args);
  const instance = result instanceof WebAssembly.Instance ? result : result.instance;
  memory = Object.values(instance.exports).find((e) => e instanceof WebAssembly.Memory);
  return result;
};

/** Points in [0, 1)^d from a fixed LCG. */
function cloud(n, d, seed) {
  const out = new Float64Array(n * d);
  let s = seed >>> 0;
  for (let i = 0; i < out.length; i++) {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    out[i] = s / 4294967296;
  }
  return { coords: out, d };
}

/** The growth of the module's memory during `run`, on a fresh instance. */
async function growth(run) {
  tda.unload();
  await tda.load();
  const before = memory.buffer.byteLength;
  const result = run();
  return { bytes: memory.buffer.byteLength - before, result };
}

const CASES = [
  ['ellipsoidRipsPersistence', 1, (complex) => tda.ellipsoidRipsPersistence(cloud(3000, 2, 9), { neighbors: 6, axes: 2, maxEdgeLength: 0.07, maxSimplexDim: 2, complex })],
  ['cechPersistence in 4D (the full Čech complex)', 1, (complex) => tda.cechPersistence(cloud(60, 4, 3), { maxRadius: 0.45, maxSimplexDim: 3, complex })],
  ['wingPersistence', 1, (complex) => tda.wingPersistence(cloud(1500, 2, 13), { q: 0.5, theta: 1, normals: 6, maxEpsilon: 0.05, maxSimplexDim: 2, complex })],
  ['alphaPersistence', 0.5, (complex) => tda.alphaPersistence(cloud(30000, 3, 5), { complex })],
];

for (const [name, bound, run] of CASES) {
  test(`${name}: returning the complex costs less wasm memory than ${bound === 1 ? 'one copy' : `${bound} of a copy`} of it`, async () => {
    const without = await growth(() => run(false));
    const withComplex = await growth(() => run(true));
    const c = withComplex.result.complex;
    const copy = 4 * c.vertices.length + 12 * c.filtrations.length + 4;
    assert.ok(copy > 2 ** 20, `a complex of ${copy} bytes is too small to measure`);
    // The same diagram either way.
    assert.deepEqual(withComplex.result.pairs.map((p) => Array.from(p)), without.result.pairs.map((p) => Array.from(p)));
    const extra = withComplex.bytes - without.bytes;
    assert.ok(extra < bound * copy, `the complex cost ${extra} bytes of wasm memory, ${(extra / copy).toFixed(2)} times a copy of it (${copy} bytes)`);
  });
}
