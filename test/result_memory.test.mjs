/**
 * The wasm memory a returned complex costs. The module copies a builder's
 * complex into the JavaScript typed arrays of the result; no second copy of
 * it may be made inside wasm memory. For V vertex entries and N simplices,
 * a copy of the vertex lists, offsets and values costs 4V + 12N + 4 bytes.
 *
 * Measure: on a fresh instance each time, how much the module's memory grows
 * during a fused builder with `complex: true` beyond the same call with
 * `complex: false`. The vertex lists the result needs are part of that
 * difference; a further copy of the result is not. Bound: less than one
 * copy's size (4V + 12N + 4); for weighted alpha, whose flat arrays need not
 * exist during the reduction, half of it.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as tda from '@topolab/tda';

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

/** The expansion of the module's memory during `run`, on a fresh instance. */
async function memoryIncrease(run) {
  tda.unload();
  await tda.load();
  const before = memory.buffer.byteLength;
  const result = run();
  return { bytes: memory.buffer.byteLength - before, result };
}

const CASES = [
  ['ripsTypeEllipsoidPersistence', 1, (complex) => tda.ripsTypeEllipsoidPersistence(cloud(3000, 2, 9), { neighbors: 6, axes: 2, maxFiltration: 0.07, maxSimplexDim: 2, complex })],
  ['cechPersistence in 4D (the full Čech complex)', 1, (complex) => tda.cechPersistence(cloud(60, 4, 3), { maxRadius: 0.45, maxSimplexDim: 3, complex })],
  ['wingPersistence', 1, (complex) => tda.wingPersistence(cloud(1500, 2, 13), { q: 0.5, theta: 1, normals: 6, maxEpsilon: 0.05, maxSimplexDim: 2, complex })],
  ['alphaPersistence', 0.5, (complex) => tda.alphaPersistence(cloud(30000, 3, 5), { complex })],
];

for (const [name, bound, run] of CASES) {
  test(`${name}: returning the complex costs less wasm memory than ${bound === 1 ? 'one copy' : `${bound} of a copy`} of it`, async () => {
    const without = await memoryIncrease(() => run(false));
    const withComplex = await memoryIncrease(() => run(true));
    const c = withComplex.result.complex;
    const copy = 4 * c.vertices.length + 12 * c.filtrations.length + 4;
    assert.ok(copy > 2 ** 20, `a complex of ${copy} bytes is too small to measure`);
    // The same diagram either way.
    assert.deepEqual(withComplex.result.pairs.map((p) => Array.from(p)), without.result.pairs.map((p) => Array.from(p)));
    const extra = withComplex.bytes - without.bytes;
    assert.ok(extra < bound * copy, `the complex cost ${extra} bytes of wasm memory, ${(extra / copy).toFixed(2)} times a copy of it (${copy} bytes)`);
  });
}

test('alphaPersistence copies every simplex across output batches', async () => {
  await tda.load();
  const points = cloud(1500, 3, 245);
  const { complex } = tda.alphaPersistence(points, { complex: true });
  const reference = tda.alphaComplex(points);
  for (const field of ['vertices', 'offsets', 'filtrations']) {
    assert.deepEqual(complex[field], reference[field], field);
  }
});
