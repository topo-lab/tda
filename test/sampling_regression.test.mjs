/**
 * Sampling regression (WASM) — deterministic farthest-point sampling.
 *
 * rust/tda-core/src/geometry/sampling.rs uses deterministic farthest-point sampling (the
 * greedy permutation, an exact tie to the smallest index) with a fixed
 * starting index (0) and no random element. This fixture pins that
 * determinism and validates the output structure through the WASM wrapper.
 *
 * rust/tda-core/tests/geometry_witness_properties.rs and
 * geometry_witness_cpp.rs (from the C++
 * archive/cpp:test/native/test_sampling.cpp and
 * archive/cpp:test/native/test_rust_geometry.cpp, on the branch archive/cpp
 * since 2026-10-16) cover numerical correctness; this `.mjs` file covers the
 * WASM integration layer.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { load, unload, isLoaded, witnessComplex, materialize } from '@topolab/tda-wasm';

/** The module, loaded afresh when a test before unloaded it. */
async function instance() {
  if (!isLoaded()) await load();
}

const triangle = { coords: Float64Array.of(0, 0, 1, 0, 0.5, Math.sqrt(3) / 2), d: 2 };
const options = { landmarks: 3, maxSquaredRelaxation: 0.25, maxSimplexDim: 2 };

test('sampling - deterministic farthest-point sampling produces stable output', async () => {
  await instance();
  const result = witnessComplex(triangle, options);
  assert.ok(materialize(result).length > 0);
  assert.ok(materialize(result).some((s) => s.vertices.length > 1));
  unload();
});

test('sampling - repeated call with same input produces identical landmarks', async () => {
  await instance();
  const first = witnessComplex(triangle, options);
  const second = witnessComplex(triangle, options);
  assert.strictEqual(materialize(first).length, materialize(second).length);
  for (let i = 0; i < materialize(first).length; i++) {
    assert.deepStrictEqual(
      materialize(first)[i].vertices.sort((a, b) => a - b),
      materialize(second)[i].vertices.sort((a, b) => a - b)
    );
  }
  unload();
});
