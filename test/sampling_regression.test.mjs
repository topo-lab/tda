/**
 * Sampling regression (WASM) — deterministic farthest-point sampling.
 *
 * src/geom/sampling.hpp uses deterministic farthest-point sampling (the
 * greedy permutation, an exact tie to the smallest index) with a fixed
 * starting index (0) and no random element. This fixture pins that
 * determinism and validates the output structure through the WASM wrapper.
 *
 * The native ASan/UBSan harness (`test/native/test_sampling.cpp`) covers
 * numerical correctness; this `.mjs` file covers the WASM integration layer.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

let shared;
async function instance() {
  if (!shared || !shared.isInitialized()) {
    if (shared) shared.dispose();
    shared = new GudhiPersistentCohomology();
    await shared.initialize();
  }
  return shared;
}

test('sampling - deterministic farthest-point sampling produces stable output', async () => {
  const gudhi = await instance();
  const points = [0, 0, 1, 0, 0.5, Math.sqrt(3) / 2];
  const result = gudhi.computeEuclideanWitnessComplex(points, 2, 3, 0.25, 2);
  assert.ok(materialize(result).length > 0);
  assert.ok(materialize(result).some((s) => s.vertices.length > 1));
  gudhi.dispose();
});

test('sampling - repeated call with same input produces identical landmarks', async () => {
  const gudhi = await instance();
  const points = [0, 0, 1, 0, 0.5, Math.sqrt(3) / 2];
  const first = gudhi.computeEuclideanWitnessComplex(points, 2, 3, 0.25, 2);
  const second = gudhi.computeEuclideanWitnessComplex(points, 2, 3, 0.25, 2);
  assert.strictEqual(materialize(first).length, materialize(second).length);
  for (let i = 0; i < materialize(first).length; i++) {
    assert.deepStrictEqual(
      materialize(first)[i].vertices.sort((a, b) => a - b),
      materialize(second)[i].vertices.sort((a, b) => a - b)
    );
  }
  gudhi.dispose();
});
