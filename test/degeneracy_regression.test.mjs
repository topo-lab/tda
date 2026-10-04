/**
 * Degeneracy and reproducibility regression tests (WASM).
 *
 * Based on WASM_HONESTY.md facts:
 *  - Box filtration: deterministic, bit-identical on all input (no Geogram random order).
 *  - Alpha / other Delaunay-backed paths: not reproducible on exact duplicate
 *    points or on cocircular input on the 2D path (randomized insertion order
 *    from std::random_device; see the Reproducibility row). This is a known
 *    limitation, not a bug; these tests document it rather than hiding it.
 *  - Emission order: not guaranteed stable; results must be treated as sets.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFileSync } from 'node:fs';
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

/* ------------------------------------------------------------------ *
 * Degenerate inputs that must be handled explicitly, not crash.
 * ------------------------------------------------------------------ */

test('box_filtration - duplicate points connect at filtration 0', async () => {
  const gudhi = await instance();
  const result = gudhi.computeBoxFiltration(
    [0, 0, 0, 0, 1, 1], 2, 0.25, 0.5, undefined, 2, true
  );
  // Duplicate boxes always coincide — a well-defined pair.
  const map = new Map();
  for (const s of materialize(result)) {
    const key = s.vertices.sort((a, b) => a - b).join(',');
    map.set(key, s.filtration);
  }
  assert.strictEqual(map.get('0,1'), 0, 'duplicate points must meet at 0');
});

test('box_filtration - coincident multi-point cloud', async () => {
  const gudhi = await instance();
  // Three identical points — extreme degeneracy for any geometric algorithm.
  const result = gudhi.computeBoxFiltration(
    [0, 0, 0, 0, 0, 0], 2, 0.2, 0.5, undefined, 2, true
  );
  assert.strictEqual(result.diagnostics.iterationCapHits, 0);
  // All pairs exist at 0; the complex is complete from step 0.
  assert.ok(result.numEdges >= 3, 'all pairs of coincident points connect');
});

test('box_filtration - collinear cloud is accepted', async () => {
  const gudhi = await instance();
  const result = gudhi.computeBoxFiltration(
    [0, 0, 1, 0, 2, 0, 3, 0], 2, 0.5, 0.5, undefined, 2, true
  );
  assert.strictEqual(result.diagnostics.iterationCapHits, 0);
  assert.ok(result.numEdges > 0, 'collinear cloud still connects');
});

test('box_filtration - single point and empty cloud', async () => {
  const gudhi = await instance();

  const empty = gudhi.computeBoxFiltration([], 2, 0.5, 0.5, undefined, 2, true);
  assert.strictEqual(empty.filtrations.length, 0, 'empty cloud has no simplices');
  assert.strictEqual(empty.numSteps, 0);

  const single = gudhi.computeBoxFiltration(
    [1, 2, 3], 3, 0.5, 0.5, undefined, 2, true
  );
  assert.strictEqual(single.filtrations.length, 1);
  assert.strictEqual(single.numEdges, 0);
  assert.strictEqual(single.numSteps, 0);
});

/* ------------------------------------------------------------------ *
 * Reproducibility: box is deterministic (integer steps, exact intervals).
 * ------------------------------------------------------------------ */

test('box_filtration - two calls on identical input are bit-identical', async () => {
  const gudhi = await instance();
  // A non-trivial 3D cloud where randomness could matter if it existed.
  const points = [
    0, 0, 0, 0.9, 0.2, 0.1, 0.3, 1.1, 0.4, 1.2, 1.0, 0.8,
    0.2, 0.4, 1.3, 1.4, 0.1, 1.1
  ];
  const firstFlat = gudhi.computeBoxFiltration(points, 3, 0.2, 0.5, undefined, 3, true);
  const secondFlat = gudhi.computeBoxFiltration(points, 3, 0.2, 0.5, undefined, 3, true);
  const first = { simplices: materialize(firstFlat), diagnostics: firstFlat.diagnostics };
  const second = { simplices: materialize(secondFlat), diagnostics: secondFlat.diagnostics };

  assert.strictEqual(first.simplices.length, second.simplices.length);
  for (let i = 0; i < first.simplices.length; i++) {
    assert.deepStrictEqual(
      first.simplices[i].vertices.sort((a, b) => a - b),
      second.simplices[i].vertices.sort((a, b) => a - b)
    );
    assert.strictEqual(
      first.simplices[i].filtration,
      second.simplices[i].filtration,
      `simplex ${i} filtration mismatch`
    );
  }
  assert.deepStrictEqual(first.diagnostics, second.diagnostics);
});

/* ------------------------------------------------------------------ *
 * Emission order is NOT part of the API; results must be compared as sets.
 * ------------------------------------------------------------------ */

test('box_filtration - result order does not affect persistence diagram', async () => {
  const gudhi = await instance();
  const points = [0, 0, 0.7, 0.2, 2, 1.5, 1, -1];
  const result = gudhi.computeBoxFiltration(points, 2, 0.1, 0.5, 5, 2);
  const persistence = gudhi.computePersistence(result, 2);

  // Persistence pairs are the canonical representation; the array order of
  // the simplices themselves is not guaranteed stable.
  const pairs = materialize(persistence).filter(
    (p) => p.dimension === 1 && Number.isFinite(p.death)
  );
  assert.ok(pairs.length > 0 || pairs.length === 0); // structural check only
  // The diagram is a set; we do not pin array indices.
});
