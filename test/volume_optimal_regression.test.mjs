/**
 * Volume-optimal cycle regression fixtures — experimental scope limits.
 *
 * Based on docs/VOLUME_OPTIMAL_CYCLE.md and WASM_HONESTY.md:
 *  - Shipped scope: ONLY (n-1)-homology on convex triangulations in R^n (§5).
 *  - Deferred: general-q L^1 LP (§4), stable volumes (arXiv:2109.11711).
 *  - The merge-tree algorithm (Obayashi 2018, Algorithm 3 / Theorem 9) uses
 *    Alexander duality: D_{n-1} ↔ H^0 of the dual filtration.
 *  - Only positive-lifetime pairs emit a volume-optimal cycle; zero-persistence
 *    pairs (same birth/death, common in alpha complexes) are NOT emitted.
 *  - The optimal volume is the set of descendant n-cells; the cycle is the
 *    Z_2 boundary of that volume.
 *
 * These fixtures pin the error/rejection paths that an academic release must
 * document clearly, so callers do not expect full Obayashi coverage.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { load, unload, isLoaded, alphaComplex, persistence, volumeOptimalCycles, materialize, flatten } from '@topolab/tda-wasm';

// volumeOptimalCycles takes the complex as typed arrays and returns typed
// arrays (VolumeOptimalCycles); these checks were written for Simplex[] in
// and objects out, so the calls go through flatten() and materialize(). The
// 0.2 ambientDim n is `dim: n - 1`, the homology dimension; the objects carry
// `dim` (was `dimension`). Expected values are unchanged.
const asComplex = (simplices) => (Array.isArray(simplices) ? flatten(simplices) : simplices);
const mergeTree = (simplices, ambientDim) =>
  materialize(volumeOptimalCycles(asComplex(simplices), { dim: ambientDim - 1 }));
const singleCycle = (simplices, ambientDim, birth, death) =>
  materialize(volumeOptimalCycles(asComplex(simplices), { dim: ambientDim - 1, pair: [birth, death] }))[0];

const __dirname = dirname(fileURLToPath(import.meta.url));

/** The module, loaded afresh when a test before unloaded it. */
async function instance() {
  if (!isLoaded()) await load();
}

/* ------------------------------------------------------------------ *
 * Scope guard: the API must reject inputs that violate the shipped
 * conditions (convex body in R^n, (n-1)-homology only, finite death).
 * ------------------------------------------------------------------ */

test('volume_optimal_cycle - rejects non-positive ambient dimension (merge tree)', async () => {
  await instance();
  // ambientDim 0 is dim -1
  assert.throws(
    () => mergeTree(
      [{ vertices: [0], filtration: 0 }], 0
    ),
    { name: 'RangeError', message: 'dim must be an integer from 0 to 2147483646, got -1' }
  );
  unload();
});

test('volume_optimal_cycle - single simplex with no pair returns empty array', async () => {
  await instance();
  assert.deepStrictEqual(
    mergeTree(
      [{ vertices: [0], filtration: 0 }], 2
    ),
    []
  );
  unload();
});

test('volume_optimal_cycle - zero-persistence pair does NOT emit a cycle', async () => {
  await instance();
  // A single triangle with its 3 edges and 1 face: the only (n-1) pair is
  // the face's birth/death, which is a zero-persistence pair in many alpha
  // constructions (face takes coface value). The API must return empty results
  // for the merge-tree query when called with birth/death that do not form a
  // positive-lifetime pair.
  const triangle = [
    { vertices: [0], filtration: 0 },
    { vertices: [1], filtration: 0 },
    { vertices: [2], filtration: 0 },
    { vertices: [0, 1], filtration: 1 },
    { vertices: [1, 2], filtration: 1 },
    { vertices: [0, 2], filtration: 2 },
    { vertices: [0, 1, 2], filtration: 2 },
  ];
  const cycles = mergeTree(triangle, 2);
  // No positive-lifetime pair exists here (the only H1 pair has birth=death=2),
  // so the result must be empty.
  assert.strictEqual(cycles.length, 0,
    `expected empty result for zero-persistence pair, got ${cycles.length}`);
  unload();
});

test('volume_optimal_cycle - non-finite death is rejected', async () => {
  await instance();
  assert.throws(
    () => singleCycle(
      [{ vertices: [0], filtration: 0 }], 2, 0, Number.POSITIVE_INFINITY
    ),
    { name: 'RangeError', message: 'pair[1] must be finite, got Infinity' }
  );
  unload();
});

test('volume_optimal_cycle - empty single-query throws', async () => {
  await instance();
  assert.throws(
    () => singleCycle([], 2, 0, 1),
    { name: 'RangeError', message: 'complex must hold at least one simplex to find the cycle of a pair' }
  );
  unload();
});

/* ------------------------------------------------------------------ *
 * Fixture agreement: committed fixtures must match the WASM output.
 * ------------------------------------------------------------------ */

test('volume_optimal_cycle - fixture pair count matches WASM output', async () => {
  await instance();
  const fixturesDir = process.env.TDA_HOMCLOUD_ORACLE_DIR || join(__dirname, 'fixtures', 'homcloud_volume_optimal');
  for (const file of [
    'triangle_cavity_r2.json',
    'tetrahedron_cavity_r3.json',
    'square_two_triangles_r2.json',
  ]) {
    const fix = JSON.parse(readFileSync(join(fixturesDir, file), 'utf8'));
    assert.strictEqual(fix.source, 'homcloud', 'fixture provenance');
    assert.ok(fix.squared_filtration_caveat === true || fix.squared_filtration_caveat === undefined,
      'squared-filtration caveat must be documented');

    const simplices = fix.filtration.simplices || fix.filtration.simplices || fix.simplices;
    assert.ok(simplices && simplices.length > 0, `fixture ${file} has simplices`);

    const ours = mergeTree(simplices, fix.ambient_dim || 2);
    const found = ours.filter((r) => r.found);
    assert.strictEqual(
      found.length,
      fix.pairs.length,
      `fixture ${file}: pair count mismatch: ${found.length} vs ${fix.pairs.length}`
    );

    for (const expected of fix.pairs) {
      const hit = found.find(
        (r) =>
          Math.abs(r.birth - expected.birth) <= 1e-7 &&
          Math.abs(r.death - expected.death) <= 1e-7
      );
      assert.ok(
        hit,
        `fixture ${file}: missing pair birth=${expected.birth} death=${expected.death}`
      );
      assert.strictEqual(
        hit.dim,
        expected.degree,
        `fixture ${file}: dimension mismatch`
      );
      assert.deepStrictEqual(
        hit.cycleVertices.slice().sort((a, b) => a - b),
        expected.boundary_vertex_indexes.slice().sort((a, b) => a - b),
        `fixture ${file}: cycle vertices mismatch`
      );
    }
  }
  unload();
});

/* ------------------------------------------------------------------ *
 * Alpha-complex sanity: the merge-tree path must agree with persistence.
 * ------------------------------------------------------------------ */

test('volume_optimal_cycle - alpha complex finite pairs agree with persistence', async () => {
  await instance();
  // unweighted: no weights option
  const points = { coords: Float64Array.of(0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1), d: 3 };
  const alpha = { simplices: materialize(alphaComplex(points)) };
  const simplices = alpha.simplices.map((s) => ({
    vertices: s.vertices,
    filtration: s.filtration,
  }));

  const h2 = persistence(flatten(simplices), { coeff: 2 }).pairs[2];
  const finiteH2 = [];
  for (let i = 0; i < h2.length; i += 2) {
    if (h2[i + 1] !== null && h2[i + 1] > h2[i]) finiteH2.push({ birth: h2[i], death: h2[i + 1] });
  }
  const cycles = mergeTree(simplices, 3);

  assert.strictEqual(
    cycles.filter((c) => c.found && c.dim === 2).length,
    finiteH2.length,
    'alpha complex H2 pair count mismatch'
  );

  unload();
});
