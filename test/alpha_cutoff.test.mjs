/**
 * computeWeightedAlphaComplex — maxSquaredRadius cutoff.
 *
 * Alpha filtration values are squared radii, and near-degenerate input can
 * push the tail of the filtration out to an astronomically large value long
 * before any topological feature of interest dies (see the sphere_3d case
 * below: max filtration ~7e7 against an H2 void that dies at ~0.9). The
 * cutoff is a pure emission filter: the alpha filtration is monotone, so
 * dropping simplices above a bound can never orphan one below it, and every
 * finite persistence feature that dies at or below the bound is unaffected.
 *
 * The exhaustive correctness proof (bounded output is exactly the unbounded
 * output filtered by value, set equality on (vertices, filtration), on both
 * the CGAL-oracle fixture and this same sphere cloud) lives in
 * test/native/test_alpha.cpp. These tests cover the JS surface: validation
 * wording and the persistence-preserving behaviour of the cutoff.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

const __dirname = dirname(fileURLToPath(import.meta.url));

async function sphereDataset() {
  const raw = await readFile(
    join(__dirname, 'fixtures', 'datasets', 'sphere_3d.json'),
    'utf-8'
  );
  return JSON.parse(raw);
}

function asWeighted(points) {
  const out = [];
  for (let i = 0; i < points.length / 3; i++) {
    out.push({ x: points[3 * i], y: points[3 * i + 1], z: points[3 * i + 2], weight: 0 });
  }
  return out;
}

let shared;
async function instance() {
  if (!shared) {
    shared = new GudhiPersistentCohomology();
    await shared.initialize();
  }
  return shared;
}

function finiteBars(persistence, dim, maxDeath = Infinity) {
  return persistence.pairs
    .filter((p) => p.dimension === dim && Number.isFinite(p.death) && p.death <= maxDeath)
    .map((p) => ({ birth: p.birth, death: p.death }))
    .sort((a, b) => a.birth - b.birth || a.death - b.death);
}

test('computeWeightedAlphaComplex - maxSquaredRadius: 0/-1/NaN throw, omitted/Infinity unbounded', async () => {
  const gudhi = await instance();
  const points = asWeighted([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1]);

  for (const bad of [0, -1, -0.5, NaN]) {
    assert.throws(
      () => gudhi.computeWeightedAlphaComplex(points, bad),
      /Max squared radius must be positive/,
      `cutoff ${bad} must be rejected`
    );
  }

  const omitted = gudhi.computeWeightedAlphaComplex(points);
  const infinite = gudhi.computeWeightedAlphaComplex(points, Infinity);
  assert.strictEqual(infinite.simplices.length, omitted.simplices.length);
  const omittedKeys = new Set(
    omitted.simplices.map((s) => `${s.vertices.slice().sort().join(',')}|${s.filtration}`)
  );
  for (const s of infinite.simplices) {
    assert.ok(
      omittedKeys.has(`${s.vertices.slice().sort().join(',')}|${s.filtration}`),
      'omitted and Infinity must produce identical simplex streams'
    );
  }
});

test('computeWeightedAlphaComplex - sphere_3d: maxSquaredRadius=2.0 caps the tail and preserves persistence below it', async () => {
  const gudhi = await instance();
  const { points } = await sphereDataset();
  const weighted = asWeighted(points);

  const full = gudhi.computeWeightedAlphaComplex(weighted);
  const bounded = gudhi.computeWeightedAlphaComplex(weighted, 2.0);

  // The tail this feature exists for: the unbounded run really does reach
  // into the millions on this cloud (measured ~7.03e7).
  const fullMax = Math.max(...full.simplices.map((s) => s.filtration));
  assert.ok(fullMax > 1e6, `expected the unbounded max to exceed 1e6, got ${fullMax}`);

  // Bounded output never exceeds the cutoff.
  assert.ok(bounded.simplices.length < full.simplices.length);
  for (const s of bounded.simplices) {
    assert.ok(s.filtration <= 2.0 + 1e-9, `filtration ${s.filtration} exceeds the 2.0 cutoff`);
  }

  // The H2 void (measured birth 0.054158, death 0.904725) dies well below the
  // cutoff, so both runs must report it identically.
  const fullPersistence = gudhi.computePersistence(full.simplices, 2);
  const boundedPersistence = gudhi.computePersistence(bounded.simplices, 2);

  const h2 = finiteBars(fullPersistence, 2);
  assert.strictEqual(h2.length, 1, `expected exactly one finite H2 bar, got ${h2.length}`);
  assert.ok(
    Math.abs(h2[0].death - 0.904725) < 1e-6,
    `expected the H2 void to die at 0.904725 +/- 1e-6, got ${h2[0].death}`
  );
  assert.ok(h2[0].death <= 2.0, 'the H2 void must die below the 2.0 cutoff for this test to be meaningful');

  // Every finite class that dies at or below the cutoff, in every dimension,
  // must be byte-for-byte the same set on both runs: the cutoff must not
  // perturb persistence below it.
  for (const dim of [0, 1, 2]) {
    const fromFull = finiteBars(fullPersistence, dim, 2.0);
    const fromBounded = finiteBars(boundedPersistence, dim, 2.0);
    assert.strictEqual(
      fromBounded.length, fromFull.length,
      `dimension ${dim}: expected ${fromFull.length} finite bars <= 2.0, got ${fromBounded.length}`
    );
    for (let i = 0; i < fromFull.length; i++) {
      assert.ok(Math.abs(fromFull[i].birth - fromBounded[i].birth) < 1e-12);
      assert.ok(Math.abs(fromFull[i].death - fromBounded[i].death) < 1e-12);
    }
  }
});
