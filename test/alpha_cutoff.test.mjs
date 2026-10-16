/**
 * alphaComplex — the maxSquaredRadius cutoff.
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
 * the CGAL-oracle fixture and this same sphere cloud) is
 * rust/tda-core/tests/alpha_native_cpp.rs (ported from the C++
 * archive/cpp:test/native/test_alpha.cpp, on the branch archive/cpp since
 * 2026-10-16). These tests cover the JS surface: validation wording and the
 * persistence-preserving behaviour of the cutoff.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { load, alphaComplex, persistence, materialize } from '@topolab/tda-wasm';

const __dirname = dirname(fileURLToPath(import.meta.url));

await load();

async function sphereDataset() {
  const raw = await readFile(
    join(__dirname, 'fixtures', 'datasets', 'sphere_3d.json'),
    'utf-8'
  );
  return JSON.parse(raw);
}

/** A flat [x, y, z, …] list as a point cloud (unweighted: no `weights`). */
const cloudOf = (flat) => ({ coords: Float64Array.from(flat), d: 3 });

function finiteBars(diagram, dim, maxDeath = Infinity) {
  const p = diagram.pairs[dim] ?? new Float64Array(0);
  const out = [];
  for (let i = 0; i < p.length; i += 2) {
    if (Number.isFinite(p[i + 1]) && p[i + 1] <= maxDeath) out.push({ birth: p[i], death: p[i + 1] });
  }
  return out.sort((a, b) => a.birth - b.birth || a.death - b.death);
}

test('alphaComplex - maxSquaredRadius: 0/-1/NaN throw, omitted/Infinity unbounded', () => {
  const points = cloudOf([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1]);

  for (const bad of [0, -1, -0.5, NaN]) {
    assert.throws(
      () => alphaComplex(points, { maxSquaredRadius: bad }),
      { name: 'RangeError', message: `maxSquaredRadius must be positive, got ${bad}` },
      `cutoff ${bad} must be rejected`
    );
  }

  const omitted = materialize(alphaComplex(points));
  const infinite = materialize(alphaComplex(points, { maxSquaredRadius: Infinity }));
  assert.strictEqual(infinite.length, omitted.length);
  const omittedKeys = new Set(
    omitted.map((s) => `${s.vertices.slice().sort().join(',')}|${s.filtration}`)
  );
  for (const s of infinite) {
    assert.ok(
      omittedKeys.has(`${s.vertices.slice().sort().join(',')}|${s.filtration}`),
      'omitted and Infinity must produce identical simplex streams'
    );
  }
});

test('alphaComplex - sphere_3d: maxSquaredRadius=2.0 caps the tail and preserves persistence below it', async () => {
  const { points } = await sphereDataset();
  const cloud = cloudOf(points);

  const full = alphaComplex(cloud);
  const bounded = alphaComplex(cloud, { maxSquaredRadius: 2.0 });

  // The tail this feature exists for: the unbounded run really does reach
  // into the millions on this cloud (measured ~7.03e7).
  const fullMax = full.filtrations.reduce((m, f) => (f > m ? f : m), -Infinity);
  assert.ok(fullMax > 1e6, `expected the unbounded max to exceed 1e6, got ${fullMax}`);

  // Bounded output never exceeds the cutoff.
  assert.ok(bounded.filtrations.length < full.filtrations.length);
  for (const f of bounded.filtrations) {
    assert.ok(f <= 2.0 + 1e-9, `filtration ${f} exceeds the 2.0 cutoff`);
  }

  // The H2 void (measured birth 0.054158, death 0.904725) dies well below the
  // cutoff, so both runs must report it identically.
  const fullPersistence = persistence(full, { coeff: 2 });
  const boundedPersistence = persistence(bounded, { coeff: 2 });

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
