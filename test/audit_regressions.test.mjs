/**
 * Regressions from the 2026-09-26 pre-production audit. Every test pins an
 * observable behaviour the audit reproduced: the wrapper must not turn a
 * failure into a plausible answer, and a failure must say what it was.
 *
 *  - C++ exceptions used to reach JS as an opaque WebAssembly.Exception, so
 *    every wrapper error read "...computation failed: undefined".
 *  - coeffField / modulus: non-prime (and non-integer) fields.
 *  - non-finite input: a missing alpha weight produced all-NaN filtrations; a
 *    NaN coordinate silently became an isolated vertex (or dropped the point).
 *  - k-fold cover on the Explorer's bundled sphere at k >= 4 (oracle: the exact
 *    brute-force enumeration in test/native/test_kfold.cpp; counts recorded
 *    from it).
 *  - the npm tarball must ship the license files the notice file points at.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology, flatten, materialize } from '../dist/persistent_cohomology.js';

const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..');
const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

const tetra = [
  { x: 0, y: 0, z: 0, weight: 0 },
  { x: 1, y: 0, z: 0, weight: 0 },
  { x: 0, y: 1, z: 0, weight: 0 },
  { x: 0, y: 0, z: 1, weight: 0 },
];

// ---------------------------------------------------------------------------
// C++ exception messages
// ---------------------------------------------------------------------------

test('a C++ exception reaches the caller with its own message, not "undefined"', () => {
  // Coplanar cloud: the C++ builder throws std::invalid_argument about the
  // affine rank; the wrapper has no pre-check for it.
  const flat = [];
  for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) flat.push(i, j, 0);
  assert.throws(
    () => gudhi.computeKFoldCoverComplex(flat, 1),
    (e) => /full 3D affine rank/.test(e.message) && !/undefined/.test(e.message)
  );
  // A negative weight is refused by the C++ alpha builder.
  assert.throws(
    () => gudhi.computeWeightedAlphaComplex([{ ...tetra[0], weight: -0.1 }, ...tetra.slice(1)]),
    (e) => /Alpha complex computation failed: \S/.test(e.message) && !/undefined/.test(e.message)
  );
});

test('a dist built without the exception helpers says so instead of "undefined"', async () => {
  const older = new GudhiPersistentCohomology();
  await older.initialize();
  // Simulate a binary linked without -s EXPORT_EXCEPTION_HANDLING_HELPERS.
  older.module.getExceptionMessage = undefined;
  const flat = [];
  for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) flat.push(i, j, 0);
  assert.throws(
    () => older.computeKFoldCoverComplex(flat, 1),
    (e) => /cannot read its message/.test(e.message) && /EXPORT_EXCEPTION_HANDLING_HELPERS/.test(e.message) && !/undefined/.test(e.message)
  );
});

// ---------------------------------------------------------------------------
// Coefficient fields
// ---------------------------------------------------------------------------

const edge = flatten([
  { vertices: [0], filtration: 0 },
  { vertices: [1], filtration: 0 },
  { vertices: [0, 1], filtration: 1 },
]);

test('a non-prime or non-integer coefficient field is rejected with the reason', () => {
  for (const bad of [0, 1, 4, 6, 9, -3, 2.5, 2.9, NaN, Infinity, 46349 /* > 46337 */, '3']) {
    for (const call of [
      () => gudhi.computePersistence(edge, bad),
      () => gudhi.computeBettiNumbers(edge, 1, bad),
      () => gudhi.computeBettiCurve(edge, [1], bad),
      () => gudhi.computeCubicalPersistence([2, 2], [0, 1, 1, 2], bad),
      () => gudhi.computeCubicalPersistence([2, 2, 2], [0, 1, 1, 2, 3, 1, 0, 2], bad),
    ]) {
      assert.throws(
        call,
        (e) => e.name === 'ValidationError' && /prime integer/.test(e.message) && /coeffField/.test(e.message),
        `coeffField=${String(bad)} must be rejected`
      );
    }
  }
  for (const bad of [4, 9, 2.9, NaN, 46349]) {
    assert.throws(
      () => gudhi.computeRipsPersistence([0, 0, 1, 0, 0, 1], 2, 1, Infinity, bad),
      (e) => e.name === 'ValidationError' && /modulus must be a prime integer in \[2, 46337\]/.test(e.message)
    );
  }
  // The representative methods take the same fields (the vendored Ripser
  // they replaced kept a byte-sized field, [2, 251]).
  for (const bad of [4, 9, 2.9, NaN, 46349]) {
    assert.throws(
      () => gudhi.computeRipsPersistenceWithRepresentatives([0, 0, 1, 0, 0, 1], 2, 1, Infinity, bad),
      (e) => e.name === 'ValidationError' && /modulus must be a prime integer in \[2, 46337\]/.test(e.message)
    );
  }
  assert.equal(materialize(gudhi.computeRipsPersistenceWithRepresentatives([0, 0, 1, 0, 0, 1], 2, 1, Infinity, 257).pairs).length, 3);
  // valid primes still reach the engine
  for (const p of [2, 3, 5, 7]) {
    assert.ok(gudhi.computePersistence(edge, p).length >= 3, 'at least one [dimension, birth, death] pair');
  }
});

// ---------------------------------------------------------------------------
// Non-finite input
// ---------------------------------------------------------------------------

test('weighted alpha: a missing or non-finite field is rejected, naming the point and field', () => {
  const plain = tetra.map(({ x, y, z }) => ({ x, y, z }));
  assert.throws(
    () => gudhi.computeWeightedAlphaComplex(plain),
    (e) => e.name === 'ValidationError' && /points\[0\]\.weight must be a finite number, got undefined/.test(e.message) && /weight: 0/.test(e.message)
  );
  assert.throws(
    () => gudhi.computeWeightedAlphaComplex([tetra[0], tetra[1], tetra[2], { ...tetra[3], x: NaN }]),
    /points\[3\]\.x must be a finite number, got NaN/
  );
  assert.throws(
    () => gudhi.computeWeightedAlphaComplex([tetra[0], tetra[1], tetra[2], { ...tetra[3], weight: Infinity }]),
    /points\[3\]\.weight must be a finite number, got Infinity/
  );
  // the honest spelling of "unweighted" still works and is fully finite
  const ok = gudhi.computeWeightedAlphaComplex(tetra);
  assert.strictEqual(ok.filtrations.length, 15);
  assert.ok(ok.filtrations.every((f) => Number.isFinite(f)));
});

test('point-cloud builders reject NaN/Infinity coordinates instead of dropping the point', () => {
  const nan3 = [0, 0, 0, 1, 0, 0, 0, 1, 0, NaN, 0, 1];
  const inf3 = [0, 0, 0, 1, 0, 0, 0, 1, 0, Infinity, 0, 1];
  const msg = /points\[9\] must be a finite number/;
  assert.throws(() => gudhi.computeRipsComplex(nan3, 3, 2), msg);
  assert.throws(() => gudhi.computeRipsComplex(inf3, 3, 2), /points\[9\] must be a finite number, got Infinity/);
  assert.throws(() => gudhi.computeCechComplex(nan3, 3, 2), msg);
  assert.throws(() => gudhi.computeKFoldCoverComplex([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, NaN, 0, 0], 1), /points\[12\]/);
  assert.throws(() => gudhi.computeEuclideanWitnessComplex([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, NaN, 0, 0, 2, 2, 2], 3, 3, 4), /points\[12\]/);
  assert.throws(() => gudhi.computeRipsPersistence(nan3, 3, 1), msg);
});

test('distance matrices reject NaN but keep Infinity as "no edge"', () => {
  assert.throws(() => gudhi.computeRipsComplexFromDistanceMatrix([0, NaN, NaN, 0], 2, 2), /distanceMatrix\[1\] must be a number and not NaN/);
  assert.throws(() => gudhi.computeRipsPersistenceFromDistanceMatrix([0, NaN, NaN, 0], 2, 1), /distanceMatrix\[1\]/);
  const disconnected = gudhi.computeRipsComplexFromDistanceMatrix([0, Infinity, Infinity, 0], 2, 5);
  assert.strictEqual(disconnected.filtrations.length, 2, 'two isolated vertices, no edge');
});

// ---------------------------------------------------------------------------
// k-fold cover on the bundled sphere
// ---------------------------------------------------------------------------

test('k-fold cover of the bundled sphere matches the exact oracle at every k', () => {
  const ds = JSON.parse(readFileSync(join(ROOT, 'test/fixtures/datasets/explorer_sphere_100.json'), 'utf8'));
  const pts = ds.points.flat();
  assert.strictEqual(pts.length, 300);
  // Counts recorded from kfold_cover_complex_3d_brute_force (exact in-sphere
  // signs on the input points); k >= 4 is where the lifted level sweep cannot
  // be certified and the exact path answers.
  const want = { 1: [590, false], 2: [1754, false], 3: [2894, false], 4: [4010, true], 5: [4984, true] };
  for (const [k, [count, fallback]] of Object.entries(want)) {
    const r = gudhi.computeKFoldCoverComplex(pts, Number(k), 0.25, 2);
    assert.strictEqual(r.filtrations.length, count, `k=${k} simplex count`);
    assert.strictEqual(r.diagnostics.usedExactFallback, fallback, `k=${k} usedExactFallback`);
    assert.strictEqual(r.diagnostics.intervalAnomalies, 0);
    assert.ok(r.filtrations.every((f) => Number.isFinite(f)));
  }
});

test('an exactly degenerate lattice is still refused, and the message says why', () => {
  const grid = [];
  for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) for (let l = 0; l < 5; l++) grid.push(i, j, l);
  assert.throws(
    () => gudhi.computeKFoldCoverComplex(grid, 2),
    (e) => /degenerate input/.test(e.message) && /exactly cospherical/.test(e.message) && /perturb the points/.test(e.message)
  );
});

// ---------------------------------------------------------------------------
// Packaging
// ---------------------------------------------------------------------------

test('the npm tarball ships every third_party license file the notice file references, and the notices the shipped code needs', () => {
  const out = execFileSync('npm', ['pack', '--dry-run', '--json', '--ignore-scripts'], { cwd: ROOT, encoding: 'utf8' });
  const files = JSON.parse(out.slice(out.indexOf('[')))[0].files.map((f) => f.path);
  assert.ok(files.includes('LICENSE') && files.includes('THIRD_PARTY_LICENSES.md'));
  const notice = readFileSync(join(ROOT, 'THIRD_PARTY_LICENSES.md'), 'utf8');
  const referenced = [...new Set([...notice.matchAll(/third_party\/[\w./-]+/g)].map((m) => m[0]))];
  // Geogram's LICENSE is the one vendored licence file since the vendored
  // Ripser was removed (2026-10-05).
  assert.ok(referenced.includes('third_party/geogram_delaunay/LICENSE'), 'the notice file should reference the vendored license files');
  const missing = referenced.filter((p) => !files.includes(p));
  assert.deepStrictEqual(missing, [], `referenced but not packed: ${missing.join(', ')}`);
  // The notices the shipped code needs travel in that file: Inria's for the
  // compiled Geogram PSM (BSD-3 asks for it with the binary), GUDHI's MIT
  // notice for the port in src/geom/sampling.hpp, LEMON's BSL-1.0 for the
  // network simplex pivot of the Rust core.
  assert.match(notice, /Copyright \(c\) 2000-2022 Inria/);
  assert.match(notice, /Neither the name of the ALICE Project-Team/);
  assert.match(notice, /Copyright \(c\) 2014-2019 The GUDHI developers\./);
  assert.match(notice, /Boost Software License, Version 1\.0/);
  // The ported file itself carries GUDHI's notice.
  assert.ok(files.includes('src/geom/sampling.hpp'));
  const sampling = readFileSync(join(ROOT, 'src/geom/sampling.hpp'), 'utf8');
  assert.match(sampling, /Copyright \(c\) 2014-2019 The GUDHI developers\./);
  assert.match(sampling, /Copyright \(C\) 2016 Inria/);
});
