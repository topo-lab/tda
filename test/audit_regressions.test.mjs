/**
 * Regressions from the 2026-09-26 pre-production audit. Every test pins an
 * observable behaviour the audit reproduced: the wrapper must not turn a
 * failure into a plausible answer, and a failure must say what it was.
 *
 *  - C++ exceptions used to reach JS as an opaque WebAssembly.Exception, so
 *  every wrapper error read "...computation failed: undefined". Now: the
 *  engine's own message, as a RangeError for a refused input, thrown by the
 *  module itself (the wasm-bindgen module since 2026-10-16; the Emscripten
 *  module before it needed exception helpers to read it). - coeff (0.2
 *  coeffField / modulus): non-prime (and non-integer) fields. - non-finite
 *  input: a missing alpha weight produced all-NaN filtrations; a NaN
 *  coordinate silently became an isolated vertex (or dropped the point). -
 *  k-fold cover on the Explorer's bundled sphere at k >= 4 (oracle: the exact
 *  brute-force enumeration of the C++ archive/cpp:test/native/test_kfold.cpp,
 *  now on the branch archive/cpp; counts recorded from it, and its outcome
 *  pinned in rust/tda-core/tests/fixtures/kfold/cpp_builder.tsv). - the npm
 *  tarball must ship the license files the notice file points at.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as tda from '@topolab/tda-wasm';
import { module as engine } from '../dist/load.js';

const ROOT = join(dirname(fileURLToPath(import.meta.url)), '..');
await tda.load();

const cloud = (flat, d) => ({ coords: Float64Array.from(flat), d });
const tetra = cloud([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1], 3);
const coplanar = (() => {
  const flat = [];
  for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) flat.push(i, j, 0);
  return cloud(flat, 3);
})();

// ---------------------------------------------------------------------------
// C++ exception messages
// ---------------------------------------------------------------------------

test('a C++ exception reaches the caller with its own message, not "undefined"', () => {
  // Coplanar cloud: the C++ builder throws std::invalid_argument about the
  // affine rank; the wrapper has no pre-check for it.
  assert.throws(() => tda.kFoldCoverComplex(coplanar, { k: 1 }), {
    name: 'RangeError',
    message: 'kfold_cover_complex_3d: input must have full 3D affine rank (got rank 2); the order-k Delaunay mosaic is implemented for 3D only',
  });
  // Weights beyond the range of the power-sphere arithmetic: until
  // 2026-10-17 the alpha builder refused them ("6 filtration value(s) are
  // NaN"); since the power sphere's accuracy contract (report 33) their
  // values are computed (+-Infinity beyond the double range). (A negative
  // weight, the 0.2 example, is refused by the TypeScript check, before the
  // engine.)
  const six = cloud([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1, 0.3, 0.6, 0.2], 3);
  const huge = tda.alphaComplex(six, { weights: [1.7e308, 0, 1.7e308, 0, 1.7e308, 0] }).filtrations;
  assert.ok(huge.every((v) => !Number.isNaN(v)));
  assert.throws(() => tda.alphaComplex(tetra, { weights: [-0.1, 0, 0, 0] }), { name: 'RangeError', message: 'weights[0] must be finite and non-negative, got -0.1' });
});

test('the module throws the refusal itself: the engine\'s message, as a RangeError or an Error', () => {
  // The Emscripten module (until 2026-10-16) threw C++ exceptions that the
  // loader read with getExceptionMessage; without that helper they were the
  // 0.2 "undefined" messages. The wasm-bindgen module throws the final error
  // object itself, so even a raw call, outside the loader's call(), carries
  // the class and the message.
  const m = engine();
  assert.strictEqual(m.getExceptionMessage, undefined);
  const coords = Float64Array.from(coplanar.coords);
  assert.throws(() => m.kFoldCoverComplexFlat(coords, 1, 0, 3), {
    name: 'RangeError',
    message: 'kfold_cover_complex_3d: input must have full 3D affine rank (got rank 2); the order-k Delaunay mosaic is implemented for 3D only',
  });
  assert.throws(() => m.mapperFlat(Float64Array.of(0), 1, Float64Array.of(0), 0, 0.2, 1), (e) =>
    e.constructor === Error && e.message === 'input too large: mapper: a cover of 0.000000 intervals does not fit in memory');
  assert.throws(() => tda.kFoldCoverComplex(coplanar, { k: 1 }), { name: 'RangeError', message: /full 3D affine rank/ });
});

// ---------------------------------------------------------------------------
// Coefficient fields
// ---------------------------------------------------------------------------

const edge = tda.flatten([
  { vertices: [0], filtration: 0 },
  { vertices: [1], filtration: 0 },
  { vertices: [0, 1], filtration: 1 },
]);

test('a non-prime or non-integer coefficient field is rejected with the reason', () => {
  const three = cloud([0, 0, 1, 0, 0, 1], 2);
  // Betti numbers are read off a diagram now, so the field reaches them
  // through persistence() (0.2 computeBettiNumbers / computeBettiCurve took it).
  const calls = (coeff) => [
    () => tda.persistence(edge, { coeff }),
    () => tda.cubicalPersistence({ values: Float64Array.of(0, 1, 1, 2), shape: [2, 2] }, { coeff }),
    () => tda.cubicalPersistence({ values: Float64Array.of(0, 1, 1, 2, 3, 1, 0, 2), shape: [2, 2, 2] }, { coeff }),
    () => tda.ripsPersistence(three, { coeff }),
    // The representatives take the same fields (the vendored Ripser they
    // replaced kept a byte-sized field, [2, 251]).
    () => tda.ripsPersistence(three, { coeff, representatives: true }),
  ];
  for (const bad of [0, 1, 4, 6, 9, -3, 2.5, 2.9, NaN, Infinity, 2147483649, 2147483659 /* > 2^31 - 1 */]) {
    for (const call of calls(bad)) {
      assert.throws(call, { name: 'RangeError', message: `coeff must be a prime from 2 to 2147483647, got ${bad}` }, `coeff=${String(bad)} must be rejected`);
    }
  }
  for (const call of calls('3')) assert.throws(call, { name: 'TypeError', message: 'coeff must be a number, got string 3' });
  const reps = tda.ripsPersistence(three, { coeff: 257, representatives: true });
  assert.equal(reps.pairs.reduce((n, p) => n + p.length / 2, 0), 3);
  // valid primes still reach the engine, up to 2^31 - 1 (46349 was refused by 0.2)
  for (const p of [2, 3, 5, 7, 46349, 2147483647]) {
    const D = tda.persistence(edge, { coeff: p });
    assert.strictEqual(D.coeff, p);
    assert.deepStrictEqual(Array.from(D.pairs[0]), [0, 1, 0, Infinity], 'one finite and one essential pair');
    for (const call of calls(p)) call();
  }
});

// ---------------------------------------------------------------------------
// Non-finite input
// ---------------------------------------------------------------------------

test('weighted alpha: a missing or non-finite weight or coordinate is rejected, naming it', () => {
  assert.throws(() => tda.alphaComplex(tetra, { weights: [0, 0, 0] }), { name: 'RangeError', message: 'weights must have one weight per point (4), got length 3' });
  // A hole in the array is refused, never read as a weight.
  // eslint-disable-next-line no-sparse-arrays
  assert.throws(() => tda.alphaComplex(tetra, { weights: [0, , 0, 0] }), { name: 'TypeError', message: 'weights[1] must be a number, got undefined' });
  assert.throws(() => tda.alphaComplex(tetra, { weights: [0, NaN, 0, 0] }), { name: 'RangeError', message: 'weights[1] must be finite and non-negative, got NaN' });
  assert.throws(() => tda.alphaComplex(tetra, { weights: [0, 0, 0, Infinity] }), { name: 'RangeError', message: 'weights[3] must be finite and non-negative, got Infinity' });
  assert.throws(() => tda.alphaComplex(cloud([0, 0, 0, 1, 0, 0, 0, 1, 0, NaN, 0, 1], 3)), { name: 'RangeError', message: 'points.coords[9] must be finite, got NaN' });
  // the honest spelling of "unweighted" (no weights) still works and is fully finite
  for (const ok of [tda.alphaComplex(tetra), tda.alphaComplex(tetra, { weights: [0, 0, 0, 0] })]) {
    assert.strictEqual(ok.filtrations.length, 15);
    assert.ok(ok.filtrations.every((f) => Number.isFinite(f)));
  }
});

test('point-cloud builders reject NaN/Infinity coordinates instead of dropping the point', () => {
  const nan3 = cloud([0, 0, 0, 1, 0, 0, 0, 1, 0, NaN, 0, 1], 3);
  const inf3 = cloud([0, 0, 0, 1, 0, 0, 0, 1, 0, Infinity, 0, 1], 3);
  const msg = { name: 'RangeError', message: 'points.coords[9] must be finite, got NaN' };
  assert.throws(() => tda.ripsComplex(nan3, { maxEdgeLength: 2 }), msg);
  assert.throws(() => tda.ripsComplex(inf3, { maxEdgeLength: 2 }), { name: 'RangeError', message: 'points.coords[9] must be finite, got Infinity' });
  assert.throws(() => tda.cechComplex(nan3, { maxRadius: 2 }), msg);
  assert.throws(() => tda.kFoldCoverComplex(cloud([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, NaN, 0, 0], 3), { k: 1 }), { name: 'RangeError', message: /points\.coords\[12\]/ });
  assert.throws(() => tda.witnessComplex(cloud([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, NaN, 0, 0, 2, 2, 2], 3), { landmarks: 3, maxSquaredRelaxation: 4 }), { name: 'RangeError', message: /points\.coords\[12\]/ });
  assert.throws(() => tda.ripsPersistence(nan3), msg);
});

test('distance matrices reject NaN but keep Infinity as "no edge"', () => {
  const nan = { distances: Float64Array.of(0, NaN, NaN, 0) };
  assert.throws(() => tda.ripsComplex(nan, { maxEdgeLength: 2 }), { name: 'RangeError', message: 'points.distances[1] must not be NaN' });
  assert.throws(() => tda.ripsPersistence(nan), { name: 'RangeError', message: 'points.distances[1] must not be NaN' });
  const disconnected = tda.ripsComplex({ distances: Float64Array.of(0, Infinity, Infinity, 0) }, { maxEdgeLength: 5 });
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
  // signs on the input points). Exact subset lifts now resolve every
  // level here without enumeration (report 36).
  // before: k=4 [4010,true], k=5 [4984,true].
  const want = { 1: [590, false], 2: [1754, false], 3: [2894, false], 4: [4010, false], 5: [4984, false] };
  for (const [k, [count, fallback]] of Object.entries(want)) {
    const r = tda.kFoldCoverComplex(cloud(pts, 3), { k: Number(k), maxSquaredRadius: 0.25, maxSimplexDim: 2 });
    assert.strictEqual(r.filtrations.length, count, `k=${k} simplex count`);
    assert.strictEqual(r.diagnostics.usedExactFallback, fallback, `k=${k} usedExactFallback`);
    assert.strictEqual(r.diagnostics.intervalAnomalies, 0);
    assert.ok(r.filtrations.every((f) => Number.isFinite(f)));
  }
});

test('an exactly degenerate lattice is still refused, and the message says why', () => {
  // The class of this refusal is pinned in test/wrapper_error_paths.test.mjs.
  const grid = [];
  for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) for (let l = 0; l < 5; l++) grid.push(i, j, l);
  assert.throws(
    () => tda.kFoldCoverComplex(cloud(grid, 3), { k: 2 }),
    (e) => e instanceof Error && /degenerate input/.test(e.message) && /exactly cospherical/.test(e.message) && /perturb the points/.test(e.message)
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
  // Nothing is vendored since the Geogram PSM was removed (2026-10-15; the
  // vendored Ripser went on 2026-10-05), so no licence file under
  // third_party/ is referenced, and any that were would have to be packed.
  const missing = referenced.filter((p) => !files.includes(p));
  assert.deepStrictEqual(missing, [], `referenced but not packed: ${missing.join(', ')}`);
  assert.ok(!files.some((p) => p.startsWith('third_party/')), 'nothing under third_party/ is packed');
  // The notices the shipped code needs travel in that file: Inria's for the
  // conventions of the regular triangulations, ported from Geogram (BSD-3),
  // GUDHI's MIT notice for the port in rust/tda-core/src/geometry/sampling.rs
  // (compiled into the binary, like the rest of the Rust core), LEMON's
  // BSL-1.0 for the network simplex pivot of the Rust core.
  assert.match(notice, /Copyright \(c\) 2000-2022 Inria/);
  assert.match(notice, /Neither the name of the ALICE Project-Team/);
  assert.match(notice, /Copyright \(c\) 2014-2019 The GUDHI developers\./);
  assert.match(notice, /Boost Software License, Version 1\.0/);
  // The ported file itself carries GUDHI's notice, and the packed notice file
  // names it.
  assert.match(notice, /rust\/tda-core\/src\/geometry\/sampling\.rs/);
  const sampling = readFileSync(join(ROOT, 'rust/tda-core/src/geometry/sampling.rs'), 'utf8');
  assert.match(sampling, /Copyright \(c\) 2014-2019 The GUDHI developers\./);
  assert.match(sampling, /Copyright \(C\) 2016 Inria/);
});
