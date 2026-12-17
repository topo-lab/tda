/**
 * Wrapper regressions: refused input carries the engine's error class and
 * message; coefficient fields must be prime integers; coordinates and weights
 * must be finite. The order-k mosaic is checked on the bundled sphere at every k
 * against counts in rust/tda-core/tests/fixtures/kfold/recorded_builder.tsv.
 * The npm tarball must ship the licence files named by its notices.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as tda from '@topolab/tda';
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

// ---- Engine error messages ----

test('a C++ exception reaches the caller with its own message, not "undefined"', () => {
  // Coplanar cloud: the builder refuses the affine rank; the wrapper has
  // no pre-check for it. The message names the API function, not the Rust
  // routine.
  assert.throws(() => tda.orderKDelaunayMosaic(coplanar, { k: 1 }), {
    name: 'RangeError',
    message: 'orderKDelaunayMosaic: input must have full 3D affine rank (got rank 2); the order-k Delaunay mosaic is implemented for 3D only',
  });
  assert.throws(() => tda.orderKDelaunayMosaicPersistence(coplanar, { k: 1 }), {
    name: 'RangeError',
    message: 'orderKDelaunayMosaicPersistence: input must have full 3D affine rank (got rank 2); the order-k Delaunay mosaic is implemented for 3D only',
  });
  // An overflowing power radius is refused in the engine. A negative
  // weight is refused by the TypeScript check before reaching the engine.
  const six = cloud([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1, 0.3, 0.6, 0.2], 3);
  assert.throws(() => tda.alphaComplex(six, { weights: [1.7e308, 0, 1.7e308, 0, 1.7e308, 0] }),
    { name: 'RangeError', message: 'a squared radius overflows double precision; rescale the points' });
  assert.throws(() => tda.alphaComplex(tetra, { weights: [-0.1, 0, 0, 0] }), { name: 'RangeError', message: 'weights[0] must be finite and non-negative, got -0.1' });
});

test('the module throws the refusal itself: the engine\'s message, as a RangeError, a size limit included', () => {
  // The wasm-bindgen module throws the final error object itself, so even a raw call, outside the loader's call(), carries
  // the class and the message (the routine's name, which the public functions replace by theirs).
  const m = engine();
  assert.strictEqual(m.getExceptionMessage, undefined);
  const coords = Float64Array.from(coplanar.coords);
  assert.throws(() => m.orderKDelaunayMosaicFlat(coords, 1, 0, 3), {
    name: 'RangeError',
    message: 'order_k_delaunay_mosaic_3d: input must have full 3D affine rank (got rank 2); the order-k Delaunay mosaic is implemented for 3D only',
  });
  assert.throws(() => m.persistenceImageFlat(Float64Array.of(0, 1), 65536, 65536, false, 0, 1, 0, 1, 0.1, 1), (e) =>
    e.constructor === RangeError && e.message === 'input too large: 65536 x 65536 pixels exceed 134217728');
  assert.throws(() => tda.orderKDelaunayMosaic(coplanar, { k: 1 }), { name: 'RangeError', message: /full 3D affine rank/ });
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
  // Betti numbers are read off a diagram, so the field reaches them
  // through persistence().
  const calls = (coeff) => [
    () => tda.persistence(edge, { coeff }),
    () => tda.cubicalPersistence({ values: Float64Array.of(0, 1, 1, 2), shape: [2, 2] }, { coeff }),
    () => tda.cubicalPersistence({ values: Float64Array.of(0, 1, 1, 2, 3, 1, 0, 2), shape: [2, 2, 2] }, { coeff }),
    () => tda.ripsPersistence(three, { coeff }),
    // The representatives take the same fields.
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
  // Valid primes reach the engine, up to 2^31 - 1.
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
  // the plain spelling of "unweighted" (no weights) still works and is fully finite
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
  assert.throws(() => tda.orderKDelaunayMosaic(cloud([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, NaN, 0, 0], 3), { k: 1 }), { name: 'RangeError', message: /points\.coords\[12\]/ });
  assert.throws(() => tda.witnessComplex(cloud([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, NaN, 0, 0, 2, 2, 2], 3), { numLandmarks: 3, maxAlphaSquare: 4 }), { name: 'RangeError', message: /points\.coords\[12\]/ });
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
// order-k Delaunay mosaic on the bundled sphere
// ---------------------------------------------------------------------------

test('order-k Delaunay mosaic of the bundled sphere matches the exact oracle at every k', () => {
  const ds = JSON.parse(readFileSync(join(ROOT, 'test/fixtures/datasets/explorer_sphere_100.json'), 'utf8'));
  const pts = ds.points.flat();
  assert.strictEqual(pts.length, 300);
  // Counts recorded from order_k_delaunay_mosaic_3d_brute_force (exact in-sphere
  // signs on the input points). Exact subset lifts now resolve every
  // level here without enumeration.
  const want = { 1: [590, false], 2: [1754, false], 3: [2894, false], 4: [4010, false], 5: [4984, false] };
  for (const [k, [count, fallback]] of Object.entries(want)) {
    const r = tda.orderKDelaunayMosaic(cloud(pts, 3), { k: Number(k), maxSquaredRadius: 0.25, maxSimplexDim: 2 });
    assert.strictEqual(r.filtrations.length, count, `k=${k} simplex count`);
    assert.strictEqual(r.diagnostics.usedExactFallback, fallback, `k=${k} usedExactFallback`);
    assert.strictEqual(r.diagnostics.incompleteRhomboidIntervals, 0);
    assert.ok(r.filtrations.every((f) => Number.isFinite(f)));
  }
});

test('an exactly degenerate lattice is still refused, and the message says why', () => {
  // The class of this refusal is pinned in test/wrapper_error_paths.test.mjs.
  const grid = [];
  for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) for (let l = 0; l < 5; l++) grid.push(i, j, l);
  assert.throws(
    () => tda.orderKDelaunayMosaic(cloud(grid, 3), { k: 2 }),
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
  // Every licence file referenced under third_party/ must be packed.
  const missing = referenced.filter((p) => !files.includes(p));
  assert.deepStrictEqual(missing, [], `referenced but not packed: ${missing.join(', ')}`);
  assert.ok(!files.some((p) => p.startsWith('third_party/')), 'nothing under third_party/ is packed');
  // The notices the shipped code needs travel in that file: Inria's for the
  // conventions of the regular triangulations (Geogram, BSD-3),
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
