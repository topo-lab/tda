/**
 * Inputs below the documented size limits whose buffers outgrow what wasm32
 * can allocate end in one of the package's documented refusals, never in an
 * internal trap: a buffer that grows by doubling past 1 GiB has no wasm32
 * Layout, and that expansion is checked first (`TOO_LARGE` with
 * `capacityOverflow`); a complex over 2^25 simplices is refused while it is
 * built (`input too large:`).
 *
 * Checks:
 *  G1 cechComplex: a level of the nerve whose certificates outgrow 2 GiB
 *     (467 points in the plane up to dimension 3) is TOO_LARGE
 *  G2 cechComplex: the edges over 2^25 simplices (8192 points, maxSimplexDim
 *     1) are refused while they are listed, as the size limit
 *  G3 cechComplex: the top dimension keeps no certificate (no coface reads
 *     it), so 140 points up to dimension 2 fit in a 64 MiB module, with the
 *     same complex as in the full one
 *  G4 cubicalVineyard (over Z/2 and Z/3) and ripsVineyard: the decomposition's
 *     U outgrowing 2 GiB (two constant 1500 x 1500 images; two 300-point clouds)
 *     is TOO_LARGE, reported as building the boundary matrix
 *  G5 ellipsoidalCechComplex without maxRadius, or with one that a single
 *     point reaches from every ellipsoid: a nerve over 2^25 simplices is
 *     refused before any is solved (it had no limit)
 *  G6 ripsTypeEllipsoidComplex and ellipsoidalCechComplex of 12,000 points: every
 *     pair an edge, refused before the 72 million pairs are solved (their
 *     edge list outgrew 2 GiB and trapped)
 * After each refusal the next call works without load().
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { smallMemory } from './small-memory.mjs';
import * as tda from '../dist/index.js';

const bytes = await readFile(new URL('../dist/tda.wasm', import.meta.url));

/** `n` points in the unit square, the same on every platform. */
function cloud(n, d = 2) {
  let a = 1;
  const coords = new Float64Array(n * d);
  for (let i = 0; i < coords.length; i++) {
    a = (a * 48271) % 2147483647;
    coords[i] = a / 2147483647;
  }
  return { coords, d };
}

const tooLarge = (fn, phase) => (e) => {
  assert.ok(e instanceof RangeError, `${e.name}: ${e.message}`);
  assert.equal(e.code, 'TOO_LARGE', e.message);
  assert.equal(e.details.function, fn);
  assert.equal(e.details.phase, phase);
  assert.equal(e.details.capacityOverflow, true);
  assert.ok(e.details.requestedBytes > 2147483647);
  return true;
};

const sizeLimit = (message) => (e) => {
  assert.ok(e instanceof RangeError, `${e.name}: ${e.message}`);
  assert.equal(e.code, undefined);
  assert.equal(e.message, message);
  return true;
};

const stillWorks = () => assert.equal(tda.cechComplex(cloud(3), { maxRadius: 1 }).filtrations.length, 7);

test('G1 cechComplex: a nerve level whose certificates outgrow 2 GiB is TOO_LARGE, not a trap', async () => {
  await tda.load();
  assert.throws(() => tda.cechComplex(cloud(467), { maxRadius: Infinity, maxSimplexDim: 3 }), tooLarge('cechComplex', 'filtration'));
  stillWorks();
  tda.unload();
});

test('G2 cechComplex: edges over 2^25 simplices are refused while they are listed', async () => {
  await tda.load();
  assert.throws(() => tda.cechComplex(cloud(8192), { maxRadius: Infinity, maxSimplexDim: 1 }), sizeLimit(
    'input too large: the Čech complex would have more than 33554432 simplices (33554433 or more); lower the threshold or the simplex dimension'));
  stillWorks();
  tda.unload();
});

test('G3 cechComplex: the top dimension keeps no certificate, so 140 points to dimension 2 fit in 64 MiB', async () => {
  await tda.load();
  const full = tda.cechComplex(cloud(140), { maxRadius: Infinity, maxSimplexDim: 2 });
  tda.unload();
  await tda.load(await WebAssembly.compile(smallMemory(bytes)));
  try {
    const small = tda.cechComplex(cloud(140), { maxRadius: Infinity, maxSimplexDim: 2 });
    assert.equal(small.filtrations.length, 140 + 9730 + 447580);
    assert.deepEqual(small, full);
  } finally {
    tda.unload();
  }
});

test('G4 cubicalVineyard: U outgrowing 2 GiB is TOO_LARGE while building the boundary matrix', async () => {
  await tda.load();
  const side = 1500;
  const images = [0, 1].map((v) => ({ shape: [side, side], values: new Float64Array(side * side).fill(v) }));
  assert.throws(() => tda.cubicalVineyard(images), tooLarge('cubicalVineyard', 'boundary matrix'));
  stillWorks();
  tda.unload();
});

test('G4 cubicalVineyard (Z/3): U outgrowing 2 GiB is TOO_LARGE while building the boundary matrix', async () => {
  await tda.load();
  const side = 1500;
  const images = [0, 1].map((v) => ({ shape: [side, side], values: new Float64Array(side * side).fill(v) }));
  assert.throws(() => tda.cubicalVineyard(images, { coeff: 3 }), tooLarge('cubicalVineyard', 'boundary matrix'));
  stillWorks();
  tda.unload();
});

test('G4 ripsVineyard: U outgrowing 2 GiB is TOO_LARGE while building the boundary matrix', async () => {
  await tda.load();
  const n = 300;
  const frame = (s) => ({
    coords: Float64Array.from({ length: 2 * n }, (_, i) => (i % 2 ? Math.cos(Math.floor(i / 2) * 1.3 * s) : Math.sin(Math.floor(i / 2) * s))),
    d: 2
  });
  assert.throws(() => tda.ripsVineyard([frame(1), frame(1.01)], { maxDim: 1 }), tooLarge('ripsVineyard', 'boundary matrix'));
  stillWorks();
  tda.unload();
});

test('G5 ellipsoidalCechComplex without maxRadius, or with one every family reaches: a nerve over 2^25 simplices is refused at once', { timeout: 60000 }, async () => {
  await tda.load();
  const message = 'input too large: ellipsoidalCechComplex: more than 33554432 simplices; use a smaller maxRadius or maxSimplexDim';
  // Without maxRadius, and with one that a single point reaches from every
  // ellipsoid (the centroid, at a radius below 10 for points in the unit
  // square): every set of points is a simplex.
  for (const [n, maxSimplexDim, maxRadius] of [[30, 15, undefined], [100, 6, undefined], [30, 15, 10]]) {
    const opts = { neighbors: 5, axes: 2, maxSimplexDim, maxRadius };
    assert.throws(() => tda.ellipsoidalCechComplex(cloud(n), opts), sizeLimit(message));
    assert.throws(() => tda.ellipsoidalCechPersistence(cloud(n), opts),
      sizeLimit(message.replace('ellipsoidalCechComplex', 'ellipsoidalCechPersistence')));
  }
  // Below the limit the complex is every set of at most maxSimplexDim + 1 points.
  assert.equal(tda.ellipsoidalCechComplex(cloud(20), { neighbors: 5, axes: 2, maxSimplexDim: 3 }).filtrations.length, 20 + 190 + 1140 + 4845);
  tda.unload();
});

test('G6 the ellipsoid complexes: a 1-skeleton over the limit is refused before its pairs are solved', { timeout: 60000 }, async () => {
  await tda.load();
  const flag = 'input too large: the flag complex would have more than 33554432 simplices (33554433 or more); lower the threshold or the simplex dimension';
  const nerve = 'input too large: ellipsoidalCechComplex: more than 33554432 simplices; use a smaller maxRadius or maxSimplexDim';
  for (const cutoff of [{}, { maxEdgeLength: 100 }]) {
    assert.throws(() => tda.ripsTypeEllipsoidComplex(cloud(12000), { neighbors: 5, axes: 2, maxSimplexDim: 1, ...cutoff }), sizeLimit(flag));
  }
  assert.throws(() => tda.ripsTypeEllipsoidPersistence(cloud(12000), { neighbors: 5, axes: 2, maxSimplexDim: 1 }),
    (e) => e instanceof RangeError && e.message === flag);
  for (const cutoff of [{}, { maxRadius: 50 }]) {
    assert.throws(() => tda.ellipsoidalCechComplex(cloud(12000), { neighbors: 5, axes: 2, maxSimplexDim: 1, ...cutoff }), sizeLimit(nerve));
  }
  // Below the limit, every pair: 20 points to dimension 3 have every set of at most 4.
  assert.equal(tda.ripsTypeEllipsoidComplex(cloud(20), { neighbors: 5, axes: 2, maxSimplexDim: 3 }).filtrations.length, 20 + 190 + 1140 + 4845);
  tda.unload();
});
