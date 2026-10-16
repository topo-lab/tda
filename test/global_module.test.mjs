/**
 * Issue #21: with a global `module` binding (Vitest's module runner, CommonJS
 * wrappers, some bundler shims), every call that reached Geogram's
 * GEO::initialize() threw "Cannot read properties of undefined (reading
 * 'module')". The vendored Geogram ran an EM_ASM block there that tested
 * `this.module`, and `this` is undefined in the ES module the build emits.
 * The block was written to mount the host's working directory and root
 * directory (NODEFS) into the module's file system. It was removed, and since
 * 2026-10-15 Geogram is not compiled into the module at all (the regular
 * triangulations and exact predicates are the Rust core's); the cases stay
 * as a regression test of the entry points under a global `module`.
 *
 * Each case below unloads, sets the global, loads, makes the entry point
 * under test the new instance's first call, and requires the result of the
 * same call on an instance loaded without the global. Each case restores
 * globalThis.module.
 *
 * The cases are the public entry points that reached GEO::initialize()
 * (through archive/cpp:test/native/regular_triangulation.hpp and
 * archive/cpp:test/native/kfold_cover.hpp), the 13 of the 0.2 test (issue
 * #21) under their 0.3 names: weighted alpha on 3D and on planar input
 * (Geogram's "BPOW" and "BPOW2d" then), Delaunay–Čech in 3D and 2D,
 * cechPersistence (Delaunay–Čech in dimensions 1 to 3) and the k-fold cover.
 * 0.2's complex handles are persistence() of the builder's complex in 0.3.
 * The planar coupled alpha complex never reached Geogram; its case builds it
 * and then the weighted alpha complex of its points with weight 0, the
 * comparison test/coupled_alpha.test.mjs makes.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';

import * as tda from '@topolab/tda-wasm';

const GLOBALS = [
  ['an empty object', () => ({})],
  ['a CommonJS-style { exports: {} }', () => ({ exports: {} })]
];

/** Deterministic coordinates in [-1, 1) (64-bit LCG, as test/kfold.test.mjs). */
function cloud(n, d, seed) {
  let s = BigInt(seed);
  const coords = new Float64Array(n * d);
  for (let i = 0; i < n * d; i++) {
    s = (s * 6364136223846793005n + 1442695040888963407n) & ((1n << 64n) - 1n);
    coords[i] = (Number(s >> 11n) / Number(1n << 53n)) * 2 - 1;
  }
  return { coords, d };
}

const cloud3 = cloud(16, 3, 2101);
const cloud2 = cloud(16, 2, 2102);
const kfoldCloud = cloud(12, 3, 2103);
/** Three weights. */
const weights3 = Array.from({ length: 16 }, (_, i) => 0.01 * (i % 3));
/** The four planar points of the issue's reproduction (weight 0). */
const square = tda.pointCloud([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0]]);
const coupledPoints = tda.pointCloud([[-0.91, 0.13], [-0.41, -0.83], [0.37, -0.69], [1.07, 0.19], [0.21, 0.94], [-0.23, 0.22]]);
const coupledColors = [0, 1, 0, 1, 0, 1];

/** Typed arrays to plain arrays, recursively, for deepEqual. */
function plain(value) {
  if (ArrayBuffer.isView(value)) return Array.from(value);
  if (Array.isArray(value)) return value.map(plain);
  if (value && typeof value === 'object') {
    return Object.fromEntries(Object.entries(value).map(([k, v]) => [k, plain(v)]));
  }
  return value;
}

/** What 0.2's handle gave (its simplices and its pairs), from the builder's complex. */
function complexAndPersistence(complex) {
  return plain({ complex, diagram: tda.persistence(complex) });
}

const CASES = [
  ['alphaPersistence with { complex: true }, 3D (BPOW; 0.2 computeWeightedAlphaPipeline)',
    () => plain(tda.alphaPersistence(cloud3, { weights: weights3, complex: true }))],
  ['alphaPersistence, the issue\'s four planar points (BPOW2d; 0.2 computeWeightedAlphaPipeline)',
    () => plain(tda.alphaPersistence(square))],
  ['alphaComplex, 3D (0.2 computeWeightedAlphaComplex)',
    () => plain(tda.alphaComplex(cloud3, { weights: weights3 }))],
  ['persistence of alphaComplex, 3D (0.2 buildWeightedAlphaComplexHandle)',
    () => complexAndPersistence(tda.alphaComplex(cloud3, { weights: weights3 }))],
  ['cechPersistence with { complex: true }, 3D, through Delaunay–Čech (0.2 computeDelaunayCechPipeline)',
    () => plain(tda.cechPersistence(cloud3, { maxRadius: 10, maxSimplexDim: 3, complex: true }))],
  ['delaunayCechComplex, 2D (0.2 computeDelaunayCechComplex)',
    () => plain(tda.delaunayCechComplex(cloud2, { maxRadius: 10 }))],
  ['persistence of delaunayCechComplex, 3D (0.2 buildDelaunayCechComplexHandle)',
    () => complexAndPersistence(tda.delaunayCechComplex(cloud3, { maxRadius: 10 }))],
  ['cechPersistence with { complex: true, coeff: 3 }, 3D, through Delaunay–Čech (0.2 computeCechPipeline)',
    () => plain(tda.cechPersistence(cloud3, { maxRadius: 10, maxSimplexDim: 3, coeff: 3, complex: true }))],
  ['cechPersistence, 2D, through Delaunay–Čech (0.2 buildCechComplexHandle)',
    () => plain(tda.cechPersistence(cloud2, { maxRadius: 10, complex: true }))],
  ['kFoldCoverComplex, k = 2 (0.2 computeKFoldCoverComplex)',
    () => plain(tda.kFoldCoverComplex(kfoldCloud, { k: 2 }))],
  ['kFoldCoverPersistence with { complex: true }, k = 1 (0.2 computeKFoldCoverPipeline)',
    () => plain(tda.kFoldCoverPersistence(kfoldCloud, { k: 1, complex: true }))],
  ['persistence of kFoldCoverComplex, k = 2 (0.2 buildKFoldCoverComplexHandle)',
    () => complexAndPersistence(tda.kFoldCoverComplex(kfoldCloud, { k: 2 }))],
  ['coupledAlphaComplex, then the weighted alpha complex of its points (0.2 computeCoupledAlphaComplex2D)',
    () => plain({
      coupled: tda.coupledAlphaComplex(coupledPoints, { colors: coupledColors }),
      alpha: tda.alphaComplex({
        coords: Float64Array.from({ length: 6 * 3 }, (_, j) => (j % 3 < 2 ? coupledPoints.coords[2 * Math.floor(j / 3) + (j % 3)] : 0)),
        d: 3
      })
    })]
];

// Compiled once; every load() of it instantiates a new module.
const compiled = await WebAssembly.compile(readFileSync(fileURLToPath(import.meta.resolve('@topolab/tda-wasm/tda.wasm'))));

/** A new module instance, on which nothing has been called. */
async function freshModule() {
  tda.unload();
  await tda.load(compiled);
}

/** Run `fn` with globalThis.module set to `value`, then restore it. */
async function withGlobalModule(value, fn) {
  const saved = Object.getOwnPropertyDescriptor(globalThis, 'module');
  globalThis.module = value;
  try {
    return await fn();
  } finally {
    if (saved) Object.defineProperty(globalThis, 'module', saved);
    else delete globalThis.module;
  }
}

assert.equal(typeof globalThis.module, 'undefined', 'the test runner itself defines no global module');

// The results without the global, each from a new module instance.
const expected = [];
for (const [, run] of CASES) {
  await freshModule();
  expected.push(run());
}

for (const [what, make] of GLOBALS) {
  for (const [i, [name, run]] of CASES.entries()) {
    test(`with globalThis.module set to ${what}: ${name}`, async () => {
      const got = await withGlobalModule(make(), async () => {
        await freshModule();
        return run();
      });
      assert.equal(typeof globalThis.module, 'undefined', 'globalThis.module is restored');
      assert.deepEqual(got, expected[i]);
    });
  }
}

/** Pairs and filtration values in a digest, at any depth. */
function values(digest) {
  if (!digest || typeof digest !== 'object') return 0;
  return Object.entries(digest).reduce(
    (n, [k, v]) => n + (k === 'filtrations' && Array.isArray(v) ? v.length : k === 'pairs' && Array.isArray(v) ? v.flat().length : values(v)),
    0
  );
}

test('the results compared are not empty; the issue\'s reproduction gives its five pairs', () => {
  for (const [i, [name]] of CASES.entries()) assert.ok(values(expected[i]) > 0, name);
  assert.equal(expected[1].pairs.reduce((n, p) => n + p.length / 2, 0), 5);
});

test('the built glue neither mounts NODEFS nor reads this.module', () => {
  // The wasm-bindgen glue since 2026-10-16 (the Emscripten glue, dist/tda.mjs,
  // before): neither has a file system, and neither may read this.module.
  const glue = readFileSync(new URL('../dist/pkg/tda_wasm.js', import.meta.url), 'utf8');
  assert.doesNotMatch(glue, /FS\.mount\(\s*NODEFS/);
  assert.doesNotMatch(glue, /\bthis\.module\b/);
  const wasm = readFileSync(new URL('../dist/tda.wasm', import.meta.url)).toString('latin1');
  assert.ok(!wasm.includes('this.module'), 'the .wasm carries no EM_ASM text that reads this.module');
});
