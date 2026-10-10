/**
 * Issue #21: with a global `module` binding (Vitest's module runner, CommonJS
 * wrappers, some bundler shims), every call that reached Geogram's
 * GEO::initialize() threw "Cannot read properties of undefined (reading
 * 'module')". The vendored Geogram ran an EM_ASM block there that tested
 * `this.module`, and `this` is undefined in the ES module the build emits.
 * The block was written to mount the host's working directory and root
 * directory (NODEFS) into the module's file system. It is removed
 * (third_party/geogram_delaunay/README.md, "Local patches").
 *
 * GEO::initialize() runs once per module instance, on the instance's first
 * call into Geogram, and every engine has its own module instance. So each
 * case below sets the global, creates and initializes a fresh engine, makes
 * the entry point under test that engine's first call, and requires the
 * result of the same call on an engine made without the global. Each case
 * restores globalThis.module.
 *
 * The cases are the public entry points that reach GEO::initialize()
 * (src/geom/regular_triangulation.hpp and src/geom/kfold_cover.hpp): weighted
 * alpha on 3D and on planar input (Geogram's "BPOW" and "BPOW2d"),
 * Delaunay–Čech in 3D and 2D, the Čech pipeline and handle (Delaunay–Čech in
 * dimensions 1 to 3) and the k-fold cover. The planar coupled alpha complex
 * does not reach Geogram; its case builds it and then the weighted alpha
 * complex of its points with weight 0, the comparison
 * test/coupled_alpha.test.mjs makes.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

const GLOBALS = [
  ['an empty object', () => ({})],
  ['a CommonJS-style { exports: {} }', () => ({ exports: {} })]
];

/** Deterministic coordinates in [-1, 1) (64-bit LCG, as test/kfold.test.mjs). */
function cloud(n, dim, seed) {
  let s = BigInt(seed);
  const out = [];
  for (let i = 0; i < n * dim; i++) {
    s = (s * 6364136223846793005n + 1442695040888963407n) & ((1n << 64n) - 1n);
    out.push((Number(s >> 11n) / Number(1n << 53n)) * 2 - 1);
  }
  return out;
}

const cloud3 = cloud(16, 3, 2101);
const cloud2 = cloud(16, 2, 2102);
const kfoldCloud = cloud(12, 3, 2103);
/** [x, y, z, w] per point, three weights. */
const weighted3 = Float64Array.from(
  { length: 16 * 4 },
  (_, j) => (j % 4 === 3 ? 0.01 * ((j >> 2) % 3) : cloud3[3 * (j >> 2) + (j % 4)])
);
/** The four planar points of the issue's reproduction (weight 0). */
const square = new Float64Array([0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 0]);
const coupledPoints = [-0.91, 0.13, -0.41, -0.83, 0.37, -0.69, 1.07, 0.19, 0.21, 0.94, -0.23, 0.22];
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

function handleDigest(handle) {
  try {
    return plain({
      numSimplices: handle.numSimplices,
      simplices: handle.simplices(),
      pairs: handle.persistence(),
      extras: handle.extras
    });
  } finally {
    handle.dispose();
  }
}

const withSimplices = { withSimplices: true };

const CASES = [
  ['computeWeightedAlphaPipeline, 3D (BPOW)',
    (api) => plain(api.computeWeightedAlphaPipeline(weighted3, undefined, 2, withSimplices))],
  ['computeWeightedAlphaPipeline, the issue\'s four planar points (BPOW2d)',
    (api) => plain(api.computeWeightedAlphaPipeline(square))],
  ['computeWeightedAlphaComplex, 3D',
    (api) => plain(api.computeWeightedAlphaComplex(weighted3))],
  ['buildWeightedAlphaComplexHandle, 3D',
    (api) => handleDigest(api.buildWeightedAlphaComplexHandle(weighted3))],
  ['computeDelaunayCechPipeline, 3D',
    (api) => plain(api.computeDelaunayCechPipeline(cloud3, 3, 10, 3, 2, withSimplices))],
  ['computeDelaunayCechComplex, 2D',
    (api) => plain(api.computeDelaunayCechComplex(cloud2, 2, 10))],
  ['buildDelaunayCechComplexHandle, 3D',
    (api) => handleDigest(api.buildDelaunayCechComplexHandle(cloud3, 3, 10))],
  ['computeCechPipeline, 3D (through Delaunay–Čech)',
    (api) => plain(api.computeCechPipeline(cloud3, 3, 10, 3, 2, withSimplices))],
  ['buildCechComplexHandle, 2D (through Delaunay–Čech)',
    (api) => handleDigest(api.buildCechComplexHandle(cloud2, 2, 10))],
  ['computeKFoldCoverComplex, k = 2',
    (api) => plain(api.computeKFoldCoverComplex(kfoldCloud, 2))],
  ['computeKFoldCoverPipeline, k = 1',
    (api) => plain(api.computeKFoldCoverPipeline(kfoldCloud, 1, undefined, 3, 2, withSimplices))],
  ['buildKFoldCoverComplexHandle, k = 2',
    (api) => handleDigest(api.buildKFoldCoverComplexHandle(kfoldCloud, 2))],
  ['computeCoupledAlphaComplex2D, then the weighted alpha complex of its points',
    (api) => plain({
      coupled: api.computeCoupledAlphaComplex2D(coupledPoints, coupledColors),
      alpha: api.computeWeightedAlphaComplex(Float64Array.from(
        { length: 6 * 4 }, (_, j) => (j % 4 < 2 ? coupledPoints[2 * (j >> 2) + (j % 4)] : 0)
      ))
    })]
];

async function freshEngine() {
  const api = new GudhiPersistentCohomology();
  await api.initialize();
  return api;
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

// The results without the global, each from its own engine.
const expected = [];
for (const [, run] of CASES) expected.push(run(await freshEngine()));

for (const [what, make] of GLOBALS) {
  for (const [i, [name, run]] of CASES.entries()) {
    test(`with globalThis.module set to ${what}: ${name}`, async () => {
      const got = await withGlobalModule(make(), async () => run(await freshEngine()));
      assert.equal(typeof globalThis.module, 'undefined', 'globalThis.module is restored');
      assert.deepEqual(got, expected[i]);
    });
  }
}

/** Pairs and filtration values in a digest, at any depth. */
function values(digest) {
  if (!digest || typeof digest !== 'object') return 0;
  return Object.entries(digest).reduce(
    (n, [k, v]) => n + ((k === 'pairs' || k === 'filtrations') && Array.isArray(v) ? v.length : values(v)),
    0
  );
}

test('the results compared are not empty; the issue\'s reproduction gives its five pairs', () => {
  for (const [i, [name]] of CASES.entries()) assert.ok(values(expected[i]) > 0, name);
  assert.equal(expected[1].pairs.length / 3, 5);
});

test('the built glue neither mounts NODEFS nor reads this.module', () => {
  const glue = readFileSync(new URL('../dist/persistent_cohomology.mjs', import.meta.url), 'utf8');
  assert.doesNotMatch(glue, /FS\.mount\(\s*NODEFS/);
  assert.doesNotMatch(glue, /\bthis\.module\b/);
  const wasm = readFileSync(new URL('../dist/persistent_cohomology.wasm', import.meta.url)).toString('latin1');
  assert.ok(!wasm.includes('this.module'), 'the .wasm carries no EM_ASM text that reads this.module');
});
