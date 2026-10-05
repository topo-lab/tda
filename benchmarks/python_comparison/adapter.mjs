/**
 * The adapter: the ONLY file that names tda-wasm API calls.
 *
 * Each entry of OURS maps a benchmark implementation id (the public function
 * name, plus a `:variant` suffix where one function is measured two ways) to
 *
 *   api       the public function(s) the row covers (used by the coverage check)
 *   prepare   (build, input, params) -> zero-argument function to time. Inputs
 *             arrive as typed arrays from data/; everything converted here
 *             (plain arrays, Point3D[], Simplex[], ZigzagOperation[], ...)
 *             is converted outside the timer.
 *   result    how js_worker.mjs reads the returned value for the agreement
 *             check (outside the timer): one of the readers in js_worker.mjs.
 *
 * When a build renames, merges or removes methods, update this map (and the
 * matching ids in cases.py); js_worker.mjs, the Python side and the report do
 * not change. Entries for methods a build does not have are simply never set
 * up: cases.plan() keeps only the pairs whose functions the build exports, so
 * one adapter serves the feat/fast-alpha API, the engine-routing API and the
 * integrated typed-array API (integrate/engine-2026-10: every builder returns
 * typed arrays, the functions that take a complex take typed arrays, the
 * volume-optimal cycles and the Rips representatives come back as typed
 * arrays; see README.md). `publicFunctions` lists what the build exports, so a public
 * function that no row and no no-counterpart entry covers is reported as
 * NOT COVERED instead of being silently skipped.
 */
import { pathToFileURL } from 'node:url';
import { join } from 'node:path';
import { existsSync, readFileSync } from 'node:fs';

/** Load the build under test. `dist` holds persistent_cohomology.js; `rustCore` is optional. */
export async function loadBuild({ dist, rustCore, ladder }) {
  const mod = await import(pathToFileURL(join(dist, 'persistent_cohomology.js')).href);
  const g = new mod.GudhiPersistentCohomology();
  const t0 = performance.now();
  await g.initialize();
  const initMs = performance.now() - t0;
  let rc = null;
  let rcInitMs = null;
  if (rustCore && existsSync(rustCore)) {
    rc = await import(pathToFileURL(rustCore).href);
    const t1 = performance.now();
    await rc.initRustCore();
    rcInitMs = performance.now() - t1;
  }
  let ladderMod = null;
  if (ladder && existsSync(ladder)) ladderMod = await import(pathToFileURL(ladder).href);
  return { mod, g, rc, ladder: ladderMod, initMs, rcInitMs, features: new Set(buildFeatures(dist)) };
}

/**
 * Capabilities a method name does not show, read from the build's
 * declarations: `voc-flat` when the volume-optimal-cycle methods take a
 * typed-array complex (feat/witness-voc's `VolumeOptimalCycleInput`, or the
 * integrated API's `VolumeOptimalCycles`); `voc-typed-out` when they also
 * return typed arrays (the integrated API).
 */
function buildFeatures(dist) {
  const dts = readFileSync(join(dist, 'persistent_cohomology.d.ts'), 'utf8');
  const out = [];
  if (dts.includes('VolumeOptimalCycleInput') || dts.includes('VolumeOptimalCycles')) out.push('voc-flat');
  if (dts.includes('VolumeOptimalCycles')) out.push('voc-typed-out');
  return out;
}

/**
 * Every public function of the build, read from its declaration files
 * (TypeScript `private` is erased at runtime, so the prototype cannot say):
 * the public methods of GudhiPersistentCohomology in persistent_cohomology.d.ts
 * (the same 74 that scripts/gen-api-reference.mjs documents on feat/fast-alpha),
 * the function exports of the Rust core, and the exports of the ladder module.
 */
export function publicFunctions({ dist, rustCore, ladder }) {
  const dts = readFileSync(join(dist, 'persistent_cohomology.d.ts'), 'utf8');
  const start = dts.indexOf('export declare class GudhiPersistentCohomology');
  const body = dts.slice(start, dts.indexOf('\n}\n', start));
  const classMethods = [...new Set(
    [...body.matchAll(/^ {4}(?:async )?([A-Za-z_$][\w$]*)(?:<[^>]*>)?\(/gm)].map((m) => m[1])
  )];
  const exportsOf = (file, re) =>
    file && existsSync(file) ? [...new Set([...readFileSync(file, 'utf8').matchAll(re)].map((m) => m[1]))] : [];
  const rustDts = rustCore ? rustCore.replace(/\.js$/, '.d.ts') : null;
  const ladderDts = ladder ? ladder.replace(/\.js$/, '.d.ts') : null;
  return {
    classMethods,
    rustCore: exportsOf(rustDts, /^export declare function ([\w$]+)/gm),
    ladder: exportsOf(ladderDts, /^export (?:declare )?(?:function|class) ([\w$]+)/gm),
    features: buildFeatures(dist)
  };
}

// ---------------------------------------------------------------------------
// input helpers (outside the timer)
// ---------------------------------------------------------------------------
const arr = (t) => Array.from(t);
const point3D = (t) => {
  const out = [];
  for (let i = 0; i < t.length; i += 3) out.push({ x: t[i], y: t[i + 1], z: t[i + 2], weight: 0 });
  return out;
};
const pairsOf = (t) => {
  const out = [];
  for (let i = 0; i < t.length; i += 3) out.push({ dimension: t[i], birth: t[i + 1], death: t[i + 2] });
  return out;
};
const simplicesOf = (c) => {
  const out = [];
  for (let i = 0; i + 1 < c.offsets.length; i++) {
    const v = [];
    for (let j = c.offsets[i]; j < c.offsets[i + 1]; j++) v.push(c.vertices[j]);
    out.push({ vertices: v, filtration: c.filtrations[i] });
  }
  return out;
};
const flatComplexOf = (c) => ({ vertices: c.vertices, offsets: c.offsets, filtrations: c.filtrations });
/** ZigzagOperation[] exactly as createInsertOp / createRemoveOp build them. */
const zigzagOps = (z) => {
  const ops = [];
  let b = 0;
  for (let i = 0; i < z.filtration.length; i++) {
    const [type, cell, dim, nb] = [z.ops[4 * i], z.ops[4 * i + 1], z.ops[4 * i + 2], z.ops[4 * i + 3]];
    const boundary = Array.from(z.boundary.subarray(b, b + nb));
    b += nb;
    ops.push(type === 0
      ? { op_type: 0, cell_id: cell, boundary, dimension: dim, filtration: z.filtration[i] }
      : { op_type: 1, cell_id: cell, boundary: [], dimension: 0, filtration: z.filtration[i] });
  }
  return ops;
};
const range = (a, b) => Array.from({ length: b - a + 1 }, (_, i) => a + i);

// ---------------------------------------------------------------------------
// the map
// ---------------------------------------------------------------------------
const C = (b) => b.g;
/** The flat API (typed arrays in and out) is the build without computePersistenceFlat. */
const isFlat = (b) => typeof b.g.computePersistenceFlat !== 'function';
/** Point3D[] or, for the `:typed` rows, Float64Array [x, y, z, 0]*. */
const coords4 = (t) => {
  const out = new Float64Array((t.length / 3) * 4);
  for (let i = 0, j = 0; i < t.length; i += 3, j += 4) { out[j] = t[i]; out[j + 1] = t[i + 1]; out[j + 2] = t[i + 2]; }
  return out;
};
/** The flat API's object helper, for the rows whose callee still takes objects (VOC). */
const materializeOf = (b) => b.mod.materialize;
/** The VOC methods take a typed-array complex (feat/witness-voc, the integrated API). */
const vocFlat = (b) => b.features.has('voc-flat');
/**
 * The alpha complex as typed arrays: computeWeightedAlphaComplex itself on the
 * flat API, computeWeightedAlphaComplexFlat (`.flat`) on feat/witness-voc.
 */
const alphaFlat = (b, pts) => (isFlat(b) ? C(b).computeWeightedAlphaComplex(pts) : C(b).computeWeightedAlphaComplexFlat(pts));
const R = (b) => {
  if (!b.rc) throw new Error('Rust core not loaded (pass --rust-core)');
  return b.rc;
};

export const OURS = {
  // --- Rips (GUDHI simplex tree) -------------------------------------------
  computeRipsComplex: {
    prepare: (b, x, p) => { const pts = arr(x.points); return () => C(b).computeRipsComplex(pts, p.dim, p.thr, p.maxSimplexDim); },
    result: 'complexObjects'
  },
  'computeRipsComplex:typed': {
    api: ['computeRipsComplex'],
    prepare: (b, x, p) => () => C(b).computeRipsComplex(x.points, p.dim, p.thr, p.maxSimplexDim),
    result: 'complexObjects'
  },
  computeRipsComplexManual: {
    prepare: (b, x, p) => { const pts = arr(x.points); return () => C(b).computeRipsComplexManual(pts, p.dim, p.thr, p.maxSimplexDim); },
    result: 'complexObjects'
  },
  computeRipsComplexFlat: {
    prepare: (b, x, p) => () => C(b).computeRipsComplexFlat(x.points, p.dim, p.thr, p.maxSimplexDim),
    result: 'complexFlat'
  },
  buildRipsComplexHandle: {
    prepare: (b, x, p) => () => C(b).buildRipsComplexHandle(x.points, p.dim, p.thr, p.maxSimplexDim),
    result: 'handle'
  },
  computeRipsPipeline: {
    prepare: (b, x, p) => () => C(b).computeRipsPipeline(x.points, p.dim, p.thr, p.maxSimplexDim, p.coeff),
    result: 'pipeline'
  },
  computeRipsComplexPersistence: {
    prepare: (b, x, p) => { const pts = arr(x.points); return () => C(b).computeRipsComplexPersistence(pts, p.dim, p.thr, p.maxSimplexDim, p.coeff); },
    result: 'complexAndPersistence'
  },
  computeRipsComplexFromDistanceMatrix: {
    prepare: (b, x, p) => { const dm = arr(x.dm); return () => C(b).computeRipsComplexFromDistanceMatrix(dm, p.n, p.thr, p.maxSimplexDim); },
    result: 'complexObjects'
  },
  'computeRipsComplexFromDistanceMatrix:typed': {
    api: ['computeRipsComplexFromDistanceMatrix'],
    prepare: (b, x, p) => () => C(b).computeRipsComplexFromDistanceMatrix(x.dm, p.n, p.thr, p.maxSimplexDim),
    result: 'complexObjects'
  },
  computeRipsComplexFromDistanceMatrixManual: {
    prepare: (b, x, p) => { const dm = arr(x.dm); return () => C(b).computeRipsComplexFromDistanceMatrixManual(dm, p.n, p.thr, p.maxSimplexDim); },
    result: 'complexObjects'
  },

  // --- Ripser path and Rust core (no threshold argument: complete Rips) ----
  computeRipsPersistenceRipser: {
    prepare: (b, x, p) => { const pts = arr(x.points); return () => C(b).computeRipsPersistenceRipser(pts, p.dim, p.maxDim); },
    result: 'persistence'
  },
  computeRipsPersistenceRipserFromDistanceMatrix: {
    prepare: (b, x, p) => { const dm = arr(x.dm); return () => C(b).computeRipsPersistenceRipserFromDistanceMatrix(dm, p.n, p.maxDim); },
    result: 'persistence'
  },
  // threshold = Infinity is the method's own default (no threshold); it is
  // spelled out only because representativeDims comes after it.
  computeRipsPersistenceRipserWithRepresentatives: {
    prepare: (b, x, p) => {
      const pts = arr(x.points);
      const dims = range(1, p.maxDim);
      return () => C(b).computeRipsPersistenceRipserWithRepresentatives(pts, p.dim, p.maxDim, Infinity, p.coeff, dims);
    },
    result: 'persistenceWithRepresentatives'
  },
  computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix: {
    prepare: (b, x, p) => {
      const dm = arr(x.dm);
      const dims = range(1, p.maxDim);
      return () => C(b).computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix(dm, p.n, p.maxDim, Infinity, p.coeff, dims);
    },
    result: 'persistenceWithRepresentatives'
  },
  // Integrated API: the Rust core's representatives (feat/rust-representatives),
  // `{ kind, dimensions }`; the same dimensions as the Ripser rows above.
  computeRipsPersistenceWithRepresentatives: {
    prepare: (b, x, p) => {
      const pts = arr(x.points);
      const dimensions = range(1, p.maxDim);
      return () => C(b).computeRipsPersistenceWithRepresentatives(pts, p.dim, p.maxDim, Infinity, p.coeff, { kind: 'cycles', dimensions });
    },
    result: 'persistenceWithRepresentatives'
  },
  'computeRipsPersistenceWithRepresentatives:cocycles': {
    api: ['computeRipsPersistenceWithRepresentatives'],
    prepare: (b, x, p) => {
      const pts = arr(x.points);
      const dimensions = range(1, p.maxDim);
      return () => C(b).computeRipsPersistenceWithRepresentatives(pts, p.dim, p.maxDim, Infinity, p.coeff, { kind: 'cocycles', dimensions });
    },
    result: 'persistenceWithRepresentatives'
  },
  computeRipsPersistenceWithRepresentativesFromDistanceMatrix: {
    prepare: (b, x, p) => {
      const dm = arr(x.dm);
      const dimensions = range(1, p.maxDim);
      return () => C(b).computeRipsPersistenceWithRepresentativesFromDistanceMatrix(dm, p.n, p.maxDim, Infinity, p.coeff, { kind: 'cycles', dimensions });
    },
    result: 'persistenceWithRepresentatives'
  },
  'computeRipsPersistenceWithRepresentativesFromDistanceMatrix:cocycles': {
    api: ['computeRipsPersistenceWithRepresentativesFromDistanceMatrix'],
    prepare: (b, x, p) => {
      const dm = arr(x.dm);
      const dimensions = range(1, p.maxDim);
      return () => C(b).computeRipsPersistenceWithRepresentativesFromDistanceMatrix(dm, p.n, p.maxDim, Infinity, p.coeff, { kind: 'cocycles', dimensions });
    },
    result: 'persistenceWithRepresentatives'
  },
  computeRipsPersistence: {
    prepare: (b, x, p) => {
      const pts = arr(x.points);
      return p.thr === undefined
        ? () => C(b).computeRipsPersistence(pts, p.dim, p.maxDim)
        : () => C(b).computeRipsPersistence(pts, p.dim, p.maxDim, p.thr, p.coeff);
    },
    result: 'persistence'
  },
  'computeRipsPersistence:typed': {
    api: ['computeRipsPersistence'],
    prepare: (b, x, p) => (p.thr === undefined
      ? () => C(b).computeRipsPersistence(x.points, p.dim, p.maxDim)
      : () => C(b).computeRipsPersistence(x.points, p.dim, p.maxDim, p.thr, p.coeff)),
    result: 'persistence'
  },
  computeRipsPersistenceFromDistanceMatrix: {
    prepare: (b, x, p) => { const dm = arr(x.dm); return () => C(b).computeRipsPersistenceFromDistanceMatrix(dm, p.n, p.maxDim); },
    result: 'persistence'
  },
  'computeRipsPersistenceFromDistanceMatrix:typed': {
    api: ['computeRipsPersistenceFromDistanceMatrix'],
    prepare: (b, x, p) => () => C(b).computeRipsPersistenceFromDistanceMatrix(x.dm, p.n, p.maxDim),
    result: 'persistence'
  },
  // The routed build's replacements for computeRipsComplexPersistence and
  // computeAlphaComplexPersistence: the fused call with the complex copied out.
  'computeRipsPipeline:withSimplices': {
    api: ['computeRipsPipeline'],
    prepare: (b, x, p) => () => C(b).computeRipsPipeline(x.points, p.dim, p.thr, p.maxSimplexDim, p.coeff, { withSimplices: true }),
    result: 'pipelineWithSimplices'
  },
  'computeWeightedAlphaPipeline:withSimplices': {
    api: ['computeWeightedAlphaPipeline'],
    prepare: (b, x, p) => { const pts = point3D(x.points); return () => C(b).computeWeightedAlphaPipeline(pts, undefined, p.coeff, { withSimplices: true }); },
    result: 'pipelineWithSimplices'
  },
  rustRipsPersistence: {
    prepare: (b, x, p) => () => R(b).rustRipsPersistence(x.points, p.dim, { maxDim: p.maxDim, modulus: p.coeff }),
    result: 'flatPairs'
  },
  rustRipsPersistenceFromDistanceMatrix: {
    prepare: (b, x, p) => () => R(b).rustRipsPersistenceFromDistanceMatrix(x.dm, p.n, { maxDim: p.maxDim, modulus: p.coeff }),
    result: 'flatPairs'
  },

  // --- alpha ----------------------------------------------------------------
  computeWeightedAlphaComplex: {
    prepare: (b, x) => { const pts = point3D(x.points); return () => C(b).computeWeightedAlphaComplex(pts); },
    result: 'complexObjects'
  },
  'computeWeightedAlphaComplex:typed': {
    api: ['computeWeightedAlphaComplex'],
    prepare: (b, x) => { const pts = coords4(x.points); return () => C(b).computeWeightedAlphaComplex(pts); },
    result: 'complexObjects'
  },
  computeWeightedAlphaComplexFlat: {
    prepare: (b, x) => { const pts = point3D(x.points); return () => C(b).computeWeightedAlphaComplexFlat(pts); },
    result: 'complexFlat'
  },
  buildWeightedAlphaComplexHandle: {
    prepare: (b, x) => { const pts = point3D(x.points); return () => C(b).buildWeightedAlphaComplexHandle(pts); },
    result: 'handle'
  },
  computeWeightedAlphaPipeline: {
    prepare: (b, x, p) => { const pts = point3D(x.points); return () => C(b).computeWeightedAlphaPipeline(pts, undefined, p.coeff); },
    result: 'pipeline'
  },
  computeAlphaComplexPersistence: {
    prepare: (b, x, p) => { const pts = point3D(x.points); return () => C(b).computeAlphaComplexPersistence(pts, p.coeff); },
    result: 'complexAndPersistence'
  },

  // --- Cech -------------------------------------------------------------------
  computeCechComplex: {
    prepare: (b, x, p) => { const pts = arr(x.points); return () => C(b).computeCechComplex(pts, p.dim, p.maxRadius, p.maxSimplexDim); },
    result: 'complexObjects'
  },
  computeCechComplexFlat: {
    prepare: (b, x, p) => () => C(b).computeCechComplexFlat(x.points, p.dim, p.maxRadius, p.maxSimplexDim),
    result: 'complexFlat'
  },
  // Integrated API: computeCechComplex returns the typed arrays (its Flat twin
  // merged into it) and takes a Float64Array too.
  'computeCechComplex:typed': {
    api: ['computeCechComplex'],
    prepare: (b, x, p) => () => C(b).computeCechComplex(x.points, p.dim, p.maxRadius, p.maxSimplexDim),
    result: 'complexObjects'
  },
  computeDelaunayCechComplex: {
    prepare: (b, x, p) => { const pts = arr(x.points); return () => C(b).computeDelaunayCechComplex(pts, p.dim, p.maxRadius, p.maxSimplexDim); },
    result: 'complexObjects'
  },
  'computeDelaunayCechComplex:typed': {
    api: ['computeDelaunayCechComplex'],
    prepare: (b, x, p) => () => C(b).computeDelaunayCechComplex(x.points, p.dim, p.maxRadius, p.maxSimplexDim),
    result: 'complexObjects'
  },
  buildDelaunayCechComplexHandle: {
    prepare: (b, x, p) => () => C(b).buildDelaunayCechComplexHandle(x.points, p.dim, p.maxRadius, p.maxSimplexDim),
    result: 'handle'
  },
  computeDelaunayCechPipeline: {
    prepare: (b, x, p) => () => C(b).computeDelaunayCechPipeline(x.points, p.dim, p.maxRadius, p.maxSimplexDim, p.coeff),
    result: 'pipeline'
  },
  buildCechComplexHandle: {
    prepare: (b, x, p) => () => C(b).buildCechComplexHandle(x.points, p.dim, p.maxRadius, p.maxSimplexDim),
    result: 'handle'
  },
  computeCechPipeline: {
    prepare: (b, x, p) => () => C(b).computeCechPipeline(x.points, p.dim, p.maxRadius, p.maxSimplexDim, p.coeff),
    result: 'pipeline'
  },

  // --- witness ------------------------------------------------------------------
  computeEuclideanWitnessComplex: {
    prepare: (b, x, p) => {
      const pts = arr(x.points);
      return () => C(b).computeEuclideanWitnessComplex(pts, p.dim, p.landmarks, p.maxAlphaSquare, p.maxSimplexDim);
    },
    result: 'complexObjects'
  },
  // (from feat/witness-voc's run) the same method given the Float64Array, and
  // the same call with the object list built inside the timer: `.simplices`
  // on the builds that return objects or build them on first read,
  // materialize() of the typed arrays on the integrated API.
  'computeEuclideanWitnessComplex:typed': {
    api: ['computeEuclideanWitnessComplex'],
    prepare: (b, x, p) => () => C(b).computeEuclideanWitnessComplex(x.points, p.dim, p.landmarks, p.maxAlphaSquare, p.maxSimplexDim),
    result: 'complexObjects'
  },
  'computeEuclideanWitnessComplex:objects': {
    api: ['computeEuclideanWitnessComplex'],
    prepare: (b, x, p) => {
      const pts = arr(x.points);
      return () => {
        const r = C(b).computeEuclideanWitnessComplex(pts, p.dim, p.landmarks, p.maxAlphaSquare, p.maxSimplexDim);
        const objects = r.simplices ?? b.mod.materialize(r);
        if (objects.length < 0) throw new Error('unreachable');
        return r;
      };
    },
    result: 'complexObjects'
  },

  // --- persistence of a given complex, Betti numbers and curve -------------------
  computePersistence: {
    prepare: (b, x, p) => {
      if (isFlat(b)) { const f = flatComplexOf(x.complex); return () => C(b).computePersistence(f, p.coeff); }
      const s = simplicesOf(x.complex); return () => C(b).computePersistence(s, p.coeff);
    },
    result: 'persistence'
  },
  computePersistenceFlat: {
    prepare: (b, x, p) => { const f = flatComplexOf(x.complex); return () => C(b).computePersistenceFlat(f, p.coeff); },
    result: 'persistence'
  },
  computeBettiNumbers: {
    prepare: (b, x, p) => {
      if (isFlat(b)) { const f = flatComplexOf(x.complex); return () => C(b).computeBettiNumbers(f, p.value, p.coeff); }
      const s = simplicesOf(x.complex); return () => C(b).computeBettiNumbers(s, p.value, p.coeff);
    },
    result: 'betti'
  },
  computeBettiCurve: {
    prepare: (b, x, p) => {
      const grid = arr(x.grid);
      if (isFlat(b)) { const f = flatComplexOf(x.complex); return () => C(b).computeBettiCurve(f, grid, p.coeff); }
      const s = simplicesOf(x.complex);
      return () => C(b).computeBettiCurve(s, grid, p.coeff);
    },
    result: 'matrix'
  },

  // --- representations ------------------------------------------------------------
  computePersistenceLandscape: {
    prepare: (b, x, p) => {
      const pairs = pairsOf(x.diagram);
      const grid = arr(x.grid);
      return () => C(b).computePersistenceLandscape(pairs, p.level, grid);
    },
    result: 'vector'
  },
  computePersistenceImage: {
    prepare: (b, x, p) => {
      const pairs = pairsOf(x.diagram);
      const [bmin, bmax, pmin, pmax] = p.bounds;
      const bounds = { birthMin: bmin, birthMax: bmax, persMin: pmin, persMax: pmax };
      return () => C(b).computePersistenceImage(pairs, p.resolution, bounds, p.sigma, p.weightPower);
    },
    result: 'image'
  },

  // --- distances ---------------------------------------------------------------------
  computeBottleneckDistance: {
    prepare: (b, x) => { const A = pairsOf(x.a), B = pairsOf(x.b); return () => C(b).computeBottleneckDistance(A, B); },
    result: 'scalar'
  },
  computeBottleneckDistanceForDimension: {
    prepare: (b, x, p) => { const A = pairsOf(x.a), B = pairsOf(x.b); return () => C(b).computeBottleneckDistanceForDimension(A, B, p.dimension); },
    result: 'scalar'
  },
  computeWassersteinDistance: {
    prepare: (b, x, p) => { const A = pairsOf(x.a), B = pairsOf(x.b); return () => C(b).computeWassersteinDistance(A, B, p.q); },
    result: 'scalar'
  },
  computeWassersteinDistanceForDimension: {
    prepare: (b, x, p) => { const A = pairsOf(x.a), B = pairsOf(x.b); return () => C(b).computeWassersteinDistanceForDimension(A, B, p.dimension, p.q); },
    result: 'scalar'
  },
  computeWassersteinDistanceGreedy: {
    prepare: (b, x, p) => { const A = pairsOf(x.a), B = pairsOf(x.b); return () => C(b).computeWassersteinDistanceGreedy(A, B, p.q); },
    result: 'scalar'
  },
  computeWassersteinDistanceForDimensionGreedy: {
    prepare: (b, x, p) => { const A = pairsOf(x.a), B = pairsOf(x.b); return () => C(b).computeWassersteinDistanceForDimensionGreedy(A, B, p.dimension, p.q); },
    result: 'scalar'
  },

  // --- cubical (inputs are row-major (y, x) / (z, y, x) arrays; width first) --------
  computeCubicalComplex2D: {
    prepare: (b, x, p) => { const v = arr(x.grid); return () => C(b).computeCubicalComplex2D(v, p.shape[1], p.shape[0]); },
    result: 'cubicalCells'
  },
  computeCubicalComplex: {
    prepare: (b, x, p) => { const v = arr(x.grid); const dims = [...p.shape].reverse(); return () => C(b).computeCubicalComplex(dims, v); },
    result: 'cubicalCells'
  },
  computeCubicalComplex3D: {
    prepare: (b, x, p) => { const v = arr(x.grid); return () => C(b).computeCubicalComplex3D(v, p.shape[2], p.shape[1], p.shape[0]); },
    result: 'cubicalCells'
  },
  'computeCubicalComplex2D:typed': {
    api: ['computeCubicalComplex2D'],
    prepare: (b, x, p) => () => C(b).computeCubicalComplex2D(x.grid, p.shape[1], p.shape[0]),
    result: 'cubicalCells'
  },
  'computeCubicalComplex:typed': {
    api: ['computeCubicalComplex'],
    prepare: (b, x, p) => { const dims = [...p.shape].reverse(); return () => C(b).computeCubicalComplex(dims, x.grid); },
    result: 'cubicalCells'
  },
  'computeCubicalComplex3D:typed': {
    api: ['computeCubicalComplex3D'],
    prepare: (b, x, p) => () => C(b).computeCubicalComplex3D(x.grid, p.shape[2], p.shape[1], p.shape[0]),
    result: 'cubicalCells'
  },
  // No coefficient argument: the routed build dropped it, and Z/2 is the default of both builds.
  computeCubicalPersistence2D: {
    prepare: (b, x, p) => { const v = arr(x.grid); return () => C(b).computeCubicalPersistence2D(v, p.shape[1], p.shape[0]); },
    result: 'persistence'
  },
  // Engine-routing API: the merged methods take a Float64Array as well as a
  // plain array; `:typed` times them on the Float64Array (what the removed
  // *Flat methods and the Rust core took), the plain id on the plain array.
  'computeCubicalPersistence2D:typed': {
    api: ['computeCubicalPersistence2D'],
    prepare: (b, x, p) => () => C(b).computeCubicalPersistence2D(x.grid, p.shape[1], p.shape[0]),
    result: 'persistence'
  },
  'computeCubicalPersistence:typed': {
    api: ['computeCubicalPersistence'],
    prepare: (b, x, p) => { const dims = [...p.shape].reverse(); return () => C(b).computeCubicalPersistence(dims, x.grid, p.coeff); },
    result: 'persistence'
  },
  'computeCubicalPersistenceFromVertices2D:typed': {
    api: ['computeCubicalPersistenceFromVertices2D'],
    prepare: (b, x, p) => () => C(b).computeCubicalPersistenceFromVertices2D(x.grid, p.shape[1], p.shape[0]),
    result: 'persistence'
  },
  computeCubicalPersistence: {
    prepare: (b, x, p) => { const v = arr(x.grid); const dims = [...p.shape].reverse(); return () => C(b).computeCubicalPersistence(dims, v, p.coeff); },
    result: 'persistence'
  },
  computeCubicalPersistenceFlat: {
    prepare: (b, x, p) => { const dims = [...p.shape].reverse(); return () => C(b).computeCubicalPersistenceFlat(dims, x.grid, p.coeff); },
    result: 'persistence'
  },
  computeCubicalPersistenceFromVertices2D: {
    prepare: (b, x, p) => { const v = arr(x.grid); return () => C(b).computeCubicalPersistenceFromVertices2D(v, p.shape[1], p.shape[0]); },
    result: 'persistence'
  },
  computeCubicalPersistenceFromVertices2DFlat: {
    prepare: (b, x, p) => () => C(b).computeCubicalPersistenceFromVertices2DFlat(x.grid, p.shape[1], p.shape[0]),
    result: 'persistence'
  },
  'rustCubicalPersistence2D:T': {
    api: ['rustCubicalPersistence2D'],
    prepare: (b, x, p) => () => R(b).rustCubicalPersistence2D(x.grid, p.shape[1], p.shape[0], { construction: 'T' }),
    result: 'flatPairs'
  },
  'rustCubicalPersistence2D:V': {
    api: ['rustCubicalPersistence2D'],
    prepare: (b, x, p) => () => R(b).rustCubicalPersistence2D(x.grid, p.shape[1], p.shape[0], { construction: 'V' }),
    result: 'flatPairs'
  },
  rustCubicalPersistence3D: {
    prepare: (b, x, p) => () => R(b).rustCubicalPersistence3D(x.grid, p.shape[2], p.shape[1], p.shape[0], { modulus: p.coeff }),
    result: 'flatPairs'
  },

  // --- zigzag ---------------------------------------------------------------------------
  computeZigzagPersistence: {
    prepare: (b, x) => { const ops = zigzagOps(x.zigzag); return () => C(b).computeZigzagPersistence(ops); },
    result: 'zigzagIndex'
  },
  computeZigzagPersistenceFast: {
    prepare: (b, x) => { const ops = zigzagOps(x.zigzag); return () => C(b).computeZigzagPersistenceFast(ops); },
    result: 'zigzagIndex'
  },
  computeFilteredZigzagPersistence: {
    prepare: (b, x) => { const ops = zigzagOps(x.zigzag); return () => C(b).computeFilteredZigzagPersistence(ops); },
    result: 'zigzagFiltered'
  },
  computeFilteredZigzagPersistenceFast: {
    prepare: (b, x) => { const ops = zigzagOps(x.zigzag); return () => C(b).computeFilteredZigzagPersistenceFast(ops); },
    result: 'zigzagFiltered'
  },

  // --- k-fold cover ---------------------------------------------------------------------
  computeKFoldCoverComplex: {
    prepare: (b, x, p) => { const pts = arr(x.points); return () => C(b).computeKFoldCoverComplex(pts, p.k); },
    result: 'kfold'
  },
  computeKFoldCoverComplexFlat: {
    prepare: (b, x, p) => () => C(b).computeKFoldCoverComplexFlat(x.points, p.k),
    result: 'kfold'
  },
  // Flat API: the same method given the Float64Array (what the removed Flat twin took).
  'computeKFoldCoverComplex:typed': {
    api: ['computeKFoldCoverComplex'],
    prepare: (b, x, p) => () => C(b).computeKFoldCoverComplex(x.points, p.k),
    result: 'kfold'
  },
  buildKFoldCoverComplexHandle: {
    prepare: (b, x, p) => () => C(b).buildKFoldCoverComplexHandle(x.points, p.k),
    result: 'kfoldHandle'
  },
  computeKFoldCoverPipeline: {
    prepare: (b, x, p) => () => C(b).computeKFoldCoverPipeline(x.points, p.k, undefined, 3, p.coeff),
    result: 'kfoldPipeline'
  },

  // --- volume-optimal cycles (points in, cycles out: alpha complex + VOC) ---------------
  // The alpha complex as the VOC methods take it: the typed arrays as they
  // come where the build's VOC takes them (`voc-flat`: feat/witness-voc, the
  // integrated API), its objects otherwise.
  computeVolumeOptimalCyclesMergeTree: {
    api: ['computeVolumeOptimalCyclesMergeTree', 'computeWeightedAlphaComplex'],
    prepare: (b, x) => {
      const pts = point3D(x.points);
      if (vocFlat(b)) return () => C(b).computeVolumeOptimalCyclesMergeTree(alphaFlat(b, pts), 3);
      if (isFlat(b)) { const m = materializeOf(b); return () => C(b).computeVolumeOptimalCyclesMergeTree(m(C(b).computeWeightedAlphaComplex(pts)), 3); }
      return () => C(b).computeVolumeOptimalCyclesMergeTree(C(b).computeWeightedAlphaComplex(pts).simplices, 3);
    },
    result: 'voc'
  },
  computeVolumeOptimalCycle: {
    api: ['computeVolumeOptimalCycle', 'computeWeightedAlphaComplex'],
    prepare: (b, x, p) => {
      const pts = point3D(x.points);
      if (vocFlat(b)) return () => C(b).computeVolumeOptimalCycle(alphaFlat(b, pts), 3, p.birth, p.death);
      if (isFlat(b)) { const m = materializeOf(b); return () => C(b).computeVolumeOptimalCycle(m(C(b).computeWeightedAlphaComplex(pts)), 3, p.birth, p.death); }
      return () => C(b).computeVolumeOptimalCycle(C(b).computeWeightedAlphaComplex(pts).simplices, 3, p.birth, p.death);
    },
    result: 'voc'
  },
  // Integrated API: the points as a Float64Array [x, y, z, 0]* (no Point3D[]
  // objects at all), alpha complex and VOC on typed arrays.
  'computeVolumeOptimalCyclesMergeTree:typed': {
    api: ['computeVolumeOptimalCyclesMergeTree', 'computeWeightedAlphaComplex'],
    prepare: (b, x) => { const pts = coords4(x.points); return () => C(b).computeVolumeOptimalCyclesMergeTree(C(b).computeWeightedAlphaComplex(pts), 3); },
    result: 'voc'
  },
  'computeVolumeOptimalCycle:typed': {
    api: ['computeVolumeOptimalCycle', 'computeWeightedAlphaComplex'],
    prepare: (b, x, p) => { const pts = coords4(x.points); return () => C(b).computeVolumeOptimalCycle(C(b).computeWeightedAlphaComplex(pts), 3, p.birth, p.death); },
    result: 'voc'
  },
  // The same two calls with the alpha complex built outside the timer: the
  // VOC step alone, for the notes (no Python call has this scope).
  'computeVolumeOptimalCyclesMergeTree:complexIn': {
    api: ['computeVolumeOptimalCyclesMergeTree'],
    prepare: (b, x) => {
      const a = vocFlat(b) ? alphaFlat(b, point3D(x.points)) : C(b).computeWeightedAlphaComplex(point3D(x.points));
      const s = vocFlat(b) ? a : isFlat(b) ? materializeOf(b)(a) : a.simplices;
      return () => C(b).computeVolumeOptimalCyclesMergeTree(s, 3);
    },
    result: 'voc'
  },
  'computeVolumeOptimalCycle:complexIn': {
    api: ['computeVolumeOptimalCycle'],
    prepare: (b, x, p) => {
      const a = vocFlat(b) ? alphaFlat(b, point3D(x.points)) : C(b).computeWeightedAlphaComplex(point3D(x.points));
      const s = vocFlat(b) ? a : isFlat(b) ? materializeOf(b)(a) : a.simplices;
      return () => C(b).computeVolumeOptimalCycle(s, 3, p.birth, p.death);
    },
    result: 'voc'
  }
};

/** Public functions this adapter covers (for the coverage check). */
export function coveredApis() {
  const out = new Map();
  for (const [id, e] of Object.entries(OURS)) {
    for (const api of e.api ?? [id.split(':')[0]]) {
      if (!out.has(api)) out.set(api, []);
      out.get(api).push(id);
    }
  }
  return out;
}
