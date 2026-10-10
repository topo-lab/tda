/**
 * The adapter: the ONLY file that names @topolab/tda-wasm API calls.
 *
 * Each entry of OURS maps a benchmark implementation id (the public function
 * name, plus a `:variant` suffix where one function is measured two ways) to
 *
 *   api       the public function(s) the row covers (used by the coverage check)
 *   prepare   (build, input, params) -> zero-argument function to time. Inputs
 *             arrive as typed arrays from data/; everything converted here
 *             (point clouds, one dimension's pairs, zigzag operations, ...)
 *             is converted outside the timer.
 *   result    how js_worker.mjs reads the returned value for the agreement
 *             check (outside the timer): one of the readers in js_worker.mjs.
 *
 * When the API renames, merges or removes functions, update this map (and the
 * matching ids in cases.py); js_worker.mjs, the Python side and the report do
 * not change. cases.plan() keeps only the pairs whose functions the build
 * exports, and `publicFunctions` lists what the build exports, so a public
 * function that no row and no no-counterpart entry covers is reported as
 * NOT COVERED instead of being silently skipped.
 *
 * The API is the 0.3 one: `await load()`, then plain functions on point clouds
 * `{ coords, d }`, distance matrices `{ distances }`, images `{ values, shape }`
 * (NumPy order) and complexes as typed arrays; diagrams come back as
 * `{ pairs, scale, coeff }` with one `[birth, death, …]` array per dimension.
 */
import { pathToFileURL } from 'node:url';
import { dirname, join } from 'node:path';
import { existsSync, readFileSync } from 'node:fs';

/** Load the build under test: `<dist>/index.js`, then `load()` (its time is reported under Run). */
export async function loadBuild({ dist }) {
  const mod = await import(pathToFileURL(join(dist, 'index.js')).href);
  const t0 = performance.now();
  await mod.load();
  const initMs = performance.now() - t0;
  return { mod, initMs };
}

/**
 * The functions a declaration file exports: its `export declare function`s
 * and the names it re-exports (`export { a, b } from './x.js'`) that are
 * functions in the file they come from.
 */
function declaredFunctions(file) {
  if (!existsSync(file)) return [];
  const src = readFileSync(file, 'utf8');
  const out = [...src.matchAll(/^export declare function ([\w$]+)/gm)].map((m) => m[1]);
  for (const m of src.matchAll(/^export \{([^}]*)\} from '([^']+)';/gm)) {
    const there = new Set(declaredFunctions(join(dirname(file), m[2].replace(/\.js$/, '.d.ts'))));
    for (const name of m[1].split(',').map((s) => s.trim()).filter(Boolean)) if (there.has(name)) out.push(name);
  }
  return [...new Set(out)];
}

/**
 * Every public function of the build, read from its declaration files: the
 * functions of the package root (`dist/index.d.ts`), and those of the
 * `ladder` and `mapper` entry points (listed only; this harness times the
 * root's).
 */
export function publicFunctions({ dist }) {
  return {
    functions: declaredFunctions(join(dist, 'index.d.ts')),
    ladder: declaredFunctions(join(dist, 'ladder.d.ts')),
    mapper: declaredFunctions(join(dist, 'mapper', 'index.d.ts'))
  };
}

// ---------------------------------------------------------------------------
// input helpers (outside the timer)
// ---------------------------------------------------------------------------
/** A point cloud of `d` coordinates per point from the row-major Float64Array of data/. */
const cloud = (t, d) => ({ coords: t, d });
/**
 * One diagram's pairs `[birth, death, …]` from data/'s `[dimension, birth,
 * death]` rows: the rows of dimension `dim`, or every row (the dimensions
 * merged, as the Python side reads the same rows) when `dim` is undefined.
 */
const pairsOf = (t, dim) => {
  const out = [];
  for (let i = 0; i < t.length; i += 3) if (dim === undefined || t[i] === dim) out.push(t[i + 1], t[i + 2]);
  return Float64Array.from(out);
};
const complexOf = (c) => ({ vertices: c.vertices, offsets: c.offsets, filtrations: c.filtrations });
/** Zigzag operations from data/'s records, with the operation's value or without. */
const zigzagOps = (T, z, withValues) => {
  const ops = [];
  let b = 0;
  for (let i = 0; i < z.filtration.length; i++) {
    const [type, cell, dim, nb] = [z.ops[4 * i], z.ops[4 * i + 1], z.ops[4 * i + 2], z.ops[4 * i + 3]];
    const boundary = Array.from(z.boundary.subarray(b, b + nb));
    b += nb;
    const value = withValues ? z.filtration[i] : undefined;
    ops.push(type === 0 ? T.insertOp(cell, boundary, dim, value) : T.removeOp(cell, value));
  }
  return ops;
};
const range = (a, b) => Array.from({ length: b - a + 1 }, (_, i) => a + i);
/** Rips options: `maxEdgeLength` only where the group has a threshold (else the default, Infinity). */
const ripsOpts = (p, extra = {}) => ({ maxDim: p.maxDim, coeff: p.coeff, ...(p.thr === undefined ? {} : { maxEdgeLength: p.thr }), ...extra });

// ---------------------------------------------------------------------------
// the map
// ---------------------------------------------------------------------------
const T = (b) => b.mod;

export const OURS = {
  // --- Rips complex ----------------------------------------------------------
  ripsComplex: {
    prepare: (b, x, p) => { const pts = cloud(x.points, p.dim); return () => T(b).ripsComplex(pts, { maxEdgeLength: p.thr, maxSimplexDim: p.maxSimplexDim }); },
    result: 'complex'
  },
  'ripsComplex:distances': {
    api: ['ripsComplex'],
    prepare: (b, x, p) => { const dm = { distances: x.dm }; return () => T(b).ripsComplex(dm, { maxEdgeLength: p.thr, maxSimplexDim: p.maxSimplexDim }); },
    result: 'complex'
  },
  // The complex and its diagram: `persistence(ripsComplex(…))`, two calls
  // (ripsPersistence computes the diagram without building the complex).
  'ripsComplex:persistence': {
    api: ['ripsComplex', 'persistence'],
    prepare: (b, x, p) => {
      const pts = cloud(x.points, p.dim);
      return () => {
        const complex = T(b).ripsComplex(pts, { maxEdgeLength: p.thr, maxSimplexDim: p.maxSimplexDim });
        return { ...T(b).persistence(complex, { coeff: p.coeff }), complex };
      };
    },
    result: 'complexAndDiagram'
  },

  // --- Rips persistence (Rust core) ---------------------------------------------
  ripsPersistence: {
    prepare: (b, x, p) => { const pts = cloud(x.points, p.dim); const o = ripsOpts(p); return () => T(b).ripsPersistence(pts, o); },
    result: 'diagram'
  },
  'ripsPersistence:distances': {
    api: ['ripsPersistence'],
    prepare: (b, x, p) => { const dm = { distances: x.dm }; const o = ripsOpts(p); return () => T(b).ripsPersistence(dm, o); },
    result: 'diagram'
  },
  // Representatives of H1 .. H_maxDim, cycles (the default kind) or cocycles.
  'ripsPersistence:cycles': {
    api: ['ripsPersistence'],
    prepare: (b, x, p) => {
      const pts = cloud(x.points, p.dim);
      const o = ripsOpts(p, { representatives: { kind: 'cycles', dims: range(1, p.maxDim) } });
      return () => T(b).ripsPersistence(pts, o);
    },
    result: 'diagramWithRepresentatives'
  },
  'ripsPersistence:cocycles': {
    api: ['ripsPersistence'],
    prepare: (b, x, p) => {
      const pts = cloud(x.points, p.dim);
      const o = ripsOpts(p, { representatives: { kind: 'cocycles', dims: range(1, p.maxDim) } });
      return () => T(b).ripsPersistence(pts, o);
    },
    result: 'diagramWithRepresentatives'
  },
  'ripsPersistence:distances,cycles': {
    api: ['ripsPersistence'],
    prepare: (b, x, p) => {
      const dm = { distances: x.dm };
      const o = ripsOpts(p, { representatives: { kind: 'cycles', dims: range(1, p.maxDim) } });
      return () => T(b).ripsPersistence(dm, o);
    },
    result: 'diagramWithRepresentatives'
  },
  'ripsPersistence:distances,cocycles': {
    api: ['ripsPersistence'],
    prepare: (b, x, p) => {
      const dm = { distances: x.dm };
      const o = ripsOpts(p, { representatives: { kind: 'cocycles', dims: range(1, p.maxDim) } });
      return () => T(b).ripsPersistence(dm, o);
    },
    result: 'diagramWithRepresentatives'
  },

  // --- alpha ----------------------------------------------------------------------
  alphaComplex: {
    prepare: (b, x) => { const pts = cloud(x.points, 3); return () => T(b).alphaComplex(pts); },
    result: 'complex'
  },
  alphaPersistence: {
    prepare: (b, x, p) => { const pts = cloud(x.points, 3); return () => T(b).alphaPersistence(pts, { coeff: p.coeff }); },
    result: 'diagram'
  },
  'alphaPersistence:complex': {
    api: ['alphaPersistence'],
    prepare: (b, x, p) => { const pts = cloud(x.points, 3); return () => T(b).alphaPersistence(pts, { coeff: p.coeff, complex: true }); },
    result: 'complexAndDiagram'
  },

  // --- Čech and Delaunay–Čech ------------------------------------------------------
  cechComplex: {
    prepare: (b, x, p) => { const pts = cloud(x.points, p.dim); return () => T(b).cechComplex(pts, { maxRadius: p.maxRadius, maxSimplexDim: p.maxSimplexDim }); },
    result: 'complex'
  },
  cechPersistence: {
    prepare: (b, x, p) => {
      const pts = cloud(x.points, p.dim);
      return () => T(b).cechPersistence(pts, { maxRadius: p.maxRadius, maxSimplexDim: p.maxSimplexDim, coeff: p.coeff });
    },
    result: 'diagram'
  },
  delaunayCechComplex: {
    prepare: (b, x, p) => { const pts = cloud(x.points, p.dim); return () => T(b).delaunayCechComplex(pts, { maxRadius: p.maxRadius, maxSimplexDim: p.maxSimplexDim }); },
    result: 'complex'
  },

  // --- witness ------------------------------------------------------------------------
  witnessComplex: {
    prepare: (b, x, p) => {
      const pts = cloud(x.points, p.dim);
      const o = { landmarks: p.landmarks, maxSquaredRelaxation: p.maxAlphaSquare, maxSimplexDim: p.maxSimplexDim };
      return () => T(b).witnessComplex(pts, o);
    },
    result: 'complex'
  },
  // The same call with materialize() of its typed arrays inside the timer (the
  // object list a Python simplex tree's get_filtration() gives).
  'witnessComplex:objects': {
    api: ['witnessComplex'],
    prepare: (b, x, p) => {
      const pts = cloud(x.points, p.dim);
      const o = { landmarks: p.landmarks, maxSquaredRelaxation: p.maxAlphaSquare, maxSimplexDim: p.maxSimplexDim };
      return () => {
        const r = T(b).witnessComplex(pts, o);
        const objects = T(b).materialize(r);
        if (objects.length < 0) throw new Error('unreachable');
        return r;
      };
    },
    result: 'complex'
  },

  // --- persistence of a given complex, Betti numbers and curves ---------------------------
  persistence: {
    prepare: (b, x, p) => { const c = complexOf(x.complex); return () => T(b).persistence(c, { coeff: p.coeff }); },
    result: 'diagram'
  },
  // bettiNumbers and bettiCurve read a diagram; from a complex (what GUDHI's
  // rows start from) they are persistence() then the reading, both timed.
  bettiNumbers: {
    api: ['bettiNumbers', 'persistence'],
    prepare: (b, x, p) => { const c = complexOf(x.complex); return () => T(b).bettiNumbers(T(b).persistence(c, { coeff: p.coeff }), p.value); },
    result: 'ints'
  },
  bettiCurve: {
    api: ['bettiCurve', 'persistence'],
    prepare: (b, x, p) => { const c = complexOf(x.complex); const grid = x.grid; return () => T(b).bettiCurve(T(b).persistence(c, { coeff: p.coeff }), grid); },
    result: 'curves'
  },

  // --- representations (the diagram's rows of every dimension, as the Python side) -------------
  persistenceLandscape: {
    prepare: (b, x, p) => {
      const pairs = pairsOf(x.diagram);
      const o = { grid: x.grid, layers: p.level };
      return () => T(b).persistenceLandscape(pairs, o)[p.level - 1];
    },
    result: 'vector'
  },
  persistenceImage: {
    prepare: (b, x, p) => {
      const pairs = pairsOf(x.diagram);
      const [bmin, bmax, pmin, pmax] = p.bounds;
      const [W, H] = p.resolution;
      const o = {
        resolution: [H, W],
        bounds: { birthMin: bmin, birthMax: bmax, persMin: pmin, persMax: pmax },
        sigma: p.sigma,
        weightPower: p.weightPower
      };
      return () => T(b).persistenceImage(pairs, o);
    },
    result: 'image'
  },

  // --- distances: one dimension's pairs, or every pair as one diagram ---------------------
  diagramBottleneck: {
    prepare: (b, x, p) => { const A = pairsOf(x.a, p.dimension), B = pairsOf(x.b, p.dimension); return () => T(b).diagramBottleneck(A, B); },
    result: 'distance'
  },
  'diagramBottleneck:merged': {
    api: ['diagramBottleneck'],
    prepare: (b, x) => { const A = pairsOf(x.a), B = pairsOf(x.b); return () => T(b).diagramBottleneck(A, B); },
    result: 'distance'
  },
  diagramWasserstein: {
    prepare: (b, x, p) => { const A = pairsOf(x.a, p.dimension), B = pairsOf(x.b, p.dimension); return () => T(b).diagramWasserstein(A, B, { order: p.q }); },
    result: 'distance'
  },
  'diagramWasserstein:merged': {
    api: ['diagramWasserstein'],
    prepare: (b, x, p) => { const A = pairsOf(x.a), B = pairsOf(x.b); return () => T(b).diagramWasserstein(A, B, { order: p.q }); },
    result: 'distance'
  },

  // --- cubical (inputs are row-major (y, x) / (z, y, x) arrays: `shape` in NumPy order) ------
  cubicalComplex: {
    prepare: (b, x, p) => { const img = { values: x.grid, shape: [...p.shape] }; return () => T(b).cubicalComplex(img); },
    result: 'cubicalCells'
  },
  cubicalPersistence: {
    prepare: (b, x, p) => { const img = { values: x.grid, shape: [...p.shape] }; return () => T(b).cubicalPersistence(img, { coeff: p.coeff }); },
    result: 'diagram'
  },
  'cubicalPersistence:V': {
    api: ['cubicalPersistence'],
    prepare: (b, x, p) => { const img = { values: x.grid, shape: [...p.shape] }; return () => T(b).cubicalPersistence(img, { construction: 'V' }); },
    result: 'diagram'
  },

  // --- zigzag ----------------------------------------------------------------------------
  // With a value on every operation the result has the bars on values
  // (`pairs`) beside the bars on operation indices (`indexPairs`).
  zigzagPersistence: {
    prepare: (b, x) => { const ops = zigzagOps(T(b), x.zigzag, true); return () => T(b).zigzagPersistence(ops); },
    result: 'zigzagValues'
  },
  'zigzagPersistence:index': {
    api: ['zigzagPersistence'],
    prepare: (b, x) => { const ops = zigzagOps(T(b), x.zigzag, false); return () => T(b).zigzagPersistence(ops); },
    result: 'zigzagIndex'
  },

  // --- k-fold cover ------------------------------------------------------------------------
  kFoldCoverComplex: {
    prepare: (b, x, p) => { const pts = cloud(x.points, 3); return () => T(b).kFoldCoverComplex(pts, { k: p.k }); },
    result: 'kfold'
  },
  // `complex: true` returns the mosaic the comparison reads.
  'kFoldCoverPersistence:complex': {
    api: ['kFoldCoverPersistence'],
    prepare: (b, x, p) => { const pts = cloud(x.points, 3); return () => T(b).kFoldCoverPersistence(pts, { k: p.k, coeff: p.coeff, complex: true }); },
    result: 'kfoldPersistence'
  },

  // --- volume-optimal cycles (points in, cycles out: alpha complex + volumeOptimalCycles) ---------
  volumeOptimalCycles: {
    api: ['volumeOptimalCycles', 'alphaComplex'],
    prepare: (b, x) => { const pts = cloud(x.points, 3); return () => T(b).volumeOptimalCycles(T(b).alphaComplex(pts), { dim: 2 }); },
    result: 'voc'
  },
  'volumeOptimalCycles:pair': {
    api: ['volumeOptimalCycles', 'alphaComplex'],
    prepare: (b, x, p) => {
      const pts = cloud(x.points, 3);
      const o = { dim: 2, pair: [p.birth, p.death] };
      return () => T(b).volumeOptimalCycles(T(b).alphaComplex(pts), o);
    },
    result: 'voc'
  },
  // The same two calls with the alpha complex built outside the timer: the
  // volumeOptimalCycles step alone, for the notes (no Python call has this scope).
  'volumeOptimalCycles:complexIn': {
    api: ['volumeOptimalCycles'],
    prepare: (b, x) => { const a = T(b).alphaComplex(cloud(x.points, 3)); return () => T(b).volumeOptimalCycles(a, { dim: 2 }); },
    result: 'voc'
  },
  'volumeOptimalCycles:pair,complexIn': {
    api: ['volumeOptimalCycles'],
    prepare: (b, x, p) => {
      const a = T(b).alphaComplex(cloud(x.points, 3));
      const o = { dim: 2, pair: [p.birth, p.death] };
      return () => T(b).volumeOptimalCycles(a, o);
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
