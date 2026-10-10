// Records oracle.json for test/engine_routing.test.mjs from a built dist/.
//
//   node test/fixtures/engine_routing/record.mjs <path/to/dist> "<what was built>"
//
// The oracle describes the engine BEFORE the routing, so run this against a
// build of the unmodified tree (the 2026-10-05 recording used a build of
// feat/engine-routing at a1794308: feat/fast-alpha + feat/rust-core +
// feat/ladder-engine, nothing routed), never against the build under test.
// Where two of that build's paths are meant to agree (Manual vs GUDHI Rips on
// a symmetric matrix, the Flat twins, Pipeline vs the two-call path), the
// recorder checks it and refuses to write anything if they do not.
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import {
  GENERATOR_VERSION, ripsCases, ripsErrorCases, ripsMatrixCases, ripsMatrixErrorCases,
  cubicalCases, vertexCubicalCases, cubicalErrorCases, distanceCases, distanceErrorCases,
  simplexListCases, simplexListErrorCases, builderCases, INVALID_FIELDS, INVALID_EXPONENTS,
} from './inputs.mjs';
import { oracleCases as alphaCases, errorCases as alphaErrorCases } from '../alpha_oracle/inputs.mjs';
import {
  complexDigest, simplicesToFlat, pairsToFlat, errorMessage, diagramSummary, bitsOf,
} from './digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const { GudhiPersistentCohomology } = await import(join(distDir, 'persistent_cohomology.js'));
const g = new GudhiPersistentCohomology();
await g.initialize();
const module = g.module;

const t0 = Date.now();
const log = (...a) => console.error(`[${((Date.now() - t0) / 1000).toFixed(1)}s]`, ...a);

/** { error } or { value } of a call. */
function attempt(run) {
  let value;
  const error = errorMessage(module, () => {
    value = run();
  });
  return error === null ? { value } : { error };
}

const diag = (flatPairs, full) => diagramSummary(flatPairs, { full: full ?? flatPairs.length <= 3 * 40 });
const diagOfPairs = (pairs) => diag(pairsToFlat(pairs));
const thresholdKey = (t) => (t === Infinity ? 'inf' : String(t));

const oracle = {
  recordedWith: builtFrom,
  generatorVersion: GENERATOR_VERSION,
  recordedAt: new Date().toISOString(),
  rips: {},
  ripsErrors: {},
  ripsMatrix: {},
  ripsMatrixErrors: {},
  cubical: {},
  vertexCubical: {},
  cubicalErrors: {},
  distances: {},
  distanceErrors: {},
  simplexLists: {},
  simplexListErrors: {},
  bettiNumbers: {},
  builders: {},
  alphaComplexPersistence: {},
};

// ---- Rips (points) --------------------------------------------------------
for (const c of ripsCases()) {
  const entry = (oracle.rips[c.name] = { n: c.points.length / c.dim, dim: c.dim, runs: {} });
  for (const t of c.thresholds) {
    for (const k of c.ks) {
      const key = `t=${thresholdKey(t)},k=${k}`;
      const run = (entry.runs[key] = { threshold: thresholdKey(t), k, gudhi: {}, ripser: {} });
      const complex = attempt(() => g.computeRipsComplex(c.points, c.dim, t, k));
      const manual = attempt(() => g.computeRipsComplexManual(c.points, c.dim, t, k));
      if (complex.error) {
        run.complexError = complex.error;
        run.manualError = manual.error;
      } else {
        run.complex = complexDigest(simplicesToFlat(complex.value.simplices));
        run.complexCount = complex.value.simplices.length;
        assert.equal(complexDigest(simplicesToFlat(manual.value.simplices)), run.complex, `${c.name} ${key}: Manual = GUDHI`);
      }
      for (const p of c.fields) {
        const r = attempt(() => g.computeRipsComplexPersistence(c.points, c.dim, t, k, p));
        if (r.error) {
          run.gudhi[p] = { error: r.error };
        } else {
          assert.equal(complexDigest(simplicesToFlat(r.value.complex.simplices)), run.complex);
          run.gudhi[p] = diagOfPairs(r.value.persistence.pairs);
        }
        const s = attempt(() => g.computeRipsPersistenceRipser(c.points, c.dim, k - 1, t, p));
        run.ripser[p] = s.error ? { error: s.error } : diagOfPairs(s.value.pairs);
      }
    }
  }
  log('rips', c.name);
}
for (const e of ripsErrorCases()) {
  oracle.ripsErrors[e.name] = {
    complexPersistence: attempt(() => g.computeRipsComplexPersistence(e.points, e.dim, e.threshold, e.k, 2)).error ?? null,
    ripser: attempt(() => g.computeRipsPersistenceRipser(e.points, e.dim, e.k - 1, e.threshold, 2)).error ?? null,
    pipeline: attempt(() => g.computeRipsPipeline(e.points, e.dim, e.threshold, e.k, 2)).error ?? null,
  };
}
{
  const pts = [0, 0, 1, 0, 0, 1, 1, 1];
  const fields = {};
  for (const p of INVALID_FIELDS) {
    fields[String(p)] = {
      complexPersistence: attempt(() => g.computeRipsComplexPersistence(pts, 2, Infinity, 2, p)).error ?? null,
      ripser: attempt(() => g.computeRipsPersistenceRipser(pts, 2, 1, Infinity, p)).error ?? null,
      pipeline: attempt(() => g.computeRipsPipeline(pts, 2, Infinity, 2, p)).error ?? null,
    };
  }
  oracle.ripsErrors.invalidFields = fields;
}

// ---- Rips (distance matrix) -------------------------------------------------
for (const c of ripsMatrixCases()) {
  const entry = (oracle.ripsMatrix[c.name] = { n: c.n, symmetric: c.symmetric, runs: {} });
  for (const t of c.thresholds) {
    for (const k of c.ks) {
      const key = `t=${thresholdKey(t)},k=${k}`;
      const run = (entry.runs[key] = { threshold: thresholdKey(t), k, gudhi: {}, ripser: {} });
      const complex = g.computeRipsComplexFromDistanceMatrix(c.matrix, c.n, t, k);
      const manual = g.computeRipsComplexFromDistanceMatrixManual(c.matrix, c.n, t, k);
      run.complex = complexDigest(simplicesToFlat(complex.simplices));
      run.complexCount = complex.simplices.length;
      run.manualComplex = complexDigest(simplicesToFlat(manual.simplices));
      if (c.symmetric) assert.equal(run.manualComplex, run.complex, `${c.name} ${key}: Manual = GUDHI`);
      for (const p of c.fields) {
        run.gudhi[p] = diagOfPairs(g.computePersistence(complex.simplices, p).pairs);
        if (!c.symmetric) run.manualGudhi = { ...(run.manualGudhi ?? {}), [p]: diagOfPairs(g.computePersistence(manual.simplices, p).pairs) };
        const s = attempt(() => g.computeRipsPersistenceRipserFromDistanceMatrix(c.matrix, c.n, k - 1, t, p));
        run.ripser[p] = s.error ? { error: s.error } : diagOfPairs(s.value.pairs);
      }
    }
  }
  log('rips matrix', c.name);
}
for (const e of ripsMatrixErrorCases()) {
  oracle.ripsMatrixErrors[e.name] = {
    complex: attempt(() => g.computeRipsComplexFromDistanceMatrix(e.matrix, e.n, Infinity, 2)).error ?? null,
    ripser: attempt(() => g.computeRipsPersistenceRipserFromDistanceMatrix(e.matrix, e.n, 1, Infinity, 2)).error ?? null,
  };
}

// ---- Cubical ------------------------------------------------------------------
for (const c of cubicalCases()) {
  const entry = (oracle.cubical[c.name] = { dims: c.dims, fields: {} });
  for (const p of c.fields) {
    const r = g.computeCubicalPersistence(c.dims, c.data, p);
    const d = diagOfPairs(r.pairs);
    const flat = g.computeCubicalPersistenceFlat(c.dims, Float64Array.from(c.data), p);
    assert.equal(diag(flat.flatPairs).ordered, d.ordered, `${c.name}: Flat = object`);
    if (c.dims.length === 2) {
      const r2 = g.computeCubicalPersistence2D(c.data, c.dims[0], c.dims[1], p);
      assert.equal(diagOfPairs(r2.pairs).ordered, d.ordered, `${c.name}: 2D = general`);
    }
    entry.fields[p] = d;
  }
  log('cubical', c.name);
}
for (const c of vertexCubicalCases()) {
  const r = g.computeCubicalPersistenceFromVertices2D(c.data, c.width, c.height);
  const d = diagOfPairs(r.pairs);
  const flat = g.computeCubicalPersistenceFromVertices2DFlat(c.data, c.width, c.height);
  assert.equal(diag(flat.flatPairs).ordered, d.ordered, `${c.name}: Flat = object`);
  oracle.vertexCubical[c.name] = d;
}
for (const e of cubicalErrorCases()) {
  oracle.cubicalErrors[e.name] = {
    general: attempt(() => g.computeCubicalPersistence(e.dims, e.data, 2)).error ?? null,
    twoD: e.dims.length === 2 ? attempt(() => g.computeCubicalPersistence2D(e.data, e.dims[0], e.dims[1], 2)).error ?? null : null,
    vertex: e.dims.length === 2 ? attempt(() => g.computeCubicalPersistenceFromVertices2D(e.data, e.dims[0], e.dims[1])).error ?? null : null,
  };
}
{
  const fields = {};
  for (const p of INVALID_FIELDS) {
    fields[String(p)] = {
      general2d: attempt(() => g.computeCubicalPersistence([5, 5], new Array(25).fill(0).map((_, i) => i % 7), p)).error ?? null,
      general3d: attempt(() => g.computeCubicalPersistence([3, 3, 3], new Array(27).fill(0).map((_, i) => i % 5), p)).error ?? null,
      twoD: attempt(() => g.computeCubicalPersistence2D(new Array(25).fill(0).map((_, i) => i % 7), 5, 5, p)).error ?? null,
    };
  }
  oracle.cubicalErrors.invalidFields = fields;
}
log('cubical errors');

// ---- Distances ------------------------------------------------------------------
for (const c of distanceCases()) {
  const entry = (oracle.distances[c.name] = { sizes: [c.a.length, c.b.length], bottleneck: {}, wasserstein: {}, greedy: {}, perDimension: {} });
  const value = (run) => {
    const r = attempt(run);
    return r.error !== undefined ? { error: r.error } : { value: r.value, bits: bitsOf(r.value) };
  };
  entry.bottleneck.eps0 = value(() => g.computeBottleneckDistance(c.a, c.b));
  entry.bottleneck.eps01 = value(() => g.computeBottleneckDistance(c.a, c.b, 0.1));
  for (const q of c.qs) {
    const qk = thresholdKey(q);
    entry.wasserstein[qk] = {
      default: value(() => g.computeWassersteinDistance(c.a, c.b, q)),
      tight: value(() => g.computeWassersteinDistance(c.a, c.b, q, { relativeError: 1e-6 })),
    };
    entry.greedy[qk] = value(() => g.computeWassersteinDistanceGreedy(c.a, c.b, q));
  }
  const dims = [...new Set([...c.a, ...c.b].map((p) => p.dimension))].sort((x, y) => x - y);
  for (const d of [...dims, 7]) {
    const per = (entry.perDimension[d] = { bottleneck: value(() => g.computeBottleneckDistanceForDimension(c.a, c.b, d)), wasserstein: {}, greedy: {} });
    for (const q of c.qs) {
      const qk = thresholdKey(q);
      per.wasserstein[qk] = value(() => g.computeWassersteinDistanceForDimension(c.a, c.b, d, q));
      per.greedy[qk] = value(() => g.computeWassersteinDistanceForDimensionGreedy(c.a, c.b, d, q));
    }
  }
  log('distance', c.name);
}
{
  const a = [{ dimension: 1, birth: 0, death: 1 }];
  const b = [{ dimension: 1, birth: 0.2, death: 0.5 }];
  const exps = {};
  for (const q of INVALID_EXPONENTS) {
    exps[String(q)] = {
      wasserstein: attempt(() => g.computeWassersteinDistance(a, b, q)).error ?? null,
      greedy: attempt(() => g.computeWassersteinDistanceGreedy(a, b, q)).error ?? null,
      forDimension: attempt(() => g.computeWassersteinDistanceForDimension(a, b, 1, q)).error ?? null,
    };
  }
  oracle.distanceErrors.invalidExponents = exps;
}

// ---- Persistence of explicit simplex lists ---------------------------------------
const flatOf = (simplices) => simplicesToFlat(simplices);
for (const c of simplexListCases()) {
  const entry = (oracle.simplexLists[c.name] = { count: c.simplices.length, fields: {} });
  for (const p of c.fields) {
    const r = attempt(() => g.computePersistence(c.simplices, p));
    if (r.error) {
      entry.fields[p] = { error: r.error };
      continue;
    }
    const d = diagOfPairs(r.value.pairs);
    const f = attempt(() => g.computePersistenceFlat(flatOf(c.simplices), p));
    if (f.error) entry.fields[p] = { ...d, flatError: f.error };
    else {
      assert.equal(diag(f.value.flatPairs).ordered, d.ordered, `${c.name} Z/${p}: Flat = object`);
      entry.fields[p] = d;
    }
  }
  // Betti numbers at a few values: below, inside and above the filtration.
  const values = c.simplices.map((s) => s.filtration).filter((v) => Number.isFinite(v)).sort((a, b) => a - b);
  if (values.length > 0) {
    const ts = [values[0] - 1, values[0], values[Math.floor(values.length / 2)], values[values.length - 1], Infinity];
    const betti = (oracle.bettiNumbers[c.name] = {});
    for (const p of [2, 3]) {
      for (const t of ts) {
        const r = attempt(() => g.computeBettiNumbers(c.simplices, t, p));
        betti[`p=${p},t=${bitsOf(t)}`] = r.error ? { error: r.error } : r.value.betti;
      }
      const curve = attempt(() => g.computeBettiCurve(c.simplices, ts.filter(Number.isFinite), p));
      betti[`curve,p=${p}`] = curve.error ? { error: curve.error } : curve.value;
    }
  }
}
{
  const edge = [{ vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0 }, { vertices: [0, 1], filtration: 1 }];
  const fields = {};
  for (const p of INVALID_FIELDS) {
    fields[String(p)] = {
      object: attempt(() => g.computePersistence(edge, p)).error ?? null,
      flat: attempt(() => g.computePersistenceFlat(flatOf(edge), p)).error ?? null,
      betti: attempt(() => g.computeBettiNumbers(edge, 0.5, p)).error ?? null,
    };
  }
  oracle.simplexListErrors.invalidFields = fields;
  oracle.simplexListErrors.flatMalformed = {
    offsetsTooShort: attempt(() => g.computePersistenceFlat({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 1), filtrations: Float64Array.of(0, 0) }, 2)).error ?? null,
    offsetsNotEndingAtLength: attempt(() => g.computePersistenceFlat({ vertices: Int32Array.of(0, 1, 2), offsets: Uint32Array.of(0, 1, 2), filtrations: Float64Array.of(0, 0) }, 2)).error ?? null,
    offsetsDecreasing: attempt(() => g.computePersistenceFlat({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 2, 1, 2), filtrations: Float64Array.of(0, 0, 0) }, 2)).error ?? null,
  };
}
log('simplex lists');

// ---- Builders: complex, two-call persistence, Pipeline, Handle ---------------------
const FORMS = {
  rips: { arity: 4, object: 'computeRipsComplex', pipeline: 'computeRipsPipeline', handle: 'buildRipsComplexHandle' },
  cech: { arity: 4, object: 'computeCechComplex', pipeline: 'computeCechPipeline', handle: 'buildCechComplexHandle' },
  ellipsoidRips: { arity: 6, object: 'computeEllipsoidRipsComplex', pipeline: 'computeEllipsoidRipsPipeline', handle: 'buildEllipsoidRipsComplexHandle' },
  ellipsoidCech: { arity: 6, object: 'computeEllipsoidCechComplex', pipeline: 'computeEllipsoidCechPipeline', handle: 'buildEllipsoidCechComplexHandle' },
  wing: { arity: 6, object: 'computeWingComplex', pipeline: 'computeWingPipeline', handle: 'buildWingComplexHandle' },
  box: { arity: 7, object: 'computeBoxFiltration', pipeline: 'computeBoxFiltrationPipeline', handle: 'buildBoxFiltrationHandle' },
  kfold: { arity: 4, object: 'computeKFoldCoverComplex', pipeline: 'computeKFoldCoverPipeline', handle: 'buildKFoldCoverComplexHandle' },
  alpha: { arity: 2, object: 'computeWeightedAlphaComplex', pipeline: 'computeWeightedAlphaPipeline', handle: 'buildWeightedAlphaComplexHandle' },
  witness: { arity: 5, object: 'computeEuclideanWitnessComplex' },
};
const BUILDER_FIELDS = [2, 3, 5, 11, 46337];
for (const c of builderCases()) {
  const form = FORMS[c.builder];
  const args = [...c.args];
  while (args.length < form.arity) args.push(undefined);
  const complex = g[form.object](...args);
  const flat = simplicesToFlat(complex.simplices);
  const digest = complexDigest(flat);
  assert.equal(complexDigest(simplicesToFlat(g[form.object](...args).simplices)), digest, `${c.name}: builder is deterministic`);
  const entry = (oracle.builders[c.name] = { builder: c.builder, complex: digest, count: complex.simplices.length, fields: {} });
  // Monotonicity of the emitted values (Čech emits one-ulp inversions).
  const key = (i) => Array.from(flat.vertices.slice(flat.offsets[i], flat.offsets[i + 1])).sort((a, b) => a - b).join(',');
  const val = new Map();
  for (let i = 0; i + 1 < flat.offsets.length; i++) val.set(key(i), flat.filtrations[i]);
  let inversions = 0;
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const vs = key(i).split(',');
    if (vs.length < 2) continue;
    for (let skip = 0; skip < vs.length; skip++) {
      const face = vs.filter((_, j) => j !== skip).join(',');
      if (val.get(face) > flat.filtrations[i]) inversions++;
    }
  }
  entry.facesAboveCofaces = inversions;
  for (const p of BUILDER_FIELDS) {
    const twoCall = diagOfPairs(g.computePersistence(complex.simplices, p).pairs);
    const rec = (entry.fields[p] = { twoCall });
    if (!form.pipeline) continue;
    const pipe = g[form.pipeline](...args, p);
    rec.pipeline = diag(pipe.persistence.flatPairs);
    assert.equal(rec.pipeline.ordered, twoCall.ordered, `${c.name} Z/${p}: Pipeline = two calls`);
    const pipeWith = g[form.pipeline](...args, p, { withSimplices: true });
    assert.equal(complexDigest(pipeWith.complex.flat), digest, `${c.name}: Pipeline complex`);
    assert.equal(diag(pipeWith.persistence.flatPairs).ordered, twoCall.ordered);
    const handle = g[form.handle](...args);
    try {
      assert.equal(handle.numSimplices, complex.simplices.length);
      assert.equal(diag(handle.persistence(p).flatPairs).ordered, twoCall.ordered, `${c.name} Z/${p}: Handle`);
      assert.equal(complexDigest(handle.simplices().flat), digest, `${c.name}: Handle simplices`);
    } finally {
      handle.dispose();
    }
  }
  log('builder', c.name, complex.simplices.length, 'simplices', inversions, 'inversions');
}
assert.equal(g.complexHandleCount(), 0);

// ---- computeAlphaComplexPersistence -----------------------------------------------
const ALPHA_CASES = new Set([
  'one_point', 'two_points', 'triangle_only', 'square_cocircular', 'tetra_4', 'tetra_4_weighted',
  'six_points_one_hidden', 'collinear_equal_spacing_10', 'coplanar_grid_6x6', 'uniform_unweighted_300',
  'uniform_weighted_300', 'sphere_shell_500', 'integer_grid_5', 'fcc_6', 'huge_weights_inf_values_30',
  'uniform_unweighted_3000',
]);
for (const c of alphaCases()) {
  if (!ALPHA_CASES.has(c.name)) continue;
  const entry = (oracle.alphaComplexPersistence[c.name] = { fields: {} });
  for (const p of [2, 3]) {
    const r = attempt(() => g.computeAlphaComplexPersistence(c.points, p));
    if (r.error) {
      entry.fields[p] = { error: r.error };
      continue;
    }
    entry.complex = complexDigest(simplicesToFlat(r.value.complex.simplices));
    entry.fields[p] = diagOfPairs(r.value.persistence.pairs);
  }
}
for (const e of alphaErrorCases()) {
  oracle.alphaComplexPersistence[`error:${e.name}`] = { error: attempt(() => g.computeAlphaComplexPersistence(e.points, 2)).error ?? null };
}
log('alpha');

// Invalid diagrams last, on a fresh instance: the unmodified engine's Hera
// aborts (wasm `unreachable`) on a NaN birth or death, and nothing recorded
// after an abort could be trusted.
{
  const fresh = new GudhiPersistentCohomology();
  await fresh.initialize();
  const fm = fresh.module;
  for (const e of distanceErrorCases()) {
    const value = (run) => {
      let v;
      const error = errorMessage(fm, () => {
        v = run();
      });
      return error !== null ? { error } : { value: String(v) };
    };
    oracle.distanceErrors[e.name] = {
      bottleneck: value(() => fresh.computeBottleneckDistance(e.a, e.b)),
      wasserstein: value(() => fresh.computeWassersteinDistance(e.a, e.b, 2)),
      greedy: value(() => fresh.computeWassersteinDistanceGreedy(e.a, e.b, 2)),
    };
  }
}

// Invalid simplex lists, each on its own fresh instance: on the unmodified
// engine a NaN filtration value traps ("memory access out of bounds") inside
// GUDHI's sort, after which that instance's heap cannot be trusted.
for (const e of simplexListErrorCases()) {
  const run = async (call) => {
    const fresh = new GudhiPersistentCohomology();
    await fresh.initialize();
    let v;
    const error = errorMessage(fresh.module, () => {
      v = call(fresh);
    });
    return error !== null ? { error } : v;
  };
  oracle.simplexListErrors[e.name] = {
    object: await run((f) => diagOfPairs(f.computePersistence(e.simplices, 2).pairs)),
    flat: await run((f) => diag(f.computePersistenceFlat(flatOf(e.simplices), 2).flatPairs)),
  };
}

const out = join(here, 'oracle.json');
writeFileSync(out, JSON.stringify(oracle) + '\n');
log(`wrote ${out}`);
