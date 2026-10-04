// Records oracle.json for test/flat_api.test.mjs from a built dist/.
//
//   node test/fixtures/flat_api/record.mjs <path/to/dist> "<what was built>"
//
// The oracle describes the engine BEFORE the flat API: the object API of
// feat/engine-routing at 3580c3c8, where every builder went through GUDHI's
// simplex tree and computePersistence / computeBettiNumbers /
// computeBettiCurve rebuilt one from a Simplex[] with
// insert_simplex_and_subfaces. Run it against a build of that tree, never
// against the build under test. Where two paths of that build are meant to
// agree (the Flat twins, the 2D/3D cubical conveniences, Pipeline and Handle
// against the two calls), the recorder checks it and refuses to write
// anything if they do not.
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import {
  GENERATOR_VERSION, ripsComplexCases, ripsComplexErrorCases, ripsMatrixComplexCases,
  ripsMatrixComplexErrorCases, cubicalComplexCases, cubicalComplexErrorCases, simplexListCases,
  builderCases, largeComplexCases, bettiValues, bettiGrid,
} from './inputs.mjs';
import { oracleCases as alphaCases } from '../alpha_oracle/inputs.mjs';
import {
  setDigest, countsByDimension, setListing, cellsDigest, simplicesToFlat, pairsToFlat, errorMessage,
  diagramSummary, complexDigest, bitsOf, closureAndMonotonicity,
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

function attempt(run) {
  let value;
  const error = errorMessage(module, () => {
    value = run();
  });
  return error === null ? { value } : { error };
}

const tk = (t) => (t === Infinity ? 'inf' : String(t));
const LISTING_LIMIT = 150;
const diagOfPairs = (pairs) => diagramSummary(pairsToFlat(pairs), { full: pairs.length <= 40 });

function complexEntry(flat) {
  const entry = { set: setDigest(flat), count: flat.filtrations.length, counts: countsByDimension(flat) };
  if (flat.filtrations.length <= LISTING_LIMIT) entry.listing = setListing(flat);
  return entry;
}

/** Betti numbers at the values of bettiValues and the curve on bettiGrid, for fields 2 and 3. */
function bettiEntry(simplices, fields = [2, 3]) {
  const values = simplices.map((s) => s.filtration);
  const ts = bettiValues(values);
  const grid = bettiGrid(values);
  const out = { ts: ts.map(bitsOf), grid: grid.map(bitsOf), numbers: {}, curve: {} };
  for (const p of fields) {
    out.numbers[p] = ts.map((t) => {
      const r = attempt(() => g.computeBettiNumbers(simplices, t, p));
      return r.error ? { error: r.error } : r.value.betti;
    });
    const c = attempt(() => g.computeBettiCurve(simplices, grid, p));
    out.curve[p] = c.error ? { error: c.error } : c.value;
  }
  return out;
}

const oracle = {
  recordedWith: builtFrom,
  generatorVersion: GENERATOR_VERSION,
  recordedAt: new Date().toISOString(),
  ripsComplex: {},
  ripsComplexErrors: {},
  ripsMatrixComplex: {},
  ripsMatrixComplexErrors: {},
  cubicalComplex: {},
  cubicalComplexErrors: {},
  simplexLists: {},
  large: {},
  builders: {},
  alpha: {},
};

// ---- Rips complexes (points) -------------------------------------------------------
for (const c of ripsComplexCases()) {
  const entry = (oracle.ripsComplex[c.name] = { n: c.points.length / c.dim, dim: c.dim, runs: {} });
  for (const t of c.thresholds) {
    for (const k of c.ks) {
      const key = `t=${tk(t)},k=${k}`;
      const r = attempt(() => g.computeRipsComplex(c.points, c.dim, t, k));
      if (r.error) {
        entry.runs[key] = { error: r.error };
        continue;
      }
      const flat = simplicesToFlat(r.value.simplices);
      const twin = g.computeRipsComplexFlat(Float64Array.from(c.points), c.dim, t, k);
      assert.equal(complexDigest(twin.flat), complexDigest(flat), `${c.name} ${key}: Flat twin = object`);
      entry.runs[key] = complexEntry(flat);
    }
  }
  log('rips complex', c.name);
}
for (const e of ripsComplexErrorCases()) {
  oracle.ripsComplexErrors[e.name] = attempt(() => g.computeRipsComplex(e.points, e.dim, e.threshold, e.k)).error ?? null;
}

// ---- Rips complexes (distance matrix) ------------------------------------------------
for (const c of ripsMatrixComplexCases()) {
  const entry = (oracle.ripsMatrixComplex[c.name] = { n: c.n, runs: {} });
  for (const t of c.thresholds) {
    for (const k of c.ks) {
      const key = `t=${tk(t)},k=${k}`;
      const r = attempt(() => g.computeRipsComplexFromDistanceMatrix(c.matrix, c.n, t, k));
      entry.runs[key] = r.error ? { error: r.error } : complexEntry(simplicesToFlat(r.value.simplices));
    }
  }
  log('rips matrix complex', c.name);
}
for (const e of ripsMatrixComplexErrorCases()) {
  oracle.ripsMatrixComplexErrors[e.name] = attempt(() => g.computeRipsComplexFromDistanceMatrix(e.matrix, e.n, Infinity, 2)).error ?? null;
}

// ---- Cubical complexes ----------------------------------------------------------------
for (const c of cubicalComplexCases()) {
  const r = attempt(() => g.computeCubicalComplex(c.dims, c.data));
  if (r.error) {
    oracle.cubicalComplex[c.name] = { error: r.error };
    continue;
  }
  const cells = r.value.simplices.map((s) => {
    assert.equal(s.vertices.length, 1);
    return s.vertices[0];
  });
  const values = r.value.simplices.map((s) => s.filtration);
  const digest = cellsDigest(cells, values);
  if (c.dims.length === 2) {
    const r2 = g.computeCubicalComplex2D(c.data, c.dims[0], c.dims[1]);
    assert.equal(cellsDigest(r2.simplices.map((s) => s.vertices[0]), r2.simplices.map((s) => s.filtration)), digest, `${c.name}: 2D = general`);
  }
  if (c.dims.length === 3) {
    const r3 = g.computeCubicalComplex3D(c.data, c.dims[0], c.dims[1], c.dims[2]);
    assert.equal(cellsDigest(r3.simplices.map((s) => s.vertices[0]), r3.simplices.map((s) => s.filtration)), digest, `${c.name}: 3D = general`);
  }
  const entry = { dims: c.dims, count: cells.length, ordered: digest };
  if (cells.length <= LISTING_LIMIT) entry.listing = cells.map((id, i) => `${id}:${bitsOf(values[i])}`);
  oracle.cubicalComplex[c.name] = entry;
  log('cubical complex', c.name, cells.length);
}
for (const e of cubicalComplexErrorCases()) {
  oracle.cubicalComplexErrors[e.name] = {
    general: attempt(() => g.computeCubicalComplex(e.dims, e.data)).error ?? null,
    twoD: e.dims.length === 2 ? attempt(() => g.computeCubicalComplex2D(e.data, e.dims[0], e.dims[1])).error ?? null : null,
  };
}

// ---- Explicit simplex lists (old semantics: insert_simplex_and_subfaces) -----------------
for (const c of simplexListCases()) {
  const entry = (oracle.simplexLists[c.name] = { count: c.simplices.length, closure: closureAndMonotonicity(simplicesToFlat(c.simplices)), fields: {} });
  for (const p of c.fields) {
    const r = attempt(() => g.computePersistence(c.simplices, p));
    entry.fields[p] = r.error ? { error: r.error } : diagOfPairs(r.value.pairs);
  }
  entry.betti = bettiEntry(c.simplices);
  log('simplex list', c.name);
}

// ---- Larger complexes: old computeRipsComplex output fed back to computePersistence --------
for (const c of largeComplexCases()) {
  const complex = g.computeRipsComplex(c.points, c.dim, c.threshold, c.k);
  const flat = simplicesToFlat(complex.simplices);
  const entry = (oracle.large[c.name] = { ...complexEntry(flat), fields: {} });
  delete entry.listing;
  for (const p of c.fields) entry.fields[p] = diagOfPairs(g.computePersistence(complex.simplices, p).pairs);
  entry.betti = bettiEntry(complex.simplices);
  log('large', c.name, complex.simplices.length);
}

// ---- Builders: complex, two calls, Pipeline, Handle --------------------------------------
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
  const entry = (oracle.builders[c.name] = {
    builder: c.builder,
    ...complexEntry(flat),
    ordered: complexDigest(flat),
    closure: closureAndMonotonicity(flat),
    fields: {},
  });
  delete entry.listing;
  for (const p of BUILDER_FIELDS) {
    const twoCall = diagOfPairs(g.computePersistence(complex.simplices, p).pairs);
    const rec = (entry.fields[p] = { twoCall });
    if (!form.pipeline) continue;
    const pipe = g[form.pipeline](...args, p);
    rec.pipeline = diagramSummary(pipe.persistence.flatPairs);
    const handle = g[form.handle](...args);
    try {
      rec.handle = diagramSummary(handle.persistence(p).flatPairs);
      assert.equal(complexDigest(handle.simplices().flat), entry.ordered, `${c.name}: Handle simplices`);
    } finally {
      handle.dispose();
    }
    const pipeWith = g[form.pipeline](...args, p, { withSimplices: true });
    assert.equal(complexDigest(pipeWith.complex.flat), entry.ordered, `${c.name}: Pipeline complex`);
  }
  entry.betti = bettiEntry(complex.simplices);
  log('builder', c.name, complex.simplices.length, 'simplices', JSON.stringify(entry.closure));
}
assert.equal(g.complexHandleCount(), 0);

// ---- Weighted alpha: the Flat arrays (order included), which become the result ------------
for (const c of alphaCases()) {
  // Exact duplicate points: Geogram's random insertion gives a different
  // complex from call to call (documented in ../alpha_oracle/inputs.mjs).
  if (c.deterministic === false) {
    oracle.alpha[c.name] = { nondeterministic: true };
    continue;
  }
  const r = attempt(() => g.computeWeightedAlphaComplexFlat(c.points, c.maxSquaredRadius));
  if (r.error) {
    oracle.alpha[c.name] = { error: r.error };
    continue;
  }
  const obj = g.computeWeightedAlphaComplex(c.points, c.maxSquaredRadius);
  assert.equal(complexDigest(simplicesToFlat(obj.simplices)), complexDigest(r.value.flat), `${c.name}: alpha Flat = object`);
  oracle.alpha[c.name] = { ordered: complexDigest(r.value.flat), count: r.value.flat.filtrations.length, dimension: obj.dimension };
}
log('alpha');

const out = join(here, 'oracle.json');
writeFileSync(out, JSON.stringify(oracle) + '\n');
log(`wrote ${out}`);
