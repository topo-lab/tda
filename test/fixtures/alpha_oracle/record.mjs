// Records oracle.json for test/alpha_oracle.test.mjs from a built dist/.
//
//   node test/fixtures/alpha_oracle/record.mjs <path/to/dist> "<what was built>"
//
// The oracle is meant to describe the engine BEFORE a change, so run this
// against a build of the unmodified tree (the 2026-10-04 recording used a
// build of feat/flat-abi at 683055fd), never against the build under test.
// Every path (legacy object method, Flat, Pipeline, Handle, and the two-call
// computeWeightedAlphaComplex + computePersistence) is run, and the recorder
// refuses to write anything if they disagree with each other on that build.
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GENERATOR_VERSION, oracleCases, errorCases, nanValueCases, INVALID_FIELDS } from './inputs.mjs';
import {
  complexDigest, simplicesToFlat, pairsToFlat, pairsDigest, dimensionCounts,
  pairCounts, hexBits, errorMessage, coordsOf,
} from './digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const { GudhiPersistentCohomology } = await import(join(distDir, 'persistent_cohomology.js'));
const g = new GudhiPersistentCohomology();
await g.initialize();
const module = g.module;

const MAX_PRIME = 46337;
const fullComplex = (flat) => ({
  offsets: Array.from(flat.offsets),
  vertices: Array.from(flat.vertices),
  filtrationBits: hexBits(flat.filtrations),
});
const fullPairs = (flatPairs) => ({
  dimensions: Array.from(flatPairs.filter((_, i) => i % 3 === 0)),
  birthBits: hexBits(flatPairs.filter((_, i) => i % 3 === 1)),
  deathBits: hexBits(flatPairs.filter((_, i) => i % 3 === 2)),
});

function recordCase(c) {
  const { points, maxSquaredRadius: r } = c;
  const entry = { n: points.length, maxSquaredRadius: r ?? null, fields: c.fields, covers: c.covers ?? '' };
  if (!c.deterministic) {
    // Counts only, and only if they do not move between calls.
    const seen = new Set();
    for (let k = 0; k < 6; k++) seen.add(JSON.stringify(dimensionCounts(g.computeWeightedAlphaComplexFlat(points, r).flat)));
    entry.deterministic = false;
    entry.dimensionCounts = seen.size === 1 ? JSON.parse([...seen][0]) : null;
    return entry;
  }
  const legacyError = errorMessage(module, () => g.computeWeightedAlphaComplex(points, r));
  if (legacyError !== null) {
    entry.error = {
      legacy: legacyError,
      flat: errorMessage(module, () => g.computeWeightedAlphaComplexFlat(points, r)),
      pipeline: errorMessage(module, () => g.computeWeightedAlphaPipeline(points, r, 2)),
      handle: errorMessage(module, () => g.buildWeightedAlphaComplexHandle(points, r).dispose()),
    };
    assert.equal(g.complexHandleCount(), 0);
    return entry;
  }
  const legacy = g.computeWeightedAlphaComplex(points, r);
  const legacyFlat = simplicesToFlat(legacy.simplices);
  const digest = complexDigest(legacyFlat);
  entry.complex = {
    sha256: digest,
    count: legacy.simplices.length,
    vertices: legacy.vertices,
    dimension: legacy.dimension,
    dimensionCounts: legacy.dimensionCounts,
  };
  if (c.full) entry.complex.full = fullComplex(legacyFlat);

  // Internal consistency of the recording build: every path, one complex.
  const flat = g.computeWeightedAlphaComplexFlat(points, r);
  assert.equal(complexDigest(flat.flat), digest, `${c.name}: Flat`);
  const handle = g.buildWeightedAlphaComplexHandle(points, r);
  try {
    assert.equal(handle.numSimplices, legacy.simplices.length);
    assert.equal(complexDigest(handle.simplices().flat), digest, `${c.name}: Handle`);
    entry.pairs = {};
    for (const field of [...c.fields, ...(c.full ? [MAX_PRIME] : [])]) {
      const pipeError = errorMessage(module, () => g.computeWeightedAlphaPipeline(points, r, field));
      if (pipeError !== null) {
        entry.pairs[field] = { error: pipeError };
        assert.equal(errorMessage(module, () => handle.persistence(field)), pipeError, `${c.name}: handle error`);
        if (field !== MAX_PRIME) {
          assert.equal(errorMessage(module, () => g.computePersistence(legacy.simplices, field)), pipeError, `${c.name}: two-call error`);
        }
        continue;
      }
      const pipe = g.computeWeightedAlphaPipeline(points, r, field, { withSimplices: field === 2 });
      if (field === 2) assert.equal(complexDigest(pipe.complex.flat), digest, `${c.name}: Pipeline complex`);
      const pairs = pipe.persistence.flatPairs;
      const pd = pairsDigest(pairs);
      assert.equal(pairsDigest(handle.persistence(field).flatPairs), pd, `${c.name}: Handle pairs Z/${field}`);
      if (field !== MAX_PRIME) {
        assert.equal(pairsDigest(pairsToFlat(g.computePersistence(legacy.simplices, field).pairs)), pd, `${c.name}: two-call Z/${field}`);
      }
      entry.pairs[field] = { sha256: pd, count: pairs.length / 3, perDimension: pairCounts(pairs) };
      if (c.full) entry.pairs[field].full = fullPairs(pairs);
    }
  } finally {
    handle.dispose();
  }
  assert.equal(g.complexHandleCount(), 0);
  return entry;
}

const started = Date.now();
const cases = {};
for (const c of oracleCases()) {
  const t0 = Date.now();
  cases[c.name] = recordCase(c);
  console.log(`${c.name}: ${Date.now() - t0} ms`);
}

// Errors: every entry point, same input.
const errors = {};
for (const e of errorCases()) {
  errors[e.name] = {
    legacy: errorMessage(module, () => g.computeWeightedAlphaComplex(e.points, e.maxSquaredRadius)),
    flat: errorMessage(module, () => g.computeWeightedAlphaComplexFlat(e.points, e.maxSquaredRadius)),
    pipeline: errorMessage(module, () => g.computeWeightedAlphaPipeline(e.points, e.maxSquaredRadius, 2)),
    handle: errorMessage(module, () => g.buildWeightedAlphaComplexHandle(e.points, e.maxSquaredRadius).dispose()),
  };
}
assert.equal(g.complexHandleCount(), 0);

// Valid input, invalid coefficient field: wrapper paths and raw exports.
const valid = oracleCases().find((c) => c.name === 'tetra_4_weighted').points;
const fieldErrors = {};
for (const field of INVALID_FIELDS) {
  const handle = g.buildWeightedAlphaComplexHandle(valid);
  fieldErrors[field] = {
    pipeline: errorMessage(module, () => g.computeWeightedAlphaPipeline(valid, undefined, field)),
    handle: errorMessage(module, () => handle.persistence(field)),
    twoCall: errorMessage(module, () => g.computePersistence(g.computeWeightedAlphaComplex(valid).simplices, field)),
    rawPipeline: errorMessage(module, () => module.weightedAlphaPipeline(coordsOf(valid), 0, field, false)),
    rawHandle: errorMessage(module, () => module.complexHandlePersistence(handle.id, field)),
  };
  handle.dispose();
}
for (const field of [-3, 9, 46338]) {
  const handle = g.buildWeightedAlphaComplexHandle(valid);
  fieldErrors[field] = {
    rawPipeline: errorMessage(module, () => module.weightedAlphaPipeline(coordsOf(valid), 0, field, false)),
    rawHandle: errorMessage(module, () => module.complexHandlePersistence(handle.id, field)),
  };
  handle.dispose();
}
const freed = g.buildWeightedAlphaComplexHandle(valid);
const freedId = freed.id;
freed.dispose();
// Handle ids depend on how many handles the instance made before, so the id
// is recorded as <id>.
const withoutId = (message) => (message === null ? null : message.split(String(freedId)).join('<id>'));
const handleErrors = {
  rawSimplicesOfFreedHandle: withoutId(errorMessage(module, () => module.complexHandleSimplices(freedId))),
  rawPersistenceOfFreedHandle: withoutId(errorMessage(module, () => module.complexHandlePersistence(freedId, 2))),
  rawFreeOfFreedHandle: module.complexHandleFree(freedId),
  persistenceAfterDispose: withoutId(errorMessage(module, () => freed.persistence())),
};
assert.equal(g.complexHandleCount(), 0);

// NaN-valued filtrations: what the recording build did, for the record only
// (undefined behaviour there; see nanValueCases). Last, on a fresh instance,
// because a wasm trap does not unwind the C++ stack.
const nanValues = {};
for (const c of nanValueCases()) {
  const fresh = new GudhiPersistentCohomology();
  await fresh.initialize();
  const describe = (run) => {
    try {
      const out = run();
      return out === undefined ? 'returned' : out;
    } catch (error) {
      return `threw: ${errorMessage(fresh.module, () => { throw error; })}`;
    }
  };
  nanValues[c.name] = {
    note: 'Observed on the recording build only; NaN reached std::stable_sort through the simplex tree (undefined behaviour). Not compared.',
    legacy: describe(() => {
      const s = fresh.computeWeightedAlphaComplex(c.points).simplices;
      return `returned ${s.length} simplices, ${s.filter((x) => Number.isNaN(x.filtration)).length} with a NaN value`;
    }),
    pipeline: describe(() => `returned ${fresh.computeWeightedAlphaPipeline(c.points).persistence.pairs.length} pairs`),
  };
}

let buildInfo = null;
try {
  buildInfo = JSON.parse(readFileSync(join(distDir, 'build_info.json'), 'utf8'));
} catch {
  // a dist without build_info.json still records
}
const oracle = {
  about:
    'Weighted alpha oracle: digests of every simplex stream and diagram the public API returned on ' +
    'the build named in recordedWith. Inputs: inputs.mjs (seeded). Written by record.mjs; checked by ' +
    'test/alpha_oracle.test.mjs.',
  recordedWith: { builtFrom, buildInfo, node: process.version, date: new Date().toISOString().slice(0, 10) },
  generatorVersion: GENERATOR_VERSION,
  cases,
  errors,
  fieldErrors,
  handleErrors,
  nanValues,
};
writeFileSync(join(here, 'oracle.json'), JSON.stringify(oracle, null, 1) + '\n');
console.log(`wrote oracle.json (${Object.keys(cases).length} cases) in ${Date.now() - started} ms`);
