// Records oracle.json for test/no_gudhi.test.mjs from a built dist/.
//
//   node test/fixtures/no_gudhi/record.mjs <path/to/dist> "<what was built>"
//
// The oracle describes the engine BEFORE GUDHI was taken out of the module, so
// run this against a build of the unmodified integration tree (the recording
// used `integrate/engine-2026-10` at f99fed34, wasm sha256 d377975a44ce...),
// never against the build under test. Where two paths of that build are meant
// to agree (a builder's complex, its Pipeline with simplices and its Handle's
// simplices; GUDHI's zigzag and the FastZigzag path), the recorder checks it
// and refuses to write anything if they do not.
//
// What is recorded, per call: complexes as SETS (each simplex as its vertex
// ids ascending plus the bits of its value; setDigest of ../flat_api/digest.mjs)
// and in the order returned (complexDigest), diagrams as multisets with every
// value bit (diagramSummary of ../engine_routing/digest.mjs: count, ordered,
// multiset, byDim; the sorted pairs themselves when there are at most 60),
// simplex pairs of getPersistentPairs as sorted lists, Betti numbers as
// arrays, zigzag barcodes as sorted lists (operation indices, or the bits of
// the filtration values), and the message of every refusal.
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import {
  GENERATOR_VERSION, FIELDS, INVALID_FIELDS, builderCases, builderErrorCases, explicitComplexCases,
  BETTI_VALUES, rawListCases, PERSISTENT_BETTI_WINDOWS, cubicalCases, cubicalErrorCases, zigzagCases,
  zigzagErrorCases,
} from './inputs.mjs';
import { diagramSummary, bitsOf, errorMessage, complexDigest } from '../engine_routing/digest.mjs';
import { setDigest, setListing, countsByDimension, closureAndMonotonicity } from '../flat_api/digest.mjs';
import { createHash } from 'node:crypto';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const api = await import(join(distDir, 'persistent_cohomology.js'));
const { GudhiPersistentCohomology, flatten } = api;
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

const diag = (flatPairs) => diagramSummary(flatPairs, { full: flatPairs.length <= 3 * 30 });
const sha = (text) => createHash('sha256').update(text).digest('hex');

/** A complex (FlatSimplices) as the oracle keeps it. */
function complexSummary(flat) {
  const n = flat.filtrations.length;
  const out = { count: n, set: setDigest(flat), ordered: complexDigest(flat), byDim: countsByDimension(flat) };
  if (n <= 40) out.listing = setListing(flat);
  const cm = closureAndMonotonicity(flat);
  out.missingFacets = cm.missing;
  out.inversions = cm.inversions;
  return out;
}

/** Extras of a builder result, without the complex arrays (typed arrays hashed). */
function extrasSummary(result) {
  const out = {};
  for (const [k, v] of Object.entries(result)) {
    if (k === 'vertices' || k === 'offsets' || k === 'filtrations') continue;
    out[k] = sha(JSON.stringify(v, (_key, x) => (ArrayBuffer.isView(x) ? Array.from(x) : typeof x === 'number' && !Number.isFinite(x) ? String(x) : x)));
  }
  return out;
}

// ---- the builder families: arity of the builder's own arguments, and its forms
const FAMILIES = {
  kfold: { arity: 4, flat: 'computeKFoldCoverComplex', pipeline: 'computeKFoldCoverPipeline', handle: 'buildKFoldCoverComplexHandle' },
  ellipsoidRips: { arity: 6, flat: 'computeEllipsoidRipsComplex', pipeline: 'computeEllipsoidRipsPipeline', handle: 'buildEllipsoidRipsComplexHandle' },
  ellipsoidCech: { arity: 6, flat: 'computeEllipsoidCechComplex', pipeline: 'computeEllipsoidCechPipeline', handle: 'buildEllipsoidCechComplexHandle' },
  wing: { arity: 6, flat: 'computeWingComplex', pipeline: 'computeWingPipeline', handle: 'buildWingComplexHandle' },
  box: { arity: 7, flat: 'computeBoxFiltration', pipeline: 'computeBoxFiltrationPipeline', handle: 'buildBoxFiltrationHandle' },
  cech: { arity: 4, flat: 'computeCechComplex', pipeline: 'computeCechPipeline', handle: 'buildCechComplexHandle' },
  witness: { arity: 5, flat: 'computeEuclideanWitnessComplex' },
  alpha: { arity: 2, flat: 'computeWeightedAlphaComplex', pipeline: 'computeWeightedAlphaPipeline', handle: 'buildWeightedAlphaComplexHandle' },
  delaunayCech: { arity: 4, flat: 'computeDelaunayCechComplex', pipeline: 'computeDelaunayCechPipeline', handle: 'buildDelaunayCechComplexHandle' },
  rips: { arity: 4, flat: 'computeRipsComplex', pipeline: 'computeRipsPipeline', handle: 'buildRipsComplexHandle' },
};

/** The builder's arguments padded to its arity, so coeffField and options land in place. */
const padded = (fam, args) => Array.from({ length: fam.arity }, (_, i) => args[i]);

const oracle = {
  recordedWith: builtFrom,
  generatorVersion: GENERATOR_VERSION,
  recordedAt: new Date().toISOString(),
  fields: FIELDS,
  builders: {},
  builderErrors: {},
  builderInvalidFields: {},
  explicit: {},
  raw: {},
  rawErrors: {},
  cubical: {},
  cubicalErrors: {},
  zigzag: {},
  zigzagErrors: {},
};

// ---- builders ------------------------------------------------------------------
for (const c of builderCases()) {
  const fam = FAMILIES[c.builder];
  const args = padded(fam, c.args);
  const entry = (oracle.builders[c.name] = { builder: c.builder, fields: c.fields });
  const flat = attempt(() => g[fam.flat](...args));
  if (flat.error !== undefined) {
    entry.complexError = flat.error;
  } else {
    entry.complex = complexSummary(flat.value);
    entry.extras = extrasSummary(flat.value);
    entry.twoCall = {};
    for (const p of c.fields) {
      const r = attempt(() => g.computePersistence(flat.value, p));
      entry.twoCall[p] = r.error !== undefined ? { error: r.error } : diag(r.value);
    }
  }
  if (fam.pipeline) {
    entry.pipeline = {};
    for (const p of c.fields) {
      const r = attempt(() => g[fam.pipeline](...args, p, {}));
      entry.pipeline[p] = r.error !== undefined ? { error: r.error } : { pairs: diag(r.value.pairs), extras: extrasSummary(r.value.extras) };
    }
    const w = attempt(() => g[fam.pipeline](...args, 2, { withSimplices: true }));
    if (w.error !== undefined) {
      entry.pipelineWithSimplices = { error: w.error };
    } else {
      entry.pipelineWithSimplices = { pairs: diag(w.value.pairs), complexSet: setDigest(w.value.complex) };
      // The Čech Pipeline and Handle hold the Delaunay–Čech complex for points
      // in dimension 1 to 3, the full Čech complex above.
      const sameComplex = !(c.builder === 'cech' && c.args[1] <= 3);
      if (entry.complex && sameComplex) assert.equal(entry.pipelineWithSimplices.complexSet, entry.complex.set, `${c.name}: Pipeline complex = flat complex`);
      assert.equal(entry.pipelineWithSimplices.pairs.ordered, entry.pipeline[2].pairs.ordered, `${c.name}: Pipeline pairs with and without simplices`);
    }
    const before = g.complexHandleCount();
    const h = attempt(() => g[fam.handle](...args));
    if (h.error !== undefined) {
      entry.handle = { error: h.error };
    } else {
      const handle = h.value;
      const hs = handle.simplices();
      entry.handle = { numSimplices: handle.numSimplices, simplicesSet: setDigest(hs), simplicesOrdered: complexDigest(hs), extras: extrasSummary(handle.extras), persistence: {} };
      for (const p of c.fields) {
        const r = attempt(() => handle.persistence(p));
        entry.handle.persistence[p] = r.error !== undefined ? { error: r.error } : diag(r.value);
      }
      const again = attempt(() => handle.persistence(2));
      if (again.error === undefined) assert.equal(diag(again.value).ordered, entry.handle.persistence[2].ordered, `${c.name}: Handle persistence repeated`);
      handle.dispose();
      assert.equal(g.complexHandleCount(), before, `${c.name}: handle freed`);
      for (const p of INVALID_FIELDS.slice(0, 2)) {
        const h2 = g[fam.handle](...args);
        entry.handle[`invalidField_${p}`] = attempt(() => h2.persistence(p)).error ?? null;
        h2.dispose();
      }
    }
  }
  log('builder', c.name, entry.complex ? entry.complex.count : entry.complexError);
}
for (const e of builderErrorCases()) {
  const fam = FAMILIES[e.builder];
  const args = padded(fam, e.args);
  const before = fam.handle ? g.complexHandleCount() : 0;
  oracle.builderErrors[e.name] = {
    flat: attempt(() => g[fam.flat](...args)).error ?? null,
    pipeline: fam.pipeline ? attempt(() => g[fam.pipeline](...args, 2, {})).error ?? null : undefined,
    handle: fam.handle ? attempt(() => { const h = g[fam.handle](...args); h.dispose(); }).error ?? null : undefined,
  };
  if (fam.handle) assert.equal(g.complexHandleCount(), before, `${e.name}: no handle leaked`);
}
{
  // Invalid fields on every Pipeline (the builder's own errors come first).
  const small = {
    kfold: [[0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1], 1, undefined, 3],
    ellipsoidRips: [[0, 0, 1, 0, 0, 1, 1, 1], 2, 3, 2, 2, undefined],
    ellipsoidCech: [[0, 0, 1, 0, 0, 1, 1, 1], 2, 3, 2, 2, undefined],
    wing: [[1, 0, 0, 1, -1, 0, 0, -1], 0.5, 1, 3, 2, Infinity],
    box: [[0, 0, 1, 0, 0, 1, 1, 1], 2, 0.25, 0.5, undefined, 2, false],
    cech: [[0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1, 1], 4, 1, 3],
  };
  for (const [name, a] of Object.entries(small)) {
    const fam = FAMILIES[name];
    const args = padded(fam, a);
    const out = {};
    for (const p of INVALID_FIELDS) out[String(p)] = attempt(() => g[fam.pipeline](...args, p, {})).error ?? null;
    oracle.builderInvalidFields[name] = out;
  }
}
log('builder errors');

// ---- explicit complexes ----------------------------------------------------------
for (const c of explicitComplexCases()) {
  const flat = flatten(c.simplices);
  const entry = (oracle.explicit[c.name] = { complex: complexSummary(flat), persistence: {}, betti: {}, curve: {} });
  for (const p of c.fields) {
    const r = attempt(() => g.computePersistence(flat, p));
    entry.persistence[p] = r.error !== undefined ? { error: r.error } : diag(r.value);
  }
  for (const p of [2, 3]) {
    entry.betti[p] = BETTI_VALUES.map((t) => {
      const r = attempt(() => Array.from(g.computeBettiNumbers(flat, t, p)));
      return r.error !== undefined ? { error: r.error } : r.value;
    });
    const r = attempt(() => g.computeBettiCurve(flat, BETTI_VALUES, p).map((u) => Array.from(u)));
    entry.curve[p] = r.error !== undefined ? { error: r.error } : r.value;
  }
}
log('explicit complexes');

// ---- raw exports -------------------------------------------------------------------
function simplexPairsOf(vector) {
  const out = [];
  try {
    for (let i = 0; i < vector.size(); i++) {
      const p = vector.get(i);
      const take = (v) => { try { return Array.from({ length: v.size() }, (_, j) => v.get(j)).sort((a, b) => a - b); } finally { v.delete(); } };
      try {
        out.push({ dimension: p.dimension, birth_simplex: take(p.birth_simplex), death_simplex: take(p.death_simplex), birth: bitsOf(p.birth_time), death: bitsOf(p.death_time) });
      } finally { p.delete(); }
    }
  } finally { vector.delete(); }
  return out;
}
const pairKey = (p) => `${p.dimension}|${p.birth_simplex.join(',')}|${p.death_simplex.join(',')}|${p.birth}|${p.death}`;
function intVector(v) {
  try { return Array.from({ length: v.size() }, (_, i) => v.get(i)); } finally { v.delete(); }
}
for (const c of rawListCases()) {
  const entry = (oracle.raw[c.name] = { pairs: {}, diagram: {}, persistentBetti: {}, persistentBettiNumber: {} });
  let vec;
  try {
    vec = g.buildVectorSimplexData(c.simplices);
  } catch (error) {
    entry.buildError = String(error.message ?? error);
    continue;
  }
  try {
    for (const p of c.fields) {
      const r = attempt(() => simplexPairsOf(module.getPersistentPairs(vec, p)));
      if (r.error !== undefined) {
        entry.pairs[p] = { error: r.error };
        continue;
      }
      const list = r.value.slice().sort((a, b) => (pairKey(a) < pairKey(b) ? -1 : pairKey(a) > pairKey(b) ? 1 : 0));
      entry.pairs[p] = list.length <= 30 ? list : { count: list.length, digest: sha(list.map(pairKey).join('\n')) };
      const flat = new Float64Array(3 * r.value.length);
      r.value.forEach((q, i) => {
        flat[3 * i] = q.dimension;
        flat[3 * i + 1] = new Float64Array(new BigUint64Array([BigInt(`0x${q.birth}`)]).buffer)[0];
        flat[3 * i + 2] = new Float64Array(new BigUint64Array([BigInt(`0x${q.death}`)]).buffer)[0];
      });
      entry.diagram[p] = diag(flat);
    }
    for (const p of [2, 3]) {
      entry.persistentBetti[p] = PERSISTENT_BETTI_WINDOWS.map(([b, d]) => {
        const r = attempt(() => intVector(module.computePersistentBettiNumbers(vec, b, d, p)));
        return r.error !== undefined ? { error: r.error } : r.value;
      });
      entry.persistentBettiNumber[p] = PERSISTENT_BETTI_WINDOWS.map(([b, d]) =>
        [-1, 0, 1, 2, 3, 7].map((dim) => {
          const r = attempt(() => module.computePersistentBettiNumber(vec, dim, b, d, p));
          return r.error !== undefined ? { error: r.error } : r.value;
        })
      );
    }
  } finally {
    vec.delete();
  }
}
{
  // Raw exports on empty input and invalid fields.
  const vec = g.buildVectorSimplexData([]);
  try {
    oracle.rawErrors.emptyPairs = attempt(() => simplexPairsOf(module.getPersistentPairs(vec, 2)));
    oracle.rawErrors.emptyBetti = attempt(() => intVector(module.computePersistentBettiNumbers(vec, 0, 1, 2)));
  } finally { vec.delete(); }
  const tri = g.buildVectorSimplexData([{ vertices: [0, 1, 2], filtration: 1 }]);
  try {
    for (const p of [4, 1, 0, -3, 46349]) {
      oracle.rawErrors[`pairs_field_${p}`] = attempt(() => simplexPairsOf(module.getPersistentPairs(tri, p))).error ?? null;
      oracle.rawErrors[`betti_field_${p}`] = attempt(() => intVector(module.computePersistentBettiNumbers(tri, 0, 1, p))).error ?? null;
    }
  } finally { tri.delete(); }
}
log('raw exports');

// ---- cubical ------------------------------------------------------------------------
for (const c of cubicalCases()) {
  const entry = (oracle.cubical[c.name] = { dims: c.dims, fields: {} });
  for (const p of c.fields) {
    const r = attempt(() => g.computeCubicalPersistence(c.dims, c.data, p));
    entry.fields[p] = r.error !== undefined ? { error: r.error } : diag(r.value);
    if (r.error === undefined) {
      const t = g.computeCubicalPersistence(c.dims, Float64Array.from(c.data), p);
      assert.equal(diag(t).ordered, entry.fields[p].ordered, `${c.name}: typed = plain`);
    }
  }
}
for (const e of cubicalErrorCases()) {
  oracle.cubicalErrors[e.name] = attempt(() => g.computeCubicalPersistence(e.dims, e.data, 2)).error ?? null;
}
for (const p of INVALID_FIELDS) {
  oracle.cubicalErrors[`field_${p}_1d`] = attempt(() => g.computeCubicalPersistence([5], [1, 0, 2, 0, 1], p)).error ?? null;
  oracle.cubicalErrors[`field_${p}_4d`] = attempt(() => g.computeCubicalPersistence([2, 2, 2, 2], new Array(16).fill(0).map((_, i) => i % 3), p)).error ?? null;
}
log('cubical');

// ---- zigzag ---------------------------------------------------------------------------
const indexForm = (bars) => bars.map((b) => [b.dimension, b.birth_index, b.death_index]).sort((x, y) => x[0] - y[0] || x[1] - y[1] || x[2] - y[2]);
const valueForm = (bars) =>
  bars.map((b) => [b.dimension, b.birth_value, b.death_value])
    .sort((x, y) => x[0] - y[0] || x[1] - y[1] || x[2] - y[2])
    .map(([d, b, e]) => [d, bitsOf(b), bitsOf(e)]);
const listOrDigest = (list) => (list.length <= 60 ? list : { count: list.length, digest: sha(JSON.stringify(list)) });
for (const c of zigzagCases()) {
  const idx = g.computeZigzagPersistence(c.ops);
  const fast = g.computeZigzagPersistenceFast(c.ops);
  const fil = g.computeFilteredZigzagPersistence(c.ops);
  const filFast = g.computeFilteredZigzagPersistenceFast(c.ops);
  const a = indexForm(idx.bars), b = indexForm(fast.bars);
  assert.deepEqual(a, b, `${c.name}: GUDHI zigzag = FastZigzag (index)`);
  const fa = valueForm(fil.bars), fb = valueForm(filFast.bars);
  assert.deepEqual(fa, fb, `${c.name}: GUDHI zigzag = FastZigzag (filtered)`);
  oracle.zigzag[c.name] = {
    numOperations: c.ops.length,
    index: listOrDigest(a), indexCount: a.length,
    filtered: listOrDigest(fa), filteredCount: fa.length,
    numOperationsReported: [idx.numOperations, fil.numOperations],
  };
}
for (const e of zigzagErrorCases()) {
  oracle.zigzagErrors[e.name] = {
    index: attempt(() => g.computeZigzagPersistence(e.ops)).error ?? null,
    filtered: attempt(() => g.computeFilteredZigzagPersistence(e.ops)).error ?? null,
    indexFast: attempt(() => g.computeZigzagPersistenceFast(e.ops)).error ?? null,
    filteredFast: attempt(() => g.computeFilteredZigzagPersistenceFast(e.ops)).error ?? null,
  };
}
log('zigzag');

assert.equal(g.complexHandleCount(), 0, 'no handle left');
const out = join(here, 'oracle.json');
// One line per case: small diffs, a compact file.
const lines = ['{'];
const top = Object.entries(oracle);
top.forEach(([k, v], i) => {
  const comma = i + 1 < top.length ? ',' : '';
  if (v && typeof v === 'object' && !Array.isArray(v) && Object.keys(v).length > 0 && typeof Object.values(v)[0] === 'object') {
    lines.push(`${JSON.stringify(k)}: {`);
    const inner = Object.entries(v);
    inner.forEach(([k2, v2], j) => lines.push(`  ${JSON.stringify(k2)}: ${JSON.stringify(v2)}${j + 1 < inner.length ? ',' : ''}`));
    lines.push(`}${comma}`);
  } else {
    lines.push(`${JSON.stringify(k)}: ${JSON.stringify(v)}${comma}`);
  }
});
lines.push('}');
writeFileSync(out, `${lines.join('\n')}\n`);
log('wrote', out);
