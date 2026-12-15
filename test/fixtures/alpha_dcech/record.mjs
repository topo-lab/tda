// Records oracle.json for test/alpha_dcech_oracle.test.mjs from a built dist/.
//
//   node test/fixtures/alpha_dcech/record.mjs <path/to/dist> "<what was built>"
//   node test/fixtures/alpha_dcech/record.mjs <path/to/dist> "<what was built>" \
//       --rerecord "<why the result changed>" "<case name>" ...
//       records the named cases again (public or module), keeps each old
//       entry under `before` (an entry re-recorded before is nested whole)
//       and the reason under `rerecorded`; for a deliberate behaviour change
//       only.
//   node test/fixtures/alpha_dcech/record.mjs <path/to/dist> "<what was built>" --add
//       records the cases of inputs.mjs that oracle.json does not have yet
//       (each gets `addedFrom`); from a build of the unmodified tree.
//
// Record from the reference build, never from the build under test.
// Every result is called twice; a
// result that moves between calls stops the recording.
//
// Per public case: the complex (sha256 of every simplex, its position and
// every value bit; the full list as hex bits up to 60 simplices), the diagram
// over Z/2 and Z/3 as the API returns it, whether the persistence call's
// complex is the builder's, and the module pipeline's raw pairs (zero-length
// pairs included) over Z/2. A refusal: its class and message as the API
// throws them.
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { cases, rawCases } from './inputs.mjs';
import { complexDigest, pairsDigest, dimensionCounts, hexBits } from '../alpha_oracle/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));

/** A diagram's pairs as [dimension, birth, death] * m, dimension after dimension. */
function triplets(D) {
  const o = [];
  D.pairs.forEach((p, k) => {
    for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  });
  return Float64Array.from(o);
}

function attempt(run) {
  try {
    return run();
  } catch (e) {
    return { error: `${e.constructor.name}: ${e.message}` };
  }
}

function complexSummary(cx) {
  const out = { sha256: complexDigest(cx), count: cx.filtrations.length, counts: dimensionCounts(cx) };
  if (cx.filtrations.length <= 60) {
    const bits = hexBits(cx.filtrations);
    out.simplices = bits.map((b, i) => `${Array.from(cx.vertices.subarray(cx.offsets[i], cx.offsets[i + 1])).join(',')}:${b}`);
  }
  return out;
}

const pairsSummary = (t) => ({ sha256: pairsDigest(t), count: t.length / 3 });

/** The module's [x, y, z, w] array and cutoff for an alpha case (complex.ts, alphaArgs). */
function alphaModuleArgs(c) {
  const n = c.coords.length / 3;
  const coords = new Float64Array(4 * n);
  for (let i = 0; i < n; i++) {
    for (let k = 0; k < 3; k++) coords[4 * i + k] = c.coords[3 * i + k];
    coords[4 * i + 3] = c.opts.weights ? c.opts.weights[i] : 0;
  }
  const max = c.opts.maxSquaredRadius ?? Infinity;
  return [coords, Number.isFinite(max) ? max : 0];
}

function rawResult(r) {
  if (r.groupedPairs) {
    const pairs = triplets({ pairs: r.groupedPairs });
    const out = pairs.length ? { empty: false, pairs: pairsSummary(pairs) } : { empty: true };
    if (r.simplices) out.simplices = complexSummary(r.simplices);
    return out;
  }
  if (r.pairs !== undefined || r.empty !== undefined) {
    const out = { empty: r.empty === true };
    if (r.pairs) out.pairs = pairsSummary(Float64Array.from(r.pairs));
    if (r.simplices) out.simplices = complexSummary(r.simplices);
    return out;
  }
  return complexSummary(r);
}

/** One public case, reduced to digests (or error texts). */
export function runCase(api, call, c) {
  const pc = { coords: Float64Array.from(c.coords), d: c.d };
  const [build, persist] = c.fn === 'alpha' ? [api.alphaComplex, api.alphaPersistence] : [api.delaunayCechComplex, api.cechPersistence];
  const out = {};
  let builderDigest = null;
  out.complex = attempt(() => {
    const s = complexSummary(build(pc, c.opts));
    builderDigest = s.sha256;
    return s;
  });
  out.z2 = attempt(() => {
    const D = persist(pc, { ...c.opts, coeff: 2, complex: true });
    return { ...pairsSummary(triplets(D)), complexIsTheBuilders: complexDigest(D.complex) === builderDigest };
  });
  out.z3 = attempt(() => pairsSummary(triplets(persist(pc, { ...c.opts, coeff: 3 }))));
  out.raw = attempt(() => {
    if (c.fn === 'alpha') {
      const [coords, cutoff] = alphaModuleArgs(c);
      return rawResult(call((m) => m.weightedAlphaPipeline(coords, cutoff, 2, false, NaN, 0)));
    }
    const cap = c.opts.maxSimplexDim ?? 3;
    return rawResult(call((m) => m.cechPipeline(pc.coords, c.d, c.opts.maxRadius, cap, 2, false)));
  });
  return out;
}

/** One case of the module's own entry points. */
export function runRaw(call, c) {
  const args = c.args.map((a) => (Array.isArray(a) ? Float64Array.from(a) : a));
  return attempt(() => rawResult(call((m) => m[c.fn](...args))));
}

export function summarize(api, call) {
  const out = { cases: {}, raw: {} };
  for (const c of cases()) {
    if (out.cases[c.name]) throw new Error(`duplicate case ${c.name}`);
    const first = runCase(api, call, c);
    if (JSON.stringify(runCase(api, call, c)) !== JSON.stringify(first)) throw new Error(`${c.name}: the result moved between calls`);
    out.cases[c.name] = { fn: c.fn, d: c.d, n: c.coords.length / c.d, covers: c.covers, ...first };
  }
  for (const c of rawCases()) {
    if (out.raw[c.name]) throw new Error(`duplicate raw case ${c.name}`);
    const first = runRaw(call, c);
    if (JSON.stringify(runRaw(call, c)) !== JSON.stringify(first)) throw new Error(`${c.name}: the result moved between calls`);
    out.raw[c.name] = { fn: c.fn, covers: c.covers, ...first };
  }
  return out;
}

if (process.argv[1] === fileURLToPath(import.meta.url)) {
  const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
  const builtFrom = process.argv[3] ?? '(unspecified)';
  const api = await import(pathToFileURL(join(distDir, 'index.js')).href);
  const { call } = await import(pathToFileURL(join(distDir, 'load.js')).href);
  await api.load();
  if (process.argv[4] === '--add') {
    const oracle = JSON.parse(readFileSync(join(here, 'oracle.json'), 'utf8'));
    for (const c of cases()) {
      if (oracle.cases[c.name]) continue;
      oracle.cases[c.name] = { fn: c.fn, d: c.d, n: c.coords.length / c.d, covers: c.covers, ...runCase(api, call, c), addedFrom: builtFrom };
      console.log(`added ${c.name}`);
    }
    for (const c of rawCases()) {
      if (oracle.raw[c.name]) continue;
      oracle.raw[c.name] = { fn: c.fn, covers: c.covers, ...runRaw(call, c), addedFrom: builtFrom };
      console.log(`added ${c.name}`);
    }
    writeFileSync(join(here, 'oracle.json'), `${JSON.stringify(oracle, null, 1)}\n`);
  } else if (process.argv[4] === '--rerecord') {
    const reason = process.argv[5];
    const names = process.argv.slice(6);
    if (!reason || names.length === 0) throw new Error('--rerecord needs a reason and case names');
    const oracle = JSON.parse(readFileSync(join(here, 'oracle.json'), 'utf8'));
    const pub = new Map(cases().map((c) => [c.name, c]));
    const raw = new Map(rawCases().map((c) => [c.name, c]));
    for (const name of names) {
      const group = pub.has(name) ? 'cases' : raw.has(name) ? 'raw' : null;
      if (!group || !oracle[group][name]) throw new Error(`no case ${name}`);
      const old = oracle[group][name];
      const { before, rerecorded, addedFrom, ...plain } = old;
      const c = group === 'cases' ? pub.get(name) : raw.get(name);
      const now = group === 'cases' ? runCase(api, call, c) : runRaw(call, c);
      const head = group === 'cases' ? { fn: c.fn, d: c.d, n: c.coords.length / c.d, covers: c.covers } : { fn: c.fn, covers: c.covers };
      oracle[group][name] = { ...head, ...now, ...(addedFrom ? { addedFrom } : {}), rerecorded: { from: builtFrom, reason }, before: before ? old : plain };
      console.log(`re-recorded ${name}`);
    }
    writeFileSync(join(here, 'oracle.json'), `${JSON.stringify(oracle, null, 1)}\n`);
  } else {
    const oracle = { recorded: new Date().toISOString().slice(0, 10), builtFrom, ...summarize(api, call) };
    writeFileSync(join(here, 'oracle.json'), `${JSON.stringify(oracle, null, 1)}\n`);
    const errors = Object.values(oracle.raw).filter((r) => r.error).length;
    console.log(`recorded ${Object.keys(oracle.cases).length} public cases and ${Object.keys(oracle.raw).length} module cases (${errors} refusals)`);
  }
}
