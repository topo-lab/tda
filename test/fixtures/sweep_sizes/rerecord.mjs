// Re-records, in oracle.json, the named cases whose result changed on
// purpose, with the calls and summaries of sweep_sizes.test.mjs (copied
// below; keep them in step). The old entry stays under `before` (an entry
// re-recorded before is nested whole), the build and the reason under
// `rerecorded`. For a deliberate behaviour change only, in its own commit.
//
//   node test/fixtures/sweep_sizes/rerecord.mjs <path/to/dist> "<what was built>" "<reason>" <alpha|delaunayCech> <case>...
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { alphaCases, delaunayCechCases } from './inputs.mjs';
import { complexDigest, setDigest, countsByDimension, simplexTreeOrder, diagramSummary } from '../flat_api/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const [distArg, builtFrom, reason, group, ...names] = process.argv.slice(2);
if (!distArg || !builtFrom || !reason || !['alpha', 'delaunayCech'].includes(group) || names.length === 0) {
  throw new Error('usage: rerecord.mjs <dist> <built from> <reason> <alpha|delaunayCech> <case>...');
}
const tda = await import(pathToFileURL(join(resolve(distArg), 'index.js')).href);
await tda.load();

/** A diagram as the 0.2 flat [dimension, birth, death] * m, dimension after dimension. */
const triplets = (D) => Float64Array.from(D.pairs.flatMap((p, k) => {
  const o = [];
  for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  return o;
}));

/** Lexicographic comparison of two vertex lists. */
function lex(a, b) {
  for (let j = 0; j < Math.min(a.length, b.length); j++) if (a[j] !== b[j]) return a[j] - b[j];
  return a.length - b.length;
}

/**
 * Whether a complex is in the documented order: vertex ids increasing within
 * a simplex; simplices by value (-0 equal to +0), then dimension, then
 * lexicographically on the vertex lists, no simplex twice. Returns the first
 * violation, or null.
 */
function documentedOrderViolation(flat) {
  let prev = null;
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const ids = Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1]));
    for (let j = 1; j < ids.length; j++) if (!(ids[j - 1] < ids[j])) return `simplex ${i} [${ids}] is not in increasing vertex order`;
    const value = flat.filtrations[i];
    if (prev !== null) {
      const c = prev.value < value ? -1 : prev.value > value ? 1 : prev.ids.length - ids.length || lex(prev.ids, ids);
      if (!(c < 0)) return `simplex ${i} [${ids}] at ${value} comes after [${prev.ids}] at ${prev.value}`;
    }
    prev = { ids, value };
  }
  return null;
}

/**
 * A complex as the oracle keeps it: counts, set digest, counts per dimension,
 * and the ordered digest of the complex re-sorted into the 0.2 simplex-tree
 * order; with the documented-order check of the complex as returned.
 */
function complexSummary(flat) {
  return {
    count: flat.filtrations.length,
    ordered: complexDigest(simplexTreeOrder(flat)),
    set: setDigest(flat),
    byDim: countsByDimension(flat),
    documentedOrder: documentedOrderViolation(flat),
  };
}

/** A diagram as the oracle keeps it (as recorded: full pairs up to 30). */
function diagram(D) {
  const flat = triplets(D);
  return diagramSummary(flat, { full: flat.length <= 3 * 30 });
}

/** The 0.2 Pipeline's summary: the pairs, and the complex when it came back. */
function pipelineSummary(r) {
  const out = { pairs: diagram(r) };
  if (r.complex) out.complex = complexSummary(r.complex);
  return out;
}

/** The 0.2 handle's summary, from the complex and its persistence in two calls. */
function twoCallSummary(complex) {
  return {
    numSimplices: complex.filtrations.length,
    simplices: complexSummary(complex),
    persistence: diagram(tda.persistence(complex, { coeff: 2 })),
    persistence3: diagram(tda.persistence(complex, { coeff: 3 })),
  };
}

/** { error } or the summary of a call. */
function one(run, shape) {
  let value;
  try {
    value = run();
  } catch (error) {
    return { error: error.message };
  }
  return shape(value);
}

/** The alpha cases' [x, y, z, weight] per point as a point cloud and the weights. */
function alphaInput(c) {
  const n = c.points.length / 4;
  const coords = new Float64Array(3 * n);
  const weights = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    coords[3 * i] = c.points[4 * i];
    coords[3 * i + 1] = c.points[4 * i + 1];
    coords[3 * i + 2] = c.points[4 * i + 2];
    weights[i] = c.points[4 * i + 3];
  }
  return { points: { coords, d: 3 }, weights };
}

/**
 * The 0.2 calls of runAlpha (fixtures/sweep_sizes/run.mjs), in 0.3:
 * computeWeightedAlphaComplex → alphaComplex; computeWeightedAlphaPipeline →
 * alphaPersistence (withSimplices → complex: true); the handle → alphaComplex
 * then persistence.
 */
function runAlpha(c) {
  const { points, weights } = alphaInput(c);
  return {
    complex: one(() => tda.alphaComplex(points, { weights }), complexSummary),
    pipeline: one(() => tda.alphaPersistence(points, { weights, coeff: 2 }), pipelineSummary),
    pipelineWithSimplices: one(() => tda.alphaPersistence(points, { weights, coeff: 2, complex: true }), pipelineSummary),
    pipelineZ3: one(() => tda.alphaPersistence(points, { weights, coeff: 3 }), pipelineSummary),
    cutoff: one(() => tda.alphaComplex(points, { weights, maxSquaredRadius: 0.05 }), complexSummary),
    handle: one(() => tda.alphaComplex(points, { weights }), twoCallSummary),
  };
}

/**
 * The 0.2 calls of runDelaunayCech, in 0.3: computeDelaunayCechComplex →
 * delaunayCechComplex; computeDelaunayCechPipeline and computeCechPipeline →
 * cechPersistence (for points in dimension 1 to 3 computed on the
 * Delaunay–Čech complex, as both were); the Delaunay–Čech handle →
 * delaunayCechComplex then persistence; the Čech handle (which held the
 * Delaunay–Čech complex) → the complex cechPersistence returns with
 * complex: true, then persistence.
 */
function runDelaunayCech(c) {
  const points = { coords: Float64Array.from(c.points), d: c.dimension };
  const opts = { maxRadius: c.maxRadius, maxSimplexDim: c.maxSimplexDim ?? 3 };
  return {
    complex: one(() => tda.delaunayCechComplex(points, opts), complexSummary),
    pipeline: one(() => tda.cechPersistence(points, { ...opts, coeff: 2 }), pipelineSummary),
    pipelineWithSimplices: one(() => tda.cechPersistence(points, { ...opts, coeff: 2, complex: true }), pipelineSummary),
    handle: one(() => tda.delaunayCechComplex(points, opts), twoCallSummary),
    cechHandle: one(() => tda.cechPersistence(points, { ...opts, coeff: 2, complex: true }).complex, twoCallSummary),
    cechPipeline: one(() => tda.cechPersistence(points, { ...opts, coeff: 2 }), pipelineSummary),
  };
}

function withoutOrderChecks(form) {
  if (form === null || typeof form !== 'object' || Array.isArray(form)) return form;
  const out = {};
  for (const [k, v] of Object.entries(form)) if (k !== 'documentedOrder') out[k] = withoutOrderChecks(v);
  return out;
}


const path = join(here, 'oracle.json');
const oracle = JSON.parse(readFileSync(path, 'utf8'));
const cases = group === 'alpha' ? alphaCases() : delaunayCechCases();
const run = group === 'alpha' ? runAlpha : runDelaunayCech;
for (const name of names) {
  const i = cases.findIndex((c) => c.name === name);
  if (i < 0 || oracle[group][i].name !== name) throw new Error(`no ${group} case ${name}`);
  const old = oracle[group][i];
  oracle[group][i] = { name, ...withoutOrderChecks(run(cases[i])), rerecorded: { from: builtFrom, reason }, before: old };
  console.log(`re-recorded ${group}/${name}`);
}
writeFileSync(path, `${JSON.stringify(oracle, null, 1)}\n`);
