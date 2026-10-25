// Re-records the oracle entries of the wing complexes with estimated normals
// (test/fixtures/{engine_routing,flat_api,no_gudhi}/oracle.json) after the
// 2026-10-15 change of the neighbour choice (docs/DEVELOPMENT_HISTORY.md, "estimated wing
// normals choose tied neighbours by index"). The recorders of those oracles
// run the 0.2 API, which is gone, so this script recomputes each entry from
// the 0.3 API with the oracles' own digest functions, field by field as the
// recorders laid them out, and writes it in place of the old one (the rest of
// each file is untouched). Fields that only the 0.2 API could produce are
// replaced by their 0.3 equivalents, which the entry's `rerecorded` note
// names: a diagram's `ordered` digest is of the 0.3 order (dimension by
// dimension, the reducer's order within one), and the no_gudhi `handle`
// fields are those of the complex and of its persistence.
//
//   node benchmarks/wing_neighbours/rerecord.mjs [path/to/dist]
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { complexDigest, diagramSummary, simplicesToFlat, bitsOf } from '../../test/fixtures/engine_routing/digest.mjs';
import { setDigest, countsByDimension, closureAndMonotonicity } from '../../test/fixtures/flat_api/digest.mjs';
import { builderCases as routingCases } from '../../test/fixtures/engine_routing/inputs.mjs';
import { builderCases as flatCases, bettiValues, bettiGrid } from '../../test/fixtures/flat_api/inputs.mjs';
import { builderCases as noGudhiCases } from '../../test/fixtures/no_gudhi/inputs.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const root = resolve(here, '..', '..');
const tda = await import(join(resolve(process.argv[2] ?? join(root, 'dist')), 'index.js'));
await tda.load();
const NOTE = '2026-10-15: re-recorded from the 0.3 API after the wing neighbour change ' +
  '(benchmarks/wing_neighbours/rerecord.mjs); diagram "ordered" digests are of the 0.3 order';

/** The 0.2 positional wing arguments as the 0.3 call. */
const wingCall = ([p, q, theta, normals, dim, eps]) => [
  { coords: Float64Array.from(p), d: 2 },
  { q, theta, normals, maxSimplexDim: dim, ...(eps === undefined ? {} : { maxEpsilon: eps }) },
];
/** A 0.3 diagram as the flat [dimension, birth, death] * m the oracles digest. */
const flatPairs = (D) => Float64Array.from(D.pairs.flatMap((p, k) => {
  const out = [];
  for (let i = 0; i < p.length; i += 2) out.push(k, p[i], p[i + 1]);
  return out;
}));
/** GUDHI's simplex-tree order (test/engine_routing.test.mjs, gudhiOrder). */
function gudhiOrder(flat) {
  const rows = [];
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const ids = Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])).sort((a, b) => b - a);
    rows.push({ vertices: ids, filtration: flat.filtrations[i] });
  }
  rows.sort((a, b) => {
    if (a.filtration < b.filtration) return -1;
    if (a.filtration > b.filtration) return 1;
    const m = Math.min(a.vertices.length, b.vertices.length);
    for (let j = 0; j < m; j++) if (a.vertices[j] !== b.vertices[j]) return a.vertices[j] - b.vertices[j];
    return a.vertices.length - b.vertices.length;
  });
  return simplicesToFlat(rows);
}

/** Replaces the value of builders[name] in an oracle's text by `entry`, compactly. */
function replaceEntry(text, name, entry) {
  const key = `"${name}":`;
  let at = text.indexOf(key, text.indexOf('"builders"')) + key.length;
  while (text[at] === ' ') at++;
  let depth = 0;
  let end = at;
  for (; end < text.length; end++) {
    if (text[end] === '{') depth++;
    else if (text[end] === '}' && --depth === 0) { end++; break; }
  }
  return text.slice(0, at) + JSON.stringify(entry) + text.slice(end);
}

function rewrite(file, cases, build) {
  const path = join(root, 'test', 'fixtures', file, 'oracle.json');
  let text = readFileSync(path, 'utf8');
  const oracle = JSON.parse(text);
  for (const c of cases) {
    const old = oracle.builders[c.name];
    const entry = build(c, old);
    // Only the entries the change moved: the same set of simplices and value bits stays as recorded.
    if ((entry.set ?? entry.complex?.set ?? entry.complex) === (old.set ?? old.complex?.set ?? old.complex)) {
      console.log(`${file}: ${c.name} unchanged`);
      continue;
    }
    text = replaceEntry(text, c.name, entry);
    console.log(`${file}: ${c.name} (${entry.count ?? entry.complex.count} simplices)`);
  }
  writeFileSync(path, text);
}

const estimated = (cases) => cases.filter((c) => c.builder === 'wing' && typeof c.args[3] === 'number');

// engine_routing: complex in GUDHI's order, per field the two calls and the fused call.
rewrite('engine_routing', estimated(routingCases()), (c, old) => {
  const [points, opts] = wingCall(c.args);
  const flat = tda.wingComplex(points, opts);
  const fields = {};
  for (const p of Object.keys(old.fields)) {
    fields[p] = {
      twoCall: diagramSummary(flatPairs(tda.persistence(flat, { coeff: Number(p) }))),
      pipeline: diagramSummary(flatPairs(tda.wingPersistence(points, { ...opts, coeff: Number(p) }))),
    };
  }
  return { builder: 'wing', complex: complexDigest(gudhiOrder(flat)), count: flat.filtrations.length, fields,
    facesAboveCofaces: closureAndMonotonicity(flat).inversions, rerecorded: NOTE };
});

// flat_api: the set, counts and order of the complex, the diagrams, the Betti numbers and curves.
rewrite('flat_api', estimated(flatCases()), (c, old) => {
  const [points, opts] = wingCall(c.args);
  const flat = tda.wingComplex(points, opts);
  const cm = closureAndMonotonicity(flat);
  const fields = {};
  for (const p of Object.keys(old.fields)) {
    const two = diagramSummary(flatPairs(tda.persistence(flat, { coeff: Number(p) })));
    fields[p] = { twoCall: two, pipeline: diagramSummary(flatPairs(tda.wingPersistence(points, { ...opts, coeff: Number(p) }))), handle: two };
  }
  const values = Array.from(flat.filtrations);
  const ts = bettiValues(values);
  const grid = bettiGrid(values);
  const numbers = {};
  const curve = {};
  for (const p of Object.keys(old.betti.numbers)) {
    const D = tda.persistence(flat, { coeff: Number(p) });
    numbers[p] = ts.map((t) => Array.from(tda.bettiNumbers(D, t)));
    const curves = tda.bettiCurve(D, grid);
    curve[p] = grid.map((_, i) => curves.map((cv) => cv[i]));
  }
  return { builder: 'wing', set: setDigest(flat), count: flat.filtrations.length, counts: countsByDimension(flat),
    ordered: complexDigest(gudhiOrder(flat)), closure: { missing: cm.missing, inversions: cm.inversions }, fields,
    betti: { ts: ts.map(bitsOf), grid: grid.map(bitsOf), numbers, curve }, rerecorded: NOTE };
});

// no_gudhi: the complex, extras, the two calls, the fused call, with complex: true, and the 0.2 handle's equivalents.
rewrite('no_gudhi', estimated(noGudhiCases()), (c, old) => {
  const [points, opts] = wingCall(c.args);
  const flat = tda.wingComplex(points, opts);
  const cm = closureAndMonotonicity(flat);
  const diag = (pairs) => diagramSummary(pairs, { full: pairs.length <= 3 * 30 });
  const complex = { count: flat.filtrations.length, set: setDigest(flat), ordered: complexDigest(gudhiOrder(flat)),
    byDim: countsByDimension(flat), missingFacets: cm.missing, inversions: cm.inversions };
  const twoCall = {};
  const pipeline = {};
  for (const p of c.fields) {
    twoCall[p] = diag(flatPairs(tda.persistence(flat, { coeff: p })));
    pipeline[p] = { pairs: diag(flatPairs(tda.wingPersistence(points, { ...opts, coeff: p }))), extras: {} };
  }
  const w = tda.wingPersistence(points, { ...opts, coeff: 2, complex: true });
  const handle = { numSimplices: complex.count, simplicesSet: complex.set, simplicesOrdered: complex.ordered, extras: {},
    persistence: twoCall, invalidField_4: old.handle.invalidField_4, 'invalidField_2.5': old.handle['invalidField_2.5'] };
  return { builder: 'wing', fields: c.fields, complex, extras: {}, twoCall, pipeline,
    pipelineWithSimplices: { pairs: diag(flatPairs(w)), complexSet: setDigest(w.complex) }, handle, rerecorded: NOTE };
});
