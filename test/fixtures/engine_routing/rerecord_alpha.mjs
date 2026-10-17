// Re-records, in oracle.json, the `alphaComplexPersistence` entries whose
// result changed on purpose: those whose complex (in GUDHI's order) or whose
// diagrams over Z/2 and Z/3 (multisets) differ from what the build computes
// now, the checks of engine_routing.test.mjs. The old entry stays under
// `before` (an entry re-recorded before is nested whole), the build and the
// reason under `rerecorded`; fields the test does not compare keep their old
// values. For a deliberate behaviour change only, in its own commit.
//
//   node test/fixtures/engine_routing/rerecord_alpha.mjs <path/to/dist> "<what was built>" "<reason>"
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { oracleCases as alphaCases } from '../alpha_oracle/inputs.mjs';
import { complexDigest, simplicesToFlat, diagramSummary } from './digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const [distArg, builtFrom, reason] = process.argv.slice(2);
if (!distArg || !builtFrom || !reason) throw new Error('usage: rerecord_alpha.mjs <dist> <built from> <reason>');
const tda = await import(pathToFileURL(join(resolve(distArg), 'index.js')).href);
await tda.load();

// As in engine_routing.test.mjs.
const triplets = (D) => Float64Array.from(D.pairs.flatMap((p, k) => {
  const o = [];
  for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  return o;
}));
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

const path = join(here, 'oracle.json');
const oracle = JSON.parse(readFileSync(path, 'utf8'));
const recorded = oracle.alphaComplexPersistence;
for (const c of alphaCases()) {
  const old = recorded[c.name];
  if (!old) continue;
  const points = { coords: Float64Array.from(c.points.flatMap((q) => [q.x, q.y, q.z])), d: 3 };
  const weights = Float64Array.from(c.points, (q) => (q.weight === undefined ? NaN : q.weight));
  const now = { complex: undefined, fields: {} };
  let differs = false;
  for (const p of [2, 3]) {
    const r = tda.alphaPersistence(points, { weights, coeff: p, complex: true });
    now.complex = complexDigest(gudhiOrder(r.complex));
    const multiset = diagramSummary(triplets(r)).multiset;
    now.fields[p] = { ...old.fields[p], multiset };
    if (multiset !== old.fields[p].multiset) differs = true;
  }
  if (now.complex !== old.complex) differs = true;
  if (!differs) continue;
  const { rerecorded: _r, before: _b, ...plain } = old;
  recorded[c.name] = { ...plain, fields: { ...old.fields, ...now.fields }, complex: now.complex, rerecorded: { from: builtFrom, reason }, before: old };
  console.log(`re-recorded alphaComplexPersistence/${c.name}`);
}
writeFileSync(path, `${JSON.stringify(oracle, null, 1)}\n`);
