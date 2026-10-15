// Records one case of oracle.json again, from a build of the 0.3 API, when
// its result changed on purpose. The old entry stays under `before` and the
// reason under `rerecorded`; nothing else in oracle.json changes.
//
//   node test/fixtures/alpha_oracle/rerecord.mjs <path/to/dist> "<case>" "<what was built>" "<reason>"
//
// The entry has the recording's shape (record.mjs): the complex digest in the
// simplex-tree order, the counts, and per field the ordered and multiset
// digests of the diagram.
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { oracleCases } from './inputs.mjs';
import { complexDigest, pairsDigest, dimensionCounts } from './digest.mjs';
import { multisetDigest } from '../engine_routing/digest.mjs';
import { simplexTreeOrder } from '../flat_api/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const [distArg, name, builtFrom, reason] = process.argv.slice(2);
if (!distArg || !name || !builtFrom || !reason) throw new Error('usage: rerecord.mjs <dist> <case> <built from> <reason>');
const api = await import(join(resolve(distArg), 'index.js'));
await api.load();

const path = join(here, 'oracle.json');
const oracle = JSON.parse(readFileSync(path, 'utf8'));
const c = oracleCases().find((x) => x.name === name);
if (!c || !oracle.cases[name]) throw new Error(`no case ${name}`);
const cloud = { coords: Float64Array.from(c.points.flatMap((p) => [p.x, p.y, p.z])), d: 3 };
const opts = { weights: Float64Array.from(c.points.map((p) => p.weight)) };
if (c.maxSquaredRadius !== undefined) opts.maxSquaredRadius = c.maxSquaredRadius;
const triplets = (D) => Float64Array.from(D.pairs.flatMap((p, k) => {
  const o = [];
  for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  return o;
}));

const complex = api.alphaComplex(cloud, opts);
const counts = dimensionCounts(complex);
const dims = Object.keys(counts).map(Number);
const old = oracle.cases[name];
const entry = {
  n: old.n,
  maxSquaredRadius: old.maxSquaredRadius,
  fields: old.fields,
  covers: old.covers,
  complex: {
    sha256: complexDigest(simplexTreeOrder(complex)),
    count: complex.filtrations.length,
    vertices: new Set(complex.vertices).size,
    dimension: Math.max(...dims),
    dimensionCounts: counts,
  },
  pairs: {},
  rerecorded: { from: builtFrom, reason },
  before: old.before ?? old,
};
for (const field of c.fields) {
  const t = triplets(api.alphaPersistence(cloud, { ...opts, coeff: field }));
  entry.pairs[field] = { sha256: pairsDigest(t), count: t.length / 3, multiset: multisetDigest(t) };
}
oracle.cases[name] = entry;
writeFileSync(path, `${JSON.stringify(oracle, null, 1)}\n`);
console.log(`re-recorded ${name}: ${entry.complex.count} simplices, ${JSON.stringify(counts)}`);
