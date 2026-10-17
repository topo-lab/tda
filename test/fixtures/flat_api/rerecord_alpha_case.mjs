// Records one alpha case of oracle.json again, from a build of the 0.3 API,
// when its result changed on purpose (the recorder, record.mjs, needs the
// pre-flat-API build and cannot be re-run). The old entry stays under
// `before` (an entry re-recorded before is nested whole), the build and the reason under
// `rerecorded`; nothing else in oracle.json changes.
//
//   node test/fixtures/flat_api/rerecord_alpha_case.mjs <path/to/dist> "<case>" "<what was built>" "<reason>"
//
// The entry has the shape of the recorder's alpha entries: the complex digest
// in the simplex-tree order, the count and the dimension.
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { oracleCases } from '../alpha_oracle/inputs.mjs';
import { complexDigest } from '../alpha_oracle/digest.mjs';
import { simplexTreeOrder } from './digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const [distArg, name, builtFrom, reason] = process.argv.slice(2);
if (!distArg || !name || !builtFrom || !reason) throw new Error('usage: rerecord_alpha_case.mjs <dist> <case> <built from> <reason>');
const api = await import(join(resolve(distArg), 'index.js'));
await api.load();

const path = join(here, 'oracle.json');
const text = readFileSync(path, 'utf8');
const oracle = JSON.parse(text);
const c = oracleCases().find((x) => x.name === name);
if (!c || !oracle.alpha[name]) throw new Error(`no alpha case ${name}`);
const flat = api.alphaComplex(
  { coords: Float64Array.from(c.points.flatMap((q) => [q.x, q.y, q.z])), d: 3 },
  { weights: c.points.map((q) => q.weight) },
);
let dimension = -1;
for (let i = 0; i + 1 < flat.offsets.length; i++) dimension = Math.max(dimension, flat.offsets[i + 1] - flat.offsets[i] - 1);
const old = oracle.alpha[name];
oracle.alpha[name] = {
  ordered: complexDigest(simplexTreeOrder(flat)),
  count: flat.filtrations.length,
  dimension,
  rerecorded: { from: builtFrom, reason },
  before: old,
};
const indent = text.includes('\n ') ? 1 : 0;
writeFileSync(path, (indent ? JSON.stringify(oracle, null, indent) : JSON.stringify(oracle)) + (text.endsWith('\n') ? '\n' : ''));
console.log(`re-recorded ${name}: ${flat.filtrations.length} simplices, dimension ${dimension}`);
