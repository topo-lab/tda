// Adds `orderedPositiveZeros` to the cubical-complex cases whose input holds
// both -0 and +0: the recorded digest of the cells, their order and their
// values with every -0 read as +0. Run once (2026-10-05) against a build of
// integrate/engine-2026-10 at f99fed34, which reproduces each case's recorded
// `ordered` digest (checked here before anything is written): since then the
// sign of such a zero comes from the definition (the IEEE total-order minimum
// over a cell's top cells), not from GUDHI's propagation order, so the test
// compares the numbers with the recording and the signs with the definition.
//
// Usage: node add_positive_zeros.mjs <dist of the recorded build>
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { cubicalComplexCases } from './inputs.mjs';
import { cellsDigest } from './digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const dist = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const { GudhiPersistentCohomology } = await import(pathToFileURL(join(dist, 'persistent_cohomology.js')).href);
const g = new GudhiPersistentCohomology();
await g.initialize();
const path = join(here, 'oracle.json');
const oracle = JSON.parse(readFileSync(path, 'utf8'));
const bothZeros = (data) => data.some((x) => Object.is(x, -0)) && data.some((x) => Object.is(x, 0));
let added = 0;
for (const c of cubicalComplexCases()) {
  if (!bothZeros(Array.from(c.data))) continue;
  const rec = oracle.cubicalComplex[c.name];
  const cc = g.computeCubicalComplex(c.dims, c.data);
  assert.equal(cellsDigest(cc.cells, cc.filtrations), rec.ordered, `${c.name}: this build is not the recorded one`);
  rec.orderedPositiveZeros = cellsDigest(cc.cells, Float64Array.from(cc.filtrations, (x) => (x === 0 ? 0 : x)));
  added++;
}
g.dispose();
writeFileSync(path, JSON.stringify(oracle) + '\n');
console.log(`added orderedPositiveZeros to ${added} cases`);
