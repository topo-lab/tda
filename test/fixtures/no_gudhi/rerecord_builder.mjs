// Re-records, in oracle.json, the `pipelineWithSimplices.complexSet` of the
// named Čech builder cases (points in dimension 1 to 3, where the complex
// cechPersistence holds is the Delaunay–Čech complex), when that complex
// changed on purpose; the diagram is compared by the test as recorded. The
// old entry stays under `before` (an entry re-recorded before is nested
// whole), the build and the reason under `rerecorded`. For a deliberate
// behaviour change only, in its own commit.
//
//   node test/fixtures/no_gudhi/rerecord_builder.mjs <path/to/dist> "<what was built>" "<reason>" <case>...
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { builderCases } from './inputs.mjs';
import { setDigest } from '../flat_api/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const [distArg, builtFrom, reason, ...names] = process.argv.slice(2);
if (!distArg || !builtFrom || !reason || names.length === 0) throw new Error('usage: rerecord_builder.mjs <dist> <built from> <reason> <case>...');
const tda = await import(pathToFileURL(join(resolve(distArg), 'index.js')).href);
await tda.load();
const path = join(here, 'oracle.json');
const oracle = JSON.parse(readFileSync(path, 'utf8'));
for (const name of names) {
  const c = builderCases().find((x) => x.name === name);
  if (!c || c.builder !== 'cech' || !oracle.builders[name]) throw new Error(`no Čech builder case ${name}`);
  const [p, d, maxRadius, maxSimplexDim] = c.args;
  const w = tda.cechPersistence({ coords: Float64Array.from(p), d }, { maxRadius, maxSimplexDim, coeff: 2, complex: true });
  const old = oracle.builders[name];
  const { rerecorded: _r, before: _b, ...plain } = old;
  oracle.builders[name] = {
    ...plain,
    pipelineWithSimplices: { ...old.pipelineWithSimplices, complexSet: setDigest(w.complex) },
    rerecorded: { from: builtFrom, reason },
    before: old,
  };
  console.log(`re-recorded builders/${name}`);
}
writeFileSync(path, `${JSON.stringify(oracle, null, 1)}\n`);
