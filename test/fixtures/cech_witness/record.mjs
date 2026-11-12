// Records oracle.json for test/cech_witness.test.mjs from a built dist/.
//
//   node test/fixtures/cech_witness/record.mjs <path/to/dist> "<what was built>"
//
// Record from the reference build, never from the build under test.
// Everything goes through the public API (and, for the refusals below the
// TypeScript checks, through the module's own entry points with the API's
// error decoding).
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { summarize } from './summary.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const tda = await import(pathToFileURL(join(distDir, 'index.js')).href);
const { call } = await import(pathToFileURL(join(distDir, 'load.js')).href);
await tda.load();

const oracle = summarize(tda, call);
oracle.recordedWith = { build: builtFrom, date: new Date().toISOString() };
writeFileSync(join(here, 'oracle.json'), JSON.stringify(oracle, null, 1) + '\n');
let count = 0;
for (const [name, group] of Object.entries(oracle)) if (name !== 'recordedWith') count += Object.keys(group).length;
console.log(`recorded ${count} entries`);
