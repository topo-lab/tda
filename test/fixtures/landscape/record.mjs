// Records oracle.json for test/landscape.test.mjs from a built dist/.
//
//   node test/fixtures/landscape/record.mjs <path/to/dist> "<what was built>"
//
// The oracle is computePersistenceLandscape as it was BEFORE its rewrite: run
// this against a build of feat/no-gudhi at a0addb98 (wasm sha256
// 3e15272b4a5d...), whose wrapper passed the pairs to the C++ loop of
// historical src/persistent_cohomology.cpp (every grid point: the tent values
// of the pairs whose open interval holds it, sorted, the level-th largest).
// Never against the build under test.
//
// Per case: the result's length, whether it is a plain Array, and every value
// as its 64 bits (hex) when there are at most 128 values, else the sha256 of
// the values as little-endian doubles plus the bits of the first and last 8.
// Per refused call: the message. And the module's own vector export
// (computePersistenceLandscape on a VectorPersistencePair), for 40 cases.
import { readFileSync, writeFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { GENERATOR_VERSION, landscapeCases, landscapeErrorCases, rawExportCases, argumentsOf, summary, rawExport } from './inputs.mjs';
import { errorMessage } from '../alpha_oracle/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const api = await import(pathToFileURL(join(distDir, 'persistent_cohomology.js')).href);
const g = new api.GudhiPersistentCohomology();
await g.initialize();

const cases = landscapeCases().map((c) => ({ name: c.name, ...summary(g.computePersistenceLandscape(argumentsOf(c), c.level, c.points)) }));
const errors = landscapeErrorCases().map((c) => ({
  name: c.name,
  message: errorMessage(g.module, () => g.computePersistenceLandscape(argumentsOf(c), c.level, c.points)),
}));
const raw = rawExportCases().map((c) => ({ name: c.name, ...summary(rawExport(g.module, c)) }));
const fresh = new api.GudhiPersistentCohomology();
const notInitialized = errorMessage(null, () => fresh.computePersistenceLandscape([{ dimension: 0, birth: 0, death: 1 }], 1, [0.5]));
for (const e of errors) if (e.message === null) throw new Error(`error case "${e.name}" did not throw on ${builtFrom}`);

const wasm = readFileSync(join(distDir, 'persistent_cohomology.wasm'));
writeFileSync(join(here, 'oracle.json'), JSON.stringify({
  generator: GENERATOR_VERSION,
  builtFrom,
  wasmSha256: createHash('sha256').update(wasm).digest('hex'),
  cases,
  errors,
  raw,
  notInitialized,
}, null, 1) + '\n');
console.error(`recorded ${cases.length} cases and ${errors.length} refusals from ${distDir}`);
