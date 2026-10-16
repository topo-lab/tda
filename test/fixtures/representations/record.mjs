// Records oracle.json for test/representations_oracle.test.mjs from a built
// package (its dist/), through the public API:
//
//   node test/fixtures/representations/record.mjs <path/to/dist> "<what was built>"
//
// The oracle is the engines as they were BEFORE the Rust port: run this
// against a build of main at 0657e6e6 (landscape:
// archive/cpp:test/native/representations_reference.hpp, image:
// persistenceImageFlat in historical src/persistent_cohomology.cpp, Betti
// numbers and curves: src/diagram.ts), never against the build under test.
// Inputs from inputs.mjs; per case what `record` in inputs.mjs keeps, per
// refused call its class and message.
import { readFileSync, writeFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { GENERATOR_VERSION, allCases, errorCases, outcome, record } from './inputs.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const tda = await import(pathToFileURL(join(distDir, 'index.js')).href);
await tda.load();

const cases = allCases().map(([kind, c]) => ({ kind, name: c.name, ...record[kind](tda, c) }));
const names = new Set(cases.map((c) => `${c.kind}: ${c.name}`));
if (names.size !== cases.length) throw new Error('case names are not unique');
const errors = errorCases().map(([name, run]) => ({ name, error: outcome(() => run(tda)) }));
for (const e of errors) if (e.error === null) throw new Error(`"${e.name}" did not throw on ${builtFrom}`);

const wasm = readFileSync(join(distDir, 'tda.wasm'));
writeFileSync(join(here, 'oracle.json'), JSON.stringify({
  generator: GENERATOR_VERSION,
  builtFrom,
  wasmSha256: createHash('sha256').update(wasm).digest('hex'),
  cases,
  errors,
}, null, 1) + '\n');
console.error(`recorded ${cases.length} cases and ${errors.length} refusals from ${distDir}`);
