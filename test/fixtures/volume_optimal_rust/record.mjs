// Records oracle.json for test/volume_optimal_oracle.test.mjs from a built
// package (its dist/), through the public API:
//
//   node test/fixtures/volume_optimal_rust/record.mjs <path/to/dist> "<what was built>"
//
// The oracle is the C++ engine
// (archive/cpp:test/native/volume_optimal_cycle.hpp with the stable result
// sort of 2026-10-15) BEFORE its Rust port: run this against a build of that
// commit, never against the build under test. Inputs and what is kept of each
// call: inputs.mjs.
import { readFileSync, writeFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { GENERATOR_VERSION, allCases, calls, errorCases, outcome } from './inputs.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const tda = await import(pathToFileURL(join(distDir, 'index.js')).href);
await tda.load();

const cases = allCases().map((c) => ({ group: c.group, name: c.name, dim: c.dim, calls: calls(tda, c) }));
const names = new Set(cases.map((c) => c.name));
if (names.size !== cases.length) throw new Error('case names are not unique');
const errors = errorCases().map(([name, run]) => ({ name, error: outcome(() => run(tda)).error ?? null }));
for (const e of errors) if (e.error === null) throw new Error(`"${e.name}" did not throw on ${builtFrom}`);

const wasm = readFileSync(join(distDir, 'tda.wasm'));
writeFileSync(join(here, 'oracle.json'), JSON.stringify({
  generator: GENERATOR_VERSION,
  builtFrom,
  wasmSha256: createHash('sha256').update(wasm).digest('hex'),
  cases,
  errors,
}, null, 1) + '\n');
const count = cases.reduce((s, c) => s + c.calls.length - 1, 0);
const results = cases.reduce((s, c) => s + c.calls.reduce((t, [, o]) => t + (o.count ?? 0), 0), 0);
console.error(`recorded ${cases.length} cases (${count} calls, ${results} results) and ${errors.length} refusals from ${distDir}`);
