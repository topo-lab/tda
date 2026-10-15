// Records oracle.json for test/min_persistence_oracle.test.mjs from a built
// package (its dist/), through the public API:
//
//   node test/fixtures/min_persistence_rust/record.mjs <path/to/dist> "<what was built>"
//
// The oracle is the minPersistence filtering in TypeScript (diagram_of.ts
// longPairs, keepRows, keepEntries; persistence.ts representativesOf) BEFORE
// its Rust port. Inputs: inputs.mjs.
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { GENERATOR_VERSION, allCases, calls } from './inputs.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const tda = await import(pathToFileURL(join(distDir, 'index.js')).href);
const experimental = await import(pathToFileURL(join(distDir, 'experimental.js')).href);
await tda.load();
const cases = allCases().map((c) => ({ name: c.name, calls: calls(tda, experimental, c) }));
writeFileSync(join(here, 'oracle.json'), JSON.stringify({ generator: GENERATOR_VERSION, builtFrom, cases }, null, 1) + '\n');
console.error(`recorded ${cases.length} cases, ${cases.reduce((s, c) => s + c.calls.length, 0)} calls`);
