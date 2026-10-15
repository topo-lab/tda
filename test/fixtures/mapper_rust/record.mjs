// Records oracle.json for test/mapper_oracle.test.mjs from a built package
// (its dist/), through the public API:
//
//   node test/fixtures/mapper_rust/record.mjs <path/to/dist> "<what was built>"
//
// The oracle is the TypeScript Mapper (src/mapper) BEFORE its Rust port: run
// this against a build of main at c1dc2de7, never against the build under
// test. Inputs and what is kept of each record: inputs.mjs.
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { GENERATOR_VERSION, allCases, errorCases, outcome, summary } from './inputs.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const root = await import(pathToFileURL(join(distDir, 'index.js')).href);
const { mapper } = await import(pathToFileURL(join(distDir, 'mapper', 'index.js')).href);
await root.load();

const cases = allCases().map((c) => {
  const o = outcome(() => mapper(c.points(), c.options()));
  if (o.error) throw new Error(`${c.name}: ${o.error.message}`);
  return { name: c.name, ...summary(o.value) };
});
if (new Set(cases.map((c) => c.name)).size !== cases.length) throw new Error('case names are not unique');
const errors = errorCases().map(([name, run]) => ({ name, error: outcome(() => run(mapper)).error ?? null }));
for (const e of errors) if (e.error === null) throw new Error(`"${e.name}" did not throw on ${builtFrom}`);

writeFileSync(join(here, 'oracle.json'), JSON.stringify({ generator: GENERATOR_VERSION, builtFrom, cases, errors }, null, 1) + '\n');
console.error(`recorded ${cases.length} records (${cases.reduce((s, c) => s + c.nodes, 0)} nodes, ${cases.reduce((s, c) => s + c.edges, 0)} edges) and ${errors.length} refusals from ${distDir}`);
