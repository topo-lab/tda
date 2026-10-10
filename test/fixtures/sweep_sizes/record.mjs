// Records oracle.json for test/sweep_sizes.test.mjs from a built dist/.
//
//   node test/fixtures/sweep_sizes/record.mjs <path/to/dist> "<what was built>"
//
// The oracle is the weighted alpha and Delaunay–Čech builders (and the Čech
// handle and Pipeline, which hold the Delaunay–Čech complex for points in
// dimension 1 to 3) as they were BEFORE the size-sweep changes: run this
// against a build of feat/no-gudhi at a0addb98 (wasm sha256 3e15272b4a5d...),
// never against the build under test.
//
// Per case and form: the complex in the order returned (complexDigest) and as
// a set (setDigest: vertex ids and value bits), with its count per dimension;
// diagrams as multisets with every value bit (diagramSummary, per dimension);
// a handle's numSimplices, simplices() and persistence(); refusals by message.
import { readFileSync, writeFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { GENERATOR_VERSION, alphaCases, delaunayCechCases } from './inputs.mjs';
import { runAlpha, runDelaunayCech } from './run.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const api = await import(pathToFileURL(join(distDir, 'persistent_cohomology.js')).href);
const g = new api.GudhiPersistentCohomology();
await g.initialize();

const alpha = alphaCases().map((c) => ({ name: c.name, ...runAlpha(g, c) }));
const delaunayCech = delaunayCechCases().map((c) => ({ name: c.name, ...runDelaunayCech(g, c) }));
if (g.complexHandleCount() !== 0) throw new Error(`handles left open: ${g.complexHandleCount()}`);

const wasm = readFileSync(join(distDir, 'persistent_cohomology.wasm'));
writeFileSync(join(here, 'oracle.json'), JSON.stringify({
  generator: GENERATOR_VERSION,
  builtFrom,
  wasmSha256: createHash('sha256').update(wasm).digest('hex'),
  alpha,
  delaunayCech,
}, null, 1) + '\n');
console.error(`recorded ${alpha.length} alpha and ${delaunayCech.length} Delaunay–Čech cases from ${distDir}`);
