/**
 * The README API Reference is generated from the entry points (src/index.ts,
 * src/ladder.ts, src/mapper/index.ts, src/experimental.ts) by scripts/gen-api-reference.mjs.
 * These tests fail when it is stale, so a new or renamed export cannot land
 * without the reference following it; test/exports.test.mjs pins the export
 * lists themselves.
 */

import { readFileSync } from 'node:fs';
import { test } from 'node:test';
import assert from 'node:assert/strict';

import { generate, spliceReadme, BEGIN_MARKER, END_MARKER, ENTRY_POINTS } from '../scripts/gen-api-reference.mjs';

const readme = readFileSync(new URL('../README.md', import.meta.url), 'utf8');

test('README API Reference matches the generated output', () => {
  const { section } = generate();
  assert.equal(readme, spliceReadme(readme, section), 'README.md API Reference is stale. Run `npm run docs:api` and commit the result.');
});

test('README API Reference carries the generated-section markers exactly once', () => {
  assert.equal(readme.split(BEGIN_MARKER).length - 1, 1);
  assert.equal(readme.split(END_MARKER).length - 1, 1);
  assert.ok(readme.indexOf(BEGIN_MARKER) < readme.indexOf(END_MARKER));
});

test('every function of every entry point has a section with its signature', () => {
  const { section, counts } = generate();
  assert.deepEqual(counts, { '@topolab/tda-wasm': 104, '@topolab/tda-wasm/ladder': 29, '@topolab/tda-wasm/mapper': 22, '@topolab/tda-wasm/experimental': 2 });
  const documented = [...section.matchAll(/^##### `([A-Za-z0-9_]+)\(/gm)].map((m) => m[1]);
  const listed = ENTRY_POINTS.flatMap((e) => e.groups.flatMap((g) => g.functions));
  assert.deepEqual(documented, listed);
  // unload, isLoaded and version appear once per module with a wasm binary;
  // load also under ./mapper, which re-exports the root's (the same module)
  assert.equal(documented.filter((n) => n === 'load').length, 3);
});

test('the reference names no 0.2 method', () => {
  const { section } = generate();
  for (const old of [
    'GudhiPersistentCohomology', 'computePersistence(', 'computeRipsPersistence', 'buildRipsComplexHandle', 'initialize(',
    'coeffField', 'maxSimplexDimension', 'computeMapper', 'initLadder', 'Greedy'
  ]) {
    assert.ok(!section.includes(old), `the generated reference mentions ${old}`);
  }
});
