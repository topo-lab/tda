/**
 * The README's account of `TOO_LARGE` (the Errors section) against a real
 * refusal: a module with a 64 MiB maximum, the same instance the allocation
 * tests use. The ```ts example of the section is transpiled and run as
 * written, and every `details` field the README tabulates is checked against
 * what a real error carries and what the exported type declares. A field in
 * the table that no error has, and a documented recovery that does not hold,
 * fail here.
 */
import { readFileSync } from 'node:fs';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';
import assert from 'node:assert/strict';
import ts from 'typescript';
import * as api from '../dist/index.js';
import { smallMemory } from './small-memory.mjs';

const readme = readFileSync(new URL('../README.md', import.meta.url), 'utf8');
const memoryTs = readFileSync(new URL('../src/memory.ts', import.meta.url), 'utf8');
const bytes = await readFile(new URL('../dist/tda.wasm', import.meta.url));

/** The text of the README's "#### `TOO_LARGE`" subsection. */
const start = readme.indexOf('\n#### `TOO_LARGE`: the input does not fit\n');
assert.ok(start !== -1, 'the README has the TOO_LARGE subsection');
const section = readme.slice(start, readme.indexOf('\n### ', start + 1));

test('the ts example of the Errors section runs as written and the module recovers', async () => {
  const block = /```ts\n([\s\S]*?)\n```/.exec(section);
  assert.ok(block, 'the section has a ts example');
  const js = ts.transpileModule(block[1], { compilerOptions: { module: ts.ModuleKind.ESNext, target: ts.ScriptTarget.ES2022 } }).outputText;
  const url = new URL('../dist/index.js', import.meta.url).href;
  const source = js.replace(/from ['"]@topolab\/tda-wasm['"]/g, `from '${url}'`);
  await api.load(smallMemory(bytes));
  const warnings = [];
  const warn = console.warn;
  console.warn = (...args) => warnings.push(args.join(' '));
  globalThis.cloud = { coords: new Float64Array(4096 * 3), d: 3 };
  try {
    await import(`data:text/javascript;base64,${Buffer.from(source).toString('base64')}`);
  } finally {
    console.warn = warn;
    delete globalThis.cloud;
  }
  assert.ok(warnings.length >= 1, 'the catch branch ran');
  assert.match(warnings[0], /bytes asked, limit 67108864/);
  // "The module is still loaded: the next call needs no load()."
  assert.equal(api.isLoaded(), true);
  assert.ok(api.ripsPersistence({ coords: Float64Array.of(0, 0, 0), d: 3 }).pairs[0].length > 0);
  api.unload();
});

test('every details field the README tabulates exists on a real error or in the exported type', async () => {
  await api.load(smallMemory(bytes));
  let error;
  try {
    api.ripsPersistence({ coords: new Float64Array(4096 * 3), d: 3 });
  } catch (e) {
    error = e;
  }
  api.unload();
  assert.ok(error instanceof RangeError);
  assert.equal(error.code, 'TOO_LARGE');
  const declared = new Set([...memoryTs.matchAll(/^\s+readonly (\w+)\??:/gm)].map((m) => m[1]));
  const table = section.slice(section.indexOf('| Field | Meaning |'), section.indexOf('Other fields ('));
  const names = [...table.matchAll(/^\| ((?:`\w+`(?:, )?)+) \|/gm)].flatMap((m) => [...m[1].matchAll(/`(\w+)`/g)].map((x) => x[1]));
  assert.ok(names.length >= 17, `the table lists ${names.length} fields`);
  for (const name of names) assert.ok(declared.has(name), `${name} is in CapacityDetails`);
  // The fields every refusal carries are on this one.
  for (const name of ['function', 'phase', 'requestedBytes', 'memoryBytes', 'committedBytes', 'limitBytes', 'declaredMaxBytes', 'allocationLimitBytes', 'input', 'parameters']) {
    assert.ok(name in error.details, `a real error has details.${name}`);
  }
  assert.equal(error.details.inUseBytes, null);
});

test('the recovery the README promises: the next call works without load(), earlier results stay valid', async () => {
  await api.load(smallMemory(bytes));
  const before = api.ripsPersistence({ coords: Float64Array.of(0, 0, 1, 0, 0, 1), d: 2 });
  assert.throws(() => api.ripsPersistence({ coords: new Float64Array(4096 * 3), d: 3 }), (e) => e.code === 'TOO_LARGE');
  assert.equal(api.isLoaded(), true);
  assert.deepEqual(Array.from(before.pairs[0]), Array.from(api.ripsPersistence({ coords: Float64Array.of(0, 0, 1, 0, 0, 1), d: 2 }).pairs[0]));
  api.unload();
});

test('TOO_LARGE is the only error with a code; the README says what else is thrown', () => {
  const errors = readme.slice(readme.indexOf('### Errors\n'), readme.indexOf('### Coefficient fields'));
  for (const kind of ['TypeError', 'RangeError', '`Error`']) assert.ok(errors.includes(kind), kind);
  assert.match(errors, /16,777,216 entries/);
});
