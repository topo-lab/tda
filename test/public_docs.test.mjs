/**
 * The documents a user reads (README.md and the files the npm package ships)
 * say what the code does: contradictions found in review stay fixed, no
 * private report number or internal field is shown to the user, and the
 * platform scope of the numerical contracts is stated. Properties of the
 * text, so the test reads the files.
 */
import { readFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { test } from 'node:test';
import assert from 'node:assert';

const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const read = (p) => readFileSync(join(root, p), 'utf8');
const pkg = JSON.parse(read('package.json'));
const shipped = pkg.files.filter((f) => f.endsWith('.md'));

test('NUMERICAL_CONTRACTS.md: the Wasserstein size limit is stated once and not contradicted', () => {
  const doc = read('docs/NUMERICAL_CONTRACTS.md');
  assert.match(doc, /16,777,216 entries/);
  assert.doesNotMatch(doc, /no size limit/i);
  assert.doesNotMatch(read('SECURITY.md'), /has no size limit/i);
  assert.doesNotMatch(read('README.md'), /no size limit/i);
});

test('NUMERICAL_CONTRACTS.md: the tested platforms are stated, with what was not tested', () => {
  const doc = read('docs/NUMERICAL_CONTRACTS.md');
  assert.match(doc, /## Platforms the contracts were tested on/);
  assert.match(doc, /Apple M2 Ultra/);
  assert.match(doc, /iOS 27\.1 \*\*Simulator\*\*/);
  assert.match(doc, /\*\*Not tested:\*\* Windows, native Linux x86-64 hardware, Android, and physical\s+iPhones and iPads/);
  assert.match(doc, /\*\*absolute\*\*/);
});

test('tolerances that are absolute say so', () => {
  const doc = read('docs/NUMERICAL_CONTRACTS.md');
  assert.match(doc, /within an \*\*absolute\*\* 1e-13 times the cloud's extent/);
  assert.match(doc, /within a relative 2\^-43 of GUDHI's/);
});

test('the capacity tables do not still say the weighted 3D alpha stop is an internal error', () => {
  for (const f of ['README.md', 'WASM_HONESTY.md']) {
    assert.doesNotMatch(read(f), /internal error; instance recovered/, f);
    assert.doesNotMatch(read(f), /return an internal `Error` after instance recovery/, f);
  }
});

test('shipped documents and the public types show no private report number', () => {
  const files = ['README.md', 'SECURITY.md', ...shipped, 'src/memory.ts', 'src/ladder.ts', 'src/experimental.ts', 'src/index.ts'];
  const hits = [];
  for (const f of new Set(files)) {
    const text = read(f);
    for (const m of text.matchAll(/\b[Rr]eport[ -]?\d{2}\b|\breports \d{2}\b|research report/g)) {
      const at = text.lastIndexOf('\n', m.index) + 1;
      hits.push(`${f}: ${text.slice(at, text.indexOf('\n', m.index)).slice(0, 120)}`);
    }
  }
  assert.deepStrictEqual(hits, []);
});
