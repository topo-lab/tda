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

// --- the newcomer path ---------------------------------------------------------

import { spawnSync } from 'node:child_process';
import { existsSync } from 'node:fs';

/** The files `npm pack` would put in the tarball (no build, no upload). */
function packedFiles() {
  const r = spawnSync('npm', ['pack', '--dry-run', '--json', '--ignore-scripts'], { cwd: root, encoding: 'utf8', maxBuffer: 1 << 26 });
  assert.strictEqual(r.status, 0, r.stderr);
  return new Set(JSON.parse(r.stdout)[0].files.map((f) => f.path));
}

test('the README has an npm install line and a quick start that the examples test runs', () => {
  const readme = read('README.md');
  assert.match(readme, /## Installation\n\n```bash\nnpm install @topolab\/tda-wasm\n```/);
  const quick = readme.slice(readme.indexOf('\n## Quick start\n'), readme.indexOf('\n## Data\n'));
  assert.match(quick, /```js\nimport \{ load, pointCloud, ripsPersistence \} from '@topolab\/tda-wasm';/);
  assert.match(quick, /node quickstart\.mjs/);
  // test/readme_examples.test.mjs pins the heading of the first js block and runs it.
  assert.match(read('test/readme_examples.test.mjs'), /'Quick start',\n\s+'A complex, step by step'/);
});

test('a Čech user is pointed to cechPersistence', () => {
  const readme = read('README.md');
  const quick = readme.slice(readme.indexOf('\n### Which function do I call?\n'), readme.indexOf('\n## Data\n'));
  assert.match(quick, /\*\*`cechPersistence`\*\*/);
  assert.match(quick, /Do not build `cechComplex` and pass it to `persistence`/);
});

test('every relative link of the README and of the shipped documents resolves to a file in the npm package', () => {
  const packed = packedFiles();
  const docs = ['README.md', ...[...packed].filter((f) => f.endsWith('.md') && f !== 'CHANGELOG.md')];
  const broken = [];
  for (const doc of new Set(docs)) {
    const text = read(doc).replace(/^```[\s\S]*?^```$/gm, '');
    for (const m of text.matchAll(/\[(?:[^\[\]]|\[[^\]]*\])+\]\(([^)\s]+)\)/g)) {
      const target = m[1];
      if (/^(https?|mailto):/.test(target) || target.startsWith('#')) continue;
      const path = join(dirname(doc), target.split('#')[0]).replace(/\\/g, '/');
      const normal = path.replace(/^\.\//, '');
      if (!packed.has(normal)) broken.push(`${doc}: ${target}`);
    }
  }
  assert.deepStrictEqual(broken, []);
});

test('docs/PUBLICATION.md (the internal approval procedure) is not shipped or linked', () => {
  assert.ok(!pkg.files.includes('docs/PUBLICATION.md'));
  assert.doesNotMatch(read('README.md'), /PUBLICATION/);
});

test('the shipped documents exist as listed', () => {
  for (const f of pkg.files.filter((p) => !p.endsWith('/') && p !== 'dist/')) assert.ok(existsSync(join(root, f)), f);
});

// --- public claims -----------------------------------------------------------------

test('claims that the reviewed benchmark contradicts are gone', () => {
  const readme = read('README.md');
  for (const gone of [/faster in all 414/, /no native library was faster/i, /172 of 172/, /like-for-like comparisons/, /No GUDHI, Boost, Eigen or CGAL code/, /CI tests Node 22 and 24/]) {
    assert.doesNotMatch(readme, gone, String(gone));
  }
  // History may keep dated numbers, but it says they are superseded and where the reviewed ones are.
  const honesty = read('WASM_HONESTY.md');
  assert.match(honesty, /\*\*Speed figures in this file\*\*/);
  for (const row of ['No GUDHI: cost', 'Size sweep']) {
    const line = honesty.split('\n').find((l) => l.startsWith(`| ${row} |`));
    assert.match(line, /Superseded/, row);
  }
  assert.match(read('CHANGELOG.md').replace(/\s+/g, ' '), /faster in all 414 like-for-like comparisons, none within 10% \(an in-repository measurement, superseded/);
});

test('the speed section states size, machine, threads, date and baseline, links the benchmark report, and lists what is slower', () => {
  const readme = read('README.md');
  const speed = readme.slice(readme.indexOf('\n### Speed\n'), readme.indexOf('\n### Architecture\n')).replace(/\s+/g, ' ');
  for (const needle of ['Apple M2 Ultra', 'one numerical thread', '2026-10-20', 'fastest measured', 'smallest ("S")', '[benchmark report](docs/BENCHMARKS.md)', '1.28× slower', '1.72× slower']) {
    assert.ok(speed.includes(needle), needle);
  }
  const page = read('docs/BENCHMARKS.md');
  for (const needle of ['Apple M2 Ultra', 'one\n  numerical thread', 'Stage S', 'Stage M', 'Where this package is slower', 'What these numbers do not show', 'median of five interleaved rounds']) {
    assert.ok(page.replace(/\s+/g, ' ').includes(needle.replace(/\s+/g, ' ')), needle);
  }
  // No private path or report number on the page.
  assert.doesNotMatch(page, /\/Users\/|[Rr]eport[ -]?\d{2}\b|benchmarks\/reports|research\//);
});

test('the stability labels are defined, and every feature row carries one', () => {
  const readme = read('README.md');
  const stability = readme.slice(readme.indexOf('\n## Stability\n'), readme.indexOf('\n## Installation\n'));
  assert.match(stability, /\*\*Stable\*\*/);
  assert.match(stability, /\*\*Experimental\*\*/);
  assert.match(stability, /@topolab\/tda-wasm\/experimental/);
  const rows = readme.slice(readme.indexOf('\n## Features\n'), readme.indexOf('\n## Stability\n')).split('\n').filter((l) => l.startsWith('| **'));
  assert.ok(rows.length >= 20);
  for (const row of rows) assert.match(row, /\| (Stable|Experimental) \|/, row.slice(0, 40));
});
