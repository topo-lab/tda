/**
 * README.npm.md is the README of the published archive (the registry page);
 * README.md stays the repository's. scripts/prepare-publication.mjs puts the
 * short file into the archive as README.md, leaves CONTRIBUTING.md and
 * docs/*.md out, and runs the short file's example from the installed archive.
 *
 * What this catches:
 * - a relative link (the registry resolves links against a repository the
 *   package does not declare) or a link to a documentation page that the
 *   site does not have;
 * - wording the documentation does not use (the lifecycle verbs of a class
 *   outside the `birth` and `death` field names, superlatives, another
 *   spelling of the name, middle dots);
 * - an example that is not the documentation's first computation, or that the
 *   publication check does not run;
 * - an archive that still carries the long README, CONTRIBUTING.md or a
 *   docs/ file, or that names one of them.
 */
import { execFileSync, spawnSync } from 'node:child_process';
import { createHash } from 'node:crypto';
import { existsSync, mkdtempSync, readFileSync, readdirSync, rmSync, statSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { test } from 'node:test';
import assert from 'node:assert/strict';

const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const read = (p) => readFileSync(join(root, p), 'utf8');
const short = read('README.npm.md');
const DOCS = 'https://topolab.ai/tda/docs/';

/** The fenced blocks of one language, as the text between the fences. */
const blocks = (text, lang) => [...text.matchAll(new RegExp('^```' + lang + '\\n([\\s\\S]*?)^```$', 'gm'))].map((m) => m[1]);
/** The text without fenced blocks and without inline code. */
const prose = (text) => text.replace(/^```[\s\S]*?^```$/gm, '').replace(/`[^`\n]*`/g, '');
/** The targets of the Markdown links of a text. */
const links = (text) => [...text.matchAll(/\]\(([^)\s]*)\)/g)].map((m) => m[1]);

test('README.npm.md is short and has the sections of a registry page, in order', () => {
  const lines = short.split('\n').length;
  assert.ok(lines >= 60 && lines <= 150, `${lines} lines`);
  const headings = [...short.matchAll(/^## (.*)$/gm)].map((m) => m[1]);
  assert.deepEqual(headings, ['Install', 'First computation', 'What it computes', 'Documentation', 'Security', 'Licence']);
  assert.match(short, /^# @topolab\/tda\n/);
  assert.match(short, /## Install\n\n```bash\nnpm install @topolab\/tda\n```/);
  assert.match(short, /security@topolab\.ai/);
  assert.match(short, /`THIRD_PARTY_LICENSES\.md`/);
});

test('every link of README.npm.md is absolute', () => {
  // The same rule as the publication script: "](" is followed by http, # or mailto:.
  const relative = [...short.matchAll(/\]\((?!https?:\/\/|#|mailto:)[^)]*\)?/g)].map((m) => m[0]);
  assert.deepEqual(relative, []);
  assert.ok(links(short).length >= 8);
  for (const target of links(short)) assert.match(target, /^https:\/\/topolab\.ai\//, target);
});

test('the documentation links of README.npm.md lead to pages the site has', () => {
  const pages = links(short).filter((t) => t.startsWith(DOCS));
  for (const wanted of ['', 'getting-started/', 'api/js/', 'benchmarks/', 'references/']) {
    assert.ok(pages.includes(DOCS + wanted), `no link to ${DOCS}${wanted}`);
  }
  for (const page of pages) {
    const path = page.slice(DOCS.length);
    assert.match(path, /^([a-z0-9-]+\/)*$/, `${page}: a page path ends in / and has no anchor`);
    // The API reference is generated at build time into api/js/ (docs-site/astro.config.mjs).
    if (path === 'api/js/') {
      assert.match(read('docs-site/astro.config.mjs'), /output: "api\/js"/);
      continue;
    }
    const slug = path === '' ? 'index' : path.slice(0, -1);
    const base = join(root, 'docs-site/src/content/docs', slug);
    assert.ok(existsSync(`${base}.md`) || existsSync(`${base}.mdx`), `${page}: no docs-site/src/content/docs/${slug}.md(x)`);
  }
  for (const other of ['https://topolab.ai/tda/play', 'https://topolab.ai/licenses/']) assert.ok(links(short).includes(other), other);
});

test('README.npm.md keeps to the wording of the documentation', () => {
  const text = prose(short);
  for (const word of ['born', 'dies', 'die', 'died', 'alive']) {
    assert.doesNotMatch(text, new RegExp(`\\b${word}\\b`, 'i'), `"${word}" outside code`);
  }
  assert.doesNotMatch(short, /fastest/i);
  assert.doesNotMatch(short, /state[ -]of[ -]the[ -]art/i);
  assert.doesNotMatch(short, /·/, 'a middle dot');
  // One spelling of the name, lower case, also in addresses and code.
  for (const m of short.matchAll(/topolab/gi)) assert.equal(m[0], 'topolab');
  for (const phrase of [/not copied/i, /not vendored/i, /this package's own/i, /\bhonest/i]) assert.doesNotMatch(short, phrase);
});

test('the example of README.npm.md is the first computation of the documentation and loads the module first', () => {
  const [example, ...more] = blocks(short, 'js');
  assert.ok(example, 'README.npm.md has a js example');
  assert.deepEqual(more, [], 'one js example, the one the publication check runs');
  const first = short.slice(short.indexOf('\n## First computation\n'), short.indexOf('\n## What it computes\n'));
  assert.ok(first.includes(example), 'the example sits under "First computation"');
  assert.match(first, /Save as `quickstart\.mjs` in a project that has the package installed and run `node quickstart\.mjs`\./);
  const guide = read('docs-site/src/content/docs/getting-started.mdx');
  const section = guide.slice(guide.indexOf('\n## First computation\n'), guide.indexOf('\n## Run it in the browser\n'));
  assert.deepEqual(blocks(section, 'js'), [example], 'the same block as Getting started, "First computation"');
  const load = example.indexOf('await load()');
  assert.ok(load > 0, 'the example awaits load()');
  for (const call of ['pointCloud(', 'ripsPersistence(']) assert.ok(example.indexOf(call) > load, `${call} comes after await load()`);
  for (const line of example.split('\n').filter((l) => l.includes('console.log('))) assert.match(line, /\); +\/\/ \S/, line);
});

/** Every file under a directory, as paths relative to it. */
function walk(dir, prefix = '') {
  return readdirSync(join(dir, prefix)).flatMap((name) => {
    const rel = prefix ? `${prefix}/${name}` : name;
    return statSync(join(dir, rel)).isDirectory() ? walk(dir, rel) : [rel];
  });
}

// The script records the commit it packed, so it needs a git checkout.
const inGit = spawnSync('git', ['rev-parse', '--is-inside-work-tree'], { cwd: root, encoding: 'utf8' }).status === 0;

test('the publication archive carries the short README, runs its example, and holds no CONTRIBUTING.md or docs/', { skip: !inGit && 'not a git checkout' }, () => {
  const out = mkdtempSync(join(tmpdir(), 'tda-readme-npm-'));
  try {
    const script = read('scripts/prepare-publication.mjs');
    assert.match(script, /const SHORT_README = 'README\.npm\.md';/);
    execFileSync(process.execPath, [join(root, 'scripts/prepare-publication.mjs'), root, '--out', out], { cwd: root, encoding: 'utf8', stdio: ['ignore', 'pipe', 'pipe'] });
    const pkg = JSON.parse(read('package.json'));
    const archive = `topolab-tda-${pkg.version}.tgz`;
    const evidence = JSON.parse(readFileSync(join(out, `${archive}.json`), 'utf8'));
    // The block the script saved as quickstart.mjs in the installed consumer and ran is this file's block.
    assert.deepEqual(evidence.readme, {
      source: 'README.npm.md',
      exampleSha256: createHash('sha256').update(blocks(short, 'js')[0]).digest('hex'),
      exampleRan: true,
    });

    execFileSync('tar', ['-xzf', join(out, archive), '-C', out]);
    const unpacked = join(out, 'package');
    const files = walk(unpacked);
    assert.equal(readFileSync(join(unpacked, 'README.md'), 'utf8'), short, 'README.md of the archive is README.npm.md');
    assert.deepEqual(files.filter((f) => !f.startsWith('dist/') && !f.startsWith('src/')).sort(), [
      'CHANGELOG.md', 'CITATION.cff', 'LICENSE', 'README.md', 'SECURITY.md', 'THIRD_PARTY_LICENSES.md', 'package.json',
    ]);
    const listed = JSON.parse(readFileSync(join(unpacked, 'package.json'), 'utf8')).files;
    assert.deepEqual(listed, pkg.files.filter((f) => f !== 'CONTRIBUTING.md' && !f.startsWith('docs/')));

    // Nothing in the archive names a file the archive left out, or a section only the long README has.
    const hits = [];
    for (const f of files.filter((f) => /\.(md|cff|json|ts|js|map)$/.test(f))) {
      const text = readFileSync(join(unpacked, f), 'utf8');
      for (const m of text.matchAll(/\bdocs\/[A-Za-z0-9_.-]+\.md\b|\bCONTRIBUTING\.md\b|README\.npm\.md|\bthe README\b|\]\(#/g)) hits.push(`${f}: ${m[0]}`);
    }
    assert.deepEqual(hits, []);
  } finally {
    rmSync(out, { recursive: true, force: true });
  }
});

test('the publication script refuses a short README with a relative link', () => {
  const script = read('scripts/prepare-publication.mjs');
  const rule = /const relative = \[\.\.\.short\.matchAll\((\/.*\/g)\)\]/.exec(script);
  assert.ok(rule, 'the relative-link rule is in the script');
  const pattern = new Function(`return ${rule[1]};`)();
  const found = (text) => [...text.matchAll(pattern)].length;
  assert.equal(found('[a](docs/LADDER.md) [b](./x) [c](/guides/) [d](CONTRIBUTING.md)'), 4);
  assert.equal(found('[a](https://topolab.ai/tda/docs/) [b](http://example.org) [c](#install) [d](mailto:security@topolab.ai)'), 0);
  assert.equal(found(short), 0);
});
