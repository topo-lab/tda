/**
 * README.md is the repository's front page: one library, three packages. The
 * long manual of the TypeScript package is MANUAL.md, and README.npm.md is the
 * README of the npm archive.
 *
 * What this catches:
 * - a package missing from the page, or an install line that is not the
 *   package's own;
 * - an example that no test runs: each code block must be, character for
 *   character, a block that is run elsewhere (README.npm.md by
 *   scripts/prepare-publication.mjs, python/README.md by
 *   python/tests/test_readme.py, the Rust example by
 *   scripts/check_readme_rust.mjs);
 * - a relative link to a file the repository does not have;
 * - the manual's content back on the front page.
 */
import { existsSync, readFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { test } from 'node:test';
import assert from 'node:assert/strict';

const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const read = (p) => readFileSync(join(root, p), 'utf8');
const readme = read('README.md');
/** The fenced blocks of one language, as the text between the fences. */
const blocks = (text, lang) => [...text.matchAll(new RegExp('^```' + lang + '\\n([\\s\\S]*?)^```$', 'gm'))].map((m) => m[1]);

test('the front page names the three packages, each with its own install line', () => {
  const pkg = JSON.parse(read('package.json'));
  const pyproject = read('python/pyproject.toml');
  const cargo = read('rust/tda-core/Cargo.toml');
  const python = /^name = "([^"]+)"/m.exec(pyproject)[1];
  const crate = /^name = "([^"]+)"/m.exec(cargo)[1];
  const pythonVersion = /^version = "([^"]+)"/m.exec(pyproject)[1];
  const crateVersion = /^version = "([^"]+)"/m.exec(cargo)[1];
  for (const line of [`npm install ${pkg.name}@${pkg.version}`, `pip install ${python}==${pythonVersion}`, `cargo add ${crate}@${crateVersion}`]) {
    assert.ok(readme.includes('`' + line + '`'), line);
  }
  for (const url of [`https://www.npmjs.com/package/${pkg.name}`, `https://pypi.org/project/${python}/`, `https://crates.io/crates/${crate}`]) {
    assert.ok(readme.includes(`(${url})`), url);
  }
  for (const support of ['memory-phase', 'musl-math']) {
    const name = /^name = "([^"]+)"/m.exec(read(`rust/${support}/Cargo.toml`))[1];
    assert.ok(readme.includes('`' + name + '`'), name);
  }
});

test('each example of the front page is one that a test runs, character for character', () => {
  const sources = {
    js: blocks(read('README.npm.md'), 'js'),
    python: blocks(read('python/README.md'), 'python'),
  };
  // The Rust example is run where it stands: scripts/check_readme_rust.mjs builds and runs README.md's rust blocks.
  assert.match(read('scripts/check_readme_rust.mjs'), /readFileSync\(join\(ROOT, 'README\.md'\)/);
  sources.rust = blocks(readme, 'rust');
  for (const [lang, known] of Object.entries(sources)) {
    const mine = blocks(readme, lang);
    assert.equal(mine.length, 1, `one ${lang} example`);
    assert.ok(known.includes(mine[0]), `the ${lang} example is not a block of the file whose examples are run`);
  }
  const languages = [...readme.matchAll(/^```([a-z]+)$/gm)].map((m) => m[1]);
  assert.deepEqual(languages, ['js', 'python', 'rust', 'bash'], 'the three examples, then the build commands');
});

test('every relative link of the front page leads to a file or folder of the repository', () => {
  const prose = readme.replace(/^```[\s\S]*?^```$/gm, '');
  const targets = [...prose.matchAll(/\]\(([^)\s]+)\)/g)].map((m) => m[1]).filter((t) => !/^(https?|mailto):/.test(t) && !t.startsWith('#'));
  assert.ok(targets.length >= 15, `${targets.length} relative links`);
  const missing = targets.filter((t) => !existsSync(join(root, t.split('#')[0])));
  assert.deepEqual(missing, []);
  // An anchor into another Markdown file is a heading of that file.
  for (const t of targets.filter((x) => x.includes('#'))) {
    const [file, anchor] = t.split('#');
    const slugs = [...read(file).matchAll(/^#{1,6} (.+)$/gm)].map((m) => m[1].toLowerCase().replace(/[^\p{L}\p{N} -]/gu, '').replace(/ /g, '-'));
    assert.ok(slugs.includes(anchor), `${t}: no such heading`);
  }
});

test('the front page stays short, and the manual keeps the reference', () => {
  assert.ok(readme.split('\n').length <= 200, 'README.md is the front page; the reference goes to MANUAL.md');
  assert.doesNotMatch(readme, /\n## API Reference\n/);
  assert.match(read('MANUAL.md'), /\n## API Reference\n/);
  assert.match(readme, /\[MANUAL\.md\]\(MANUAL\.md\)/);
  // CONTRIBUTING.md sends a contributor to this heading.
  assert.match(readme, /\n## Build from source\n/);
  assert.match(read('CONTRIBUTING.md'), /\(README\.md#build-from-source\)/);
});
