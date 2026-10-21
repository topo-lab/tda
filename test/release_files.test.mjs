/**
 * Release hygiene of the repository's own configuration files: the CI runner
 * image, Dependabot, crate publication locks, the npm publish job, and the
 * name and contact addresses. These are properties of tracked text, so the
 * test reads the files.
 */
import { readFileSync, readdirSync, existsSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { test } from 'node:test';
import assert from 'node:assert';
import { spawnSync } from 'node:child_process';

const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const read = (p) => readFileSync(join(root, p), 'utf8');
const inGit = spawnSync('git', ['rev-parse', '--is-inside-work-tree'], { cwd: root, encoding: 'utf8' }).status === 0;
const tracked = () => spawnSync('git', ['ls-files', '-z'], { cwd: root, encoding: 'utf8', maxBuffer: 64 << 20 }).stdout.split('\0').filter(Boolean);

/** The text of one top-level job of ci.yml. */
function job(name) {
  const text = read('.github/workflows/ci.yml');
  const m = text.match(new RegExp(`^  ${name}:\\n((?:(?:    .*|\\s*)\\n)+)`, 'm'));
  assert.ok(m, `job ${name} exists`);
  return m[1];
}

test('every workflow job runs on ubuntu-24.04, never ubuntu-latest', () => {
  for (const f of readdirSync(join(root, '.github/workflows'))) {
    const text = read(`.github/workflows/${f}`);
    assert.doesNotMatch(text, /ubuntu-latest/, f);
    for (const m of text.matchAll(/runs-on:\s*(\S+)/g)) assert.strictEqual(m[1], 'ubuntu-24.04', `${f}: ${m[0]}`);
  }
});

test('dependabot.yml: github-actions, cargo (both workspaces) and npm, monthly', () => {
  const text = read('.github/dependabot.yml');
  const entries = [...text.matchAll(/- package-ecosystem: (\S+)\n\s+directory: (\S+)\n\s+schedule:\n\s+interval: (\S+)/g)]
    .map((m) => `${m[1]} ${m[2]} ${m[3]}`);
  assert.deepStrictEqual(entries.sort(), [
    'cargo /ladder monthly', 'cargo /rust monthly', 'github-actions / monthly', 'npm / monthly',
  ]);
});

test('every crate is locked with publish = false until the crates are released', { skip: !inGit && 'not a git checkout' }, () => {
  const manifests = tracked().filter((f) => /(^|\/)Cargo\.toml$/.test(f));
  const crates = manifests.filter((f) => /^\[package\]/m.test(read(f)));
  assert.ok(crates.length >= 8, `found ${crates.length} crates`);
  const open = crates.filter((f) => !/^publish\s*=\s*false\s*$/m.test(read(f)));
  assert.deepStrictEqual(open, [], 'crates without publish = false');
});

test('the npm publish job is disabled, manual, provenance-signed and in a protected environment', () => {
  const text = read('.github/workflows/ci.yml');
  const on = text.slice(text.indexOf('\non:'), text.indexOf('\npermissions:'));
  assert.match(on, /workflow_dispatch:/);
  assert.match(on, /publish_npm:/);
  const j = job('publish-npm');
  assert.match(j, /^\s*if: false\s*$/m, 'disabled');
  assert.match(j, /^\s*environment: npm-publish\s*$/m, 'protected environment');
  assert.match(j, /id-token: write/);
  assert.match(j, /npm publish .*--provenance/);
  assert.match(j, /--access public/);
  assert.doesNotMatch(j, /secrets\.(?!NPM_TOKEN)/, 'no other secret');
  // No other job may publish, and the job is not wired to push or tags.
  assert.strictEqual((text.match(/npm publish/g) ?? []).length, 1, 'one publish command in the workflow');
});

test('one spelling "Topolab", one contact address, security contact in SECURITY.md', { skip: !inGit && 'not a git checkout' }, () => {
  assert.match(read('SECURITY.md'), /security@topolab\.app/);
  assert.doesNotMatch(read('SECURITY.md'), /hello@topolab\.app/);
  const cff = read('CITATION.cff');
  assert.match(cff, /authors:\n\s+- name: "Topolab"\n\s+email: "hello@topolab\.app"/);
  const pkg = JSON.parse(read('package.json'));
  assert.strictEqual(pkg.author, 'Topolab <hello@topolab.app>');
  // The LICENSE file is excluded: the licence decision is pending.
  const wrong = [];
  for (const f of tracked()) {
    if (f === 'LICENSE' || f === 'test/private_references.test.mjs' || f === 'test/release_files.test.mjs' || f.startsWith('test/fixtures/upstream/') || f.startsWith('demos/vendor/') || f.endsWith('package-lock.json')) continue;
    if (/\.(png|jpg|gz|wasm|ico|woff2?)$/.test(f)) continue;
    const text = readFileSync(join(root, f), 'utf8');
    if (/TopoLab/.test(text)) wrong.push(`${f}: TopoLab`);
    if (f !== 'test/release_files.test.mjs') {
      for (const m of text.matchAll(/[A-Za-z0-9._%+-]+@(gmail|googlemail|hotmail|outlook|yahoo|icloud|proton|protonmail)\.[a-z.]+/gi)) wrong.push(`${f}: ${m[0]}`);
    }
  }
  assert.deepStrictEqual(wrong, []);
});

test('contact addresses in tracked source are the two Topolab ones', { skip: !inGit && 'not a git checkout' }, () => {
  const bad = [];
  for (const f of tracked()) {
    if (f.startsWith('test/fixtures/upstream/') || f.startsWith('demos/vendor/') || f.startsWith('scripts/vendor-notices/')) continue;
    if (!/\.(md|json|ya?ml|toml|cff|txt|ts|mjs|js|rs|sh|py)$/.test(f) || f.endsWith('package-lock.json')) continue;
    for (const m of readFileSync(join(root, f), 'utf8').matchAll(/\b[A-Za-z0-9._%+-]+@topolab\.app\b/g)) {
      if (!['hello@topolab.app', 'security@topolab.app'].includes(m[0])) bad.push(`${f}: ${m[0]}`);
    }
  }
  assert.deepStrictEqual(bad, []);
});
