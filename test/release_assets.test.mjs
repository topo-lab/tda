/**
 * scripts/pack_release_assets.sh, the packing step of ci.yml's release-assets
 * job: the dist bundle that carries the licences with the binaries.
 *
 * Fails when: the bundle lacks dist/, LICENSE or THIRD_PARTY_LICENSES.md; a
 * missing module file, LICENSE or THIRD_PARTY_LICENSES.md does not stop the
 * script; a licence file that THIRD_PARTY_LICENSES.md says ships under
 * third_party/ is left out of the bundle or its absence is not refused; the
 * repository's own THIRD_PARTY_LICENSES.md leaves the script with nothing to
 * pack; ci.yml stops calling the script or
 * ci-local.sh stops running it.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { copyFileSync, mkdirSync, mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { dirname, join } from 'node:path';

const root = new URL('../', import.meta.url);
const script = new URL('scripts/pack_release_assets.sh', root).pathname;

/** A tree like the release job's: the built files and the two licence files. */
function tree({ licences = readFileSync(new URL('THIRD_PARTY_LICENSES.md', root), 'utf8'), omit = [], extra = {} } = {}) {
  const dir = mkdtempSync(join(tmpdir(), 'release-assets-'));
  const files = {
    'dist/tda.wasm': 'wasm', 'dist/pkg/tda_wasm.js': 'js', 'dist/index.js': 'js', 'dist/ladder/tda_ladder_bg.wasm': 'wasm',
    LICENSE: readFileSync(new URL('LICENSE', root), 'utf8'), 'THIRD_PARTY_LICENSES.md': licences, ...extra
  };
  for (const [name, body] of Object.entries(files)) {
    if (omit.includes(name)) continue;
    mkdirSync(dirname(join(dir, name)), { recursive: true });
    writeFileSync(join(dir, name), body);
  }
  return dir;
}

function pack(dir) {
  const r = spawnSync('bash', [script, 'bundle.tar.gz'], { cwd: dir, encoding: 'utf8' });
  const listing = r.status === 0 ? spawnSync('tar', ['tzf', join(dir, 'bundle.tar.gz')], { encoding: 'utf8' }).stdout.split('\n').filter(Boolean) : [];
  return { status: r.status, output: r.stdout + r.stderr, listing };
}

test('the repository\'s licence files pack: dist, LICENSE and THIRD_PARTY_LICENSES.md', () => {
  const dir = tree();
  try {
    const r = pack(dir);
    assert.equal(r.status, 0, r.output);
    for (const name of ['dist/tda.wasm', 'dist/pkg/tda_wasm.js', 'dist/ladder/tda_ladder_bg.wasm', 'LICENSE', 'THIRD_PARTY_LICENSES.md']) {
      assert.ok(r.listing.includes(name), `${name} is not in the bundle: ${r.listing}`);
    }
    // No vendored licence path is invented: nothing outside dist and the two files.
    assert.deepEqual(r.listing.filter((n) => !n.startsWith('dist')), ['LICENSE', 'THIRD_PARTY_LICENSES.md']);
  } finally { rmSync(dir, { recursive: true, force: true }); }
});

test('a missing file the bundle must carry stops the script', () => {
  for (const name of ['LICENSE', 'THIRD_PARTY_LICENSES.md', 'dist/tda.wasm', 'dist/pkg/tda_wasm.js', 'dist/ladder/tda_ladder_bg.wasm']) {
    const dir = tree({ omit: [name] });
    try {
      const r = pack(dir);
      assert.notEqual(r.status, 0, `${name} missing, but the script succeeded`);
      assert.ok(r.output.includes(name), `the message does not name ${name}: ${r.output}`);
    } finally { rmSync(dir, { recursive: true, force: true }); }
  }
});

test('a vendored licence file that THIRD_PARTY_LICENSES.md names is packed, and refused when absent', () => {
  const notes = 'Vendored under `third_party/foo/LICENSE.txt` and third_party/bar/COPYING-LICENSE.\n';
  const present = tree({ licences: `# x\n${notes}`, extra: { 'third_party/foo/LICENSE.txt': 'foo', 'third_party/bar/COPYING-LICENSE': 'bar' } });
  try {
    const r = pack(present);
    assert.equal(r.status, 0, r.output);
    assert.ok(r.listing.includes('third_party/foo/LICENSE.txt') && r.listing.includes('third_party/bar/COPYING-LICENSE'), r.listing.join('\n'));
  } finally { rmSync(present, { recursive: true, force: true }); }
  const absent = tree({ licences: `# x\n${notes}`, extra: { 'third_party/foo/LICENSE.txt': 'foo' } });
  try {
    const r = pack(absent);
    assert.notEqual(r.status, 0);
    assert.match(r.output, /third_party\/bar\/COPYING-LICENSE/);
  } finally { rmSync(absent, { recursive: true, force: true }); }
});

test('a listing longer than a pipe buffer still checks out (no SIGPIPE under pipefail)', () => {
  // The listing check once piped `printf "$listing"` into `grep -qx`: grep
  // exits at its first match, printf then writes into a closed pipe and dies
  // of SIGPIPE, and `set -o pipefail` reports a file that is in the bundle as
  // missing. With a short listing that needs an unlucky schedule; with a
  // listing past the 64 KiB pipe buffer
  // it happens every time.
  // Long paths exceed the pipe buffer without creating thousands of files.
  const directory = `dist/many/${['a', 'b', 'c', 'd'].map((part) => part.repeat(170)).join('/')}`;
  const extra = {};
  for (let i = 0; i < 100; i++) extra[`${directory}/file-${i}.js`] = '';
  const dir = tree({ extra });
  try {
    const r = pack(dir);
    assert.equal(r.status, 0, r.output);
    assert.ok(r.listing.includes('dist/tda.wasm'));
    assert.ok(Buffer.byteLength(r.listing.join('\n')) > 64 * 1024, 'the listing must exceed the pipe buffer');
  } finally { rmSync(dir, { recursive: true, force: true }); }
});

test('ci.yml packs through the script and ci-local.sh runs it', () => {
  const ci = readFileSync(new URL('.github/workflows/ci.yml', root), 'utf8');
  const job = ci.slice(ci.indexOf('\n  release-assets:'));
  assert.match(job, /bash scripts\/pack_release_assets\.sh tda-wasm-dist\.tar\.gz/);
  assert.doesNotMatch(job, /test -n "\$licences"/);
  const local = readFileSync(new URL('scripts/ci-local.sh', root), 'utf8');
  assert.match(local, /^step release_assets_pack on24 bash scripts\/pack_release_assets\.sh "\$LOGS\/tda-wasm-dist\.tar\.gz"$/m);
});
