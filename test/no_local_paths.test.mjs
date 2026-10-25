/**
 * No tracked file names a local directory: a macOS home (`/Users/...`) or a
 * macOS temporary directory (`/private/tmp/...`). Benchmark results record
 * paths relative to the checkout or as placeholders (`<dist>`), scripts take
 * environment variables, and docs use placeholders.
 *
 * Excluded: third_party/ (vendored as published), lockfiles, this test,
 * test/package_smoke.test.mjs and test/private_references.test.mjs (they name
 * the markers they look for).
 */
import { spawnSync } from 'node:child_process';
import { dirname, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { test } from 'node:test';
import assert from 'node:assert';

const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const inGit = spawnSync('git', ['rev-parse', '--is-inside-work-tree'], { cwd: root, encoding: 'utf8' });

test('no tracked file contains /Users/ or /private/tmp/', { skip: inGit.status !== 0 && 'not a git checkout' }, () => {
  const r = spawnSync('git', [
    'grep', '-I', '-n', '-E', '/Users/|/private/tmp/', '--',
    '.',
    ':(exclude)third_party',
    ':(exclude,glob)**/package-lock.json',
    ':(exclude,glob)**/Cargo.lock',
    ':(exclude)test/no_local_paths.test.mjs',
    ':(exclude)test/package_smoke.test.mjs',
    ':(exclude)test/private_references.test.mjs',
  ], { cwd: root, encoding: 'utf8', maxBuffer: 64 << 20 });
  // git grep: 0 = matches, 1 = none, anything else = an error.
  assert.ok(r.status === 0 || r.status === 1, `git grep failed: ${r.stderr}`);
  const hits = r.stdout.split('\n').filter(Boolean).map((line) => line.slice(0, 200));
  assert.deepStrictEqual(hits, [], `local paths in tracked files:\n${hits.join('\n')}`);
});
