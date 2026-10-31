/**
 * No tracked file points at something only the maintainers' machines have:
 * the private research folder, a workspace or home directory, an agent's
 * context file or the name of an agent that wrote or reviewed a change. Each
 * of these is a dead reference for a reader of the public repository.
 *
 * `/Users/` and `/private/tmp/` are also covered by test/no_local_paths.test.mjs;
 * this test adds the project's own private names. Excluded: lockfiles, vendored
 * code as published, and the two tests that name the markers they look for.
 */
import { spawnSync } from 'node:child_process';
import { dirname, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { test } from 'node:test';
import assert from 'node:assert';

const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const inGit = spawnSync('git', ['rev-parse', '--is-inside-work-tree'], { cwd: root, encoding: 'utf8' });

const FORBIDDEN = [
  ['the private research folder', 'rust-port-2026-10'],
  ['a workspace path', 'Documents/topolab|topolab-workspace|Topolab workspace|TopoLab workspace'],
  ['the private report folders', 'engineering/reports|records/(reports|decisions|release|agents)|benchmarks/reports|storage/private-test-inputs'],
  ['an agent context file', 'CONTEXT\\.md|AGENTS\\.md|CLAUDE\\.md'],
  ['an agent name', '\\b(Codex|Gemini|Claude|Droid)\\b'],
  ['a home or temporary directory', '/Users/|/private/tmp/|/private/var/'],
];

for (const [what, pattern] of FORBIDDEN) {
  test(`no tracked file names ${what}`, { skip: inGit.status !== 0 && 'not a git checkout' }, () => {
    const r = spawnSync('git', [
      'grep', '-I', '-n', '-E', pattern, '--', '.',
      ':(exclude,glob)**/package-lock.json',
      ':(exclude,glob)**/Cargo.lock',
      ':(exclude)demos/vendor',
      ':(exclude)test/no_local_paths.test.mjs',
      ':(exclude)test/package_smoke.test.mjs',
      ':(exclude)test/private_references.test.mjs',
      ':(exclude).gitignore',
    ], { cwd: root, encoding: 'utf8', maxBuffer: 64 << 20 });
    assert.ok(r.status === 0 || r.status === 1, `git grep failed: ${r.stderr}`);
    const hits = r.stdout.split('\n').filter(Boolean).map((line) => line.slice(0, 200));
    assert.deepStrictEqual(hits, [], `${what} in tracked files:\n${hits.join('\n')}`);
  });
}
