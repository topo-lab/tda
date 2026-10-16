/**
 * Main is Rust (plus TypeScript and WGSL) since 2026-10-16: the C++ oracles,
 * test/native, archive/cpp:rust/tda-core-c and the C++ benchmark harnesses
 * are on the branch archive/cpp (tag archive/cpp-2026-10-16), and main keeps
 * the fixtures recorded from them. scripts/check_no_cpp.sh fails when a C or
 * C++ file is tracked again; this file checks the check, and that both gates
 * run it.
 *
 * Fails when: the repository tracks a C or C++ file; the script passes a
 * repository holding one (.c, .cpp, .hpp, .h, .cc, any case) or fails one
 * holding none; ci-local.sh or ci.yml stops running it.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { mkdtempSync, mkdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';

const root = new URL('../', import.meta.url).pathname;
const script = join(root, 'scripts/check_no_cpp.sh');

function check(dir) {
  return spawnSync('bash', [script, dir], { encoding: 'utf8' });
}

function repoWith(files) {
  const dir = mkdtempSync(join(tmpdir(), 'no-cpp-'));
  const git = (...args) => {
    const r = spawnSync('git', ['-C', dir, ...args], { encoding: 'utf8' });
    assert.equal(r.status, 0, r.stderr);
  };
  git('init', '--quiet');
  for (const f of files) {
    mkdirSync(join(dir, f, '..'), { recursive: true });
    writeFileSync(join(dir, f), '\n');
  }
  git('add', '--all');
  return dir;
}

test('this repository tracks no C or C++ file', () => {
  const r = check(root);
  assert.equal(r.status, 0, r.stdout + r.stderr);
});

test('a tracked C or C++ file fails the check and is named', () => {
  for (const f of ['a/b.cpp', 'x.c', 'inc/y.hpp', 'z.h', 'w.cc', 'Q.CPP']) {
    const dir = repoWith(['src/lib.rs', f]);
    try {
      const r = check(dir);
      assert.equal(r.status, 1, f);
      assert.match(r.stderr, new RegExp(f.replace('.', '\\.')), f);
    } finally {
      rmSync(dir, { recursive: true, force: true });
    }
  }
});

test('Rust, TypeScript, WGSL and Markdown pass', () => {
  const dir = repoWith(['src/lib.rs', 'src/a.ts', 'src/s.wgsl', 'README.md', 'c/notes.txt']);
  try {
    const r = check(dir);
    assert.equal(r.status, 0, r.stdout + r.stderr);
  } finally {
    rmSync(dir, { recursive: true, force: true });
  }
});

test('both gates run the check', () => {
  assert.match(readFileSync(join(root, 'scripts/ci-local.sh'), 'utf8'), /^step no_cpp scripts\/check_no_cpp\.sh$/m);
  assert.match(readFileSync(join(root, '.github/workflows/ci.yml'), 'utf8'), /run: scripts\/check_no_cpp\.sh/);
});
