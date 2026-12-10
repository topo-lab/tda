/**
 * Runtime notices: every crate compiled into the shipped WebAssembly modules
 * is named, at its locked version, in THIRD_PARTY_LICENSES.md, and the texts
 * that notice bundle must carry (Unicode-3.0, Apache-2.0 with the LLVM
 * exception, libm's own licence file) are in it. The crate set is the normal
 * dependency graph of the two wasm crates for wasm32-unknown-unknown, without
 * proc macros (build-time only); it comes from `cargo metadata`, so the test
 * is skipped where cargo is not installed (the Node-only CI jobs).
 */
import { spawnSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { test } from 'node:test';
import assert from 'node:assert';

const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const notices = readFileSync(join(root, 'THIRD_PARTY_LICENSES.md'), 'utf8');
const haveCargo = spawnSync('cargo', ['--version'], { encoding: 'utf8' }).status === 0;

/** Registry crates reachable from `rootName` through normal dependencies, proc macros excluded. */
function runtimeCrates(dir, rootName) {
  const r = spawnSync('cargo', ['metadata', '--offline', '--locked', '--format-version', '1',
    '--filter-platform', 'wasm32-unknown-unknown'], { cwd: join(root, dir), encoding: 'utf8', maxBuffer: 1 << 28 });
  assert.strictEqual(r.status, 0, `cargo metadata (${dir}): ${r.stderr}`);
  const meta = JSON.parse(r.stdout);
  const byId = new Map(meta.packages.map((p) => [p.id, p]));
  const nodes = new Map(meta.resolve.nodes.map((n) => [n.id, n]));
  const start = meta.packages.find((p) => p.name === rootName && p.source === null);
  assert.ok(start, `${rootName} in ${dir}`);
  const seen = new Set([start.id]);
  const queue = [start.id];
  while (queue.length) {
    for (const dep of nodes.get(queue.pop()).deps) {
      if (!dep.dep_kinds.some((k) => k.kind === null) || seen.has(dep.pkg)) continue;
      if (byId.get(dep.pkg).targets.some((t) => t.kind.includes('proc-macro'))) continue;
      seen.add(dep.pkg);
      queue.push(dep.pkg);
    }
  }
  return [...seen].map((id) => byId.get(id)).filter((p) => p.source !== null).map((p) => `${p.name} ${p.version}`);
}

for (const [dir, rootName] of [['rust', 'tda-wasm'], ['rust', 'tda-ladder-wasm']]) {
  test(`every crate compiled into ${rootName} has a notice at its locked version`, { skip: !haveCargo && 'cargo not installed' }, () => {
    const crates = runtimeCrates(dir, rootName);
    assert.ok(crates.some((c) => c.startsWith('wasm-bindgen ')), 'the crate set is not empty');
    const missing = crates.filter((c) => {
      const [name, version] = c.split(' ');
      return !(new RegExp(`(^|[^A-Za-z0-9_-])${name.replace(/[-]/g, '[-_]')}([^A-Za-z0-9_-]|$)`).test(notices) && notices.includes(version));
    });
    assert.deepStrictEqual(missing, [], 'crates without a notice in THIRD_PARTY_LICENSES.md');
  });
}

test('the notice bundle carries Unicode-3.0, Apache-2.0 with the LLVM exception and libm\'s own licence', () => {
  assert.match(notices, /UNICODE LICENSE V3/);
  assert.match(notices, /Copyright © 1991-2023 Unicode, Inc\./);
  assert.match(notices, /Apache License\s+Version 2\.0, January 2004/);
  assert.match(notices, /LLVM Exceptions to the Apache 2\.0 License/);
  assert.match(notices, /This Rust library contains the following copyrights:/);
  assert.match(notices, /Copyright © 2005-2020 Rich Felker/);
  for (const holder of ['Alex Crichton', 'The Tokio Authors', 'Carl Lerche', 'Jorge Aparicio']) assert.ok(notices.includes(holder), holder);
});

test('libm is stated as MIT, and the ladder core is not said to have no dependencies', () => {
  assert.doesNotMatch(notices, /libm[^\n]{0,40}MIT OR Apache-2\.0/);
  assert.match(notices, /\*\*`libm` 0\.2\.16\*\* \(crates\.io; licence \*\*MIT\*\*/);
  assert.doesNotMatch(notices, /has no dependencies/);
});

test('every file that follows the structure of LLVM compiler-rt names the LLVM text', () => {
  const src = readFileSync(join(root, 'rust/tda-core/tests/support/bounded_coupled_alpha/binary128.rs'), 'utf8');
  assert.match(src, /compiler-rt|fp_add_impl/);
  assert.match(notices, /binary128\.rs/);
  assert.match(notices, /Apache License 2\.0 with the LLVM\s+exception is reproduced/);
});
