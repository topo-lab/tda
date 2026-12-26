/**
 * The order in which `regular_triangulation_3d` returns its tetrahedra is the
 * same in WebAssembly as in Rust. No function of the package returns that
 * order, so this builds `rust/tda-core/examples/tetrahedra_order.rs` for
 * wasm32-unknown-unknown and compares it with the recorded digests, with
 * which the Rust tests compare theirs. Skipped where that Rust target is not
 * installed (the Node-only CI jobs).
 */
import { spawnSync } from 'node:child_process';
import { existsSync, readFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { test } from 'node:test';
import assert from 'node:assert';

const rust = join(resolve(dirname(fileURLToPath(import.meta.url)), '..'), 'rust');
const recorded = readFileSync(join(rust, 'tda-core/tests/fixtures/triangulation/tetrahedra_order.tsv'), 'utf8')
  .split('\n').filter((line) => line && !line.startsWith('#'));
const target = 'wasm32-unknown-unknown';
const libdir = spawnSync('rustc', ['--print', 'target-libdir', '--target', target], { cwd: rust, encoding: 'utf8' });
const installed = libdir.status === 0 && existsSync(libdir.stdout.trim());

test('the tetrahedra come in the recorded order in WebAssembly', { skip: !installed && `no Rust target ${target}` }, async () => {
  const out = join(rust, 'target', 'tetrahedra-order');
  const build = spawnSync('cargo', ['build', '--release', '--locked', '--target', target, '--target-dir', out,
    '-p', 'topolab-tda', '--example', 'tetrahedra_order'],
  { cwd: rust, encoding: 'utf8', env: { ...process.env, RUSTFLAGS: '-C target-feature=+simd128' } });
  assert.strictEqual(build.status, 0, build.stderr);
  const wasm = readFileSync(join(out, target, 'release', 'examples', 'tetrahedra_order.wasm'));
  const { instance } = await WebAssembly.instantiate(wasm, {});
  assert.ok(recorded.length > 20);
  for (const [i, line] of recorded.entries()) {
    const digest = BigInt.asUintN(64, instance.exports.tetrahedra_order(i)).toString(16).padStart(16, '0');
    assert.strictEqual(digest, line.split('\t')[2], line);
  }
});
