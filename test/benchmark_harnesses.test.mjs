/**
 * The JavaScript benchmark harnesses under benchmarks/ (the C++ ones,
 * benchmarks/cross_language and benchmarks/rust_voc, are left out) still
 * describe the package they time.
 *
 * Fails when: a harness does not parse; a relative import names a file that
 * does not exist; a harness refers, outside a line that marks it as history
 * ("before 2026-10-16", "until 2026-10-16", "Emscripten", "Embind"), to the
 * Emscripten module (dist/tda.mjs, createTdaModule, scripts/build_ph.sh,
 * dist/persistent_cohomology.*, historical src/persistent_cohomology.cpp).
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { existsSync, readFileSync, readdirSync, statSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';

const root = new URL('../', import.meta.url).pathname;
const skipped = new Set(['cross_language', 'rust_voc', 'node_modules', 'data', 'build', 'results']);

function harnesses(dir) {
  return readdirSync(dir).flatMap((name) => {
    const path = join(dir, name);
    if (statSync(path).isDirectory()) return skipped.has(name) ? [] : harnesses(path);
    return name.endsWith('.mjs') ? [path] : [];
  });
}

const files = harnesses(join(root, 'benchmarks'));

test('there are harnesses to check', () => {
  assert.ok(files.length >= 30, `${files.length} files`);
});

test('every harness parses', () => {
  const bad = files.filter((f) => spawnSync(process.execPath, ['--check', f], { encoding: 'utf8' }).status !== 0);
  assert.deepEqual(bad.map((f) => f.slice(root.length)), []);
});

test('every relative import of a harness names a file that exists', () => {
  const missing = [];
  for (const f of files) {
    const text = readFileSync(f, 'utf8').split('\n').filter((l) => !/^\s*(\*|\/\/|\/\*)/.test(l)).join('\n');
    for (const [, spec] of text.matchAll(/(?:\bfrom|\bimport\(?)\s*'(\.{1,2}\/[^']+)'/g)) {
      if (!existsSync(resolve(dirname(f), spec))) missing.push(`${f.slice(root.length)}: ${spec}`);
    }
  }
  assert.deepEqual(missing, []);
});

test('no harness uses the Emscripten module it no longer has', () => {
  const stale = /\bdist\/tda\.mjs\b|\bcreateTdaModule\b|\bcreateTdaWasmModule\b|scripts\/build_ph\.sh|dist\/persistent_cohomology\.|src\/persistent_cohomology\.cpp/;
  const history = /before 2026-10-16|until 2026-10-16|Emscripten|Embind|embind/;
  const offenders = [];
  for (const f of files) {
    readFileSync(f, 'utf8').split('\n').forEach((line, i) => {
      if (stale.test(line) && !history.test(line)) offenders.push(`${f.slice(root.length)}:${i + 1}: ${line.trim()}`);
    });
  }
  assert.deepEqual(offenders, []);
});
