/**
 * load(), unload(), isLoaded() and version() of the package root (row t01):
 * load is shared while in progress, kept when done, dropped on failure (so
 * it can be retried); unload drops the module; and neither writes anything
 * to globalThis. The tests run in order on one module graph (this file's
 * process).
 *
 * FAILURE LIST, written before the tests:
 *  L1 a failed load kept, so a corrected retry still rejects
 *  L2 a second load while one is in flight instantiating a second module
 *  L3 unload not dropping the module, or results tied to the dropped memory
 *  L4 a load overtaken by unload() keeping its instance
 *  L5 one of the documented sources not accepted: a file URL, bytes, a
 *     compiled WebAssembly.Module, a Response, a promise of a Response
 *  L6 a write to globalThis (0.2 set require, __filename and __dirname in
 *     Node): own property names and symbols differ after load, in an ES
 *     module and in a CommonJS one (Node's require(esm))
 *  L7 version() reading the module on every call (a UTF-8 decode of the
 *     string each time; the module's version cannot change), or a version
 *     that outlives unload()
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';

// Snapshot before anything of the package is imported.
const NAMES = Object.getOwnPropertyNames(globalThis).sort();
const SYMBOLS = Object.getOwnPropertySymbols(globalThis).map(String).sort();
const globalsNow = () => ({
  names: Object.getOwnPropertyNames(globalThis).sort(),
  symbols: Object.getOwnPropertySymbols(globalThis).map(String).sort()
});

const tda = await import('@topolab/tda-wasm');
const PKG = fileURLToPath(new URL('..', import.meta.url));
const manifest = JSON.parse(readFileSync(`${PKG}package.json`, 'utf8'));
const WASM_URL = import.meta.resolve('@topolab/tda-wasm/tda.wasm');
const wasm = readFileSync(fileURLToPath(WASM_URL));
const notLoaded = { name: 'Error', message: '@topolab/tda-wasm is not loaded: await load() first' };
const square = () => tda.pointCloud([[0, 0], [1, 0], [1, 1], [0, 1]]);

test('before load: functions that need the module throw an Error', () => {
  assert.equal(tda.isLoaded(), false);
  assert.throws(() => tda.version(), notLoaded);
  assert.throws(() => tda.ripsPersistence(square()), notLoaded);
});

test('a failed load is not kept: a later call retries; a successful one is shared and kept (L1, L2)', async () => {
  await assert.rejects(() => tda.load(new Uint8Array([0, 1, 2, 3])), WebAssembly.CompileError);
  assert.equal(tda.isLoaded(), false);
  const first = tda.load(wasm);
  assert.equal(tda.load(new Uint8Array([9, 9, 9])), first, 'a load in progress is shared, its source kept');
  await first;
  assert.equal(tda.isLoaded(), true);
  // loaded: a second call with garbage neither reloads nor throws
  await tda.load(new Uint8Array([9, 9, 9]));
  assert.equal(tda.version(), manifest.version);
});

test('load() and unload() write nothing to globalThis (L6)', async () => {
  tda.unload();
  await tda.load();
  tda.ripsPersistence(square());
  assert.deepEqual(globalsNow(), { names: NAMES, symbols: SYMBOLS });
  const ladder = await import('@topolab/tda-wasm/ladder');
  await ladder.load();
  ladder.version();
  ladder.unload();
  await ladder.load(readFileSync(fileURLToPath(import.meta.resolve('@topolab/tda-wasm/ladder.wasm'))));
  assert.deepEqual(globalsNow(), { names: NAMES, symbols: SYMBOLS });
  // 0.2 set these three; the generated glue makes its own require.
  for (const name of ['require', '__filename', '__dirname']) assert.equal(name in globalThis, false, name);
});

test('the same in a CommonJS module that requires the package (L6)', () => {
  const script = `
    const before = Object.getOwnPropertyNames(globalThis).sort().join();
    const symbols = Object.getOwnPropertySymbols(globalThis).length;
    const tda = require('@topolab/tda-wasm');
    tda.load().then(() => {
      tda.ripsPersistence(tda.pointCloud([[0, 0], [1, 1]]));
      const after = Object.getOwnPropertyNames(globalThis).sort().join();
      if (after !== before || Object.getOwnPropertySymbols(globalThis).length !== symbols) {
        console.log('globals changed'); process.exit(1);
      }
      console.log('cjs ' + tda.version());
    });
  `;
  const out = execFileSync(process.execPath, ['--input-type=commonjs', '--eval', script], { cwd: PKG, encoding: 'utf8' });
  assert.equal(out.trim(), `cjs ${manifest.version}`);
});

test('unload drops the module; results already returned stay valid; load brings it back (L3)', async () => {
  await tda.load();
  const D = tda.ripsPersistence(square());
  const C = tda.ripsComplex(square(), { maxEdgeLength: 2 });
  tda.unload();
  assert.equal(tda.isLoaded(), false);
  assert.throws(() => tda.ripsPersistence(square()), notLoaded);
  tda.unload(); // a second unload does nothing
  assert.deepEqual(Array.from(D.pairs[1]), [1, Math.SQRT2]);
  assert.equal(C.filtrations.length, 15);
  await tda.load();
  assert.deepEqual(Array.from(tda.ripsPersistence(square()).pairs[1]), [1, Math.SQRT2]);
});

test('version() is read from the module once per load, and needs a loaded module (L7)', async () => {
  await tda.load();
  const { module } = await import('../dist/load.js');
  const m = module();
  const read = m.version;
  m.version = () => { throw new Error('version() read the module again'); };
  try {
    assert.equal(tda.version(), manifest.version);
    assert.equal(tda.version(), manifest.version);
  } finally {
    m.version = read;
  }
  tda.unload();
  assert.throws(() => tda.version(), notLoaded);
  await tda.load();
  assert.equal(tda.version(), manifest.version);
});

test('unload while a load is in progress: that load rejects and drops its instance; the next one works (L4)', async () => {
  tda.unload();
  const pending = tda.load(wasm);
  tda.unload();
  await assert.rejects(pending, /unload\(\) was called while load\(\) was in progress/);
  assert.equal(tda.isLoaded(), false);
  await tda.load(wasm);
  assert.equal(tda.isLoaded(), true);
});

test('every documented source loads: a file URL, its string, bytes, a module, a Response, a promise of one (L5)', async () => {
  const module = await WebAssembly.compile(wasm);
  const sources = [
    new URL(WASM_URL),
    WASM_URL,
    wasm,
    wasm.buffer.slice(wasm.byteOffset, wasm.byteOffset + wasm.byteLength),
    module,
    new Response(wasm, { headers: { 'Content-Type': 'application/wasm' } }),
    Promise.resolve(new Response(wasm))
  ];
  for (const source of sources) {
    tda.unload();
    await tda.load(source);
    assert.equal(tda.version(), manifest.version);
  }
  tda.unload();
  await assert.rejects(() => tda.load(new Response('missing', { status: 404 })), /404/);
  await assert.rejects(() => tda.load(42), TypeError);
  await tda.load();
});
