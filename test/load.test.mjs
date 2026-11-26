/**
 * load(), unload(), isLoaded() and version() of the package root:
 * load is shared while in progress, kept when done, dropped on failure (so
 * it can be retried); unload drops the module; and neither writes anything
 * to globalThis. The tests run in order on one module graph (this file's
 * process).
 *
 * Checks:
 *  L1 a failed load kept, so a corrected retry still rejects
 *  L2 a second load while one is in flight instantiating a second module
 *  L3 unload not dropping the module, or results tied to the dropped memory
 *  L4 a load overtaken by unload() keeping its instance
 *  L5 one of the documented sources not accepted: a file URL, bytes, a
 *     compiled WebAssembly.Module, a Response, a promise of a Response
 *  L6 a write to globalThis: own property names and symbols differ after load, in an ES
 *     module and in a CommonJS one (Node's require(esm))
 *  L7 version() reading the module on every call (a UTF-8 decode of the
 *     string each time; the module's version cannot change), or a version
 *     that outlives unload()
 *  L8 a load with another source sharing the failure of the load in
 *     progress, or a load with the same source starting a second one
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

const tda = await import('@topolab/tda');
const PKG = fileURLToPath(new URL('..', import.meta.url));
const manifest = JSON.parse(readFileSync(`${PKG}package.json`, 'utf8'));
const WASM_URL = import.meta.resolve('@topolab/tda/tda.wasm');
const wasm = readFileSync(fileURLToPath(WASM_URL));
const notLoaded = { name: 'Error', message: '@topolab/tda is not loaded: await load() first' };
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
  assert.equal(tda.load(wasm), first, 'a load in progress is shared by a call with the same source');
  // Another source waits for the load in progress; it succeeds, so that source is never read.
  const other = tda.load(new Uint8Array([9, 9, 9]));
  await first;
  await other;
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
  const ladder = await import('@topolab/tda/ladder');
  await ladder.load();
  ladder.version();
  ladder.unload();
  await ladder.load(readFileSync(fileURLToPath(import.meta.resolve('@topolab/tda/ladder.wasm'))));
  assert.deepEqual(globalsNow(), { names: NAMES, symbols: SYMBOLS });
  // 0.2 set these three; the generated glue makes its own require.
  for (const name of ['require', '__filename', '__dirname']) assert.equal(name in globalThis, false, name);
});

test('the same in a CommonJS module that requires the package (L6)', () => {
  const script = `
    const before = Object.getOwnPropertyNames(globalThis).sort().join();
    const symbols = Object.getOwnPropertySymbols(globalThis).length;
    const tda = require('@topolab/tda');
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

test('concurrent loads: another source does not share a failure, the same source does, unload rejects every one (L8)', async () => {
  tda.unload();
  // A failing load(source), then at once a valid load() and a valid load(bytes).
  const bad = tda.load('not a URL');
  const same = tda.load('not a URL');
  const byDefault = tda.load();
  const byBytes = tda.load(wasm);
  assert.equal(same, bad, 'the same source shares the load and its outcome');
  await assert.rejects(bad, TypeError);
  await assert.rejects(same, TypeError);
  await byDefault;
  await byBytes;
  assert.equal(tda.isLoaded(), true);
  assert.equal(tda.version(), manifest.version);
  // unload() while one load is in flight and another waits for it: both reject.
  tda.unload();
  const failing = tda.load(new Uint8Array([0, 1, 2, 3]));
  const waiting = tda.load(wasm);
  tda.unload();
  await assert.rejects(failing);
  await assert.rejects(waiting, /unload\(\) was called while load\(\) was in progress/);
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

test('load(): any view of the bytes, a DataView included; a path string in Node and another module are refused clearly', async () => {
  const ladder = await import('@topolab/tda/ladder');
  const ladderWasm = readFileSync(fileURLToPath(import.meta.resolve('@topolab/tda/ladder.wasm')));
  // A view with an offset into a larger buffer.
  const padded = new Uint8Array(wasm.byteLength + 16);
  padded.set(wasm, 8);
  for (const source of [new DataView(wasm.buffer, wasm.byteOffset, wasm.byteLength), new DataView(padded.buffer, 8, wasm.byteLength), padded.subarray(8, 8 + wasm.byteLength)]) {
    tda.unload();
    await tda.load(source);
    assert.equal(tda.version(), manifest.version);
  }
  ladder.unload();
  await ladder.load(new DataView(ladderWasm.buffer, ladderWasm.byteOffset, ladderWasm.byteLength));
  assert.equal(ladder.version(), manifest.version);
  ladder.unload();
  for (const path of ['tda.wasm', fileURLToPath(WASM_URL), './dist/tda.wasm']) {
    tda.unload();
    await assert.rejects(() => tda.load(path), {
      name: 'TypeError',
      message: `source "${path}" is not a URL: in Node, pass a URL (such as new URL('./tda.wasm', import.meta.url) or a file: URL) or the bytes (for example from fs.readFile)`
    });
  }
  // The other module of the package, and a module with no exports.
  const empty = new Uint8Array([0, 97, 115, 109, 1, 0, 0, 0]);
  for (const [source, message] of [[ladderWasm, "source is a WebAssembly module, but not @topolab/tda's tda.wasm"], [empty, "source is a WebAssembly module, but not @topolab/tda's tda.wasm"]]) {
    tda.unload();
    await assert.rejects(() => tda.load(source), { name: 'TypeError', message });
  }
  await assert.rejects(() => ladder.load(wasm), { name: 'TypeError', message: "source is a WebAssembly module, but not @topolab/tda/ladder's ladder.wasm" });
  // A failed load is not kept.
  await tda.load();
  assert.equal(tda.isLoaded(), true);
  await ladder.load();
  assert.equal(ladder.isLoaded(), true);
});

test('load(): an ArrayBuffer and a compiled module made in another realm are the same sources', async () => {
  const vm = await import('node:vm');
  const ladder = await import('@topolab/tda/ladder');
  const ladderWasm = readFileSync(fileURLToPath(import.meta.resolve('@topolab/tda/ladder.wasm')));
  const ctx = vm.createContext({ bytes: wasm, ladderBytes: ladderWasm });
  const buffer = vm.runInContext('const b = new ArrayBuffer(bytes.length); new Uint8Array(b).set(bytes); b', ctx);
  const module = vm.runInContext('new WebAssembly.Module(bytes)', ctx);
  assert.equal(buffer instanceof ArrayBuffer, false);
  assert.equal(module instanceof WebAssembly.Module, false);
  for (const source of [buffer, module]) {
    tda.unload();
    await tda.load(source);
    assert.equal(tda.ripsPersistence(square(), { maxDim: 1 }).pairs[1].length, 2);
  }
  ladder.unload();
  await ladder.load(vm.runInContext('new WebAssembly.Module(ladderBytes)', ctx));
  assert.equal(ladder.version(), manifest.version);
  ladder.unload();
  await ladder.load();
});
