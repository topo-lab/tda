// Exercise the generated loader with real module bytes and transport failures.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

const bytes = readFileSync(new URL('../dist/ladder/tda_ladder_bg.wasm', import.meta.url));
const { version } = JSON.parse(readFileSync(new URL('../package.json', import.meta.url)));
const ladder = await import('../dist/ladder/tda_ladder.js');

test('failed HTTP responses and corrupt streams leave the ladder retryable', async () => {
  try {
    await assert.rejects(ladder.default({ module_or_path: new Response(null, { status: 404 }) }), /404/);
    await assert.rejects(ladder.default({ module_or_path: new Response(bytes.subarray(0, 7),
      { headers: { 'Content-Type': 'application/wasm' } }) }), WebAssembly.CompileError);
    const instance = await ladder.default({ module_or_path: new Response(bytes,
      { headers: { 'Content-Type': 'application/wasm' } }) });
    assert.equal(ladder.version(), version);
    assert.equal(await ladder.default(), instance);
    assert.equal(ladder.initSync({ module: bytes }), instance);
  } finally {
    ladder.__ladder_unload();
  }
});

test('a data URL with a generic MIME type falls back to byte loading', async () => {
  const url = new URL('data:application/octet-stream;base64,' + bytes.toString('base64'));
  try {
    await ladder.default({ module_or_path: url });
    const f = ladder.ripsThinningLadder(new Float64Array([0,2]), 1, new Uint8Array([1,0]), new Float64Array([1,2]), 1);
    assert.deepEqual([...f.upper], [1,1,2]);
    ladder.__ladder_unload();
    ladder.initSync({ module: new WebAssembly.Module(bytes) });
    assert.throws(() => f.upper, /invalid after instance recovery or unload/);
    assert.throws(() => f.free(), /invalid after instance recovery or unload/);
    assert.equal(ladder.version(), version);
  } finally {
    ladder.__ladder_unload();
  }
});

test('bytes and a precompiled module give the same three one-column intervals', async () => {
  for (const module_or_path of [bytes, new WebAssembly.Module(bytes)]) {
    try {
      await ladder.default({ module_or_path });
      const cat = ladder.clnCatalogue(1);
      assert.equal(cat.names.split('\n').length, 3);
      const dims = [...cat.dimensionVectors];
      assert.deepEqual([dims.slice(0,2),dims.slice(2,4),dims.slice(4)].sort(), [[0,1],[1,0],[1,1]]);
      cat.free();
    } finally {
      ladder.__ladder_unload();
    }
  }
});

test('ladder handles survive failed copies and reject use after reload in independent realms', async () => {
  const { Worker } = await import('node:worker_threads');
  for (const finalization of [false, true]) {
    const result = await new Promise((resolve, reject) => {
      const worker = new Worker(new URL('./fixtures/ladder-realm.mjs', import.meta.url), {
        workerData: { finalization }
      });
      let report;
      worker.once('message', value => { report = value; });
      worker.once('error', reject);
      worker.once('exit', code => code ? reject(Error('worker exited with ' + code)) : resolve(report));
    });
    assert.deepEqual(result, {registry:finalization ? 'function' : 'undefined', classes:5});
  }
});
