import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { setImmediate } from 'node:timers/promises';
import * as root from '@topolab/tda';
import * as ladder from '@topolab/tda/ladder';

const [, , api, mode] = process.argv;
const engine = api === 'root' ? root : ladder;
const file = api === 'root' ? '../dist/tda.wasm' : '../dist/ladder/tda_ladder_bg.wasm';

async function attempt() {
  const bytes = mode === 'failure' ? Uint8Array.of(1, 2, 3) : readFileSync(new URL(file, import.meta.url));
  const buffer = new ArrayBuffer(32 * 1024 * 1024);
  const view = new Uint8Array(buffer, 123, bytes.length);
  view.set(bytes);
  let output;
  if (mode === 'cancellation') {
    const held = Promise.withResolvers();
    const pending = engine.load(held.promise);
    engine.unload();
    held.resolve(view);
    await assert.rejects(pending, /unload/);
  } else if (mode === 'failure') {
    await assert.rejects(engine.load(view), WebAssembly.CompileError);
  } else {
    await engine.load(view);
    output = api === 'root' ? root.ripsPersistence(root.pointCloud([[0], [1]])).pairs[0]
      : ladder.cl4Catalogue().indecomposables;
  }
  return { ref: new WeakRef(buffer), output };
}

const { ref, output } = await attempt();
for (let i = 0; i < 10; i++) {
  await setImmediate();
  global.gc();
}
assert.equal(ref.deref()?.byteLength, undefined);
engine.unload();
if (mode === 'success') {
  if (api === 'root') assert.deepEqual([...output], [0, 1, 0, Infinity]);
  else assert.equal(output.length, 76);
}
