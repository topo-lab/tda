import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { smallMemory, checkCapacityError } from './small-memory.mjs';
import * as api from '../dist/index.js';
const bytes = await readFile(new URL('../dist/tda.wasm', import.meta.url));
test('cubical working allocation fails without poisoning the instance', async () => {
  await api.load(smallMemory(bytes));
  const values = new Float64Array(2048*2048);
  checkCapacityError(assert, () => api.cubicalPersistence({ values, shape: [2048,2048] }));
  assert.equal(api.isLoaded(), true);
  assert.ok(api.cubicalPersistence({ values: Float64Array.of(0), shape: [1,1] }).pairs[0].length);
  api.unload();
});
test('Rips edge construction fails without poisoning the instance', async () => {
  await api.load(smallMemory(bytes));
  const points = {coords: new Float64Array(4096*3), d:3};
  checkCapacityError(assert, () => api.ripsPersistence(points));
  assert.equal(api.isLoaded(), true);
  assert.ok(api.ripsPersistence({coords: Float64Array.of(0,0,0), d:3}).pairs[0].length);
  api.unload();
});
