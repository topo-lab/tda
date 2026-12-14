import assert from "node:assert/strict";
import { copyHelperWidths, copyType } from "./browser/memory-4gib.mjs";
import { test } from 'node:test';
import { readFile } from 'node:fs/promises';
import * as tda from '../dist/index.js';
import { highAddresses, largeWorkload } from './browser/memory-4gib.mjs';
const skip = process.env.TDA_TEST_4GIB !== '1' && 'opt in with TDA_TEST_4GIB=1; commits up to 4 GiB';
test('capacity-benchmark alphaPersistence at 1048576 points succeeds above 2 GiB', { skip }, async () => {
  console.log(JSON.stringify(await largeWorkload(tda)));
});
test('all generated views and copies use unsigned high pointers; 4 GiB OOM recovers', { skip }, async () => {
  console.log(JSON.stringify(await highAddresses(
    await readFile(new URL('../dist/tda.wasm', import.meta.url)),
    await readFile(new URL('../dist/pkg/tda_wasm.js', import.meta.url), 'utf8'))));
});

test('copy_helper_widths', async () => {
  await copyHelperWidths(
    await readFile(new URL('../dist/tda.wasm', import.meta.url)),
    await readFile(new URL('../dist/pkg/tda_wasm.js', import.meta.url), 'utf8'));
  assert.throws(() => copyType('passArrayUnknownToWasm0'), /unreviewed/);
});
