#!/usr/bin/env node
/**
 * Peak wasm memory of one call of one case on one 0.3 build, in a fresh
 * process:
 *
 *   node benchmarks/engine_routing/memory.mjs <dist> <before|after> <case-name>
 *
 * `<before|after>` only labels the line (the call is the same on both
 * builds). Wasm linear memory never shrinks, so its size after the call is
 * the call's peak. The module's WebAssembly.Memory is captured while load()
 * instantiates it (the package exposes no memory). Inputs are plain JS
 * (cases.mjs), so the instance holds only what the call itself allocates;
 * for a case that prepares a complex, the memory that build grew stays
 * (wasm memory never shrinks) and shows in `initialMiB`. Prints one JSON
 * line. run_memory.sh runs every case on both builds.
 */
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { cases } from './cases.mjs';

const [dir, build, name] = process.argv.slice(2);
if (build !== 'before' && build !== 'after') throw new Error('the second argument must be before or after');
const c = cases().find((k) => k.name === name);
if (!c) throw new Error(`no case ${name}`);
const t = await import(pathToFileURL(join(resolve(dir), 'index.js')).href);
const original = WebAssembly.instantiate;
let memory = null;
WebAssembly.instantiate = async function (...args) {
  const result = await original.apply(this, args);
  for (const v of Object.values((result.instance ?? result).exports)) if (v instanceof WebAssembly.Memory) memory = v;
  return result;
};
await t.load();
WebAssembly.instantiate = original;
if (!memory) throw new Error('the wasm memory was not captured');
const x = c.input();
const y = c.prepare ? c.prepare(t, x) : x;
const initial = memory.buffer.byteLength;
c.call[1](t, y);
const MiB = (v) => +(v / 1048576).toFixed(1);
console.log(
  JSON.stringify({ case: name, build, method: c.call[0], initialMiB: MiB(initial), peakMiB: MiB(memory.buffer.byteLength) })
);
