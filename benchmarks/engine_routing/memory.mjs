#!/usr/bin/env node
/**
 * Peak wasm memory of one call of one case on one build, in a fresh process:
 *
 *   node benchmarks/engine_routing/memory.mjs <dist> <old|now> <case-name>
 *
 * Wasm linear memory never shrinks, so its size after the call is the call's
 * peak. The module's WebAssembly.Memory is captured while the wrapper
 * instantiates it (the build exports neither HEAPU8 nor wasmMemory). Inputs
 * are plain JS (cases.mjs), so the instance holds only what the call itself
 * allocates (and, for a handle, the complex it holds). Prints one JSON line.
 * run_memory.sh runs every case on both builds.
 */
import { join, resolve } from 'node:path';
import { cases } from './cases.mjs';

const [dir, side, name] = process.argv.slice(2);
const c = cases().find((k) => k.name === name);
if (!c) throw new Error(`no case ${name}`);
const { GudhiPersistentCohomology } = await import(join(resolve(dir), 'persistent_cohomology.js'));
const original = WebAssembly.instantiate;
let memory = null;
WebAssembly.instantiate = async function (...args) {
  const result = await original.apply(this, args);
  for (const v of Object.values((result.instance ?? result).exports)) if (v instanceof WebAssembly.Memory) memory = v;
  return result;
};
const g = new GudhiPersistentCohomology();
await g.initialize();
WebAssembly.instantiate = original;
if (!memory) throw new Error('the wasm memory was not captured');
const x = c.input();
const y = c.prepare ? c.prepare(g, x) : x;
const initial = memory.buffer.byteLength;
c[side][1](g, y);
if (c.release) c.release(y);
const MiB = (v) => +(v / 1048576).toFixed(1);
console.log(
  JSON.stringify({ case: name, build: side === 'old' ? 'before' : 'after', method: c[side][0], initialMiB: MiB(initial), peakMiB: MiB(memory.buffer.byteLength) })
);
