// Startup of two builds of the package (A and B: dist/ directories, written
// for the Emscripten module against the wasm-bindgen module, 2026-10-16),
// each in a fresh Node process, alternating, N processes each.
// Per process: import of the package's index.js, WebAssembly.compile of the
// bytes, load(module) (instantiation and the glue's setup), the first call
// (ripsPersistence of 10 points), and load() from the default path (read +
// compile + instantiate) in a second fresh process.
//
// Medians and minimums per field.
//
//   node benchmarks/bindgen_switch/startup.mjs <A dist> <B dist> [N] > startup.json
import { execFileSync } from 'node:child_process';
import { loadavg } from 'node:os';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const child = `
const { performance } = await import('node:perf_hooks');
const { readFile } = await import('node:fs/promises');
const dir = process.argv[1], mode = process.argv[2];
const t0 = performance.now();
const api = await import(dir + '/index.js');
const t1 = performance.now();
const pts = api.pointCloud([[0,0],[1,0],[0,1],[1,1],[2,0],[2,1],[0,2],[1,2],[2,2],[3,3]]);
if (mode === 'default') {
  await api.load();
  const t2 = performance.now();
  api.ripsPersistence(pts, { maxDim: 1 });
  const t3 = performance.now();
  console.log(JSON.stringify({ import: t1 - t0, loadDefault: t2 - t1, firstCall: t3 - t2 }));
} else {
  const bytes = await readFile(new URL(dir + '/tda.wasm'));
  const t2 = performance.now();
  const module = await WebAssembly.compile(bytes);
  const t3 = performance.now();
  await api.load(module);
  const t4 = performance.now();
  api.ripsPersistence(pts, { maxDim: 1 });
  const t5 = performance.now();
  console.log(JSON.stringify({ import: t1 - t0, compile: t3 - t2, instantiate: t4 - t3, firstCall: t5 - t4 }));
}`;
if (process.argv.length < 4) {
  console.error('usage: node benchmarks/bindgen_switch/startup.mjs <A dist> <B dist> [N]');
  process.exit(2);
}
const N = Number(process.argv[4] ?? 20);
const builds = { A: pathToFileURL(resolve(process.argv[2])).href, B: pathToFileURL(resolve(process.argv[3])).href };
const runs = { A: [], B: [] };
const load = [];
for (let i = 0; i < N; i++) {
  load.push(loadavg()[0]);
  for (const k of i % 2 === 0 ? ['A', 'B'] : ['B', 'A']) {
    const a = JSON.parse(execFileSync(process.execPath, ['--input-type=module', '-e', child, builds[k], 'module'], { encoding: 'utf8' }));
    const b = JSON.parse(execFileSync(process.execPath, ['--input-type=module', '-e', child, builds[k], 'default'], { encoding: 'utf8' }));
    runs[k].push({ ...a, loadDefault: b.loadDefault, firstCallAfterDefault: b.firstCall });
  }
}
load.push(loadavg()[0]);
const med = (a) => [...a].sort((x, y) => x - y)[a.length >> 1];
const summary = {};
for (const k of ['A', 'B']) {
  summary[k] = {};
  for (const f of Object.keys(runs.A[0])) summary[k][f] = { median_ms: med(runs[k].map((r) => r[f])), min_ms: Math.min(...runs[k].map((r) => r[f])) };
}
console.log(JSON.stringify({ node: process.version, A: builds.A, B: builds.B, N, load, summary }, null, 1));
