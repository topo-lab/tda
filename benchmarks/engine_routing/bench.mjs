#!/usr/bin/env node
/**
 * Timings of the cases of cases.mjs on two builds of the 0.3 API.
 *
 *   node benchmarks/engine_routing/bench.mjs <before-dist> <after-dist> [case-regex] [--out results.json]
 *
 * The recorded run (results.json, 2026-10-05) compared the build before the
 * engine routing (feat/engine-routing at a1794308, 0.2 API) with the routed
 * one, method against replacement. This script now compares two 0.3 builds
 * (two `dist/` directories, each with index.js and tda.wasm), the same call
 * on both. Both packages are loaded in one Node process (two module
 * instances, two wasm memories) and called with the same inputs, built once
 * in plain JS outside the timers (cases.mjs; a complex a case prepares per
 * build, also outside). One instance of each build: a second instance of the
 * same build would share its wrapper's JS code, and V8's inline caches there
 * would see two modules (measured: the simplex-list conversion about 10%
 * slower on that side). Per case: warmups (2, or 1 for a call over a
 * second), then rounds alternating which build goes first (7, or 3 for a
 * call over a second); only the call is timed, returning its own result. The
 * two results are compared outside the timers (same multiset of pairs, same
 * set of simplices; Wasserstein within 1e-12 relative), so a row never
 * compares two different answers. Writes results.json next to this file
 * (or `--out`) and prints min / median ms per side.
 */
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { performance } from 'node:perf_hooks';
import { cases } from './cases.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const argv = process.argv.slice(2);
const outAt = argv.indexOf('--out');
const outPath = outAt >= 0 ? resolve(argv[outAt + 1]) : join(here, 'results.json');
const [beforeDir, afterDir, only] = argv.filter((_, i) => i !== outAt && i !== outAt + 1);
if (!beforeDir || !afterDir) {
  console.error('usage: bench.mjs <before-dist> <after-dist> [case-regex] [--out results.json]');
  process.exit(2);
}
const load = async (dir) => {
  const t = await import(pathToFileURL(join(resolve(dir), 'index.js')).href);
  await t.load();
  return t;
};
const before = await load(beforeDir);
const after = await load(afterDir);

function timeOnce(fn) {
  const t0 = performance.now();
  const out = fn();
  return [performance.now() - t0, out];
}
function stats(times) {
  const s = [...times].sort((a, b) => a - b);
  const m = s.length >> 1;
  return { min: s[0], median: s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2, runs: s.length };
}

const results = { node: process.version, ran: new Date().toISOString(), cases: {} };
for (const c of cases()) {
  if (only && !new RegExp(only).test(c.name)) continue;
  const x = c.input();
  const xo = c.prepare ? c.prepare(before, x) : x;
  const xn = c.prepare ? c.prepare(after, x) : x;
  const oldFn = () => c.call[1](before, xo);
  const newFn = () => c.call[1](after, xn);
  const [t0, a] = timeOnce(oldFn);
  const [t1, b] = timeOnce(newFn);
  const agree = c.check(a, b);
  if (agree !== true) throw new Error(`${c.name}: results differ (${agree})`);
  const slow = Math.max(t0, t1) > 1000;
  if (!slow) {
    oldFn();
    newFn();
  }
  const rounds = slow ? 3 : 7;
  const tb = [];
  const ta = [];
  for (let i = 0; i < rounds; i++) {
    if (i % 2 === 0) {
      tb.push(timeOnce(oldFn)[0]);
      ta.push(timeOnce(newFn)[0]);
    } else {
      ta.push(timeOnce(newFn)[0]);
      tb.push(timeOnce(oldFn)[0]);
    }
  }
  const row = { before: { method: c.call[0], ...stats(tb) }, after: { method: c.call[0], ...stats(ta) } };
  results.cases[c.name] = row;
  const f = (v) => v.toFixed(v < 10 ? 2 : 1).padStart(9);
  console.log(
    `${c.name.padEnd(46)} before ${f(row.before.min)} / ${f(row.before.median)}   after ${f(row.after.min)} / ${f(row.after.median)}   x${(row.before.min / row.after.min).toFixed(2)}`
  );
  writeFileSync(outPath, JSON.stringify(results, null, 1) + '\n');
}
console.log(`wrote ${outPath}`);
