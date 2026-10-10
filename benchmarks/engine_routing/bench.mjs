#!/usr/bin/env node
/**
 * Before/after timings of every method the engine routing changed.
 *
 *   node benchmarks/engine_routing/bench.mjs <before-dist> <after-dist> [case-regex]
 *
 * <before-dist> is a build of the tree before the routing (the 2026-10-05 run
 * used feat/engine-routing at 8651b51c, the build the oracle was recorded
 * from); <after-dist> is this tree's dist/. Both modules are loaded in one
 * Node process (two instances, two wasm memories) and called with the same
 * inputs, built once in plain JS outside the timers (cases.mjs; a complex
 * handle per module, also outside). One instance of each build: a second
 * instance of the same build would share its wrapper's JS code, and V8's
 * inline caches there would see two modules (measured: the simplex-list
 * conversion about 10% slower on that side). Per case: warmups (2, or
 * 1 for a call over a second), then rounds alternating which build goes first
 * (7, or 3 for a call over a second); only the method call is timed,
 * returning the method's own result. A removed method is timed against its
 * replacement, named in the row. The two results are compared outside the
 * timers (same multiset of pairs; for Wasserstein the Hera bound), so a row
 * never compares two different answers. Writes results.json next to this
 * file and prints min / median ms per side.
 */
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { performance } from 'node:perf_hooks';
import { cases } from './cases.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const [beforeDir, afterDir, only] = process.argv.slice(2);
if (!beforeDir || !afterDir) {
  console.error('usage: bench.mjs <before-dist> <after-dist> [case-regex]');
  process.exit(2);
}
const load = async (dir) => {
  const { GudhiPersistentCohomology } = await import(join(resolve(dir), 'persistent_cohomology.js'));
  const g = new GudhiPersistentCohomology();
  await g.initialize();
  return g;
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

const outPath = join(here, 'results.json');
const results = { node: process.version, ran: new Date().toISOString(), cases: {} };
for (const c of cases()) {
  if (only && !new RegExp(only).test(c.name)) continue;
  const x = c.input();
  const xo = c.prepare ? c.prepare(before, x) : x;
  const xn = c.prepare ? c.prepare(after, x) : x;
  const oldFn = () => c.old[1](before, xo);
  const newFn = () => c.now[1](after, xn);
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
  if (c.release) {
    c.release(xo);
    c.release(xn);
  }
  const row = { before: { method: c.old[0], ...stats(tb) }, after: { method: c.now[0], ...stats(ta) } };
  results.cases[c.name] = row;
  const f = (v) => v.toFixed(v < 10 ? 2 : 1).padStart(9);
  console.log(
    `${c.name.padEnd(46)} before ${f(row.before.min)} / ${f(row.before.median)}   after ${f(row.after.min)} / ${f(row.after.median)}   x${(row.before.min / row.after.min).toFixed(2)}`
  );
  writeFileSync(outPath, JSON.stringify(results, null, 1) + '\n');
}
console.log(`wrote ${outPath}`);
