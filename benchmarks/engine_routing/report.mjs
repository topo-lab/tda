#!/usr/bin/env node
/**
 * Markdown tables of results.json (bench.mjs) and memory.jsonl
 * (run_memory.sh), in the order the cases were run:
 *
 *   node benchmarks/engine_routing/report.mjs [results.json] [memory.jsonl]
 *
 * Without arguments, the recorded files next to this script. The rows come
 * from the files themselves, not from cases.mjs, so the recorded 0.2 run
 * renders as it was measured.
 */
import { existsSync, readFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const here = dirname(fileURLToPath(import.meta.url));
const [resultsArg, memoryArg] = process.argv.slice(2);
const timings = JSON.parse(readFileSync(resultsArg ? resolve(resultsArg) : join(here, 'results.json'), 'utf8')).cases;
const memPath = memoryArg ? resolve(memoryArg) : join(here, 'memory.jsonl');
const memory = {};
if (existsSync(memPath)) {
  for (const line of readFileSync(memPath, 'utf8').split('\n')) {
    if (!line.trim()) continue;
    const m = JSON.parse(line);
    (memory[m.case] ??= {})[m.build] = m;
  }
}

const ms = (v) => (v < 10 ? v.toFixed(2) : v < 1000 ? v.toFixed(1) : Math.round(v).toLocaleString('en-US'));
const ratio = (a, b) => {
  const r = a / b;
  return r >= 100 ? Math.round(r).toLocaleString('en-US') : r >= 10 ? r.toFixed(1) : r.toFixed(2);
};

console.log('| Case | Before: method | After: method | Rounds | Before ms, min (median) | After ms, min (median) | Before / after (min) |');
console.log('|---|---|---|---:|---:|---:|---:|');
for (const [name, t] of Object.entries(timings)) {
  const same = t.before.method === t.after.method;
  console.log(
    `| ${name} | \`${t.before.method}\` | ${same ? 'same' : `\`${t.after.method}\``} | ${t.before.runs} | ` +
      `${ms(t.before.min)} (${ms(t.before.median)}) | ${ms(t.after.min)} (${ms(t.after.median)}) | ${ratio(t.before.min, t.after.min)} |`
  );
}

if (Object.keys(memory).length) {
  console.log('');
  console.log('| Case | Before: peak MiB | After: peak MiB |');
  console.log('|---|---:|---:|');
  for (const [name, m] of Object.entries(memory)) {
    console.log(`| ${name} | ${m.before?.peakMiB ?? '-'} | ${m.after?.peakMiB ?? '-'} |`);
  }
}
