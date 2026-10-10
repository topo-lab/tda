#!/usr/bin/env node
/**
 * Markdown tables of results.json (bench.mjs) and memory.jsonl
 * (run_memory.sh), in the order of cases.mjs:
 *
 *   node benchmarks/engine_routing/report.mjs
 */
import { existsSync, readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { cases } from './cases.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const timings = JSON.parse(readFileSync(join(here, 'results.json'), 'utf8')).cases;
const memPath = join(here, 'memory.jsonl');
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
for (const c of cases()) {
  const t = timings[c.name];
  if (!t) continue;
  const same = t.before.method === t.after.method;
  console.log(
    `| ${c.name} | \`${t.before.method}\` | ${same ? 'same' : `\`${t.after.method}\``} | ${t.before.runs} | ` +
      `${ms(t.before.min)} (${ms(t.before.median)}) | ${ms(t.after.min)} (${ms(t.after.median)}) | ${ratio(t.before.min, t.after.min)} |`
  );
}

if (Object.keys(memory).length) {
  console.log('');
  console.log('| Case | Before: peak MiB | After: peak MiB |');
  console.log('|---|---:|---:|');
  for (const c of cases()) {
    const m = memory[c.name];
    if (!m) continue;
    console.log(`| ${c.name} | ${m.before?.peakMiB ?? '-'} | ${m.after?.peakMiB ?? '-'} |`);
  }
}
