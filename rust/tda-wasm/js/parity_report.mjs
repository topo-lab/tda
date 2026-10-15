// Adds up the parity records that dist-parity/load.js writes (one
// parity-<pid>.json per test process, rust/tda-wasm/js/parity-load.ts) and
// fails unless every function of test/bindgen-scope.json was called at
// least once and every call had the same outcome on the Emscripten module
// and on the wasm-bindgen shadow. Writes parity-summary.json next to the
// records.
//
//   node rust/tda-wasm/js/parity_report.mjs <records dir> <bindgen-scope.json>
import { readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

const [dir, scopePath] = process.argv.slice(2);
const scope = JSON.parse(readFileSync(scopePath, 'utf8'));
const expected = scope.functions.flatMap((f) =>
  f === 'PreparedComplex' ? [f, 'PreparedComplex.persistence', 'PreparedComplex.liveCount'] : [f]);

const totals = {};
const mismatches = [];
let processes = 0;
for (const name of readdirSync(dir).filter((n) => /^parity-\d+\.json$/.test(n))) {
  const r = JSON.parse(readFileSync(join(dir, name), 'utf8'));
  processes++;
  for (const [f, c] of Object.entries(r.counts)) {
    const t = (totals[f] ??= { calls: 0, same: 0, bothThrew: 0, differ: 0, missing: 0, files: 0 });
    for (const k of ['calls', 'same', 'bothThrew', 'differ', 'missing']) t[k] += c[k];
    t.files++;
  }
  mismatches.push(...r.mismatches);
}

const problems = [];
const rows = [];
for (const f of expected) {
  const t = totals[f] ?? { calls: 0, same: 0, bothThrew: 0, differ: 0, missing: 0, files: 0 };
  rows.push([f, t.calls, t.same - t.bothThrew, t.bothThrew, t.differ, t.missing, t.files]);
  if (t.calls === 0) problems.push(`${f}: never called`);
  if (t.differ > 0) problems.push(`${f}: ${t.differ} of ${t.calls} calls differ`);
  if (t.missing > 0) problems.push(`${f}: ${t.missing} of ${t.calls} calls reached no shadow binding`);
}
for (const f of Object.keys(totals)) if (!expected.includes(f)) problems.push(`${f}: recorded but not in the scope`);

const width = [44, 9, 9, 9, 7, 8, 6];
const line = (cells) => cells.map((c, i) => (i === 0 ? String(c).padEnd(width[i]) : String(c).padStart(width[i]))).join(' ');
console.log(`parity: ${processes} test processes`);
console.log(line(['function', 'calls', 'equal', 'refused', 'differ', 'missing', 'files']));
for (const r of rows) console.log(line(r));
const sum = rows.reduce((s, r) => s.map((v, i) => v + r[i + 1]), [0, 0, 0, 0, 0]);
console.log(line(['total', ...sum, '']));
for (const m of mismatches) console.log(JSON.stringify(m));

writeFileSync(join(dir, 'parity-summary.json'), JSON.stringify({ processes, totals, mismatches, problems }, null, 1));
if (problems.length > 0) {
  console.error(`parity: ${problems.length} problem(s)\n  ${problems.join('\n  ')}`);
  process.exit(1);
}
console.log('parity: every bound function was called; every outcome identical');
