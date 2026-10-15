// Adds up the parity records that dist-parity/load.js writes (one
// parity-<pid>.json per test process, rust/tda-wasm/js/parity-load.ts) and
// writes parity-summary.json next to them. Fails unless every function of
// test/bindgen-scope.json was called at least once and every call had the
// same outcome on the Emscripten module and on the wasm-bindgen shadow, with
// one exception, listed in the scope's "knownDifferences": a function whose
// results may differ in elements by at most `maxUlps` units in the last
// place (the libm difference; rust/tda-wasm/README.md). Any other kind of
// difference in such a function still fails, and so does a listed
// difference that no longer occurs (the list must stay exact).
//
//   node rust/tda-wasm/js/parity_report.mjs <records dir> <bindgen-scope.json>
import { readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

const [dir, scopePath] = process.argv.slice(2);
const scope = JSON.parse(readFileSync(scopePath, 'utf8'));
const known = scope.knownDifferences ?? {};
const expected = scope.functions.flatMap((f) =>
  f === 'PreparedComplex' ? [f, 'PreparedComplex.persistence', 'PreparedComplex.liveCount'] : [f]);

const partialOk = scope.partial ?? {};
const empty = () => ({ calls: 0, same: 0, bothThrew: 0, differ: 0, missing: 0, partial: 0, elements: 0, differingElements: 0, otherDiffers: 0, worst: null, ulps: {}, cases: new Set(), files: 0 });
const totals = {};
const mismatches = [];
let processes = 0;
for (const name of readdirSync(dir).filter((n) => /^parity-\d+\.json$/.test(n))) {
  const r = JSON.parse(readFileSync(join(dir, name), 'utf8'));
  processes++;
  for (const [f, c] of Object.entries(r.counts)) {
    const t = (totals[f] ??= empty());
    for (const k of ['calls', 'same', 'bothThrew', 'differ', 'missing', 'partial', 'elements', 'differingElements', 'otherDiffers']) t[k] += c[k];
    for (const [u, k] of Object.entries(c.ulps)) t.ulps[u] = (t.ulps[u] ?? 0) + k;
    for (const id of c.cases) t.cases.add(id);
    if (c.worst && (!t.worst || c.worst.ulps > t.worst.ulps)) t.worst = c.worst;
    t.files++;
  }
  mismatches.push(...r.mismatches);
}

const problems = [];
const rows = [];
for (const f of expected) {
  const t = totals[f] ?? empty();
  const ulps = Object.entries(t.ulps).sort((a, b) => a[0] - b[0]).map(([u, k]) => `${u}:${k}`).join(' ');
  rows.push([f, t.calls, t.same - t.bothThrew, t.bothThrew, t.differ, t.cases.size, t.missing, t.partial,
    t.differ ? `${t.differingElements}/${t.elements}` : '', ulps]);
  if (t.calls - t.partial === 0) problems.push(`${f}: never compared (${t.calls} calls, ${t.partial} declined)`);
  if (t.partial > 0 && !partialOk[f]) problems.push(`${f}: ${t.partial} calls declined by the shadow, and the scope's "partial" does not list it`);
  if (t.missing > 0) problems.push(`${f}: ${t.missing} of ${t.calls} calls reached no shadow binding`);
  if (t.differ === 0) {
    if (known[f]) problems.push(`${f}: listed in knownDifferences but every outcome was identical; remove it`);
    continue;
  }
  if (!known[f]) {
    problems.push(`${f}: ${t.differ} of ${t.calls} calls differ`);
    continue;
  }
  const maxSeen = Math.max(...Object.keys(t.ulps).map(Number));
  if (t.otherDiffers > 0 || !(maxSeen <= known[f].maxUlps)) {
    problems.push(`${f}: differences beyond knownDifferences (elements within ${known[f].maxUlps} ulps): ` +
      `${t.otherDiffers} call(s) differ otherwise, elements up to ${maxSeen} ulps`);
  }
}
for (const f of Object.keys(totals)) if (!expected.includes(f)) problems.push(`${f}: recorded but not in the scope`);

const head = ['function', 'calls', 'equal', 'refused', 'differ', 'cases', 'missing', 'declined', 'elements', 'ulps:count'];
const width = [42, 7, 7, 8, 7, 6, 8, 9, 12, 0];
const line = (cells) => cells.map((c, i) => (i === 0 ? String(c).padEnd(width[i]) : String(c).padStart(width[i]))).join(' ');
console.log(`parity: ${processes} test processes`);
console.log(line(head));
for (const r of rows) console.log(line(r));
const sum = rows.reduce((s, r) => s.map((v, i) => v + r[i + 1]), [0, 0, 0, 0, 0, 0, 0]);
console.log(line(['total', ...sum, '', '']));
console.log('(equal: same result; refused: both threw the same class and message; cases: distinct arguments that differ;\n declined: calls the shadow cannot answer yet because the shipped module computes them in C++)');
for (const f of Object.keys(partialOk)) console.log(`declined by design, ${f}: ${partialOk[f]}`);
for (const f of Object.keys(known)) console.log(`known difference, ${f}: ${known[f].reason}`);
for (const [f, t] of Object.entries(totals)) {
  if (t.worst) console.log(`largest difference, ${f}: ${JSON.stringify({ ...t.worst, replay: undefined })}`);
}
const printed = {};
for (const m of mismatches) {
  printed[m.function] = (printed[m.function] ?? 0) + 1;
  if (printed[m.function] <= 5) console.log(JSON.stringify({ ...m, replay: undefined }));
}
if (mismatches.length > 0) console.log(`(at most 5 differing cases a function above; all ${mismatches.length} in ${join(dir, 'parity-summary.json')})`);

const serial = Object.fromEntries(Object.entries(totals).map(([f, t]) => [f, { ...t, cases: [...t.cases] }]));
writeFileSync(join(dir, 'parity-summary.json'), JSON.stringify({ processes, totals: serial, mismatches, problems }, null, 1));
if (problems.length > 0) {
  console.error(`parity: ${problems.length} problem(s)\n  ${problems.join('\n  ')}`);
  process.exit(1);
}
const knownNote = Object.keys(known).length ? ` (outside knownDifferences: ${Object.keys(known).join(', ')})` : '';
console.log(`parity: every bound function was called; every outcome identical${knownNote}`);
