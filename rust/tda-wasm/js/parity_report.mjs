// Adds up the parity records that dist-parity/load.js writes (one
// parity-<pid>.json per test process, rust/tda-wasm/js/parity-load.ts) and
// writes parity-summary.json next to them. Fails unless
//   - test/bindgen-scope.json's "functions" is exactly the set of names the
//     Emscripten module registers with Embind (embind-names.json, written by
//     scripts/build_wasm_bindgen.sh): no entry point is left unbound;
//   - the scope has no "partial" or "knownDifferences" (no call may be
//     declined, no difference allowed);
//   - every function was called at least once, every call reached a
//     wasm-bindgen binding, and every call had the same outcome on both
//     modules (the same result, element for element by Object.is, or the
//     same error class and message).
//
//   node rust/tda-wasm/js/parity_report.mjs <records dir> <bindgen-scope.json> <embind-names.json>
import { readdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

const [dir, scopePath, namesPath] = process.argv.slice(2);
if (!namesPath) {
  console.error('usage: parity_report.mjs <records dir> <bindgen-scope.json> <embind-names.json>');
  process.exit(2);
}
const scope = JSON.parse(readFileSync(scopePath, 'utf8'));
const embind = JSON.parse(readFileSync(namesPath, 'utf8'));
const expected = scope.functions.flatMap((f) =>
  f === 'PreparedComplex' ? [f, 'PreparedComplex.persistence', 'PreparedComplex.liveCount'] : [f]);

const problems = [];
for (const key of ['partial', 'knownDifferences']) {
  if (key in scope) problems.push(`the scope has "${key}"; no call may be declined and no difference allowed: remove it`);
}
for (const name of embind) {
  if (!scope.functions.includes(name)) problems.push(`${name}: registered by the Emscripten module but not in the scope's functions (unbound)`);
}
for (const name of scope.functions) {
  if (!embind.includes(name)) problems.push(`${name}: in the scope's functions but not registered by the Emscripten module`);
}
const empty = () => ({ calls: 0, same: 0, bothThrew: 0, differ: 0, missing: 0, elements: 0, differingElements: 0, otherDiffers: 0, worst: null, ulps: {}, cases: new Set(), files: 0 });
const totals = {};
const mismatches = [];
let processes = 0;
for (const name of readdirSync(dir).filter((n) => /^parity-\d+\.json$/.test(n))) {
  const r = JSON.parse(readFileSync(join(dir, name), 'utf8'));
  processes++;
  for (const [f, c] of Object.entries(r.counts)) {
    const t = (totals[f] ??= empty());
    for (const k of ['calls', 'same', 'bothThrew', 'differ', 'missing', 'elements', 'differingElements', 'otherDiffers']) t[k] += c[k];
    for (const [u, k] of Object.entries(c.ulps)) t.ulps[u] = (t.ulps[u] ?? 0) + k;
    for (const id of c.cases) t.cases.add(id);
    if (c.worst && (!t.worst || c.worst.ulps > t.worst.ulps)) t.worst = c.worst;
    t.files++;
  }
  mismatches.push(...r.mismatches);
}

const rows = [];
for (const f of expected) {
  const t = totals[f] ?? empty();
  const ulps = Object.entries(t.ulps).sort((a, b) => a[0] - b[0]).map(([u, k]) => `${u}:${k}`).join(' ');
  rows.push([f, t.calls, t.same - t.bothThrew, t.bothThrew, t.differ, t.cases.size, t.missing,
    t.differ ? `${t.differingElements}/${t.elements}` : '', ulps]);
  if (t.calls === 0) problems.push(`${f}: never called`);
  if (t.missing > 0) problems.push(`${f}: ${t.missing} of ${t.calls} calls reached no wasm-bindgen binding`);
  if (t.differ > 0) problems.push(`${f}: ${t.differ} of ${t.calls} calls differ`);
}
for (const f of Object.keys(totals)) if (!expected.includes(f)) problems.push(`${f}: recorded but not in the scope`);

const head = ['function', 'calls', 'equal', 'refused', 'differ', 'cases', 'missing', 'elements', 'ulps:count'];
const width = [42, 7, 7, 8, 7, 6, 8, 12, 0];
const line = (cells) => cells.map((c, i) => (i === 0 ? String(c).padEnd(width[i]) : String(c).padStart(width[i]))).join(' ');
console.log(`parity: ${processes} test processes`);
console.log(line(head));
for (const r of rows) console.log(line(r));
const sum = rows.reduce((s, r) => s.map((v, i) => v + r[i + 1]), [0, 0, 0, 0, 0, 0]);
console.log(line(['total', ...sum, '', '']));
console.log('(equal: same result; refused: both threw the same class and message; cases: distinct arguments that differ;\n missing: calls of a name the wasm-bindgen module does not export)');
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
console.log(`parity: all ${scope.functions.length} Embind entry points bound and called; every outcome identical`);
