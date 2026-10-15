// Re-pins oracle.json's volume-optimal-cycle entries after the 2026-10-15
// change of the result sort from std::sort to std::stable_sort, run against a
// build with the change:
//
//   node test/fixtures/witness_voc/repin_stable_sort.mjs
//
// Only the order of results with equal (birth, death) may move, so for every
// case it checks, before writing anything, that the result count and the
// order-free digest ("set") are the recorded ones, that every single-pair
// answer keeps the recorded birth and death bits, and it rewrites only the
// order digest and the single-pair answers that changed. Cases whose results
// did not move are left as recorded.
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { load, volumeOptimalCycles, materialize, flatten } from '@topolab/tda-wasm';
import { vocCases } from './inputs.mjs';
import { vocSummary, vocRecord } from './digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const path = join(here, 'oracle.json');
const oracle = JSON.parse(readFileSync(path, 'utf8'));
await load();
const recorded = (r) => ({ ...r, dimension: r.dim, method: 'merge_tree' });
const fromBits = (hex) => new Float64Array(new BigUint64Array([BigInt(`0x${hex}`)]).buffer)[0];

const moved = [];
for (const c of vocCases()) {
  if (!c.simplices) continue; // the alpha cases have no tied results (checked by the test as recorded)
  const rec = oracle.voc[c.name];
  const dim = c.ambientDim - 1;
  const complex = flatten(c.simplices);
  const summary = vocSummary(materialize(volumeOptimalCycles(complex, { dim })).map(recorded), { full: Boolean(rec.all.results) });
  assert.equal(summary.count, rec.all.count, `${c.name}: count`);
  assert.equal(summary.set, rec.all.set, `${c.name}: set`);
  let changed = summary.ordered !== rec.all.ordered;
  rec.all.ordered = summary.ordered;
  if (rec.all.results) rec.all.results = summary.results;
  for (const q of rec.single) {
    const [birth, death] = q.query.map(fromBits);
    const now = vocRecord(recorded(materialize(volumeOptimalCycles(complex, { dim, pair: [birth, death] }))[0]));
    assert.deepEqual(now.slice(0, 5), q.result.slice(0, 5), `${c.name}: single pair ${birth}, ${death} keeps its pair`);
    if (JSON.stringify(now) !== JSON.stringify(q.result)) changed = true;
    q.result = now;
  }
  if (changed) moved.push(c.name);
}
oracle.repinned = [
  ...(oracle.repinned ?? []),
  {
    date: '2026-10-15',
    reason: 'volume-optimal-cycle results sorted with std::stable_sort instead of std::sort: equal (birth, death) keep the merge-tree order',
    cases: moved,
  },
];
writeFileSync(path, `${JSON.stringify(oracle, null, 1)}\n`);
console.log(`re-pinned: ${moved.join(', ') || 'nothing moved'}`);
