// Re-records, in oracle.json, the entries whose result changed on purpose:
// every entry of the given groups that differs from what summary.mjs now
// computes. The old entry stays under `before` (an entry re-recorded before
// is nested whole), the build and the reason under `rerecorded`; nothing
// else changes. For a deliberate behaviour change only, in its own commit.
//
//   node test/fixtures/cech_witness/rerecord.mjs <path/to/dist> "<what was built>" "<reason>" <group>...
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { isDeepStrictEqual } from 'node:util';
import { summarize } from './summary.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const [distArg, builtFrom, reason, ...groups] = process.argv.slice(2);
if (!distArg || !builtFrom || !reason || groups.length === 0) throw new Error('usage: rerecord.mjs <dist> <built from> <reason> <group>...');
const dist = resolve(distArg);
const tda = await import(pathToFileURL(join(dist, 'index.js')).href);
const { call } = await import(pathToFileURL(join(dist, 'load.js')).href);
await tda.load();
const now = summarize(tda, call);
const path = join(here, 'oracle.json');
const oracle = JSON.parse(readFileSync(path, 'utf8'));
const plain = (e) => (e && typeof e === 'object' && 'rerecorded' in e
  ? Object.fromEntries(Object.entries(e).filter(([k]) => k !== 'before' && k !== 'rerecorded'))
  : e);
for (const g of groups) {
  for (const name of Object.keys(oracle[g])) {
    const old = oracle[g][name];
    if (isDeepStrictEqual(now[g][name], plain(old))) continue;
    oracle[g][name] = { ...now[g][name], rerecorded: { from: builtFrom, reason }, before: old };
    console.log(`re-recorded ${g}/${name}`);
  }
}
writeFileSync(path, `${JSON.stringify(oracle, null, 1)}\n`);
