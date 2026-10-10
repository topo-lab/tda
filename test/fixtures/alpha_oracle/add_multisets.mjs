// Adds, beside every recorded diagram of oracle.json (cases[name].pairs[field]),
// the digest of the same pairs as a MULTISET (multisetDigest of
// ../engine_routing/digest.mjs: sorted by dimension, birth, death, every bit).
//
//   node test/fixtures/alpha_oracle/add_multisets.mjs <path/to/dist>
//
// The multisets are computed by a build whose ORDERED digests are the
// recording: the script refuses to write unless every pipeline diagram it
// computes has the recorded sha256. Run once, 2026-10-05, against the
// integration build integrate/engine-2026-10 at f99fed34 (wasm sha256
// d377975a44ce...), before dimension 0 became the elder rule with the
// documented pair order (test/alpha_oracle.test.mjs compares the multiset
// where the order moved). Nothing else in oracle.json changes.
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { oracleCases } from './inputs.mjs';
import { pairsDigest } from './digest.mjs';
import { multisetDigest } from '../engine_routing/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2]);
const { GudhiPersistentCohomology } = await import(join(distDir, 'persistent_cohomology.js'));
const g = new GudhiPersistentCohomology();
await g.initialize();
const path = join(here, 'oracle.json');
const text = readFileSync(path, 'utf8');
const oracle = JSON.parse(text);
let added = 0;
for (const c of oracleCases()) {
  const rec = oracle.cases[c.name];
  if (!rec || rec.error || rec.deterministic === false || !rec.pairs) continue;
  for (const [field, recPairs] of Object.entries(rec.pairs)) {
    if (recPairs.error) continue;
    const pairs = g.computeWeightedAlphaPipeline(c.points, c.maxSquaredRadius, Number(field)).pairs;
    assert.equal(pairsDigest(pairs), recPairs.sha256, `${c.name} Z/${field}: this build is not the recording`);
    recPairs.multiset = multisetDigest(pairs);
    added++;
  }
}
writeFileSync(path, `${JSON.stringify(oracle, null, 1)}\n`);
console.error(`added ${added} multiset digests`);
