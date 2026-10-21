// Re-records oracle.json after `provenance.milestone` was removed from the
// public record (an internal label that said nothing to a user):
//
//   node test/fixtures/mapper_rust/drop_milestone.mjs
//
// The oracle stays the record of the TypeScript Mapper before its Rust port,
// minus that one member. For every case the script first checks that the
// current build still produces the oracle's old summary (so the record is
// the oracle's), then removes `provenance.milestone` from that record and
// writes the summary of what is left. Nothing else changes: the script
// refuses to write when any case differs in another way, and it keeps the
// previous summaries under `before` and the old file's SHA-256 under
// `rerecords`, as the fixture rules ask.
import { createHash } from 'node:crypto';
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import assert from 'node:assert/strict';
import { load } from '@topolab/tda-wasm';
import { mapper } from '@topolab/tda-wasm/mapper';
import { allCases, summary } from './inputs.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const file = join(here, 'oracle.json');
const text = readFileSync(file, 'utf8');
const oracle = JSON.parse(text);
if (oracle.rerecords?.some((r) => r.change === 'removed provenance.milestone')) throw new Error('already re-recorded');
await load();

const without = (record) => {
  const { provenance: { milestone, ...rest }, ...others } = record;
  assert.equal(milestone, 'M2');
  // Keep the key order of the record: provenance stays where it was.
  return Object.fromEntries(Object.keys(record).map((k) => [k, k === 'provenance' ? rest : others[k]]));
};

const cases = allCases();
assert.equal(cases.length, oracle.cases.length);
const next = cases.map((c, i) => {
  const { name, ...old } = oracle.cases[i];
  assert.equal(name, c.name);
  const record = mapper(c.points(), c.options());
  assert.deepEqual(summary(record), old, `${name}: the current build no longer matches the old oracle`);
  const now = summary(without(record));
  const stripped = JSON.stringify(record).replace('"milestone":"M2",', '');
  assert.equal(JSON.stringify(without(record)), stripped, `${name}: only the milestone member differs`);
  assert.equal(now.nodes, old.nodes);
  assert.equal(now.edges, old.edges);
  return { name, ...now, before: { json: old.json, bits: old.bits, length: old.length } };
});

const out = {
  ...oracle,
  rerecords: [...(oracle.rerecords ?? []), {
    date: '2026-10-21',
    change: 'removed provenance.milestone',
    reason: 'an internal milestone label ("M2") in a public record; every record differs from before only by that member',
    previousFileSha256: createHash('sha256').update(text).digest('hex'),
  }],
  cases: next,
};
writeFileSync(file, JSON.stringify(out, null, 1) + '\n');
console.error(`re-recorded ${next.length} records`);
