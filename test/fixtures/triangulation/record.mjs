// Records oracle.json for test/triangulation_oracle.test.mjs from a built
// dist/, through the public API.
//
//   node test/fixtures/triangulation/record.mjs <path/to/dist> "<what was built>"
//       records every case of inputs.mjs afresh;
//   node test/fixtures/triangulation/record.mjs <path/to/dist> "<what was built>" \
//       --rerecord "<case name>" "<why the result changed>"
//       records one case again, keeps the old entry under `before` and the
//       reason under `rerecorded`;
//   node test/fixtures/triangulation/record.mjs <path/to/dist> "<what was built>" --add
//       records the cases of inputs.mjs that oracle.json does not have yet
//       (each gets `addedFrom`).
//
// The first recording (2026-10-15) was taken from a build of main at
// c1dc2de7, when every triangulation was Geogram's. Each case is called six
// times; a case whose outputs differ between calls is recorded as unstable,
// with the distinct outputs' counts only.
import { readFileSync, writeFileSync, existsSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { cases } from './inputs.mjs';
import { complexDigest, pairsDigest, dimensionCounts } from '../alpha_oracle/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const ORACLE = join(here, 'oracle.json');

/** A diagram's pairs as [dimension, birth, death] * m, dimension after dimension. */
export function triplets(D) {
  const o = [];
  D.pairs.forEach((p, k) => {
    for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  });
  return Float64Array.from(o);
}

/** One call of a case's two functions, reduced to digests (or error texts). */
export function run(api, c) {
  const pc = { coords: Float64Array.from(c.coords), d: c.d };
  const fns = {
    alpha: [api.alphaComplex, api.alphaPersistence],
    dcech: [api.delaunayCechComplex, api.cechPersistence],
    kfold: [api.kFoldCoverComplex, api.kFoldCoverPersistence],
  }[c.fn];
  const out = {};
  try {
    const cx = fns[0](pc, c.opts);
    out.complex = { sha256: complexDigest(cx), count: cx.filtrations.length, counts: dimensionCounts(cx) };
    if (c.fn === 'kfold') {
      out.complex.mosaicVertices = JSON.stringify(cx.mosaicVertices).length;
      out.complex.diagnostics = cx.diagnostics;
    }
  } catch (e) {
    out.complex = { error: `${e.constructor.name}: ${e.message}` };
  }
  try {
    const D = fns[1](pc, c.opts);
    const t = triplets(D);
    out.pairs = { sha256: pairsDigest(t), count: t.length / 3 };
  } catch (e) {
    out.pairs = { error: `${e.constructor.name}: ${e.message}` };
  }
  return out;
}

export function record(api, c) {
  const first = run(api, c);
  const seen = new Map([[JSON.stringify(first), first]]);
  for (let k = 0; k < 5; k++) {
    const again = run(api, c);
    seen.set(JSON.stringify(again), again);
  }
  const entry = { fn: c.fn, d: c.d, n: c.coords.length / c.d, opts: Object.keys(c.opts), covers: c.covers };
  if (seen.size === 1) return { ...entry, stable: true, ...first };
  return {
    ...entry,
    stable: false,
    outcomes: [...seen.values()].map((o) => ({ counts: o.complex.counts ?? o.complex.error, pairs: o.pairs.count ?? o.pairs.error })),
  };
}

if (process.argv[1] === fileURLToPath(import.meta.url)) {
  const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
  const builtFrom = process.argv[3] ?? '(unspecified)';
  const api = await import(join(distDir, 'index.js'));
  await api.load();
  const all = cases();
  if (process.argv[4] === '--add') {
    const oracle = JSON.parse(readFileSync(ORACLE, 'utf8'));
    const added = [];
    for (const c of all) {
      if (oracle.cases[c.name]) continue;
      oracle.cases[c.name] = { ...record(api, c), addedFrom: builtFrom };
      added.push(c.name);
    }
    writeFileSync(ORACLE, `${JSON.stringify(oracle, null, 1)}\n`);
    console.log(`added ${added.length}: ${added.join('; ')}`);
  } else if (process.argv[4] === '--rerecord') {
    const name = process.argv[5], reason = process.argv[6];
    if (!name || !reason) throw new Error('--rerecord needs a case name and a reason');
    const oracle = JSON.parse(readFileSync(ORACLE, 'utf8'));
    const c = all.find((x) => x.name === name);
    if (!c || !oracle.cases[name]) throw new Error(`no case ${name}`);
    const before = oracle.cases[name].before ?? oracle.cases[name];
    const now = record(api, c);
    // The test then requires the recorded diagram to be the old one.
    const diagramUnchanged = before.stable && now.stable && JSON.stringify(now.pairs) === JSON.stringify(before.pairs);
    oracle.cases[name] = { ...now, rerecorded: { from: builtFrom, reason, diagramUnchanged }, before };
    writeFileSync(ORACLE, `${JSON.stringify(oracle, null, 1)}\n`);
    console.log(`re-recorded ${name}`);
  } else {
    if (existsSync(ORACLE) && process.argv[4] !== '--force') throw new Error('oracle.json exists; pass --force to record afresh');
    const oracle = { recorded: new Date().toISOString().slice(0, 10), builtFrom, cases: {} };
    for (const c of all) {
      if (oracle.cases[c.name]) throw new Error(`duplicate case ${c.name}`);
      oracle.cases[c.name] = record(api, c);
    }
    writeFileSync(ORACLE, `${JSON.stringify(oracle, null, 1)}\n`);
    const unstable = Object.entries(oracle.cases).filter(([, e]) => !e.stable).map(([k]) => k);
    console.log(`${all.length} cases recorded, ${unstable.length} unstable: ${unstable.join('; ')}`);
  }
}
