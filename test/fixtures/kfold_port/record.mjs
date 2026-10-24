// Records oracle.json for test/kfold_port_oracle.test.mjs from a built dist/.
//
//   node test/fixtures/kfold_port/record.mjs <path/to/dist> "<what was built>"
//   node test/fixtures/kfold_port/record.mjs <path/to/dist> "<what was built>" --add
//       records only the cases of inputs.mjs that oracle.json lacks (each
//       gets `addedFrom`); the dist must still be a build with the C++
//       builder.
//   node test/fixtures/kfold_port/record.mjs <path/to/dist> "<what was built>" --rerecord "<reason>" <case>...
//       records the named cases again, when the C++ builder's result changed
//       on purpose; the old entry stays under `before` (an entry re-recorded
//       before is nested whole), the build and the reason under `rerecorded`. Nothing else
//       in oracle.json changes. Until 2026-10-16 the dist was a build with
//       the C++ builder; since the module is Rust only, a case the Rust
//       builder changes on purpose is re-recorded from its own build, with
//       the change named in the reason and in docs/DEVELOPMENT_HISTORY.md.
//
// The oracle describes the k-fold cover builder BEFORE it moved from C++
// (archive/cpp:test/native/kfold_cover.hpp) to Rust, so run this against a
// build of the unmodified tree, never against the build under test. The
// 2026-10-15 recording used a build of the Geogram-free stack (local branch
// rebase-all at 0cc7cf3e: Rust triangulation and exact signs, C++ builder).
// Every case is called twice; a case whose two outputs differ is recorded as
// unstable.
//
// Per API case: the complex of kFoldCoverComplex (sha256 of the flat
// simplices, every value bit; the mosaic's k-subsets; the diagnostics), the
// complex kFoldCoverPersistence returns with `complex: true`, and the diagram
// over Z/2 (and Z/3 where the case asks), or the error class and text. Small
// complexes also keep every simplex and value bit in the clear. Raw cases
// record every field the module's entry point returns.
import { existsSync, readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { createHash } from 'node:crypto';
import { cases } from './inputs.mjs';
import { complexDigest, pairsDigest, dimensionCounts, hexBits } from '../alpha_oracle/digest.mjs';

const here = dirname(fileURLToPath(import.meta.url));
export const ORACLE = join(here, 'oracle.json');

/** Complexes with at most this many simplices are also kept in the clear. */
const CLEAR_LIMIT = 120;

/** A diagram's pairs as [dimension, birth, death] * m, dimension after dimension. */
function triplets(D) {
  const o = [];
  D.pairs.forEach((p, k) => {
    for (let i = 0; i < p.length; i += 2) o.push(k, p[i], p[i + 1]);
  });
  return Float64Array.from(o);
}

const sha = (bytes) => createHash('sha256').update(bytes).digest('hex');
const bytesOf = (t) => Buffer.from(t.buffer, t.byteOffset, t.byteLength);

function mosaicOf(cx) {
  const flat = Int32Array.from(cx.mosaicVertices.flat());
  return { count: cx.mosaicVertices.length, width: cx.mosaicVertices[0]?.length ?? 0, sha256: sha(bytesOf(flat)) };
}

function complexSummary(cx) {
  const s = {
    sha256: complexDigest(cx),
    count: cx.filtrations.length,
    counts: dimensionCounts(cx),
    mosaic: mosaicOf(cx),
    diagnostics: Object.fromEntries(Object.entries(cx.diagnostics).map(([k, v]) => [k, typeof v === 'number' ? hexBits([v])[0] : v])),
  };
  if (s.count <= CLEAR_LIMIT) {
    s.simplices = [];
    for (let i = 0; i + 1 < cx.offsets.length; i++) s.simplices.push(Array.from(cx.vertices.subarray(cx.offsets[i], cx.offsets[i + 1])));
    s.values = hexBits(cx.filtrations);
    s.mosaicVertices = cx.mosaicVertices;
  }
  return s;
}

const failure = (e) => ({ error: `${e.constructor.name}: ${e.message}` });

/** Every field of a raw module result, reduced to JSON. */
function rawSummary(x) {
  if (x === null || typeof x !== 'object') return typeof x === 'number' ? hexBits([x])[0] : x;
  if (ArrayBuffer.isView(x)) {
    // pairsDigest hashes a Float64Array with every NaN canonical.
    const digest = x instanceof Float64Array ? pairsDigest(x) : sha(bytesOf(x));
    return { type: x.constructor.name, length: x.length, sha256: digest };
  }
  return Object.fromEntries(Object.keys(x).sort().map((k) => [k, rawSummary(x[k])]));
}

/** One call of a case, reduced to digests (or error texts). */
export function run(api, call, c) {
  if (c.kind === 'raw') {
    try {
      return { result: rawSummary(call((m) => m[c.entry](...c.args.map((a) => (Array.isArray(a) ? Float64Array.from(a) : a))))) };
    } catch (e) {
      return failure(e);
    }
  }
  const pc = { coords: Float64Array.from(c.coords), d: 3 };
  const { coeff3, ...opts } = c.opts;
  const out = {};
  try {
    out.complex = complexSummary(api.kFoldCoverComplex(pc, opts));
  } catch (e) {
    out.complex = failure(e);
  }
  try {
    const D = api.kFoldCoverPersistence(pc, { ...opts, complex: true });
    const t = triplets(D);
    out.pairs = { sha256: pairsDigest(t), count: t.length / 3, complexSha256: complexDigest(D.complex) };
    if (t.length <= 3 * 40) out.pairs.triplets = hexBits(t);
  } catch (e) {
    out.pairs = failure(e);
  }
  if (coeff3) {
    try {
      const t = triplets(api.kFoldCoverPersistence(pc, { ...opts, coeff: 3 }));
      out.pairs3 = { sha256: pairsDigest(t), count: t.length / 3 };
    } catch (e) {
      out.pairs3 = failure(e);
    }
  }
  return out;
}

export function record(api, call, c) {
  const first = run(api, call, c);
  const again = run(api, call, c);
  const entry = { kind: c.kind, covers: c.covers };
  if (c.kind === 'api') Object.assign(entry, { n: c.coords.length / 3, opts: c.opts });
  if (JSON.stringify(first) === JSON.stringify(again)) return { ...entry, stable: true, ...first };
  return { ...entry, stable: false, outcomes: [first, again] };
}

if (process.argv[1] === fileURLToPath(import.meta.url)) {
  const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
  const builtFrom = process.argv[3] ?? '(unspecified)';
  const api = await import(pathToFileURL(join(distDir, 'index.js')).href);
  const { call } = await import(pathToFileURL(join(distDir, 'load.js')).href);
  await api.load();
  if (process.argv[4] === '--add') {
    const oracle = JSON.parse(readFileSync(ORACLE, 'utf8'));
    const added = [];
    for (const c of cases()) {
      if (oracle.cases[c.name]) continue;
      oracle.cases[c.name] = { ...record(api, call, c), addedFrom: builtFrom };
      added.push(c.name);
    }
    writeFileSync(ORACLE, `${JSON.stringify(oracle, null, 1)}\n`);
    console.log(`added ${added.length}: ${added.join('; ')}`);
    process.exit(0);
  }
  if (process.argv[4] === '--rerecord') {
    const [reason, ...names] = process.argv.slice(5);
    if (!reason || names.length === 0) throw new Error('--rerecord needs a reason and at least one case');
    const oracle = JSON.parse(readFileSync(ORACLE, 'utf8'));
    for (const name of names) {
      const c = cases().find((x) => x.name === name);
      const old = oracle.cases[name];
      if (!c || !old) throw new Error(`no case ${name}`);
      oracle.cases[name] = { ...record(api, call, c), rerecorded: { from: builtFrom, reason }, before: old };
    }
    writeFileSync(ORACLE, `${JSON.stringify(oracle, null, 1)}\n`);
    console.log(`re-recorded ${names.length}: ${names.join('; ')}`);
    process.exit(0);
  }
  if (existsSync(ORACLE) && process.argv[4] !== '--force') throw new Error('oracle.json exists; pass --force to record afresh');
  const oracle = { recorded: new Date().toISOString().slice(0, 10), builtFrom, cases: {} };
  const t0 = Date.now();
  for (const c of cases()) {
    if (oracle.cases[c.name]) throw new Error(`duplicate case ${c.name}`);
    oracle.cases[c.name] = record(api, call, c);
  }
  writeFileSync(ORACLE, `${JSON.stringify(oracle, null, 1)}\n`);
  const all = Object.entries(oracle.cases);
  const unstable = all.filter(([, e]) => !e.stable).map(([k]) => k);
  const errors = all.filter(([, e]) => e.complex?.error || e.error).length;
  console.log(`${all.length} cases recorded in ${((Date.now() - t0) / 1000).toFixed(1)} s; ${errors} refusals; ${unstable.length} unstable: ${unstable.join('; ')}`);
}
