// Speed of the representations before and after the Rust port, through the
// public API, in WebAssembly: a build of main at 0657e6e6 (the C++ landscape
// and image, the TypeScript Betti functions) against this checkout's build,
// on the inputs of the Python comparison's size sweep
// (benchmarks/python_comparison: run gen_inputs.py first; the calls are the
// sweep adapter's). See README.md.
//
//   node --expose-gc benchmarks/rust_representations/benchmark.mjs <before/dist> <after/dist> [rounds] > results.json
//
// Per row: the outputs of the two builds are checked equal (bit for bit)
// first; then `rounds` rounds, each timing a batch of calls (sized once to
// last about 30 ms) of one build and then of the other, the order of the two
// alternating from round to round. One Node thread; the modules are
// single-threaded. Reported: every round's ms per call, the medians, their
// ratio after/before, and the one-minute load average at every round.
import { readFileSync } from 'node:fs';
import { loadavg } from 'node:os';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const [beforeDir, afterDir] = process.argv.slice(2, 4).map((d) => resolve(d));
const ROUNDS = Number(process.argv[4] ?? 9);
const before = await import(pathToFileURL(join(beforeDir, 'index.js')).href);
const after = await import(pathToFileURL(join(afterDir, 'index.js')).href);
await before.load();
await after.load();

const DATA = new URL('../python_comparison/data/', import.meta.url);
const manifest = JSON.parse(readFileSync(new URL('manifest.json', DATA), 'utf8'));
const TYPES = { float64: Float64Array, int32: Int32Array, uint32: Uint32Array };
function data(name) {
  const meta = manifest.datasets[name];
  const bytes = readFileSync(new URL(meta.file, DATA));
  const T = TYPES[meta.dtype];
  return new T(bytes.buffer.slice(bytes.byteOffset, bytes.byteOffset + bytes.byteLength));
}
/** [dim, birth, death] rows as one dimension's [birth, death, ...] (every row, as the sweep adapter). */
function pairsOf(rows) {
  const out = new Float64Array((rows.length / 3) * 2);
  for (let i = 0; i < rows.length / 3; i++) {
    out[2 * i] = rows[3 * i + 1];
    out[2 * i + 1] = rows[3 * i + 2];
  }
  return out;
}
const complexOf = (name) => ({ vertices: data(`${name}_vertices`), offsets: data(`${name}_offsets`), filtrations: data(`${name}_filtrations`) });

/** Every number (or typed-array element) of a result, in order, for the equality check. */
function flatten(x, out = []) {
  if (ArrayBuffer.isView(x)) out.push(x.constructor.name, ...x);
  else if (Array.isArray(x)) for (const y of x) flatten(y, out);
  else if (x && typeof x === 'object') for (const k of Object.keys(x)) { out.push(k); flatten(x[k], out); }
  else out.push(x);
  return out;
}
const sameBits = (a, b) => a.length === b.length && a.every((x, i) => Object.is(x, b[i]));

const rows = [];
const sweep = manifest.params.sweep;
for (const r of sweep.representations) {
  const pairs = pairsOf(data(r.diagram));
  const grid = data(r.grid);
  const [bmin, bmax, pmin, pmax] = r.image.bounds;
  const [W, H] = r.image.resolution;
  const io = { resolution: [H, W], bounds: { birthMin: bmin, birthMax: bmax, persMin: pmin, persMax: pmax }, sigma: r.image.sigma, weightPower: r.image.weightPower };
  rows.push({ fn: 'persistenceLandscape', size: r.n, input: `${r.n} pairs, ${grid.length} points, layers ${r.landscape.level}`,
    call: (t) => t.persistenceLandscape(pairs, { grid, layers: r.landscape.level }) });
  rows.push({ fn: 'persistenceImage', size: r.n, input: `${r.n} pairs, ${H}x${W} pixels`, call: (t) => t.persistenceImage(pairs, io) });
}
for (const r of sweep.persistence) {
  const c = complexOf(r.complex);
  const value = manifest.params[r.complex].betti_value;
  const grid = data(r.grid);
  const n = c.filtrations.length;
  // The sweep's rows (persistence of the complex, then the reading) and the reading alone, on that diagram.
  const D = after.persistence(c, { coeff: 2 });
  const Dbefore = before.persistence(c, { coeff: 2 });
  rows.push({ fn: 'bettiNumbers (sweep row: persistence + reading)', size: r.n, input: `${n} simplices`, call: (t) => t.bettiNumbers(t.persistence(c, { coeff: 2 }), value) });
  rows.push({ fn: 'bettiCurve (sweep row: persistence + reading)', size: r.n, input: `${n} simplices, ${grid.length} grid values`, call: (t) => t.bettiCurve(t.persistence(c, { coeff: 2 }), grid) });
  const pairCount = D.pairs.reduce((s, p) => s + p.length / 2, 0);
  rows.push({ fn: 'bettiNumbers (reading alone)', size: r.n, input: `${pairCount} pairs`, call: (t) => t.bettiNumbers(t === after ? D : Dbefore, value) });
  rows.push({ fn: 'bettiCurve (reading alone)', size: r.n, input: `${pairCount} pairs, ${grid.length} grid values`, call: (t) => t.bettiCurve(t === after ? D : Dbefore, grid) });
}

const median = (xs) => { const s = [...xs].sort((a, b) => a - b); const m = s.length >> 1; return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };
const now = () => process.hrtime.bigint();

function batchSize(f) {
  let reps = 1;
  for (;;) {
    const t0 = now();
    for (let i = 0; i < reps; i++) f();
    const ms = Number(now() - t0) / 1e6;
    if (ms >= 30 || reps >= 1 << 20) return reps;
    reps = Math.max(reps * 2, Math.ceil((reps * 30) / Math.max(ms, 0.01)));
  }
}
function time(f, reps) {
  globalThis.gc?.();
  const t0 = now();
  for (let i = 0; i < reps; i++) f();
  return Number(now() - t0) / 1e6 / reps;
}

// BENCH_ONLY=<regexp> keeps the rows whose "function size" matches (for a partial run).
const only = process.env.BENCH_ONLY ? new RegExp(process.env.BENCH_ONLY) : null;
const results = [];
for (const row of rows.filter((r) => !only || only.test(`${r.fn} ${r.size}`))) {
  const fb = () => row.call(before);
  const fa = () => row.call(after);
  const equal = sameBits(flatten(fb()), flatten(fa()));
  if (!equal) throw new Error(`${row.fn} at ${row.size}: the two builds disagree`);
  for (let i = 0; i < 3; i++) { fb(); fa(); }
  const reps = Math.max(batchSize(fb), batchSize(fa));
  const tb = [];
  const ta = [];
  const load = [];
  for (let k = 0; k < ROUNDS; k++) {
    load.push(loadavg()[0]);
    if (k % 2 === 0) { tb.push(time(fb, reps)); ta.push(time(fa, reps)); }
    else { ta.push(time(fa, reps)); tb.push(time(fb, reps)); }
  }
  const out = { fn: row.fn, size: row.size, input: row.input, reps, equal, beforeMs: median(tb), afterMs: median(ta), ratio: median(ta) / median(tb), before: tb, after: ta, load };
  results.push(out);
  console.error(`${row.fn.padEnd(48)} ${String(row.size).padStart(6)}  before ${out.beforeMs.toPrecision(4).padStart(9)} ms  after ${out.afterMs.toPrecision(4).padStart(9)} ms  after/before ${out.ratio.toFixed(3)}  load ${Math.min(...load).toFixed(1)}-${Math.max(...load).toFixed(1)}`);
}
console.log(JSON.stringify({ node: process.version, rounds: ROUNDS, date: new Date().toISOString(), results }, null, 1));
