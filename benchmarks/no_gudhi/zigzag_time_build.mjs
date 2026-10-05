/**
 * Times the zigzag methods of one build on the 19 filtrations of
 * benchmarks/benchmark_zigzag.mjs and digests every barcode, so that two
 * builds can be compared case by case (docs/ZIGZAG_BACKEND.md §6).
 *
 *   node --expose-gc benchmarks/no_gudhi/zigzag_time_build.mjs <dist> <out.json>
 *
 * Every method of the build that exists is timed: computeFilteredZigzagPersistence
 * and computeZigzagPersistence, and on builds before 2026-10-05 their `*Fast`
 * twins too. The filtrations come from this checkout's generators
 * (test/fixtures/zigzag_filtrations.mjs) over a Rips complex the build under
 * test computes (the same complex in every build since the flat API). One
 * fresh module per case; a timed call is warmed up once and measured 5 times
 * (median), or, when its first call takes over 3 s, measured 3 times without
 * a warmup. The digest is a SHA-256 prefix of the sorted bars, so equal
 * digests mean equal barcodes.
 */
import { pathToFileURL, fileURLToPath } from 'node:url';
import { createHash } from 'node:crypto';
import { writeFileSync, readFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { performance } from 'node:perf_hooks';
import os from 'node:os';

const [distArg, out] = process.argv.slice(2);
if (!distArg || !out) {
  console.error('usage: node --expose-gc time_build.mjs <dist> <out.json>');
  process.exit(2);
}
const dist = resolve(distArg);
const root = join(dirname(fileURLToPath(import.meta.url)), '..', '..');
const { GudhiPersistentCohomology, materialize } = await import(pathToFileURL(join(dist, 'persistent_cohomology.js')).href);
const { loadCloud, noisyCircle, windowZigzag, updownZigzag, insertOnly } = await import(
  pathToFileURL(join(root, 'test', 'fixtures', 'zigzag_filtrations.mjs')).href
);

const fixture = (file) => ({ name: file.replace('.json', ''), cloud: () => loadCloud(file) });
const circle = (n) => ({ name: `circle n=${n}`, cloud: () => noisyCircle(n, 42) });
const CASES = [
  { src: fixture('noisy_circle_2d.json'), shape: 'window', r: 0.6, w: 20 },
  { src: fixture('sphere_3d.json'), shape: 'window', r: 0.5, w: 50 },
  { src: fixture('dense_ring_sparse_ring_3d.json'), shape: 'window', r: 0.4, w: 80 },
  { src: circle(200), shape: 'window', r: 0.3, w: 40 },
  { src: circle(400), shape: 'window', r: 0.2, w: 60 },
  { src: circle(800), shape: 'window', r: 0.1, w: 80 },
  { src: circle(400), shape: 'window', r: 0.3, w: 120 },
  { src: circle(1600), shape: 'window', r: 0.05, w: 100 },
  { src: circle(800), shape: 'window', r: 0.15, w: 200 },
  { src: circle(1600), shape: 'window', r: 0.08, w: 160 },
  { src: circle(200), shape: 'updown', r: 0.3, rLo: 0.2, cycles: 3 },
  { src: fixture('dense_ring_sparse_ring_3d.json'), shape: 'updown', r: 0.4, rLo: 0.3, cycles: 3 },
  { src: circle(400), shape: 'updown', r: 0.2, rLo: 0.15, cycles: 3 },
  { src: circle(800), shape: 'updown', r: 0.1, rLo: 0.05, cycles: 5 },
  { src: circle(800), shape: 'updown', r: 0.15, rLo: 0.1, cycles: 3 },
  { src: circle(200), shape: 'insert', r: 0.3 },
  { src: circle(400), shape: 'insert', r: 0.2 },
  { src: circle(800), shape: 'insert', r: 0.1 },
  { src: circle(800), shape: 'insert', r: 0.15 },
];
const METHODS = [
  ['filtered', 'computeFilteredZigzagPersistence'],
  ['index', 'computeZigzagPersistence'],
  ['fast_filtered', 'computeFilteredZigzagPersistenceFast'],
  ['fast_index', 'computeZigzagPersistenceFast'],
];

const median = (v) => {
  const s = [...v].sort((a, b) => a - b);
  const m = s.length >> 1;
  return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
};
function timed(fn) {
  const t0 = performance.now();
  let result = fn();
  const first = performance.now() - t0;
  const slow = first > 3000;
  if (!slow) result = fn();
  const samples = [];
  for (let i = 0; i < (slow ? 3 : 5); i++) {
    const a = performance.now();
    result = fn();
    samples.push(performance.now() - a);
  }
  return { ms: median(samples), min: Math.min(...samples), runs: samples.length, result };
}
const compare = (x, y) => {
  for (let i = 0; i < x.length; i++) if (x[i] !== y[i]) return x[i] < y[i] ? -1 : 1;
  return 0;
};
const digest = (bars) =>
  createHash('sha256')
    .update(JSON.stringify(bars.map((b) => Object.values(b)).sort(compare), (_k, v) => (v === Infinity ? 'inf' : v)))
    .digest('hex')
    .slice(0, 16);

const rows = [];
for (const c of CASES) {
  if (global.gc) global.gc();
  const g = new GudhiPersistentCohomology();
  await g.initialize();
  const cloud = c.src.cloud();
  const simplices = materialize(g.computeRipsComplex(cloud.pts, cloud.dim, c.r, 2));
  const zz =
    c.shape === 'window' ? windowZigzag(simplices, cloud.n, c.w)
    : c.shape === 'updown' ? updownZigzag(simplices, c.rLo, c.cycles)
    : insertOnly(simplices);
  const label = `${c.src.name} r=${c.r}` + (c.shape === 'window' ? ` w=${c.w}` : c.shape === 'updown' ? ` lo=${c.rLo} x${c.cycles}` : '');
  const row = { case: label, shape: c.shape, simplices: simplices.length, ops: zz.ops.length, max_complex: zz.maxSize };
  for (const [key, method] of METHODS) {
    if (typeof g[method] !== 'function') continue;
    const t = timed(() => g[method](zz.ops));
    row[key] = { ms: t.ms, min_ms: t.min, runs: t.runs, bars: t.result.bars.length, digest: digest(t.result.bars) };
  }
  g.dispose();
  rows.push(row);
  console.log(JSON.stringify(row));
}
let build = null;
try {
  build = JSON.parse(readFileSync(join(dist, 'build_info.json'), 'utf8'));
} catch {}
writeFileSync(out, JSON.stringify({
  metadata: {
    date: new Date().toISOString(),
    node: process.version,
    cpu: os.cpus()[0]?.model ?? 'unknown',
    platform: `${os.platform()} ${os.release()}`,
    gc_exposed: typeof global.gc === 'function',
    wasm_bytes: readFileSync(join(dist, 'persistent_cohomology.wasm')).length,
    build,
  },
  rows,
}, null, 1) + '\n');
