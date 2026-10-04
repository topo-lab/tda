/**
 * Peak-memory probe for the two zigzag backends, one case per process.
 *
 * `benchmarks/benchmark_zigzag.mjs`'s `heap_mb` column carries no signal: this
 * build exports neither `HEAPU8` nor `wasmMemory`, and Node's `arrayBuffers`
 * accounting reports a flat ~1.1 MB whatever the case. What can be measured is
 * process RSS growth across the single persistence call, with nothing else in
 * the process, which is what docs/ZIGZAG_BACKEND.md records.
 *
 * Usage:
 *   node --expose-gc benchmarks/benchmark_zigzag_memory.mjs <case> <backend>
 *     case    = a case index into CASES below
 *     backend = gudhi | fast
 *
 * It prints one JSON line. Run each combination in its own process; a second
 * measurement in the same process is meaningless because the WASM linear
 * memory never shrinks.
 */
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';
import { loadCloud, noisyCircle, windowZigzag, updownZigzag, insertOnly } from '../test/fixtures/zigzag_filtrations.mjs';

const fixture = (file) => ({ name: file.replace('.json', ''), cloud: () => loadCloud(file) });
const circle = (n) => ({ name: `circle n=${n}`, cloud: () => noisyCircle(n, 42) });

// The three cases docs/ZIGZAG_BACKEND.md measured RSS for, plus the largest
// window case, so the two backends are compared on the same rows.
export const CASES = [
  { src: circle(1600), shape: 'window', r: 0.08, w: 160 },
  { src: circle(800), shape: 'window', r: 0.1, w: 80 },
  { src: circle(800), shape: 'updown', r: 0.1, rLo: 0.05, cycles: 5 },
  { src: circle(800), shape: 'window', r: 0.15, w: 200 },
  { src: circle(800), shape: 'insert', r: 0.15 },
];

const caseIndex = Number(process.argv[2] ?? 0);
const backend = process.argv[3] ?? 'gudhi';
const c = CASES[caseIndex];
if (!c) throw new Error(`no case ${caseIndex}`);

const g = new GudhiPersistentCohomology();
await g.initialize();
const cloud = c.src.cloud();
const complex = { simplices: materialize(g.computeRipsComplex(cloud.pts, cloud.dim, c.r, 2)) };
const zz =
  c.shape === 'window' ? windowZigzag(complex.simplices, cloud.n, c.w)
  : c.shape === 'updown' ? updownZigzag(complex.simplices, c.rLo, c.cycles)
  : insertOnly(complex.simplices);

if (global.gc) global.gc();
const before = process.memoryUsage().rss;
const t0 = performance.now();
const result = backend === 'fast'
  ? g.computeFilteredZigzagPersistenceFast(zz.ops)
  : g.computeFilteredZigzagPersistence(zz.ops);
const ms = performance.now() - t0;
const after = process.memoryUsage().rss;

const label = `${c.src.name} r=${c.r}` +
  (c.shape === 'window' ? ` w=${c.w}` : c.shape === 'updown' ? ` lo=${c.rLo} x${c.cycles}` : '');
console.log(JSON.stringify({
  case: label,
  shape: c.shape,
  backend,
  ops: zz.ops.length,
  simplices: complex.simplices.length,
  bars: result.bars.length,
  ms: Number(ms.toFixed(1)),
  rss_growth_mb: Number(((after - before) / (1 << 20)).toFixed(1)),
}));
g.dispose();
