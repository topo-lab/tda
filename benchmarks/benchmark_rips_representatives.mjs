/**
 * What representatives cost, on the committed fixtures.
 *
 * Times five ripsPersistence calls on the same input:
 *   pairs_ms        no representatives (the diagram alone; it uses the
 *                   edge collapse where that pays, at maxDim >= 2)
 *   cycles_ms       representatives: { kind: 'cycles' }, cycles of every
 *                   dimension (H0..maxDim)
 *   cycles_h1_ms    { kind: 'cycles', dims: [1] } (what the Explorer draws)
 *   cocycles_ms     { kind: 'cocycles' }, every dimension
 *   cocycles_h1_ms  { kind: 'cocycles', dims: [1] }
 *
 * The representatives are computed on the uncollapsed filtration (the
 * collapse changes the complex they live in), so at maxDim 2 the ratio to
 * pairs_ms includes the collapse that pairs_ms gets and they do not. Cycles
 * add a homology-side reduction over the death simplices; cocycles add only
 * the copy of the reduction columns the cohomology pass already has.
 *
 * Methodology as benchmark_zigzag.mjs: 2 warmup iterations, median of 5, a
 * fresh module instance per fixture (unload() then load()). The numbers are
 * read in docs/RIPS_REPRESENTATIVES.md.
 *
 * Usage: node benchmarks/benchmark_rips_representatives.mjs [--dist dir] [--json out.json] [--quick]
 * --dist is a 0.3 build's dist/ (default this tree's); --quick runs the first
 * case only (a check that the script runs).
 */

import { performance } from 'node:perf_hooks';
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import os from 'node:os';

const __dirname = dirname(fileURLToPath(import.meta.url));
const DIR = join(__dirname, '..', 'test', 'fixtures', 'datasets');
const arg = (name) => {
  const i = process.argv.indexOf(name);
  return i === -1 ? undefined : process.argv[i + 1];
};
const DIST = resolve(arg('--dist') ?? join(__dirname, '..', 'dist'));
const tda = await import(pathToFileURL(join(DIST, 'index.js')).href);

const WARMUP = 2;
const RUNS = 5;

const CASES = [
  { file: 'noisy_circle_2d.json', maxDim: 1, threshold: Number.POSITIVE_INFINITY },
  { file: 'ellipse_2d.json', maxDim: 1, threshold: Number.POSITIVE_INFINITY },
  { file: 'dogbone_2d.json', maxDim: 1, threshold: Number.POSITIVE_INFINITY },
  { file: 'sphere_3d.json', maxDim: 1, threshold: 0.7 },
  { file: 'sphere_3d.json', maxDim: 1, threshold: Number.POSITIVE_INFINITY },
  { file: 'sphere_3d.json', maxDim: 2, threshold: 0.45 },
  { file: 'sphere_3d.json', maxDim: 2, threshold: Number.POSITIVE_INFINITY },
  { file: 'dense_ring_sparse_ring_3d.json', maxDim: 1, threshold: Number.POSITIVE_INFINITY },
  { file: 'dense_ring_sparse_ring_3d.json', maxDim: 2, threshold: 0.6 }
];

function readBuildInfo() {
  try {
    return JSON.parse(readFileSync(join(DIST, 'build_info.json'), 'utf8'));
  } catch {
    return null;
  }
}

/** The finite pairs of a diagram, every dimension. */
function finitePairs(diagram) {
  let n = 0;
  for (const p of diagram.pairs) for (let i = 1; i < p.length; i += 2) if (Number.isFinite(p[i])) n++;
  return n;
}

function median(values) {
  const sorted = [...values].sort((a, b) => a - b);
  const mid = sorted.length >> 1;
  return sorted.length % 2 ? sorted[mid] : 0.5 * (sorted[mid - 1] + sorted[mid]);
}

function timed(fn) {
  let result;
  for (let i = 0; i < WARMUP; i++) result = fn();
  const samples = [];
  for (let i = 0; i < RUNS; i++) {
    const t0 = performance.now();
    result = fn();
    samples.push(performance.now() - t0);
  }
  return { ms: median(samples), result };
}

function load(file) {
  const raw = JSON.parse(readFileSync(join(DIR, file), 'utf8'));
  const dim = raw.dimension ?? 2;
  const points = raw.points ?? raw.coords;
  return { points: { coords: Float64Array.from(points), d: dim }, n: points.length / dim };
}

const results = [];
const f = (x, d = 2) => x.toFixed(d);

console.log('| fixture | n | maxDim | threshold | finite pairs | pairs_ms | cycles_ms | cycles_h1_ms | cocycles_ms | cocycles_h1_ms | cycles/pairs | cocycles/pairs |');
console.log('| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |');

const cases = process.argv.includes('--quick') ? CASES.slice(0, 1) : CASES;
for (const testCase of cases) {
  const { points, n } = load(testCase.file);
  tda.unload();
  await tda.load();
  const { maxDim, threshold } = testCase;
  const options = { maxDim, maxEdgeLength: threshold, coeff: 2 };
  const reps = (representatives) => () => tda.ripsPersistence(points, { ...options, representatives });

  const pairsRun = timed(() => tda.ripsPersistence(points, options));
  const cycles = timed(reps({ kind: 'cycles' }));
  const cyclesH1 = timed(reps({ kind: 'cycles', dims: [1] }));
  const cocycles = timed(reps({ kind: 'cocycles' }));
  const cocyclesH1 = timed(reps({ kind: 'cocycles', dims: [1] }));

  const finite = finitePairs(pairsRun.result);
  const row = {
    fixture: testCase.file,
    n,
    max_dim: maxDim,
    threshold: Number.isFinite(threshold) ? threshold : null,
    finite_pairs: finite,
    pairs_ms: pairsRun.ms,
    cycles_ms: cycles.ms,
    cycles_h1_ms: cyclesH1.ms,
    cocycles_ms: cocycles.ms,
    cocycles_h1_ms: cocyclesH1.ms,
    cycles_over_pairs: cycles.ms / pairsRun.ms,
    cocycles_over_pairs: cocycles.ms / pairsRun.ms
  };
  results.push(row);
  console.log(
    `| ${testCase.file.replace('.json', '')} | ${n} | ${maxDim} | ` +
    `${Number.isFinite(threshold) ? threshold : 'enclosing'} | ${finite} | ${f(pairsRun.ms)} | ` +
    `${f(cycles.ms)} | ${f(cyclesH1.ms)} | ${f(cocycles.ms)} | ${f(cocyclesH1.ms)} | ` +
    `${f(row.cycles_over_pairs)}x | ${f(row.cocycles_over_pairs)}x |`
  );
}
tda.unload();

const out = arg('--json');
if (out) {
  writeFileSync(out, JSON.stringify({
    metadata: {
      package: '@topolab/tda-wasm',
      date: new Date().toISOString(),
      node: process.version,
      cpu: os.cpus()[0]?.model ?? 'unknown',
      memory_gb: Math.round(os.totalmem() / 2 ** 30),
      platform: `${os.platform()} ${os.release()}`,
      load_average: os.loadavg(),
      warmup: WARMUP,
      runs: RUNS,
      build: readBuildInfo(),
      note: 'medians of the full ripsPersistence call including JS marshalling (representative objects not materialized); ' +
            'cycles_ms / cocycles_ms ask for H0..maxDim, *_h1_ms for dims [1]'
    },
    results
  }, null, 2) + '\n');
}
