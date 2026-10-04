/**
 * What representative cycles cost, on the committed fixtures.
 *
 * Times three calls on the same input:
 *   pairs_ms  computeRipsPersistence                  (the Rust core; until
 *             2026-10-05 this column timed the vendored Ripser's pairs-only
 *             entry point, removed then)
 *   reps_ms   ...WithRepresentatives, every dimension (H0..maxDim)
 *   h1_ms     ...WithRepresentatives, [1] only        (what the Explorer draws)
 *
 * The overhead is the second, homology-side reduction of the boundary matrix
 * over the death simplices the cohomology pass paired — Ripser's whole design
 * is to avoid touching that matrix, so this is the price of a drawable loop
 * rather than a cocycle. It scales with the number of finite pairs in the
 * requested dimensions, not with the size of the cloud, which is why the
 * dimension list matters: H0 alone is nearly free (it rides along with the
 * union-find), and skipping H2 on a cloud with one void saves most of it.
 *
 * Methodology matches benchmark_zigzag.mjs: 2 warmup iterations, median of 5,
 * a fresh module instance per fixture. Read the numbers in docs/RIPSER.md.
 *
 * Usage: node benchmarks/benchmark_ripser_representatives.mjs [--json out.json]
 */

import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';
import { performance } from 'node:perf_hooks';
import { readFileSync, writeFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import os from 'node:os';

const __dirname = dirname(fileURLToPath(import.meta.url));
const DIR = join(__dirname, '..', 'test', 'fixtures', 'datasets');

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
    return JSON.parse(readFileSync(new URL('../dist/build_info.json', import.meta.url), 'utf8'));
  } catch {
    return null;
  }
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
  return { points, dim, n: points.length / dim };
}

const results = [];

console.log('| fixture | n | maxDim | threshold | finite pairs | H1 loops | pairs_ms | reps_ms | h1_ms | reps/pairs | h1/pairs |');
console.log('| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |');

for (const testCase of CASES) {
  const { points, dim, n } = load(testCase.file);
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const pairsRun = timed(() =>
    gudhi.computeRipsPersistence(points, dim, testCase.maxDim, testCase.threshold, 2));
  const repsRun = timed(() =>
    gudhi.computeRipsPersistenceRipserWithRepresentatives(
      points, dim, testCase.maxDim, testCase.threshold, 2));
  const h1Run = timed(() =>
    gudhi.computeRipsPersistenceRipserWithRepresentatives(
      points, dim, testCase.maxDim, testCase.threshold, 2, [1]));

  const finite = pairsRun.result.pairs.filter((pair) => Number.isFinite(pair.death)).length;
  const loops = h1Run.result.representatives.length;

  const row = {
    fixture: testCase.file,
    n,
    max_dim: testCase.maxDim,
    threshold: Number.isFinite(testCase.threshold) ? testCase.threshold : null,
    finite_pairs: finite,
    h1_loops: loops,
    pairs_ms: pairsRun.ms,
    reps_all_dims_ms: repsRun.ms,
    reps_h1_only_ms: h1Run.ms,
    overhead_all_dims: repsRun.ms / pairsRun.ms,
    overhead_h1_only: h1Run.ms / pairsRun.ms
  };
  results.push(row);

  const f = (x, d = 2) => x.toFixed(d);
  console.log(
    `| ${testCase.file.replace('.json', '')} | ${n} | ${testCase.maxDim} | ` +
    `${Number.isFinite(testCase.threshold) ? testCase.threshold : 'enclosing'} | ` +
    `${finite} | ${loops} | ${f(pairsRun.ms)} | ${f(repsRun.ms)} | ${f(h1Run.ms)} | ` +
    `${f(row.overhead_all_dims)}x | ${f(row.overhead_h1_only)}x |`
  );

  gudhi.cleanup?.();
}

const jsonFlag = process.argv.indexOf('--json');
if (jsonFlag !== -1 && process.argv[jsonFlag + 1]) {
  writeFileSync(process.argv[jsonFlag + 1], JSON.stringify({
    metadata: {
      package: 'tda-wasm',
      date: new Date().toISOString(),
      node: process.version,
      cpu: os.cpus()[0]?.model ?? 'unknown',
      memory_gb: Math.round(os.totalmem() / 2 ** 30),
      platform: `${os.platform()} ${os.release()}`,
      warmup: WARMUP,
      runs: RUNS,
      build: readBuildInfo(),
      note: 'medians of the full wrapper call including JS marshalling; ' +
            'reps_all_dims_ms asks for H0..maxDim, reps_h1_only_ms for [1]'
    },
    results
  }, null, 2));
}
