/**
 * Zigzag persistence benchmark (WASM path).
 *
 * Times both zigzag backends side by side on the same filtrations: the shipped
 * GUDHI one (computeFilteredZigzagPersistence / computeZigzagPersistence) and
 * the FastZigzag conversion path (computeFilteredZigzagPersistenceFast /
 * computeZigzagPersistenceFast, src/geom/zigzag_fast.hpp). Filtrations are
 * generated from the committed point clouds and from seeded noisy circles, at
 * sizes from 2k to 600k operations. The generators are in
 * test/fixtures/zigzag_filtrations.mjs and are shared with
 * test/zigzag_differential.test.mjs, so the filtrations timed here are exactly
 * the ones the two backends are pinned to agree on.
 *
 * Three filtration shapes: `window` (sliding-window Rips, non-repetitive),
 * `updown` (oscillating radius, re-inserts removed cells), `insert` (a plain
 * filtration through the zigzag API, timed next to computePersistence and
 * Ripser on the same input so the zigzag overhead over standard persistence is
 * a measurement rather than an estimate).
 *
 * Bar counts of the two backends are printed for every case; they are equal on
 * every case here, which is a second (weaker) check on top of the differential
 * test. `speedup` is shipped/fast on the filtered entry point.
 *
 * Methodology matches benchmark_wasm.mjs: 2 warmup iterations, median of 5.
 * `core_ms` calls the embind function on a pre-built VectorDouble, so the
 * difference to the wrapper time is JS-side marshalling. Every case runs on a
 * fresh module instance and `heap_mb` is the growth of Node's ArrayBuffer
 * accounting (process.memoryUsage().arrayBuffers) from before the instance was
 * created to after the timed runs: the WASM linear memory is that buffer, it
 * never shrinks, and Rips construction and marshalling are included. Run with
 * `node --expose-gc` so the previous instance is collected before the baseline
 * is read; without it the delta can be underestimated (metadata records which).
 *
 * Usage: node --expose-gc benchmarks/benchmark_zigzag.mjs [--json out.json]
 * Read the numbers in docs/ZIGZAG_BACKEND.md.
 */

import { GudhiPersistentCohomology, operationsToFlat } from '../dist/persistent_cohomology.js';
import { loadCloud, noisyCircle, windowZigzag, updownZigzag, insertOnly } from '../test/fixtures/zigzag_filtrations.mjs';
import { performance } from 'node:perf_hooks';
import { writeFileSync, readFileSync } from 'node:fs';
import os from 'node:os';

const WARMUP = 2;
const RUNS = 5;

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
  return { ms: median(samples), min_ms: Math.min(...samples), result };
}

const fixture = (file) => ({ name: file.replace('.json', ''), cloud: () => loadCloud(file) });
const circle = (n) => ({ name: `circle n=${n}`, cloud: () => noisyCircle(n, 42) });

const CASES = [
  // Sliding window: bounded maximal complex, long sequence, every cell in and out once.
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
  // Oscillating radius: the whole complex is the maximal complex, cells re-inserted.
  { src: circle(200), shape: 'updown', r: 0.3, rLo: 0.2, cycles: 3 },
  { src: fixture('dense_ring_sparse_ring_3d.json'), shape: 'updown', r: 0.4, rLo: 0.3, cycles: 3 },
  { src: circle(400), shape: 'updown', r: 0.2, rLo: 0.15, cycles: 3 },
  { src: circle(800), shape: 'updown', r: 0.1, rLo: 0.05, cycles: 5 },
  { src: circle(800), shape: 'updown', r: 0.15, rLo: 0.1, cycles: 3 },
  // Insert-only: the zigzag path against standard persistence on the same complex.
  { src: circle(200), shape: 'insert', r: 0.3 },
  { src: circle(400), shape: 'insert', r: 0.2 },
  { src: circle(800), shape: 'insert', r: 0.1 },
  { src: circle(800), shape: 'insert', r: 0.15 },
];

const results = [];
console.log('| case | shape | simplices | ops | max complex | bars | gudhi filt (ms) | fast filt (ms) | speedup | gudhi idx (ms) | fast idx (ms) | core (ms) | fast us/op | std. pers. (ms) | Ripser H0-1 (ms) | heap (MB) |');
console.log('| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |');

for (const c of CASES) {
  if (global.gc) global.gc();
  const buffersBefore = process.memoryUsage().arrayBuffers;
  const g = new GudhiPersistentCohomology();
  await g.initialize();
  const cloud = c.src.cloud();
  const complex = g.computeRipsComplex(cloud.pts, cloud.dim, c.r, 2);
  const zz =
    c.shape === 'window' ? windowZigzag(complex.simplices, cloud.n, c.w)
    : c.shape === 'updown' ? updownZigzag(complex.simplices, c.rLo, c.cycles)
    : insertOnly(complex.simplices);

  const filtered = timed(() => g.computeFilteredZigzagPersistence(zz.ops));
  const index = timed(() => g.computeZigzagPersistence(zz.ops));
  const fastFiltered = timed(() => g.computeFilteredZigzagPersistenceFast(zz.ops));
  const fastIndex = timed(() => g.computeZigzagPersistenceFast(zz.ops));
  const barsAgree =
    fastFiltered.result.bars.length === filtered.result.bars.length &&
    fastIndex.result.bars.length === index.result.bars.length;

  // Marshalling split: the embind call alone, on a vector built outside the timer.
  const flat = operationsToFlat(zz.ops);
  const vec = new g.module.VectorDouble();
  for (const x of flat) vec.push_back(x);
  const core = timed(() => g.module.computeFilteredZigzagPersistenceFromFlat(vec));
  const fastCore = timed(() => g.module.computeFilteredZigzagPersistenceFastFromFlat(vec));
  vec.delete();

  let std = null;
  let ripser = null;
  if (c.shape === 'insert') {
    std = timed(() => g.computePersistence(complex.simplices, 2));
    // Rips persistence (the Rust core; Ripser before 2026-10-05) reduces H0
    // and H1 against 2-cofacets without materializing the complex and reports
    // no zero-length pairs: a different amount of work, shown as the fastest
    // standard-persistence path we have on these points.
    ripser = timed(() => g.computeRipsPersistence(cloud.pts, cloud.dim, 1, c.r, 2));
  }
  // Emscripten exports neither HEAPU8 nor wasmMemory from this build, so the
  // WASM memory is read through Node's ArrayBuffer accounting instead.
  const heapMb = (process.memoryUsage().arrayBuffers - buffersBefore) / (1 << 20);
  g.dispose();

  const label = `${c.src.name} r=${c.r}` + (c.shape === 'window' ? ` w=${c.w}` : c.shape === 'updown' ? ` lo=${c.rLo} x${c.cycles}` : '');
  const row = {
    case: label,
    shape: c.shape,
    points: cloud.n,
    dim: cloud.dim,
    radius: c.r,
    window: c.w ?? null,
    radius_low: c.rLo ?? null,
    cycles: c.cycles ?? null,
    simplices: complex.simplices.length,
    ops: zz.ops.length,
    max_complex: zz.maxSize,
    bars_filtered: filtered.result.bars.length,
    bars_index: index.result.bars.length,
    bars_filtered_fast: fastFiltered.result.bars.length,
    bars_index_fast: fastIndex.result.bars.length,
    bars_agree: barsAgree,
    filtered_ms: filtered.ms,
    filtered_min_ms: filtered.min_ms,
    index_ms: index.ms,
    core_ms: core.ms,
    fast_filtered_ms: fastFiltered.ms,
    fast_filtered_min_ms: fastFiltered.min_ms,
    fast_index_ms: fastIndex.ms,
    fast_core_ms: fastCore.ms,
    speedup_filtered: filtered.ms / fastFiltered.ms,
    speedup_index: index.ms / fastIndex.ms,
    speedup_core: core.ms / fastCore.ms,
    marshal_ms: filtered.ms - core.ms,
    us_per_op: (filtered.ms * 1000) / zz.ops.length,
    fast_us_per_op: (fastFiltered.ms * 1000) / zz.ops.length,
    standard_persistence_ms: std?.ms ?? null,
    standard_persistence_pairs: std?.result.pairs.length ?? null,
    ripser_ms: ripser?.ms ?? null,
    ripser_pairs: ripser?.result.pairs.length ?? null,
    heap_mb: heapMb,
  };
  results.push(row);
  const f = (x, d = 1) => (x === null || Number.isNaN(x) ? '-' : x.toFixed(d));
  console.log(
    `| ${label} | ${c.shape} | ${complex.simplices.length} | ${zz.ops.length} | ${zz.maxSize} | ` +
    `${filtered.result.bars.length}${barsAgree ? '' : ' MISMATCH'} | ${f(filtered.ms)} | ${f(fastFiltered.ms)} | ` +
    `${f(row.speedup_filtered, 2)}x | ${f(index.ms)} | ${f(fastIndex.ms)} | ${f(fastCore.ms)} | ` +
    `${f(row.fast_us_per_op, 2)} | ${f(std?.ms ?? null)} | ${f(ripser?.ms ?? null)} | ${f(heapMb, 0)} |`
  );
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
      gc_exposed: typeof global.gc === 'function',
      build: readBuildInfo(),
      note: 'filtered_ms/index_ms/core_ms are the shipped GUDHI backend, fast_* the FastZigzag ' +
            'conversion path (src/geom/zigzag_fast.hpp); all are medians; core_ms excludes JS marshalling; ' +
            'speedup_* is shipped/fast; bars_agree is bar-count agreement only (the diagram equality ' +
            'is pinned by test/zigzag_differential.test.mjs); ' +
            'heap_mb is the ArrayBuffer growth over the case on a fresh module instance (WASM linear memory); ' +
            'ripser_ms computes H0-H1 only and drops zero-length pairs',
    },
    results,
  }, null, 2));
}
