/**
 * Zigzag persistence benchmark (WASM path).
 *
 * Times the zigzag engine (the FastZigzag conversion reduced by cohomology,
 * rust/tda-core/src/zigzag.rs; zigzagPersistence with a value on every operation
 * and without values) on generated filtrations. Until 2026-10-05 this
 * script timed two backends side by side, GUDHI's and the opt-in `*Fast`
 * conversion (results in benchmarks/benchmark_results_zigzag.json); the
 * comparison of the build before and after GUDHI left the module is
 * benchmarks/no_gudhi/ (docs/ZIGZAG_BACKEND.md §6). Filtrations are
 * generated from the committed point clouds and from seeded noisy circles, at
 * sizes from 2k to 600k operations. The generators are in
 * test/fixtures/zigzag_filtrations.mjs and are shared with
 * test/zigzag_differential.test.mjs.
 *
 * Three filtration shapes: `window` (sliding-window Rips, non-repetitive),
 * `updown` (oscillating radius, re-inserts removed cells), `insert` (a plain
 * filtration through the zigzag API, timed next to persistence and
 * ripsPersistence on the same input so the zigzag overhead over standard
 * persistence is a measurement rather than an estimate).
 *
 *
 * Methodology matches benchmark_wasm.mjs: 2 warmup iterations, median of 5.
 * `core_ms` calls the module's raw export (zigzagPersistenceFlat, through the
 * package's internal load.js, not public API) on records built outside the
 * timer in the layout zigzagPersistence writes, so the difference to the
 * wrapper time is JS-side checking and marshalling. Every case runs on a
 * fresh module instance (unload() then load()) and `heap_mb` is the growth of
 * Node's ArrayBuffer accounting (process.memoryUsage().arrayBuffers) from
 * before the instance was created to after the timed runs: the WASM linear
 * memory is that buffer, it never shrinks, and Rips construction and
 * marshalling are included. Run with `node --expose-gc` so the previous
 * instance is collected before the baseline is read; without it the delta can
 * be underestimated (metadata records which).
 *
 * Usage: node --expose-gc benchmarks/benchmark_zigzag.mjs [--json out.json] [--quick]
 * --quick runs the first case only (a check that the script runs).
 * Read the numbers in docs/ZIGZAG_BACKEND.md.
 */

import * as tda from '@topolab/tda-wasm';
import { module } from '../dist/load.js';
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

/** The number of pairs of per-dimension arrays [birth, death, …]. */
const pairCount = (pairs) => pairs.reduce((n, p) => n + p.length / 2, 0);

/** The operations as the records zigzagPersistence hands the engine (src/persistence.ts). */
function records(ops) {
  const out = [];
  for (const op of ops) {
    const boundary = op.type === 'insert' ? op.boundary : [];
    out.push(op.type === 'insert' ? 0 : 1, op.cell, op.type === 'insert' ? op.dim : 0, op.value ?? 0, boundary.length, ...boundary);
  }
  return Float64Array.from(out);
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

const cases = process.argv.includes('--quick') ? CASES.slice(0, 1) : CASES;
const results = [];
console.log('| case | shape | simplices | ops | max complex | bars | filtered (ms) | index (ms) | core (ms) | us/op | std. pers. (ms) | Rips H0-1 (ms) | heap (MB) |');
console.log('| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |');

for (const c of cases) {
  tda.unload();
  if (global.gc) global.gc();
  const buffersBefore = process.memoryUsage().arrayBuffers;
  await tda.load();
  const cloud = c.src.cloud();
  const points = { coords: Float64Array.from(cloud.pts), d: cloud.dim };
  const complex = tda.ripsComplex(points, { maxEdgeLength: c.r, maxSimplexDim: 2 });
  const simplices = tda.materialize(complex);
  const zz =
    c.shape === 'window' ? windowZigzag(simplices, cloud.n, c.w)
    : c.shape === 'updown' ? updownZigzag(simplices, c.rLo, c.cycles)
    : insertOnly(simplices);
  // The same operations without values: the diagram on operation indices only.
  const indexOps = zz.ops.map(({ value, ...op }) => op);

  const filtered = timed(() => tda.zigzagPersistence(zz.ops));
  const index = timed(() => tda.zigzagPersistence(indexOps));

  // Marshalling split: the raw export alone, on records built outside the timer.
  const flat = records(zz.ops);
  const core = timed(() => module().zigzagPersistenceFlat(flat, true));

  let std = null;
  let ripser = null;
  if (c.shape === 'insert') {
    std = timed(() => tda.persistence(complex, { coeff: 2 }));
    // Rips persistence (the Rust core; Ripser before 2026-10-05) reduces H0
    // and H1 against 2-cofacets without materializing the complex and reports
    // no zero-length pairs: a different amount of work, shown as the fastest
    // standard-persistence path we have on these points.
    ripser = timed(() => tda.ripsPersistence(points, { maxDim: 1, maxEdgeLength: c.r, coeff: 2 }));
  }
  // The module exposes no WebAssembly.Memory (the wasm-bindgen glue keeps it
  // private), so the WASM memory is read through Node's ArrayBuffer
  // accounting instead.
  const heapMb = (process.memoryUsage().arrayBuffers - buffersBefore) / (1 << 20);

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
    simplices: simplices.length,
    ops: zz.ops.length,
    max_complex: zz.maxSize,
    bars_filtered: pairCount(filtered.result.pairs),
    bars_index: pairCount(index.result.indexPairs),
    filtered_ms: filtered.ms,
    filtered_min_ms: filtered.min_ms,
    index_ms: index.ms,
    core_ms: core.ms,
    marshal_ms: filtered.ms - core.ms,
    us_per_op: (filtered.ms * 1000) / zz.ops.length,
    standard_persistence_ms: std?.ms ?? null,
    standard_persistence_pairs: std ? pairCount(std.result.pairs) : null,
    rips_ms: ripser?.ms ?? null,
    rips_pairs: ripser ? pairCount(ripser.result.pairs) : null,
    heap_mb: heapMb,
  };
  results.push(row);
  const f = (x, d = 1) => (x === null || Number.isNaN(x) ? '-' : x.toFixed(d));
  console.log(
    `| ${label} | ${c.shape} | ${simplices.length} | ${zz.ops.length} | ${zz.maxSize} | ` +
    `${row.bars_filtered} | ${f(filtered.ms)} | ${f(index.ms)} | ${f(core.ms)} | ` +
    `${f(row.us_per_op, 2)} | ${f(std?.ms ?? null)} | ${f(ripser?.ms ?? null)} | ${f(heapMb, 0)} |`
  );
}
tda.unload();

const jsonFlag = process.argv.indexOf('--json');
if (jsonFlag !== -1 && process.argv[jsonFlag + 1]) {
  writeFileSync(process.argv[jsonFlag + 1], JSON.stringify({
    metadata: {
      package: '@topolab/tda-wasm',
      date: new Date().toISOString(),
      node: process.version,
      cpu: os.cpus()[0]?.model ?? 'unknown',
      memory_gb: Math.round(os.totalmem() / 2 ** 30),
      platform: `${os.platform()} ${os.release()}`,
      warmup: WARMUP,
      runs: RUNS,
      gc_exposed: typeof global.gc === 'function',
      build: readBuildInfo(),
      note: 'filtered_ms/index_ms/core_ms are the zigzag engine (FastZigzag + cohomology, ' +
            'rust/tda-core/src/zigzag.rs): zigzagPersistence with values on every operation, without values, ' +
            'and the raw export zigzagPersistenceFlat on prepared records; all are medians; ' +
            'heap_mb is the ArrayBuffer growth over the case on a fresh module instance (WASM linear memory); ' +
            'rips_ms (ripsPersistence) computes H0-H1 only and drops zero-length pairs',
    },
    results,
  }, null, 2));
}
