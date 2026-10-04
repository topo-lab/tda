#!/usr/bin/env node
/**
 * wasm side of the same-input comparison (Node, V8). Requires `npm run build`
 * (dist/persistent_cohomology.* for the engine paths, dist/rs for the Rust
 * core) and `python benchmarks/rust_core/gen_inputs.py`.
 *
 *   node benchmarks/rust_core/bench_js.mjs [case-regex]
 *
 * Protocol as bench_py.py: per case, 2 unmeasured warmups per variant, then
 * 9 measured rounds with the variants interleaved round-robin (order
 * alternating); a variant slower than 1 s per call is capped at 3 measured
 * runs (2 if slower than 5 s). Only the call is timed, returning the API's
 * own result: the Float64Array from the Rust core, the result object from
 * the engine's class methods (their embind marshalling is part of their
 * API, so it stays inside). The input is converted once outside the timer
 * to the type each API takes (Float64Array for the Rust core, number[] for
 * the class methods). The diagram summary used for the agreement check is
 * computed once, outside the timer, from the first warmup's output.
 */
import { readFileSync, writeFileSync, existsSync } from 'node:fs';
import { performance } from 'node:perf_hooks';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology } from '../../dist/persistent_cohomology.js';
import {
  initRustCore,
  rustRipsPersistence,
  rustCubicalPersistence2D,
  rustCubicalPersistence3D
} from '../../dist/index.js';

const HERE = dirname(fileURLToPath(import.meta.url));
const D = join(HERE, 'data');
const MAN = JSON.parse(readFileSync(join(D, 'manifest.json'), 'utf8'));
const load = (n) => {
  const b = readFileSync(join(D, `${n}.bin`));
  return new Float64Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength));
};
const only = process.argv[2] ? new RegExp(process.argv[2]) : null;

await initRustCore();
const g = new GudhiPersistentCohomology();
await g.initialize();

function summary(triples, maxdim) {
  const out = {};
  for (let d = 0; d <= maxdim; d++) {
    let fin = 0, ess = 0, tp = 0;
    for (const [dd, b, e] of triples) {
      if (dd !== d) continue;
      if (!Number.isFinite(e)) ess++;
      else if (e > b) { fin++; tp += e - b; }
    }
    out[d] = { finite: fin, essential: ess, total_persistence: tp };
  }
  return out;
}
const unflat = (f) => { const o = []; for (let i = 0; i < f.length; i += 3) o.push([f[i], f[i + 1], f[i + 2]]); return o; };
const fromPairs = (pairs) => pairs.map((p) => [p.dimension, p.birth, p.death]);

function interleaved(variants) {
  // variants: [label, call, summarize]; only call() is timed.
  const res = {};
  for (const [label, call, summarize] of variants) {
    const t0 = performance.now();
    const out = call();
    const first = performance.now() - t0;
    res[label] = { first_ms: first, result: summarize(out), times: [] };
  }
  // Second warmup for everything that is not slow.
  for (const [label, call] of variants) if (res[label].first_ms < 1000) call();
  // 9 interleaved rounds, alternating order; a variant slower than 1 s per
  // call stops after 3 measured runs (2 if slower than 5 s).
  const cap = (v) => (v.first_ms > 5000 ? 2 : v.first_ms > 1000 ? 3 : 9);
  for (let i = 0; i < 9; i++) {
    const order = i % 2 === 0 ? variants : [...variants].reverse();
    for (const [label, call] of order) {
      if (res[label].times.length >= cap(res[label])) continue;
      const t0 = performance.now();
      call();
      res[label].times.push(performance.now() - t0);
    }
  }
  for (const v of Object.values(res)) {
    const ts = v.times.sort((a, b) => a - b);
    const m = ts.length >> 1;
    v.min_ms = ts[0];
    v.median_ms = ts.length % 2 ? ts[m] : (ts[m - 1] + ts[m]) / 2;
    v.runs = ts.length;
    delete v.times;
  }
  return res;
}

const outPath = join(HERE, 'results_js.json');
const R = {
  node: process.version,
  results: only && existsSync(outPath) ? JSON.parse(readFileSync(outPath, 'utf8')).results : {}
};
function record(key, variants) {
  if (only && !only.test(key)) return;
  R.results[key] = interleaved(variants);
  for (const [label, r] of Object.entries(R.results[key])) {
    console.log(`${key.padEnd(28)} ${label.padEnd(52)} min ${r.min_ms.toFixed(2).padStart(9)}  med ${r.median_ms.toFixed(2).padStart(9)}  runs ${r.runs}`);
  }
  writeFileSync(outPath, JSON.stringify(R, (k, v) => (typeof v === 'number' && !Number.isFinite(v) ? String(v) : v), 1));
}

const flatSummary = (maxdim) => (f) => summary(unflat(f), maxdim);
const objSummary = (maxdim) => (r) => summary(fromPairs(r.pairs ?? r.persistence.pairs), maxdim);

for (const [key, name, thr, maxdim, withGudhi] of [
  ['rips2d_200_inf', 'rips2d_200', Infinity, 1, true],
  ['rips2d_1000_t015', 'rips2d_1000', 0.15, 1, true],
  ['rips3d_sphere500_t05_H2', 'sphere3d_500', 0.5, 2, true],
  ['rips2d_circle800_inf', 'circle2d_800', Infinity, 1, false]
]) {
  const flat = load(name);
  const arr = Array.from(flat);
  const dim = MAN[name].shape[1];
  const v = [
    ['Rust core (wasm)', () => rustRipsPersistence(flat, dim, { threshold: thr, maxDim: maxdim }), flatSummary(maxdim)],
    ['engine: vendored Ripser (wasm, float32)', () => g.computeRipsPersistenceRipser(arr, dim, maxdim, thr, 2), objSummary(maxdim)]
  ];
  if (withGudhi) {
    v.push(['engine: GUDHI Rips + persistence (wasm)', () => g.computeRipsComplexPersistence(arr, dim, thr, maxdim + 1, 2), objSummary(maxdim)]);
  }
  record(key, v);
}

for (const name of ['cubical_256', 'cubical_1024']) {
  const flat = load(name);
  const arr = Array.from(flat);
  const [H, W] = MAN[name].shape;
  record(name, [
    ['Rust core T (wasm)', () => rustCubicalPersistence2D(flat, W, H), flatSummary(1)],
    ['Rust core V (wasm)', () => rustCubicalPersistence2D(flat, W, H, { construction: 'V' }), flatSummary(1)],
    ['engine: GUDHI cubical T (wasm)', () => g.computeCubicalPersistence2D(arr, W, H, 2), objSummary(1)],
    ['engine: C++ union-find V (wasm)', () => g.computeCubicalPersistenceFromVertices2D(flat, W, H), objSummary(1)]
  ]);
}

for (const name of ['volume_64_noise', 'volume_64_smooth']) {
  const flat = load(name);
  const arr = Array.from(flat);
  const [Dz, H, W] = MAN[name].shape;
  record(name, [
    ['Rust core T (wasm)', () => rustCubicalPersistence3D(flat, W, H, Dz), flatSummary(2)],
    ['engine: GUDHI cubical T (wasm)', () => g.computeCubicalPersistence([W, H, Dz], arr, 2), objSummary(2)]
  ]);
}
g.dispose();
console.log('done');
