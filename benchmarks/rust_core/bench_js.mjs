#!/usr/bin/env node
/**
 * wasm side of the same-input comparison (Node, V8). Requires `npm run build`
 * (dist/tda.wasm, which links the Rust core) and
 * `python benchmarks/rust_core/gen_inputs.py`.
 *
 * Since the engine routing (2026-10-05) these functions ARE the Rust core;
 * with the 0.3 API they are ripsPersistence, cubicalPersistence (T) and
 * cubicalPersistence with construction 'V'. The GUDHI, vendored-Ripser and
 * C++ union-find variants this script timed before (RESULTS.md) no longer
 * exist in the package.
 *
 *   node benchmarks/rust_core/bench_js.mjs [case-regex] [--data DIR] [--out results_js.json]
 *
 * `--data` defaults to ./data, `--out` to ./results_js.json.
 *
 * Protocol as bench_py.py: per case, 2 unmeasured warmups per variant, then
 * 9 measured rounds with the variants interleaved round-robin (order
 * alternating); a variant slower than 1 s per call is capped at 3 measured
 * runs (2 if slower than 5 s). Only the call is timed, returning the API's
 * own result (a diagram of per-dimension Float64Arrays). The input is
 * converted once outside the timer to the point cloud or image the API
 * takes. The diagram summary used for the agreement check is computed once,
 * outside the timer, from the first warmup's output.
 */
import { readFileSync, writeFileSync, existsSync } from 'node:fs';
import { performance } from 'node:perf_hooks';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as tda from '@topolab/tda-wasm';

const HERE = dirname(fileURLToPath(import.meta.url));
const argv = process.argv.slice(2);
const opt = (k) => { const i = argv.indexOf(k); return i >= 0 ? resolve(argv[i + 1]) : undefined; };
const positional = argv.filter((a, i) => !a.startsWith('--') && !(i > 0 && argv[i - 1].startsWith('--')));
const D = opt('--data') ?? join(HERE, 'data');
const MAN = JSON.parse(readFileSync(join(D, 'manifest.json'), 'utf8'));
const load = (n) => {
  const b = readFileSync(join(D, `${n}.bin`));
  return new Float64Array(b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength));
};
const only = positional[0] ? new RegExp(positional[0]) : null;

await tda.load();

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
/** A diagram as [dimension, birth, death] rows. */
const unflat = (D) => D.pairs.flatMap((p, k) => { const o = []; for (let i = 0; i < p.length; i += 2) o.push([k, p[i], p[i + 1]]); return o; });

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

const outPath = opt('--out') ?? join(HERE, 'results_js.json');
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

const diagramSummary = (maxdim) => (D) => summary(unflat(D), maxdim);

for (const [key, name, thr, maxdim] of [
  ['rips2d_200_inf', 'rips2d_200', Infinity, 1],
  ['rips2d_1000_t015', 'rips2d_1000', 0.15, 1],
  ['rips3d_sphere500_t05_H2', 'sphere3d_500', 0.5, 2],
  ['rips2d_circle800_inf', 'circle2d_800', Infinity, 1]
]) {
  const points = { coords: load(name), d: MAN[name].shape[1] };
  record(key, [
    ['ripsPersistence (Rust core, wasm)', () => tda.ripsPersistence(points, { maxDim: maxdim, maxEdgeLength: thr, coeff: 2 }), diagramSummary(maxdim)]
  ]);
}

for (const name of ['cubical_256', 'cubical_1024']) {
  const image = { values: load(name), shape: MAN[name].shape };
  record(name, [
    ['cubicalPersistence T (Rust core, wasm)', () => tda.cubicalPersistence(image), diagramSummary(1)],
    ["cubicalPersistence construction 'V' (Rust core, wasm)", () => tda.cubicalPersistence(image, { construction: 'V' }), diagramSummary(1)]
  ]);
}

for (const name of ['volume_64_noise', 'volume_64_smooth']) {
  const volume = { values: load(name), shape: MAN[name].shape };
  record(name, [
    ['cubicalPersistence 3D T (Rust core, wasm)', () => tda.cubicalPersistence(volume, { coeff: 2 }), diagramSummary(2)]
  ]);
}
tda.unload();
console.log('done');
