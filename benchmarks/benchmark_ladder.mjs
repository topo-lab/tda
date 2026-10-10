/**
 * Commutative-ladder engine benchmark (WASM path, @topolab/tda-wasm/ladder).
 *
 * Times the two computations of @topolab/tda-wasm/ladder on Rips thinning
 * ladders (upper row: Rips of a cloud; lower row: Rips of every other point):
 *
 *   approx   intervalApproximation on CL(n): n(n+1)/2 zigzag computations
 *   cl4      decomposeCL4 on CL(4): 76 zigzag computations
 *
 * against the ladder length n and the size of the complex. Clouds: seeded
 * noisy circles of 60…400 points (test/fixtures/ladder_filtrations.mjs lcg)
 * and the committed dogbone_2d cloud; edge lengths ℓ_i = rmax·i/n; simplices
 * up to dimension 2; H_1 over GF(2) (and GF(3) once, for the coefficient
 * cost).
 *
 * Methodology: 1 warmup, median of `--reps` (default 3) on one module
 * instance; `per_zigzag_ms` divides by the number of zigzag computations;
 * `ops` is the number of insertions and removals summed over those zigzags,
 * computed from the filtration (each zigzag of the approximation inserts the
 * upper row up to column d2, deletes down to the lower row at b1 and inserts
 * the lower row up to n).
 *
 * Usage: node benchmarks/benchmark_ladder.mjs [--json out.json] [--reps 3] [--quick]
 */
import { readFileSync, writeFileSync } from 'node:fs';
import { performance } from 'node:perf_hooks';
import { pointCloud } from '@topolab/tda-wasm';
import { load, version, ripsThinningLadder, intervalApproximation, decomposeCL4 } from '@topolab/tda-wasm/ladder';
import { lcg } from '../test/fixtures/ladder_filtrations.mjs';

const arg = (name, fallback) => {
  const i = process.argv.indexOf(`--${name}`);
  return i >= 0 ? process.argv[i + 1] : fallback;
};
const reps = Number(arg('reps', 3));
const quick = process.argv.includes('--quick');
const jsonOut = arg('json', null);

function noisyCircle(count, seed = 11) {
  const r = lcg(seed);
  return Array.from({ length: count }, (_, i) => {
    const t = (2 * Math.PI * i) / count;
    return [Math.cos(t) + 0.08 * (r() - 0.5), Math.sin(t) + 0.08 * (r() - 0.5)];
  });
}

function dataset(name) {
  const d = JSON.parse(readFileSync(new URL(`../test/fixtures/datasets/${name}.json`, import.meta.url), 'utf8'));
  const pts = [];
  for (let i = 0; i < d.points.length; i += d.dimension) pts.push(d.points.slice(i, i + d.dimension));
  return pts;
}

const median = (xs) => [...xs].sort((a, b) => a - b)[Math.floor(xs.length / 2)];

function time(fn) {
  fn();
  const ts = [];
  for (let k = 0; k < reps; k++) {
    const t = performance.now();
    fn();
    ts.push(performance.now() - t);
  }
  return median(ts);
}

/** Sum over the approximation's zigzags of their operation counts. */
function approxOps(f) {
  const n = f.n;
  const count = (row, upTo) => {
    let c = 0;
    const e = row === 1 ? f.lower : f.upper;
    for (let s = 0; s < e.length; s++) if (e[s] !== 0 && e[s] <= upTo) c++;
    return c;
  };
  let ops = 0;
  for (let b1 = 1; b1 <= n; b1++)
    for (let d2 = b1; d2 <= n; d2++) {
      const up = count(2, d2);
      const lowB = count(1, b1);
      ops += up + (up - lowB) + (count(1, n) - lowB);
    }
  return ops;
}

await load();
const results = [];
const clouds = quick
  ? [['circle_60', noisyCircle(60), 1.2]]
  : [
      ['circle_60', noisyCircle(60), 1.2],
      ['circle_120', noisyCircle(120), 1.2],
      ['dogbone_2d', dataset('dogbone_2d'), 1.3],
      ['circle_200', noisyCircle(200), 0.6],
      ['circle_300', noisyCircle(300), 0.45],
    ];
const ns = quick ? [4, 8] : [4, 6, 8, 12, 16];

for (const [name, points, rmax] of clouds) {
  const cloud = pointCloud(points);
  const keep = points.map((_, i) => i % 2 === 0);
  for (const n of ns) {
    const edgeLengths = Array.from({ length: n }, (_, i) => (rmax * (i + 1)) / n);
    const f = ripsThinningLadder(cloud, { keep, edgeLengths, maxSimplexDim: 2 });
    const zigzags = (n * (n + 1)) / 2;
    const ms = time(() => intervalApproximation(f, { dim: 1, coeff: 2 }));
    const row = {
      cloud: name,
      points: points.length,
      kept: keep.filter(Boolean).length,
      rmax,
      task: 'approx',
      n,
      simplices: f.lower.length,
      zigzags,
      ops: approxOps(f),
      prime: 2,
      ms: +ms.toFixed(2),
      per_zigzag_ms: +(ms / zigzags).toFixed(3),
    };
    results.push(row);
    console.log(`${name.padEnd(11)} approx CL(${String(n).padStart(2)}) simplices ${String(row.simplices).padStart(6)} zigzags ${String(zigzags).padStart(3)} ops ${String(row.ops).padStart(8)}  ${row.ms.toFixed(1).padStart(9)} ms  (${row.per_zigzag_ms} ms/zigzag)`);
    if (n === 8 && name !== 'circle_300') {
      const ms3 = time(() => intervalApproximation(f, { dim: 1, coeff: 3 }));
      results.push({ ...row, prime: 3, ms: +ms3.toFixed(2), per_zigzag_ms: +(ms3 / zigzags).toFixed(3) });
      console.log(`${name.padEnd(11)} approx CL( 8) over GF(3)                                  ${ms3.toFixed(1).padStart(9)} ms`);
    }
  }
  const t4 = [0.25, 0.5, 0.75, 1].map((x) => x * rmax);
  const f4 = ripsThinningLadder(cloud, { keep, edgeLengths: t4, maxSimplexDim: 2 });
  const ms4 = time(() => decomposeCL4(f4, { dim: 1, coeff: 2 }));
  results.push({ cloud: name, points: points.length, kept: keep.filter(Boolean).length, rmax, task: 'cl4', n: 4, simplices: f4.lower.length, zigzags: 76, prime: 2, ms: +ms4.toFixed(2), per_zigzag_ms: +(ms4 / 76).toFixed(3) });
  console.log(`${name.padEnd(11)} decomposeCL4 simplices ${String(f4.lower.length).padStart(6)} zigzags  76                 ${ms4.toFixed(1).padStart(9)} ms  (${(ms4 / 76).toFixed(3)} ms/zigzag)`);
}

if (jsonOut) {
  const meta = {
    engine: `@topolab/tda-wasm/ladder ${version()} (wasm32, wasm-bindgen 0.2.128, wasm-opt -O3)`,
    node: process.version,
    platform: `${process.platform} ${process.arch}`,
    date: new Date().toISOString(),
    reps,
    note: 'median of reps after one warmup; Rips thinning ladders (every other point kept), H_1',
  };
  writeFileSync(jsonOut, `${JSON.stringify({ meta, results }, null, 2)}\n`);
  console.log(`wrote ${jsonOut}`);
}
