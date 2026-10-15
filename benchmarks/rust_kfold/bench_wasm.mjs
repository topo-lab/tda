// The k-fold cover end to end through the public API: a build of the module
// before the Rust port (C++ builder) against a build after it, loaded side by
// side in one Node process. Each case's outputs (the complex's sha256 over
// every simplex and value bit, the mosaic, the diagnostics, the Z/2 diagram)
// are compared first; then kFoldCoverComplex and kFoldCoverPersistence are
// timed in alternating rounds and the medians printed with the ratio
// new / old.
//
//   node benchmarks/rust_kfold/bench_wasm.mjs <old dist> <new dist> [rounds]
//
// Timings mean something only on a quiet machine (three one-minute load
// averages below 6).
import { resolve, join } from 'node:path';
import { pathToFileURL } from 'node:url';
import { complexDigest, pairsDigest } from '../../test/fixtures/alpha_oracle/digest.mjs';
import { rng } from '../../test/fixtures/triangulation/inputs.mjs';

const [oldDir, newDir] = process.argv.slice(2, 4).map((d) => resolve(d));
const rounds = Number(process.argv[4] ?? 11);
const load = async (dir) => {
  const api = await import(pathToFileURL(join(dir, 'index.js')).href);
  await api.load();
  return api;
};
const OLD = await load(oldDir);
const NEW = await load(newDir);

const uniform = (n, seed) => {
  const r = rng(seed);
  return { coords: Float64Array.from({ length: 3 * n }, () => r()), d: 3 };
};
const sphere = (m) => {
  const out = [];
  for (let i = 0; i < m; i++) {
    const u = ((i * 37) % 101) / 25 - 2, v = ((i * 59) % 103) / 26 - 2;
    const s = u * u + v * v + 1;
    out.push(2 * u / s, 2 * v / s, (u * u + v * v - 1) / s);
  }
  return { coords: Float64Array.from(out), d: 3 };
};

const cases = [];
for (const n of [200, 1000]) for (let k = 1; k <= 4; k++) cases.push([`uniform ${n} k=${k}`, uniform(n, 9000 + n), k]);
cases.push(['uniform 3000 k=2', uniform(3000, 12000), 2]);
cases.push(['uniform 100 k=8', uniform(100, 12100), 8]);
cases.push(['sphere 40 k=3 (exact fallback)', sphere(40), 3]);

function summary(api, pc, k) {
  const cx = api.kFoldCoverComplex(pc, { k });
  const D = api.kFoldCoverPersistence(pc, { k });
  const t = [];
  D.pairs.forEach((p, dim) => { for (let i = 0; i < p.length; i += 2) t.push(dim, p[i], p[i + 1]); });
  return JSON.stringify({ c: complexDigest(cx), m: cx.mosaicVertices, d: cx.diagnostics, p: pairsDigest(Float64Array.from(t)) });
}

const median = (v) => [...v].sort((a, b) => a - b)[v.length >> 1];
console.log(`${'case'.padEnd(34)} ${'fn'.padEnd(12)} ${'simplices'.padStart(10)} ${'old ms'.padStart(10)} ${'new ms'.padStart(10)} ${'new/old'.padStart(8)}`);
for (const [name, pc, k] of cases) {
  if (summary(OLD, pc, k) !== summary(NEW, pc, k)) {
    console.log(`${name}: OUTPUTS DIFFER`);
    process.exit(1);
  }
  const count = NEW.kFoldCoverComplex(pc, { k }).filtrations.length;
  for (const fn of ['kFoldCoverComplex', 'kFoldCoverPersistence']) {
    const t = { old: [], new: [] };
    for (let r = 0; r < rounds; r++) {
      for (const side of r % 2 === 0 ? ['old', 'new'] : ['new', 'old']) {
        const api = side === 'old' ? OLD : NEW;
        const t0 = performance.now();
        api[fn](pc, { k });
        t[side].push(performance.now() - t0);
      }
    }
    const mo = median(t.old), mn = median(t.new);
    console.log(`${name.padEnd(34)} ${fn.slice(10).padEnd(12)} ${String(count).padStart(10)} ${mo.toFixed(2).padStart(10)} ${mn.toFixed(2).padStart(10)} ${(mn / mo).toFixed(3).padStart(8)}`);
  }
}
