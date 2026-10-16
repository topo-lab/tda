// Two module builds side by side through the public API, end to end (points
// to complex or diagram): alphaComplex, alphaPersistence, delaunayCechComplex,
// cechPersistence (dimension 1 to 3). Outputs are compared before anything is
// timed; then the two builds alternate, `rounds` samples each, medians
// reported. Single thread (one Node process, one module each).
//
//   node benchmarks/alpha_dcech/bench_wasm.mjs <old repo root> <new repo root> [rounds]
//
// Each root needs dist/ (index.js, load.js and the module: tda.mjs and tda.wasm before 2026-10-16, pkg/ and tda.wasm since) and
// package.json. Timings are meaningful only on a quiet machine (load
// averages below 6); the script prints the load averages it ran under.
import { createHash } from 'node:crypto';
import { loadavg } from 'node:os';
import { pathToFileURL } from 'node:url';

const [oldRoot, newRoot, roundsArg] = process.argv.slice(2);
const rounds = Number(roundsArg ?? 11);
const load = async (root) => {
  const api = await import(pathToFileURL(`${root}/dist/index.js`).href);
  await api.load();
  return api;
};
const A = await load(oldRoot);
const B = await load(newRoot);

let s = 0x5eedn;
const rnd = () => {
  s ^= (s << 13n) & 0xffffffffffffffffn;
  s ^= s >> 7n;
  s ^= (s << 17n) & 0xffffffffffffffffn;
  return Number(s >> 11n) / 2 ** 53;
};
const cloud = (n, d) => ({ coords: Float64Array.from({ length: n * d }, rnd), d });
const hash = (x) => createHash('sha256').update(JSON.stringify(x, (k, v) => (ArrayBuffer.isView(v) ? Array.from(v) : v))).digest('hex');

const cases = [];
for (const n of [1000, 10000, 50000]) {
  const pc = cloud(n, 3);
  cases.push([`alphaPersistence ${n}`, (api) => api.alphaPersistence(pc)]);
}
{
  const pc = cloud(10000, 3);
  const weights = Float64Array.from({ length: 10000 }, () => 1e-3 * rnd());
  cases.push(['alphaPersistence 10000 weighted', (api) => api.alphaPersistence(pc, { weights })]);
  cases.push(['alphaComplex 10000', (api) => api.alphaComplex(pc)]);
}
for (const [n, d] of [[100000, 1], [50000, 2], [10000, 3], [50000, 3]]) {
  const pc = cloud(n, d);
  cases.push([`cechPersistence ${d}D ${n}`, (api) => api.cechPersistence(pc, { maxRadius: Infinity })]);
}
{
  const pc = cloud(10000, 3);
  cases.push(['delaunayCechComplex 3D 10000', (api) => api.delaunayCechComplex(pc, { maxRadius: Infinity })]);
}
{
  const pc = cloud(60, 3);
  cases.push(['alphaPersistence 60 (x200)', (api) => { let r; for (let i = 0; i < 200; i++) r = api.alphaPersistence(pc); return r; }]);
}

const median = (v) => [...v].sort((x, y) => x - y)[v.length >> 1];
console.log(JSON.stringify({ loadavg: loadavg(), rounds }));
let differ = 0;
for (const [name, f] of cases) {
  const same = hash(f(A)) === hash(f(B));
  if (!same) {
    differ++;
    console.log(JSON.stringify({ case: name, equal: false }));
    continue;
  }
  const ta = [], tb = [];
  for (let k = 0; k < rounds; k++) {
    for (const first of k % 2 ? [B, A] : [A, B]) {
      const t0 = performance.now();
      f(first);
      (first === A ? ta : tb).push(performance.now() - t0);
    }
  }
  const [ma, mb] = [median(ta), median(tb)];
  console.log(JSON.stringify({ case: name, equal: true, old_ms: +ma.toFixed(3), new_ms: +mb.toFixed(3), new_over_old: +(mb / ma).toFixed(3) }));
}
console.log(JSON.stringify({ loadavg: loadavg(), differ }));
process.exit(differ ? 1 : 0);
