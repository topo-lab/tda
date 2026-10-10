// The integration's API step (one typed-array API for the Čech builders, the
// witness complex, the volume-optimal cycles and the Rips representatives)
// changes result SHAPES only. This compares the harmonised build (new) with
// the merged build before it (base: a dist built from 0e5d872c) on the same
// inputs: every typed array bit for bit, every object deep-equal (old object
// result against materialize() of the new one), every refusal message equal.
//
//   node benchmarks/integration/compare_api_step.mjs <base dist> <new dist> [report.json]
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { join, resolve } from 'node:path';

const [baseDir, newDir, reportPath] = process.argv.slice(2);
const base = await import(join(resolve(baseDir), 'persistent_cohomology.js'));
const next = await import(join(resolve(newDir), 'persistent_cohomology.js'));
const B = new base.GudhiPersistentCohomology(); await B.initialize();
const N = new next.GudhiPersistentCohomology(); await N.initialize();
const { materialize, flatten, flatComplexStats } = next;

const report = { base: baseDir, next: newDir, checks: {}, arraysCompared: 0, valuesCompared: 0, refusals: 0 };
const count = (k, n = 1) => { report.checks[k] = (report.checks[k] ?? 0) + n; };

function rng(seed) {
  let s = BigInt(seed) * 0x9e3779b97f4a7c15n + 0x2545f4914f6cdd1dn;
  s &= 0xffffffffffffffffn;
  return () => {
    s ^= s >> 12n; s ^= (s << 25n) & 0xffffffffffffffffn; s ^= s >> 27n;
    return Number(((s * 0x2545f4914f6cdd1dn) & 0xffffffffffffffffn) >> 11n) / 2 ** 53;
  };
}
const cloud = (n, d, seed) => { const r = rng(seed); return Array.from({ length: n * d }, () => r()); };
const grid = (k, d, step = 1) => {
  const out = [];
  const rec = (p) => { if (p.length === d) { out.push(...p.map((i) => step * i)); return; } for (let i = 0; i < k; i++) rec([...p, i]); };
  rec([]);
  return out;
};
const dataset = (name) => {
  const raw = JSON.parse(readFileSync(new URL(`../../test/fixtures/datasets/${name}.json`, import.meta.url), 'utf8'));
  return { points: raw.points ?? raw.coords, dim: raw.dimension ?? 2 };
};

/** Bitwise equality of two typed arrays or array-likes of numbers. */
function sameBits(a, b, what) {
  assert.equal(a.length, b.length, `${what}: length`);
  const fa = Float64Array.from(a), fb = Float64Array.from(b);
  const ua = new BigUint64Array(fa.buffer), ub = new BigUint64Array(fb.buffer);
  for (let i = 0; i < ua.length; i++) if (ua[i] !== ub[i]) assert.fail(`${what}: entry ${i}: ${fa[i]} vs ${fb[i]}`);
  report.arraysCompared++;
  report.valuesCompared += a.length;
}
function sameComplex(a, b, what) {
  sameBits(a.vertices, b.vertices, `${what} vertices`);
  sameBits(a.offsets, b.offsets, `${what} offsets`);
  sameBits(a.filtrations, b.filtrations, `${what} filtrations`);
}
function message(run) {
  try { run(); return null; } catch (e) { return e instanceof Error ? e.message : String(e); }
}
function sameRefusal(runBase, runNew, what) {
  const a = message(runBase), b = message(runNew);
  assert.ok(a !== null, `${what}: base accepted`);
  assert.equal(b, a, `${what}: message`);
  report.refusals++;
}

// ---- Čech (full), Delaunay–Čech, ellipsoidal Čech: X(new) = XFlat(base); materialize(X) = X(base).simplices
const cechInputs = [];
for (const d of [1, 2, 3, 4]) for (const n of [12, 40]) cechInputs.push([`cloud d${d} n${n}`, cloud(n, d, 100 * d + n), d]);
cechInputs.push(['grid 6x6 step 0.1', grid(6, 2, 0.1), 2], ['grid 3^3', grid(3, 3), 3]);
cechInputs.push(['noisy_circle_2d', dataset('noisy_circle_2d').points, 2]);
for (const [name, pts, d] of cechInputs) {
  const radii = d === 4 ? [0.4, 0.7] : [0.08, 0.2, 0.5];
  for (const r of radii) for (const k of [1, 2, 3]) {
    if (d === 4 && k === 3 && pts.length > 100) continue;
    const what = `Čech ${name} r=${r} k=${k}`;
    const a = B.computeCechComplexFlat(pts, d, r, k);
    const b = N.computeCechComplex(pts, d, r, k);
    sameComplex(a, b, what);
    assert.deepEqual(materialize(b), B.computeCechComplex(pts, d, r, k).simplices, `${what}: objects`);
    const stats = flatComplexStats(b);
    const old = B.computeCechComplex(pts, d, r, k);
    assert.deepEqual([stats.vertices, stats.dimension, stats.dimensionCounts], [old.vertices, old.dimension, old.dimensionCounts], `${what}: stats`);
    const pa = B.computeCechPipeline(pts, d, r, k, 2, { withSimplices: true });
    const pb = N.computeCechPipeline(pts, d, r, k, 2, { withSimplices: true });
    sameBits(pa.pairs, pb.pairs, `${what}: Pipeline pairs`);
    sameComplex(pa.complex, pb.complex, `${what}: Pipeline complex`);
    count('cech');
    if (d <= 3) {
      const da = B.computeDelaunayCechComplexFlat(pts, d, r, k);
      const db = N.computeDelaunayCechComplex(pts, d, r, k);
      sameComplex(da, db, `Delaunay–${what}`);
      assert.deepEqual(materialize(db), B.computeDelaunayCechComplex(pts, d, r, k).simplices, `Delaunay–${what}: objects`);
      const qa = B.computeDelaunayCechPipeline(pts, d, r, k, 3);
      const qb = N.computeDelaunayCechPipeline(pts, d, r, k, 3);
      sameBits(qa.pairs, qb.pairs, `Delaunay–${what}: Pipeline pairs`);
      count('delaunayCech');
    }
  }
}
for (const d of [2, 3]) for (const axes of [1, 2, 'pca']) for (const cut of [undefined, 1.2]) {
  const pts = cloud(18, d, 7 * d + 1);
  const what = `ellipsoidal Čech d${d} axes ${axes} cut ${cut}`;
  const a = B.computeEllipsoidCechComplexFlat(pts, d, 6, axes, 2, cut);
  const b = N.computeEllipsoidCechComplex(pts, d, 6, axes, 2, cut);
  sameComplex(a, b, what);
  assert.deepEqual(materialize(b), B.computeEllipsoidCechComplex(pts, d, 6, axes, 2, cut).simplices, `${what}: objects`);
  count('ellipsoidCech');
}

// ---- witness: X(new) = X(base).flat; materialize = .simplices; stats
const witnessInputs = [
  ['cloud 2D', cloud(200, 2, 5), 2, 20, 0.01, 2], ['cloud 3D', cloud(300, 3, 6), 3, 30, 0.05, 3],
  ['cloud 1D', cloud(50, 1, 7), 1, 10, 0.1, 2], ['cloud 5D', cloud(80, 5, 8), 5, 12, 0.3, 3],
  ['grid 7x7', grid(7, 2), 2, 49, 1, 2], ['grid 4^3', grid(4, 3), 3, 20, 0.5, 3],
  ['identical', Array.from({ length: 30 }, () => [1, 2]).flat(), 2, 5, 0, 2],
  ['cloud 3D 2000/150', cloud(2000, 3, 9), 3, 150, 0.002, 3],
];
for (const [name, pts, d, L, a2, k] of witnessInputs) {
  const old = B.computeEuclideanWitnessComplex(pts, d, L, a2, k);
  const nu = N.computeEuclideanWitnessComplex(pts, d, L, a2, k);
  sameComplex(old.flat, nu, `witness ${name}`);
  assert.deepEqual(materialize(nu), old.simplices, `witness ${name}: objects`);
  const s = flatComplexStats(nu);
  assert.deepEqual([s.vertices, s.dimension, s.dimensionCounts], [old.vertices, old.dimension, old.dimensionCounts], `witness ${name}: stats`);
  const typed = N.computeEuclideanWitnessComplex(Float64Array.from(pts), d, L, a2, k);
  sameComplex(typed, nu, `witness ${name}: Float64Array input`);
  count('witness');
}

// ---- volume-optimal cycles: materialize(new(flatten(list))) = base(list); typed builder input too
const vocInputs = [];
for (const [n, seed] of [[30, 1], [80, 2], [200, 3]]) {
  const r = rng(seed);
  const pts = Array.from({ length: n }, () => ({ x: r(), y: r(), z: r(), weight: 0 }));
  vocInputs.push([`alpha 3D n${n}`, pts, 3]);
}
for (const [name, pts, ambient] of vocInputs) {
  const alpha = N.computeWeightedAlphaComplex(pts);
  const list = materialize(alpha);
  const old = B.computeVolumeOptimalCyclesMergeTree(list, ambient);
  const nu = N.computeVolumeOptimalCyclesMergeTree(alpha, ambient);
  assert.deepEqual(materialize(nu), old, `VOC ${name}: all`);
  assert.deepEqual(materialize(N.computeVolumeOptimalCyclesMergeTree(flatten(list), ambient)), old, `VOC ${name}: through flatten()`);
  assert.equal(nu.births.length, old.length);
  for (const c of old.slice(0, 25)) {
    const o1 = B.computeVolumeOptimalCycle(list, ambient, c.birth, c.death);
    const n1 = N.computeVolumeOptimalCycle(alpha, ambient, c.birth, c.death);
    assert.equal(n1.births.length, 1);
    assert.deepEqual(materialize(n1)[0], o1, `VOC ${name}: single ${c.birth}`);
  }
  const miss = materialize(N.computeVolumeOptimalCycle(alpha, ambient, 0.123, 0.456))[0];
  assert.deepEqual(miss, B.computeVolumeOptimalCycle(list, ambient, 0.123, 0.456), `VOC ${name}: a missed pair`);
  count('voc', 1 + Math.min(25, old.length));
}
assert.deepEqual(materialize(N.computeVolumeOptimalCyclesMergeTree(flatten([]), 2)), B.computeVolumeOptimalCyclesMergeTree([], 2));

// ---- Rips representatives: the arrays and the objects
const repInputs = [
  ['noisy_circle_2d', dataset('noisy_circle_2d'), 1, Infinity],
  ['dogbone_2d', dataset('dogbone_2d'), 1, Infinity],
  ['sphere_3d', dataset('sphere_3d'), 2, 0.5],
  ['cloud 4D', { points: cloud(60, 4, 11), dim: 4 }, 2, 0.8],
];
for (const [name, { points, dim }, maxDim, t] of repInputs) {
  for (const kind of ['cycles', 'cocycles']) for (const p of [2, 3, 257]) for (const dims of [undefined, [1], []]) {
    const options = dims ? { kind, dimensions: dims } : { kind };
    const what = `representatives ${name} ${kind} Z/${p} ${JSON.stringify(dims)}`;
    let old;
    try { old = B.computeRipsPersistenceWithRepresentatives(points, dim, maxDim, t, p, options); }
    catch (e) { sameRefusal(() => { throw e; }, () => N.computeRipsPersistenceWithRepresentatives(points, dim, maxDim, t, p, options), what); continue; }
    const nu = N.computeRipsPersistenceWithRepresentatives(points, dim, maxDim, t, p, options);
    assert.equal(nu.kind, old.kind);
    sameBits(old.flatPairs, nu.pairs, `${what}: pairs`);
    for (const key of ['pairIndex', 'simplexOffsets', 'vertexOffsets', 'vertices', 'coefficients']) sameBits(old.flatRepresentatives[key], nu[key], `${what}: ${key}`);
    assert.deepEqual(materialize(nu), old.representatives, `${what}: objects`);
    assert.deepEqual(materialize(nu.pairs), old.pairs, `${what}: pair objects`);
    count('representatives');
  }
}
{
  const { points, dim } = dataset('noisy_circle_2d');
  const n = points.length / dim;
  const D = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) D[i * n + j] = Math.hypot(points[i * dim] - points[j * dim], points[i * dim + 1] - points[j * dim + 1]);
  for (const kind of ['cycles', 'cocycles']) {
    const old = B.computeRipsPersistenceWithRepresentativesFromDistanceMatrix(D, n, 1, 1.2, 2, { kind });
    const nu = N.computeRipsPersistenceWithRepresentativesFromDistanceMatrix(D, n, 1, 1.2, 2, { kind });
    sameBits(old.flatPairs, nu.pairs, `matrix ${kind}: pairs`);
    for (const key of ['pairIndex', 'simplexOffsets', 'vertexOffsets', 'vertices', 'coefficients']) sameBits(old.flatRepresentatives[key], nu[key], `matrix ${kind}: ${key}`);
    count('representatives');
  }
}

// ---- refusals keep their messages
const pts = cloud(10, 2, 3);
const refusals = [
  ['Čech dimension 0', (g) => g.computeCechComplex(pts, 0, 1, 2), (g) => g.computeCechComplexFlat(pts, 0, 1, 2)],
  ['Čech one point', (g) => g.computeCechComplex([0.5, 0.5], 2, 1, 2), (g) => g.computeCechComplexFlat([0.5, 0.5], 2, 1, 2)],
  ['Čech NaN radius', (g) => g.computeCechComplex(pts, 2, NaN, 2), (g) => g.computeCechComplexFlat(pts, 2, NaN, 2)],
  ['Čech NaN coordinate', (g) => g.computeCechComplex([0, NaN, 1, 1], 2, 1, 2), (g) => g.computeCechComplexFlat([0, NaN, 1, 1], 2, 1, 2)],
  ['Delaunay–Čech dimension 4', (g) => g.computeDelaunayCechComplex(cloud(5, 4, 1), 4, 1, 2), (g) => g.computeDelaunayCechComplexFlat(cloud(5, 4, 1), 4, 1, 2)],
  ['Delaunay–Čech fractional cap', (g) => g.computeDelaunayCechComplex(pts, 2, 1, 1.5), (g) => g.computeDelaunayCechComplexFlat(pts, 2, 1, 1.5)],
  ['ellipsoidal Čech dimension 4', (g) => g.computeEllipsoidCechComplex(cloud(6, 4, 1), 4, 3, 2), (g) => g.computeEllipsoidCechComplexFlat(cloud(6, 4, 1), 4, 3, 2)],
  ['ellipsoidal Čech negative cutoff', (g) => g.computeEllipsoidCechComplex(pts, 2, 3, 2, 2, -1), (g) => g.computeEllipsoidCechComplexFlat(pts, 2, 3, 2, 2, -1)],
  ['witness 0 landmarks', (g) => g.computeEuclideanWitnessComplex(pts, 2, 0, 1, 2)],
  ['witness negative alpha', (g) => g.computeEuclideanWitnessComplex(pts, 2, 3, -1, 2)],
  ['witness length', (g) => g.computeEuclideanWitnessComplex([0, 0, 1], 2, 1, 1, 2)],
  ['representatives kind', (g) => g.computeRipsPersistenceWithRepresentatives(pts, 2, 1, Infinity, 2, { kind: 'chains' })],
  ['representatives modulus', (g) => g.computeRipsPersistenceWithRepresentatives(pts, 2, 1, Infinity, 4)],
  ['representatives matrix length', (g) => g.computeRipsPersistenceWithRepresentativesFromDistanceMatrix([0, 1, 1], 2, 1)],
];
for (const [what, runNew, runBase = runNew] of refusals) sameRefusal(() => runBase(B), () => runNew(N), what);
const S = (v, f) => ({ vertices: v, filtration: f });
const vocRefusals = [
  ['VOC missing face', [S([0, 1, 2], 1)], 2],
  ['VOC face above coface', [S([0], 2), S([1], 0), S([0, 1], 1)], 1],
  ['VOC repeated vertex', [S([0], 0), S([1], 0), S([0, 1], 1), S([0, 0], 1)], 2],
  ['VOC NaN value', [S([0], 0), S([1], NaN), S([0, 1], 1)], 2],
  ['VOC ambient 0', [S([0], 0)], 0],
];
for (const [what, list, ambient] of vocRefusals) {
  sameRefusal(() => B.computeVolumeOptimalCyclesMergeTree(list, ambient), () => N.computeVolumeOptimalCyclesMergeTree(flatten(list), ambient), `${what} (all)`);
  sameRefusal(() => B.computeVolumeOptimalCycle(list, ambient, 0, 1), () => N.computeVolumeOptimalCycle(flatten(list), ambient, 0, 1), `${what} (single)`);
}
sameRefusal(() => B.computeVolumeOptimalCycle([], 2, 0, 1), () => N.computeVolumeOptimalCycle(flatten([]), 2, 0, 1), 'VOC empty single');
sameRefusal(() => B.computeVolumeOptimalCycle([S([0], 0)], 2, 0, Infinity), () => N.computeVolumeOptimalCycle(flatten([S([0], 0)]), 2, 0, Infinity), 'VOC infinite death');
sameRefusal(() => B.computeVolumeOptimalCyclesMergeTree([S([0, 1.5], 1)], 1), () => N.computeVolumeOptimalCyclesMergeTree(flatten([S([0, 1.5], 1)]), 1), 'VOC fractional id (flatten)');

console.log(JSON.stringify(report, null, 1));
if (reportPath) writeFileSync(reportPath, JSON.stringify(report, null, 1) + '\n');
B.dispose(); N.dispose();
