// Two builds of the 0.3 API on the same inputs: the Čech, Delaunay–Čech and
// ellipsoidal Čech builders and pipelines, the witness complex, the
// volume-optimal cycles and the Rips representatives, every typed array bit
// for bit, every refusal with the same class and message.
//
// The recorded run (compare_api_step.json) compared the integration's API
// step, a change of result SHAPES on the 0.2 API (old object results against
// materialize() of the new typed arrays), with the merged build before it
// (08fdb7d9). With the 0.3 API both builds return the same shapes, so this
// script now checks that a build changed no answer: <base dist> and <new
// dist> are two dist/ directories of the 0.3 API (index.js, tda.wasm).
//
//   node benchmarks/integration/compare_api_step.mjs <base dist> <new dist> [report.json]
import assert from 'node:assert/strict';
import { readFileSync, writeFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const [baseDir, newDir, reportPath] = process.argv.slice(2);
const B = await import(pathToFileURL(join(resolve(baseDir), 'index.js')).href);
const N = await import(pathToFileURL(join(resolve(newDir), 'index.js')).href);
await B.load();
await N.load();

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
const cloud = (n, d, seed) => { const r = rng(seed); return { coords: Float64Array.from({ length: n * d }, () => r()), d }; };
const grid = (k, d, step = 1) => {
  const out = [];
  const rec = (p) => { if (p.length === d) { out.push(...p.map((i) => step * i)); return; } for (let i = 0; i < k; i++) rec([...p, i]); };
  rec([]);
  return { coords: Float64Array.from(out), d };
};
const dataset = (name) => {
  const raw = JSON.parse(readFileSync(new URL(`../../test/fixtures/datasets/${name}.json`, import.meta.url), 'utf8'));
  return { coords: Float64Array.from(raw.points ?? raw.coords), d: raw.dimension ?? 2 };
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
  assert.equal(a.scale, b.scale, `${what} scale`);
}
function sameDiagram(a, b, what) {
  assert.equal(a.pairs.length, b.pairs.length, `${what}: dimensions`);
  a.pairs.forEach((p, k) => sameBits(p, b.pairs[k], `${what}: H${k}`));
  assert.equal(a.scale, b.scale, `${what}: scale`);
  assert.equal(a.coeff, b.coeff, `${what}: coeff`);
}
function refusal(run) {
  try { run(); return null; } catch (e) { return e instanceof Error ? `${e.name}: ${e.message}` : String(e); }
}
function sameRefusal(runBase, runNew, what) {
  const a = refusal(runBase), b = refusal(runNew);
  assert.ok(a !== null, `${what}: base accepted`);
  assert.equal(b, a, `${what}: class and message`);
  report.refusals++;
}

// ---- Čech (full), Delaunay–Čech, ellipsoidal Čech: complexes and pipelines
const cechInputs = [];
for (const d of [1, 2, 3, 4]) for (const n of [12, 40]) cechInputs.push([`cloud d${d} n${n}`, cloud(n, d, 100 * d + n)]);
cechInputs.push(['grid 6x6 step 0.1', grid(6, 2, 0.1)], ['grid 3^3', grid(3, 3)]);
cechInputs.push(['noisy_circle_2d', dataset('noisy_circle_2d')]);
for (const [name, pts] of cechInputs) {
  const d = pts.d;
  const radii = d === 4 ? [0.4, 0.7] : [0.08, 0.2, 0.5];
  for (const r of radii) for (const k of [1, 2, 3]) {
    if (d === 4 && k === 3 && pts.coords.length > 100) continue;
    const what = `Čech ${name} r=${r} k=${k}`;
    const a = B.cechComplex(pts, { maxRadius: r, maxSimplexDim: k });
    const b = N.cechComplex(pts, { maxRadius: r, maxSimplexDim: k });
    sameComplex(a, b, what);
    assert.deepEqual(N.materialize(b), B.materialize(a), `${what}: objects`);
    const pa = B.cechPersistence(pts, { maxRadius: r, maxSimplexDim: k, complex: true });
    const pb = N.cechPersistence(pts, { maxRadius: r, maxSimplexDim: k, complex: true });
    sameDiagram(pa, pb, `${what}: cechPersistence`);
    sameComplex(pa.complex, pb.complex, `${what}: cechPersistence complex`);
    count('cech');
    if (d <= 3) {
      const da = B.delaunayCechComplex(pts, { maxRadius: r, maxSimplexDim: k });
      const db = N.delaunayCechComplex(pts, { maxRadius: r, maxSimplexDim: k });
      sameComplex(da, db, `Delaunay–${what}`);
      assert.deepEqual(N.materialize(db), B.materialize(da), `Delaunay–${what}: objects`);
      const qa = B.cechPersistence(pts, { maxRadius: r, maxSimplexDim: k, coeff: 3 });
      const qb = N.cechPersistence(pts, { maxRadius: r, maxSimplexDim: k, coeff: 3 });
      sameDiagram(qa, qb, `Delaunay–${what}: cechPersistence Z/3`);
      count('delaunayCech');
    }
  }
}
// The 0.2 cutoff 1.2 on twice the radius is maxRadius 0.6.
for (const d of [2, 3]) for (const axes of [1, 2, 'pca']) for (const maxRadius of [undefined, 0.6]) {
  const pts = cloud(18, d, 7 * d + 1);
  const what = `ellipsoidal Čech d${d} axes ${axes} maxRadius ${maxRadius}`;
  const opts = { neighbors: 6, axes, maxSimplexDim: 2, ...(maxRadius === undefined ? {} : { maxRadius }) };
  const a = B.ellipsoidCechComplex(pts, opts);
  const b = N.ellipsoidCechComplex(pts, opts);
  sameComplex(a, b, what);
  assert.deepEqual(N.materialize(b), B.materialize(a), `${what}: objects`);
  count('ellipsoidCech');
}

// ---- witness
const witnessInputs = [
  ['cloud 2D', cloud(200, 2, 5), 20, 0.01, 2], ['cloud 3D', cloud(300, 3, 6), 30, 0.05, 3],
  ['cloud 1D', cloud(50, 1, 7), 10, 0.1, 2], ['cloud 5D', cloud(80, 5, 8), 12, 0.3, 3],
  ['grid 7x7', grid(7, 2), 49, 1, 2], ['grid 4^3', grid(4, 3), 20, 0.5, 3],
  ['identical', { coords: Float64Array.from(Array.from({ length: 30 }, () => [1, 2]).flat()), d: 2 }, 5, 0, 2],
  ['cloud 3D 2000/150', cloud(2000, 3, 9), 150, 0.002, 3],
];
for (const [name, pts, landmarks, maxSquaredRelaxation, maxSimplexDim] of witnessInputs) {
  const a = B.witnessComplex(pts, { landmarks, maxSquaredRelaxation, maxSimplexDim });
  const b = N.witnessComplex(pts, { landmarks, maxSquaredRelaxation, maxSimplexDim });
  sameComplex(a, b, `witness ${name}`);
  assert.deepEqual(N.materialize(b), B.materialize(a), `witness ${name}: objects`);
  count('witness');
}

// ---- volume-optimal cycles: every pair, one pair at a time, through flatten()
const sameCycles = (a, b, what) => {
  assert.equal(a.dim, b.dim, `${what}: dim`);
  for (const key of ['births', 'deaths', 'found', 'volumeOffsets', 'volumeVertices', 'boundaryOffsets', 'boundaryVertices', 'cycleVertexOffsets', 'cycleVertices']) {
    sameBits(a[key], b[key], `${what}: ${key}`);
  }
};
for (const [n, seed] of [[30, 1], [80, 2], [200, 3]]) {
  const name = `alpha 3D n${n}`;
  const pts = cloud(n, 3, seed);
  const ca = B.alphaComplex(pts);
  const cb = N.alphaComplex(pts);
  sameComplex(ca, cb, `VOC ${name}: alpha complex`);
  const all = B.volumeOptimalCycles(ca, { dim: 2 });
  sameCycles(all, N.volumeOptimalCycles(cb, { dim: 2 }), `VOC ${name}: all`);
  sameCycles(all, N.volumeOptimalCycles(N.flatten(N.materialize(cb)), { dim: 2 }), `VOC ${name}: through flatten()`);
  const old = B.materialize(all);
  for (const c of old.slice(0, 25)) {
    const one = N.volumeOptimalCycles(cb, { dim: 2, pair: [c.birth, c.death] });
    assert.equal(one.births.length, 1);
    sameCycles(B.volumeOptimalCycles(ca, { dim: 2, pair: [c.birth, c.death] }), one, `VOC ${name}: single ${c.birth}`);
    assert.deepEqual(N.materialize(one)[0], c, `VOC ${name}: single ${c.birth} against all`);
  }
  sameCycles(B.volumeOptimalCycles(ca, { dim: 2, pair: [0.123, 0.456] }), N.volumeOptimalCycles(cb, { dim: 2, pair: [0.123, 0.456] }), `VOC ${name}: a missed pair`);
  count('voc', 1 + Math.min(25, old.length));
}
sameCycles(B.volumeOptimalCycles(B.flatten([]), { dim: 1 }), N.volumeOptimalCycles(N.flatten([]), { dim: 1 }), 'VOC empty');

// ---- Rips representatives: the diagram and every array
const sameRepresentatives = (a, b, what) => {
  sameDiagram(a, b, `${what}: pairs`);
  assert.equal(a.representatives.kind, b.representatives.kind, `${what}: kind`);
  for (const key of ['dims', 'pairIndex', 'births', 'deaths', 'simplexOffsets', 'vertexOffsets', 'vertices', 'coefficients']) {
    sameBits(a.representatives[key], b.representatives[key], `${what}: ${key}`);
  }
  assert.deepEqual(N.materialize(b.representatives), B.materialize(a.representatives), `${what}: objects`);
};
const repInputs = [
  ['noisy_circle_2d', dataset('noisy_circle_2d'), 1, Infinity],
  ['dogbone_2d', dataset('dogbone_2d'), 1, Infinity],
  ['sphere_3d', dataset('sphere_3d'), 2, 0.5],
  ['cloud 4D', cloud(60, 4, 11), 2, 0.8],
];
for (const [name, pts, maxDim, maxEdgeLength] of repInputs) {
  for (const kind of ['cycles', 'cocycles']) for (const coeff of [2, 3, 257]) for (const dims of [undefined, [1], []]) {
    const opts = { maxDim, maxEdgeLength, coeff, representatives: dims ? { kind, dims } : { kind } };
    const what = `representatives ${name} ${kind} Z/${coeff} ${JSON.stringify(dims)}`;
    let a;
    try { a = B.ripsPersistence(pts, opts); }
    catch (e) { sameRefusal(() => { throw e; }, () => N.ripsPersistence(pts, opts), what); continue; }
    sameRepresentatives(a, N.ripsPersistence(pts, opts), what);
    count('representatives');
  }
}
{
  const { coords, d } = dataset('noisy_circle_2d');
  const n = coords.length / d;
  const distances = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) distances[i * n + j] = Math.hypot(coords[i * d] - coords[j * d], coords[i * d + 1] - coords[j * d + 1]);
  for (const kind of ['cycles', 'cocycles']) {
    const opts = { maxDim: 1, maxEdgeLength: 1.2, coeff: 2, representatives: { kind } };
    sameRepresentatives(B.ripsPersistence({ distances }, opts), N.ripsPersistence({ distances }, opts), `matrix ${kind}`);
    count('representatives');
  }
}

// ---- refusals keep their class and message
const pts = cloud(10, 2, 3);
const pc = (coords, d) => ({ coords: Float64Array.from(coords), d });
const refusals = [
  ['Čech dimension 0', (t) => t.cechComplex(pc(pts.coords, 0), { maxRadius: 1, maxSimplexDim: 2 })],
  ['Čech one point', (t) => t.cechComplex(pc([0.5, 0.5], 2), { maxRadius: 1, maxSimplexDim: 2 })],
  ['Čech NaN radius', (t) => t.cechComplex(pts, { maxRadius: NaN, maxSimplexDim: 2 })],
  ['Čech NaN coordinate', (t) => t.cechComplex(pc([0, NaN, 1, 1], 2), { maxRadius: 1, maxSimplexDim: 2 })],
  ['Čech plain array coordinates', (t) => t.cechComplex({ coords: Array.from(pts.coords), d: 2 }, { maxRadius: 1 })],
  ['Delaunay–Čech dimension 4', (t) => t.delaunayCechComplex(cloud(5, 4, 1), { maxRadius: 1, maxSimplexDim: 2 })],
  ['Delaunay–Čech fractional cap', (t) => t.delaunayCechComplex(pts, { maxRadius: 1, maxSimplexDim: 1.5 })],
  ['ellipsoidal Čech dimension 4', (t) => t.ellipsoidCechComplex(cloud(6, 4, 1), { neighbors: 3, axes: 2 })],
  ['ellipsoidal Čech negative cutoff', (t) => t.ellipsoidCechComplex(pts, { neighbors: 3, axes: 2, maxSimplexDim: 2, maxRadius: -1 })],
  ['witness 0 landmarks', (t) => t.witnessComplex(pts, { landmarks: 0, maxSquaredRelaxation: 1, maxSimplexDim: 2 })],
  ['witness negative relaxation', (t) => t.witnessComplex(pts, { landmarks: 3, maxSquaredRelaxation: -1, maxSimplexDim: 2 })],
  ['witness length', (t) => t.witnessComplex(pc([0, 0, 1], 2), { landmarks: 1, maxSquaredRelaxation: 1, maxSimplexDim: 2 })],
  ['representatives kind', (t) => t.ripsPersistence(pts, { maxDim: 1, representatives: { kind: 'chains' } })],
  ['representatives coeff', (t) => t.ripsPersistence(pts, { maxDim: 1, coeff: 4, representatives: true })],
  ['representatives matrix length', (t) => t.ripsPersistence({ distances: Float64Array.of(0, 1, 1) }, { maxDim: 1, representatives: true })],
];
for (const [what, run] of refusals) sameRefusal(() => run(B), () => run(N), what);
const S = (v, f) => ({ vertices: v, filtration: f });
const vocRefusals = [
  ['VOC missing face', [S([0, 1, 2], 1)], 1],
  ['VOC face above coface', [S([0], 2), S([1], 0), S([0, 1], 1)], 0],
  ['VOC repeated vertex', [S([0], 0), S([1], 0), S([0, 1], 1), S([0, 0], 1)], 1],
  ['VOC NaN value', [S([0], 0), S([1], NaN), S([0, 1], 1)], 1],
  ['VOC dim -1', [S([0], 0)], -1],
];
for (const [what, list, dim] of vocRefusals) {
  sameRefusal(() => B.volumeOptimalCycles(B.flatten(list), { dim }), () => N.volumeOptimalCycles(N.flatten(list), { dim }), `${what} (all)`);
  sameRefusal(() => B.volumeOptimalCycles(B.flatten(list), { dim, pair: [0, 1] }), () => N.volumeOptimalCycles(N.flatten(list), { dim, pair: [0, 1] }), `${what} (single)`);
}
sameRefusal(() => B.volumeOptimalCycles(B.flatten([]), { dim: 1, pair: [0, 1] }), () => N.volumeOptimalCycles(N.flatten([]), { dim: 1, pair: [0, 1] }), 'VOC empty single');
sameRefusal(() => B.volumeOptimalCycles(B.flatten([S([0], 0)]), { dim: 1, pair: [0, Infinity] }), () => N.volumeOptimalCycles(N.flatten([S([0], 0)]), { dim: 1, pair: [0, Infinity] }), 'VOC infinite death');
sameRefusal(() => B.flatten([S([0, 1.5], 1)]), () => N.flatten([S([0, 1.5], 1)]), 'flatten fractional id');

console.log(JSON.stringify(report, null, 1));
if (reportPath) writeFileSync(reportPath, JSON.stringify(report, null, 1) + '\n');
B.unload(); N.unload();
