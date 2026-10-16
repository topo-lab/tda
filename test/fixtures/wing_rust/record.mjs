// Records cases.txt, the oracle of the wing builders (wings, wingComplex and
// wingPersistence) for test/wing_oracle.test.mjs and the Rust port's
// rust/tda-core/tests/wing_fixtures.rs:
//
//   node test/fixtures/wing_rust/record.mjs <path/to/dist> "<what was built>"
//
// Record from a build of the C++ builder
// (archive/cpp:test/native/wing_complex.hpp, with tied neighbours chosen by
// index), never from the build under test. Format:
// ../geometric_rust/common.mjs. `args` is what the C++ entry point received:
// q, theta, k (0 when the normals are supplied; they are in the options),
// maxSimplexDim (0 for `wings`) and maxEpsilon (`inf` for none), or `-` for a
// call the TypeScript checks refuse before the engine.
//
// Cases: the datasets of the wing tests, evenly spaced and noisy circles,
// seeded uniform clouds, integer grids (tied neighbour distances), collinear
// and near-collinear points, duplicates, clouds far from the origin and at
// 1e-150 and 1e150 scales; q over {0, 0.2, 1/3, 0.5, 1}, theta over
// {pi/2, pi/3, pi/4, 0.3}, k over {2, 4, 7} and supplied normals (radial, and
// unnormalised ones the engine normalises); maxEpsilon on and off; every
// simplex-dimension cap; the persistence entry point with complex, coeff and
// minPersistence; the engine's refusal of a zero normal and the TypeScript
// refusals, with class and message.
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { affine, circle, dataset, grid, line2, record, rng, uniform, withDuplicates } from '../geometric_rust/common.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const builtFrom = process.argv[3] ?? '(unspecified)';
const pkg = await import(pathToFileURL(join(distDir, 'index.js')).href);
await pkg.load();

const cases = [];
const kOf = (o) => (typeof o.normals === 'number' ? o.normals : 0);
function wings(name, cloud, o) {
  cases.push({ name, api: 'wings', options: o, cloud, args: [o.q, o.theta, kOf(o), 0, Infinity] });
}
function complex(name, cloud, o, api = 'wingComplex') {
  cases.push({ name, api, options: o, cloud, args: [o.q, o.theta, kOf(o), o.maxSimplexDim ?? 3, o.maxEpsilon ?? Infinity] });
}
const refused = (name, api, cloud, o) => cases.push({ name, api, options: o, cloud, args: null });

/** The outward radial normals of a cloud (Math.hypot only at recording time). */
function radialNormals(cloud, scale = 1) {
  const out = [];
  for (let i = 0; i < cloud.coords.length; i += 2) {
    const [x, y] = [cloud.coords[i], cloud.coords[i + 1]];
    const r = Math.hypot(x, y);
    out.push(r === 0 ? scale : (scale * x) / r, r === 0 ? 0 : (scale * y) / r);
  }
  return out;
}
/** Random normals of length 0.6..1.9 (the engine accepts |n|^2 in (0.25, 4) and normalises). */
function looseNormals(n, seed) {
  const r = rng(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const a = 2 * Math.PI * r.next();
    const len = r.range(0.6, 1.9);
    out.push(len * Math.cos(a), len * Math.sin(a));
  }
  return out;
}
const nearCollinear = (n, seed) => {
  const r = rng(seed);
  return { coords: Array.from({ length: n }, (_, i) => [i * 0.5, 1e-9 * (2 * r.next() - 1)]).flat(), d: 2 };
};

const qs = [0, 0.2, 1 / 3, 0.5, 1];
const thetas = [Math.PI / 2, Math.PI / 3, Math.PI / 4, 0.3];
const clouds = [
  ['circle', dataset('noisy_circle_2d', 20)],
  ['ellipse', dataset('ellipse_2d', 18)],
  ['dogbone', dataset('dogbone_2d', 20)],
  ['unitcircle', circle(16)],
  ['uniform', uniform(71, 16, 2)],
  ['grid', grid(5, 4)],
  ['grid_dense', grid(4, 5, 0.5)],
  ['collinear', line2(10)],
  ['nearcollinear', nearCollinear(10, 74)],
  ['duplicates', withDuplicates(circle(12, 1, 0.05, 72), 3)],
  ['far', affine(circle(14, 1, 0.02, 73), 1e-3, 1e4)],
  ['tiny', affine(circle(12, 1, 0.05, 75), 1e-150, 0)],
  ['huge', affine(uniform(76, 12, 2), 1e150, 0)],
];
let i = 0;
for (const [name, cloud] of clouds) {
  const n = cloud.coords.length / 2;
  for (const k of [2, 4, 7]) {
    const q = qs[i % qs.length];
    const theta = thetas[i % thetas.length];
    wings(`${name}_wings_k${k}`, cloud, { q, theta, normals: k });
    complex(`${name}_complex_k${k}`, cloud, { q, theta, normals: k, maxSimplexDim: 2, ...(i % 3 === 0 ? { maxEpsilon: 0.8 } : {}) });
    i++;
  }
  const radial = radialNormals(cloud);
  wings(`${name}_wings_radial`, cloud, { q: 0.25, theta: Math.PI / 3, normals: radial });
  complex(`${name}_complex_radial`, cloud, { q: 0.25, theta: Math.PI / 3, normals: radial, maxSimplexDim: n > 10 ? 2 : 3 });
  const loose = looseNormals(n, 80 + i);
  wings(`${name}_wings_loose`, cloud, { q: qs[i % 5], theta: thetas[(i + 1) % 4], normals: loose });
  complex(`${name}_complex_loose_q0`, cloud, { q: 0, theta: thetas[i % 4], normals: loose, maxSimplexDim: 2 });
}
// Every (q, theta) on one cloud, both normal modes.
const small = dataset('noisy_circle_2d', 14);
for (const q of qs) {
  for (const [t, theta] of thetas.entries()) {
    complex(`grid_q${q.toFixed(3)}_t${t}`, small, { q, theta, normals: 4, maxSimplexDim: 2 });
  }
}
for (let s = 0; s < 12; s++) {
  const cloud = uniform(900 + s, 8 + s, 2, 1 + s);
  complex(`seeded_${s}`, cloud, { q: qs[s % 5], theta: thetas[s % 4], normals: 2 + (s % 6), maxSimplexDim: 2, ...(s % 2 ? { maxEpsilon: 0.5 * (1 + s) } : {}) });
}
complex('dim0', circle(10), { q: 0.3, theta: Math.PI / 2, normals: 4, maxSimplexDim: 0 });
complex('dim1', circle(10), { q: 0.3, theta: Math.PI / 2, normals: 4, maxSimplexDim: 1 });
complex('dim3_default', grid(3, 4), { q: 0.5, theta: Math.PI / 4, normals: 3 });
complex('two_points', { coords: [0, 0, 1, 0], d: 2 }, { q: 0.2, theta: Math.PI / 3, normals: [0, 1, 0, 1] });
complex('two_points_k', { coords: [0, 0, 1, 0], d: 2 }, { q: 0.2, theta: Math.PI / 3, normals: 2 });
complex('coincident', { coords: [1, 1, 1, 1, 1, 1], d: 2 }, { q: 0.2, theta: Math.PI / 3, normals: 2 });
complex('eps_tiny', circle(12), { q: 0.3, theta: Math.PI / 3, normals: 3, maxEpsilon: 1e-9 });
// The persistence entry point.
complex('persistence_circle', dataset('noisy_circle_2d', 24), { q: 0.3, theta: Math.PI / 3, normals: 5, maxSimplexDim: 2 }, 'wingPersistence');
complex('persistence_complex', dataset('ellipse_2d', 16), { q: 0.5, theta: Math.PI / 4, normals: 4, maxSimplexDim: 2, complex: true, coeff: 3 },
  'wingPersistence');
complex('persistence_min', uniform(77, 16, 2), { q: 0, theta: Math.PI / 2, normals: 4, maxSimplexDim: 2, minPersistence: 0.05, maxEpsilon: 1.5 },
  'wingPersistence');
// The engine's refusal (a zero normal), then the TypeScript checks.
const zero = [0, 0, 1, 0];
complex('zero_normal', { coords: [0, 0, 1, 0], d: 2 }, { q: 0, theta: Math.PI / 2, normals: zero });
wings('zero_normal_wings', { coords: [0, 0, 1, 0], d: 2 }, { q: 0, theta: Math.PI / 2, normals: zero });
complex('short_normal', { coords: [0, 0, 1, 0], d: 2 }, { q: 0.5, theta: Math.PI / 2, normals: [0.4, 0, 1, 0] });
complex('long_normal', { coords: [0, 0, 1, 0], d: 2 }, { q: 0.5, theta: Math.PI / 2, normals: [0, 2, 1, 0] }, 'wingPersistence');
refused('refused_q', 'wingComplex', uniform(1, 4, 2), { q: 1.5, theta: 1, normals: 2 });
refused('refused_theta', 'wingComplex', uniform(1, 4, 2), { q: 0.5, theta: 2, normals: 2 });
refused('refused_k', 'wings', uniform(1, 4, 2), { q: 0.5, theta: 1, normals: 1 });
refused('refused_dimension', 'wingComplex', uniform(1, 4, 3), { q: 0.5, theta: 1, normals: 2 });
refused('refused_normals_length', 'wingComplex', uniform(1, 4, 2), { q: 0.5, theta: 1, normals: [1, 0] });
refused('refused_eps', 'wingComplex', uniform(1, 4, 2), { q: 0.5, theta: 1, normals: 2, maxEpsilon: 0 });
refused('refused_one_point', 'wings', uniform(1, 1, 2), { q: 0.5, theta: 1, normals: 2 });

const text = record(pkg, cases, [
  'Recorded by test/fixtures/wing_rust/record.mjs from the C++ wing builder; see that file.',
  `build: ${builtFrom}`,
]);
writeFileSync(join(here, 'cases.txt'), text);
console.error(`cases.txt: ${cases.length} cases`);
