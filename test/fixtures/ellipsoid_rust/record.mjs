// Records the oracles of the ellipsoid builders for test/ellipsoid_oracle.test.mjs
// and the Rust port's rust/tda-core/tests/ellipsoid_fixtures.rs:
//
//   node test/fixtures/ellipsoid_rust/record.mjs <path/to/dist> rips "<what was built>"
//   node test/fixtures/ellipsoid_rust/record.mjs <path/to/dist> cech "<what was built>"
//
// `rips` writes rips.txt (ellipsoids, ellipsoidRipsComplex,
// ellipsoidRipsPersistence), `cech` writes cech.txt (ellipsoidCechComplex,
// ellipsoidCechPersistence). Record from a build of the C++ builders
// (archive/cpp:test/native/ellipsoid_complex.hpp and
// archive/cpp:test/native/ellipsoid_cech.hpp), never from the build under
// test. Format: ../geometric_rust/common.mjs. `args` is what the C++ entry
// point received: neighbors, the ratio (0 for 'pca'), then for the complexes
// maxSimplexDim and the cutoff (maxEdgeLength or maxRadius, 0 for none); `-`
// for a call the TypeScript checks refuse.
//
// Cases: the datasets of the ellipsoid tests and seeded clouds (uniform,
// thin circles, grids with tied neighbour distances, collinear, coplanar,
// duplicates, far from the origin, 1e-9 scale) over neighbourhood sizes
// 2..n and ratios 1 (balls), 2, 3.5, 10, 1e3, 1e6 and 'pca'; cutoffs on and
// off; every simplex-dimension cap the API takes; the persistence entry
// points; ratio 1e8, where the fitted shape can fail Cholesky (an Error from
// the engine); and the TypeScript refusals.
import { writeFileSync } from 'node:fs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { affine, circle, dataset, grid, line2, record, sphere, uniform, withDuplicates } from '../geometric_rust/common.mjs';

const here = dirname(fileURLToPath(import.meta.url));
const distDir = resolve(process.argv[2] ?? join(here, '..', '..', '..', 'dist'));
const family = process.argv[3];
const builtFrom = process.argv[4] ?? '(unspecified)';
if (family !== 'rips' && family !== 'cech') throw new Error('family must be rips or cech');
const pkg = await import(pathToFileURL(join(distDir, 'index.js')).href);
await pkg.load();

const ratioOf = (axes) => (axes === 'pca' ? 0 : axes);
const cases = [];
const add = (name, api, cloud, options, args) => cases.push({ name, api, options, cloud, args });
const ellipsoids = (name, cloud, o) => add(name, 'ellipsoids', cloud, o, [o.neighbors, ratioOf(o.axes)]);
const rips = (name, cloud, o, api = 'ellipsoidRipsComplex') =>
  add(name, api, cloud, o, [o.neighbors, ratioOf(o.axes), o.maxSimplexDim ?? 2, o.maxEdgeLength ?? 0]);
const cech = (name, cloud, o, api = 'ellipsoidCechComplex') =>
  add(name, api, cloud, o, [o.neighbors, ratioOf(o.axes), o.maxSimplexDim ?? 2, o.maxRadius ?? 0]);
const refused = (name, api, cloud, o) => add(name, api, cloud, o, null);

/** The clouds both families are recorded on. */
const clouds = [
  ['circle', dataset('noisy_circle_2d', 20)],
  ['ellipse', dataset('ellipse_2d', 18)],
  ['dogbone', dataset('dogbone_2d', 20)],
  ['sphere', dataset('sphere_3d', 18)],
  ['rings', dataset('dense_ring_sparse_ring_3d', 18)],
  ['uniform2d', uniform(31, 18, 2)],
  ['uniform3d', uniform(32, 16, 3)],
  ['thincircle', circle(16, 3, 1e-3, 33)],
  ['grid', grid(4, 4)],
  ['collinear', line2(9)],
  ['coplanar', { coords: uniform(34, 12, 2).coords.flatMap((x, i) => (i % 2 ? [x, 0.25] : [x])), d: 3 }],
  ['duplicates2d', withDuplicates(uniform(35, 10, 2), 2)],
  ['duplicates3d', withDuplicates(sphere(9, 36), 3)],
  ['far', affine(uniform(37, 12, 2), 1e-4, 1e5)],
  ['tiny', affine(uniform(38, 12, 3), 1e-9, 0)],
];

function ripsCases() {
  const axesList = [1, 2, 3.5, 10, 1e3, 1e6, 'pca'];
  let i = 0;
  for (const [name, cloud] of clouds) {
    const n = cloud.coords.length / cloud.d;
    const axes = axesList[i % axesList.length];
    const k = [2, 3, 5, 8, n][i % 5];
    ellipsoids(`${name}_k${k}_${axes}`, cloud, { neighbors: k, axes });
    ellipsoids(`${name}_k6_pca`, cloud, { neighbors: 6, axes: 'pca' });
    rips(`${name}_rips_k${k}_${axes}`, cloud, { neighbors: k, axes, maxSimplexDim: 2 });
    rips(`${name}_rips_k5_3_cut`, cloud, { neighbors: 5, axes: 3, maxSimplexDim: 3, maxEdgeLength: cloud.d === 3 ? 0.72 : 0.6 });
    i++;
  }
  for (const axes of axesList) {
    rips(`circle_axes_${axes}`, dataset('noisy_circle_2d', 18), { neighbors: 6, axes, maxSimplexDim: 2 });
    rips(`sphere_axes_${axes}`, dataset('sphere_3d', 16), { neighbors: 7, axes, maxSimplexDim: 2 });
  }
  for (let s = 0; s < 10; s++) {
    const d = 2 + (s % 2);
    const axes = s % 4 === 3 ? 'pca' : 1 + s * 1.7;
    rips(`seeded_${s}`, uniform(400 + s, 14 + s, d, 1 + s), { neighbors: 2 + (s % 6), axes, maxSimplexDim: 2, maxEdgeLength: 0.8 * (1 + s) });
  }
  rips('uniform_dim0', uniform(40, 12, 2), { neighbors: 4, axes: 2, maxSimplexDim: 0 });
  rips('uniform_dim1_cut', uniform(41, 14, 3), { neighbors: 4, axes: 'pca', maxSimplexDim: 1, maxEdgeLength: 0.5 });
  rips('uniform_dim4', uniform(42, 9, 3), { neighbors: 4, axes: 2, maxSimplexDim: 4, maxEdgeLength: 1.2 });
  rips('two_points', { coords: [0, 0, 1, 2], d: 2 }, { neighbors: 2, axes: 4, maxSimplexDim: 1 });
  rips('two_points_pca', { coords: [0, 0, 1, 2], d: 2 }, { neighbors: 2, axes: 'pca', maxSimplexDim: 1 });
  rips('all_coincident', { coords: [1, 1, 1, 1, 1, 1, 1, 1, 1], d: 3 }, { neighbors: 3, axes: 'pca', maxSimplexDim: 2 });
  rips('cut_tiny', uniform(43, 10, 2), { neighbors: 4, axes: 2, maxSimplexDim: 2, maxEdgeLength: 1e-9 });
  // Ratios of 1e8: the fitted shape can fail Cholesky, an Error from the engine.
  for (let s = 0; s < 40; s++) {
    const cloud = s % 2 ? uniform(500 + s, 15, 3) : circle(15, 1, 1e-2, 500 + s);
    const o = { neighbors: 12, axes: 1e8, maxSimplexDim: 1 };
    let failed = false;
    try {
      pkg.ellipsoidRipsComplex({ coords: Float64Array.from(cloud.coords), d: cloud.d }, o);
    } catch (e) {
      failed = e.message.startsWith('ellipsoid_complex: fitted shape matrix');
    }
    if (failed || s < 2) rips(`axes_1e8_${s}`, cloud, o);
    if (failed && s < 10) ellipsoids(`ellipsoids_axes_1e8_${s}`, cloud, { neighbors: 12, axes: 1e8 });
  }
  // The persistence entry point.
  rips('persistence_circle', dataset('noisy_circle_2d', 20), { neighbors: 5, axes: 3, maxSimplexDim: 2 }, 'ellipsoidRipsPersistence');
  rips('persistence_sphere', dataset('sphere_3d', 14), { neighbors: 6, axes: 'pca', maxSimplexDim: 2, maxEdgeLength: 1, complex: true, coeff: 3 },
    'ellipsoidRipsPersistence');
  rips('persistence_min', uniform(44, 14, 2), { neighbors: 4, axes: 2, maxSimplexDim: 2, minPersistence: 0.05 }, 'ellipsoidRipsPersistence');
  rips('persistence_refused_1e8', uniform(509, 15, 3), { neighbors: 12, axes: 1e8, maxSimplexDim: 1 }, 'ellipsoidRipsPersistence');
  // TypeScript refusals.
  refused('refused_axes', 'ellipsoidRipsComplex', uniform(1, 5, 2), { neighbors: 3, axes: 0.5 });
  refused('refused_neighbors', 'ellipsoidRipsComplex', uniform(1, 5, 2), { neighbors: 1, axes: 2 });
  refused('refused_dimension', 'ellipsoidRipsComplex', uniform(1, 5, 4), { neighbors: 3, axes: 2 });
  refused('refused_one_point', 'ellipsoids', uniform(1, 1, 2), { neighbors: 3, axes: 2 });
  refused('refused_cutoff', 'ellipsoidRipsComplex', uniform(1, 5, 2), { neighbors: 3, axes: 2, maxEdgeLength: 0 });
}

function cechCases() {
  const axesList = [1, 2, 3.5, 10, 1e3, 'pca'];
  let i = 0;
  for (const [name, cloud] of clouds) {
    const n = cloud.coords.length / cloud.d;
    const axes = axesList[i % axesList.length];
    const k = [2, 3, 5, 8, n][i % 5];
    const radius = cloud.d === 3 ? 0.45 : 0.3;
    cech(`${name}_k${k}_${axes}`, cloud, { neighbors: k, axes, maxSimplexDim: 2, maxRadius: radius });
    cech(`${name}_k5_3_dim3`, cloud, { neighbors: 5, axes: 3, maxSimplexDim: 3, maxRadius: radius });
    i++;
  }
  for (const axes of axesList) {
    cech(`circle_axes_${axes}`, dataset('noisy_circle_2d', 20), { neighbors: 6, axes, maxSimplexDim: 2, maxRadius: 0.5 });
    cech(`sphere_axes_${axes}`, dataset('sphere_3d', 16), { neighbors: 7, axes, maxSimplexDim: 3, maxRadius: 0.6 });
  }
  for (let s = 0; s < 10; s++) {
    const d = 2 + (s % 2);
    const axes = s % 4 === 3 ? 'pca' : 1 + s * 1.7;
    cech(`seeded_${s}`, uniform(600 + s, 12 + s, d, 1 + s), { neighbors: 2 + (s % 6), axes, maxSimplexDim: 3, maxRadius: 0.35 * (1 + s) });
  }
  cech('uniform_nocut', uniform(60, 9, 2), { neighbors: 4, axes: 2, maxSimplexDim: 2 });
  cech('uniform_dim4', uniform(61, 8, 3), { neighbors: 4, axes: 'pca', maxSimplexDim: 4 });
  cech('uniform_dim5', uniform(63, 8, 2), { neighbors: 3, axes: 2, maxSimplexDim: 5, maxRadius: 0.8 });
  cech('uniform_dim0', uniform(62, 9, 3), { neighbors: 4, axes: 2, maxSimplexDim: 0 });
  cech('two_points', { coords: [0, 0, 1, 2], d: 2 }, { neighbors: 2, axes: 4, maxSimplexDim: 2 });
  cech('all_coincident', { coords: [1, 1, 1, 1, 1, 1, 1, 1, 1], d: 3 }, { neighbors: 3, axes: 'pca', maxSimplexDim: 2 });
  cech('grid_ties', grid(4, 4), { neighbors: 4, axes: 2, maxSimplexDim: 3, maxRadius: 0.8 });
  cech('max_dim_16_refused', uniform(64, 6, 2), { neighbors: 3, axes: 2, maxSimplexDim: 16, maxRadius: 0.5 });
  cech('max_dim_15', uniform(65, 6, 2), { neighbors: 3, axes: 2, maxSimplexDim: 15, maxRadius: 0.5 });
  cech('axes_1e8_refused', uniform(509, 15, 3), { neighbors: 12, axes: 1e8, maxSimplexDim: 2, maxRadius: 0.5 });
  cech('persistence_circle', dataset('noisy_circle_2d', 20), { neighbors: 5, axes: 3, maxSimplexDim: 2, maxRadius: 0.5 }, 'ellipsoidCechPersistence');
  cech('persistence_sphere', dataset('sphere_3d', 14), { neighbors: 6, axes: 'pca', maxSimplexDim: 3, maxRadius: 0.6, complex: true, coeff: 5 },
    'ellipsoidCechPersistence');
  refused('refused_axes', 'ellipsoidCechComplex', uniform(1, 5, 2), { neighbors: 3, axes: 0.5 });
  refused('refused_max_dim', 'ellipsoidCechComplex', uniform(1, 5, 2), { neighbors: 3, axes: 2, maxSimplexDim: -1 });
  refused('refused_cutoff', 'ellipsoidCechComplex', uniform(1, 5, 2), { neighbors: 3, axes: 2, maxRadius: -1 });
}

(family === 'rips' ? ripsCases : cechCases)();
const text = record(pkg, cases, [
  `Recorded by test/fixtures/ellipsoid_rust/record.mjs (${family}) from the C++ ellipsoid builders; see that file.`,
  `build: ${builtFrom}`,
]);
writeFileSync(join(here, `${family}.txt`), text);
console.error(`${family}.txt: ${cases.length} cases`);
