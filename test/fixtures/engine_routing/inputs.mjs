// Seeded inputs for the engine-routing oracle (test/engine_routing.test.mjs).
//
// The oracle (oracle.json, written by record.mjs) describes the engine BEFORE
// the persistence methods were routed to the Rust core, the bulk alpha
// builder, the exact diagram distances and the twist reducer. Every case here
// is run through the public API of that build and its outputs are recorded;
// the test runs the same cases through the routed build.
//
// Deterministic on every platform: a 32-bit integer PRNG (mulberry32) and
// only +, -, *, / and Math.sqrt (correctly rounded) on its output, as in
// ../alpha_oracle/inputs.mjs. The committed point clouds in ../datasets are
// read as stored. Changing a case changes its recorded digests: re-record
// with record.mjs against the build the oracle describes, never against the
// build under test.

import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

export const GENERATOR_VERSION = 1;

const here = dirname(fileURLToPath(import.meta.url));

function mulberry32(seed) {
  let a = seed | 0;
  return () => {
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return (t ^ (t >>> 14)) >>> 0;
  };
}

/** Uniform double in [0, 1) with 53 random bits. */
export function uniform(seed) {
  const next = mulberry32(seed);
  return () => (next() * 2097152 + (next() >>> 11)) / 9007199254740992;
}

/** Uniform integer in [0, k). */
function integers(seed) {
  const next = mulberry32(seed);
  return (k) => next() % k;
}

/** n points uniform in [offset, offset + scale)^dim, row-major. */
export function cloud(n, dim, seed, scale = 1, offset = 0) {
  const u = uniform(seed);
  const out = [];
  for (let i = 0; i < n * dim; i++) out.push(offset + scale * u());
  return out;
}

/** n points near the unit circle (rejection-sampled directions, radial noise). */
function noisyCircle(n, seed, noise) {
  const u = uniform(seed);
  const out = [];
  while (out.length < 2 * n) {
    const x = 2 * u() - 1, y = 2 * u() - 1;
    const r2 = x * x + y * y;
    if (r2 > 1 || r2 < 1e-6) continue;
    const s = (1 + noise * (2 * u() - 1)) / Math.sqrt(r2);
    out.push(s * x, s * y);
  }
  return out;
}

/** n points near the unit sphere in R^3. */
function noisySphere(n, seed, noise) {
  const u = uniform(seed);
  const out = [];
  while (out.length < 3 * n) {
    const x = 2 * u() - 1, y = 2 * u() - 1, z = 2 * u() - 1;
    const r2 = x * x + y * y + z * z;
    if (r2 > 1 || r2 < 1e-6) continue;
    const s = (1 + noise * (2 * u() - 1)) / Math.sqrt(r2);
    out.push(s * x, s * y, s * z);
  }
  return out;
}

/** k x k integer grid in the plane (massive distance ties). */
function grid2(k) {
  const out = [];
  for (let y = 0; y < k; y++) for (let x = 0; x < k; x++) out.push(x, y);
  return out;
}

export function dataset(name, subsample) {
  const raw = JSON.parse(readFileSync(join(here, '..', 'datasets', `${name}.json`), 'utf8'));
  const dim = raw.dimension ?? 2;
  let pts = raw.points;
  if (subsample) {
    const n = pts.length / dim;
    const out = [];
    for (let i = 0; i < subsample; i++) {
      const j = Math.floor((i * n) / subsample);
      for (let k = 0; k < dim; k++) out.push(pts[j * dim + k]);
    }
    pts = out;
  }
  return { points: pts, dim };
}

/** Dense row-major Euclidean distance matrix, computed like the engine does. */
export function distanceMatrix(points, dim) {
  const n = points.length / dim;
  const m = new Array(n * n).fill(0);
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      let s = 0;
      for (let d = 0; d < dim; d++) {
        const diff = points[i * dim + d] - points[j * dim + d];
        s += diff * diff;
      }
      m[i * n + j] = m[j * n + i] = Math.sqrt(s);
    }
  }
  return m;
}

export const FIELDS_SMALL = [2, 3, 5, 11];
export const MAX_PRIME = 46337;

// ---------------------------------------------------------------------------
// Vietoris-Rips
// ---------------------------------------------------------------------------

/**
 * Rips cases. The unmodified engine is asked for:
 *   - computeRipsComplexPersistence(points, dim, threshold, k, p) for each
 *     k in `ks` (GUDHI Rips_complex + GUDHI cohomology; H_k of the k-skeleton
 *     is all essential), every p in `fields`;
 *   - computeRipsPersistenceRipser(points, dim, k - 1, threshold, p) for the
 *     same k and every p <= 251 (float32 values);
 *   - computeRipsComplex and computeRipsComplexManual (complex digests).
 */
export function ripsCases() {
  const cases = [];
  const add = (name, points, dim, opts) =>
    cases.push({ name, points, dim, thresholds: [Infinity], ks: [2], fields: [2, 3], ...opts });

  const circle = dataset('noisy_circle_2d');
  add('noisy_circle_2d', circle.points, 2, { thresholds: [0.6, 1.6, Infinity], ks: [1, 2] });
  add('noisy_circle_2d_all_fields', circle.points, 2, { thresholds: [1.0], ks: [2], fields: [...FIELDS_SMALL, 251, 257, MAX_PRIME] });
  const ellipse = dataset('ellipse_2d');
  add('ellipse_2d', ellipse.points, 2, { thresholds: [1.0, Infinity] });
  const dogbone = dataset('dogbone_2d');
  add('dogbone_2d', dogbone.points, 2, { thresholds: [0.5, 0.9] });
  const sphere = dataset('sphere_3d');
  add('sphere_3d', sphere.points, 3, { thresholds: [0.5, 0.7, 1.0], ks: [2, 3], fields: [2] });
  const sphere60 = dataset('sphere_3d', 60);
  add('sphere_3d_60_complete', sphere60.points, 3, { thresholds: [Infinity], ks: [3], fields: FIELDS_SMALL });
  const rings = dataset('dense_ring_sparse_ring_3d');
  add('dense_ring_sparse_ring_3d', rings.points, 3, { thresholds: [0.3, 0.6], fields: [2] });
  add('uniform_2d_150', cloud(150, 2, 150), 2, { thresholds: [0.12, Infinity] });
  add('uniform_4d_30_maxdim3', cloud(30, 4, 430), 4, { thresholds: [Infinity], ks: [4], fields: [2, 3] });
  add('noisy_sphere_80_maxdim2', noisySphere(80, 80, 0.05), 3, { thresholds: [0.9], ks: [3], fields: [2, 3, 5] });
  add('two_points', [0, 0, 3, 4], 2, { thresholds: [1, 5, Infinity], ks: [1, 2] });
  add('three_collinear', [0, 0, 1, 0, 2, 0], 2, { thresholds: [Infinity], ks: [1, 2] });
  add('duplicate_points', [0, 0, 0, 0, 1, 0, 1, 0, 0, 1, 0.5, 0.5], 2, { thresholds: [0.5, Infinity], ks: [2] });
  add('integer_grid_6x6_ties', grid2(6), 2, { thresholds: [1, 1.5, Infinity], ks: [2], fields: [2, 3] });
  add('offset_far_from_origin', cloud(60, 2, 61, 1, 1e6), 2, { thresholds: [0.3, Infinity] });
  add('noisy_circle_120_tiny_threshold', noisyCircle(120, 120, 0.1), 2, { thresholds: [1e-9], ks: [2] });
  add('unit_square_corners', [0, 0, 1, 0, 0, 1, 1, 1], 2, { thresholds: [Infinity, 1, 1.5], ks: [1, 2, 3], fields: FIELDS_SMALL });
  add('one_dimensional_line_40', cloud(40, 1, 41), 1, { thresholds: [0.05, Infinity], ks: [1, 2] });
  return cases;
}

/** Inputs every Rips persistence entry point must refuse; messages recorded. */
export function ripsErrorCases() {
  return [
    { name: 'one_point', points: [0.5, 0.5], dim: 2, threshold: Infinity, k: 2 },
    { name: 'empty', points: [], dim: 2, threshold: Infinity, k: 2 },
    { name: 'nan_coordinate', points: [0, 0, NaN, 1], dim: 2, threshold: Infinity, k: 2 },
    { name: 'infinite_coordinate', points: [0, 0, Infinity, 1], dim: 2, threshold: Infinity, k: 2 },
    { name: 'length_not_multiple', points: [0, 0, 1], dim: 2, threshold: Infinity, k: 2 },
    { name: 'dimension_zero', points: [0, 0, 1, 1], dim: 0, threshold: Infinity, k: 2 },
    { name: 'negative_threshold', points: [0, 0, 1, 1], dim: 2, threshold: -1, k: 2 },
    { name: 'nan_threshold', points: [0, 0, 1, 1], dim: 2, threshold: NaN, k: 2 },
    { name: 'zero_threshold', points: [0, 0, 1, 1], dim: 2, threshold: 0, k: 2 },
    { name: 'negative_max_dim', points: [0, 0, 1, 1], dim: 2, threshold: Infinity, k: 0 },
    { name: 'fractional_max_dim', points: [0, 0, 1, 1], dim: 2, threshold: Infinity, k: 2.5 },
  ];
}

/** Coefficient fields every Rips persistence entry point must refuse. */
export const INVALID_FIELDS = [4, 2.5, 1, 0, -3, NaN, 46349];

/**
 * Distance-matrix Rips cases. The unmodified engine is asked for
 * computeRipsComplexFromDistanceMatrix (and its Manual twin) + computePersistence
 * for each k, and computeRipsPersistenceRipserFromDistanceMatrix.
 */
export function ripsMatrixCases() {
  const cases = [];
  const add = (name, matrix, n, opts) =>
    cases.push({ name, matrix, n, thresholds: [Infinity], ks: [2], fields: [2, 3], symmetric: true, ...opts });
  const circle = dataset('noisy_circle_2d');
  add('noisy_circle_2d_matrix', distanceMatrix(circle.points, 2), 60, { thresholds: [0.6, Infinity], ks: [1, 2] });
  const sphere40 = dataset('sphere_3d', 40);
  add('sphere_3d_40_matrix', distanceMatrix(sphere40.points, 3), 40, { thresholds: [0.8, Infinity], ks: [3], fields: [2] });
  // Integer distances: every value tied many times over.
  {
    const n = 25;
    const r = integers(25);
    const m = new Array(n * n).fill(0);
    for (let i = 0; i < n; i++) for (let j = 0; j < i; j++) m[i * n + j] = m[j * n + i] = 1 + r(4);
    add('integer_distances_25', m, n, { thresholds: [2, Infinity], ks: [2, 3], fields: [2, 3] });
  }
  // Absent edges (+Infinity): two clusters that never connect.
  {
    const a = cloud(12, 2, 1201);
    const n = 24;
    const pts = [...a, ...cloud(12, 2, 1202, 1, 5)];
    const m = distanceMatrix(pts, 2);
    for (let i = 0; i < 12; i++) for (let j = 12; j < n; j++) m[i * n + j] = m[j * n + i] = Infinity;
    add('two_clusters_infinite_between', m, n, { thresholds: [Infinity, 0.7], ks: [1, 2] });
  }
  // Zero off-diagonal entries (coincident points).
  {
    const pts = [0, 0, 0, 0, 1, 0, 0, 1, 1, 1];
    add('zero_off_diagonal', distanceMatrix(pts, 2), 5, { thresholds: [Infinity], ks: [2] });
  }
  // Asymmetric: the upper and the lower triangle disagree. GUDHI's
  // Rips_complex and Ripser read the lower triangle, the Manual path the upper.
  {
    const n = 8;
    const pts = cloud(n, 2, 808);
    const m = distanceMatrix(pts, 2);
    const u = uniform(809);
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) m[i * n + j] = m[i * n + j] * (0.5 + u());
    add('asymmetric_8', m, n, { thresholds: [Infinity], ks: [2], symmetric: false });
  }
  return cases;
}

export function ripsMatrixErrorCases() {
  return [
    { name: 'one_point', matrix: [0], n: 1 },
    { name: 'size_mismatch', matrix: [0, 1, 1, 0, 0], n: 2 },
    { name: 'nan_entry', matrix: [0, NaN, NaN, 0], n: 2 },
    { name: 'negative_entry', matrix: [0, -1, -1, 0], n: 2 },
    { name: 'empty', matrix: [], n: 0 },
  ];
}

// ---------------------------------------------------------------------------
// Cubical
// ---------------------------------------------------------------------------

function grid(dims, seed, levels) {
  const n = dims.reduce((a, b) => a * b, 1);
  if (levels) {
    const r = integers(seed);
    return Array.from({ length: n }, () => r(levels));
  }
  const u = uniform(seed);
  return Array.from({ length: n }, () => u());
}

/** 5x5 ring: an H1 class born at 0, killed at 100. */
const RING = [
  100, 100, 100, 100, 100,
  100, 0, 0, 0, 100,
  100, 0, 100, 0, 100,
  100, 0, 0, 0, 100,
  100, 100, 100, 100, 100,
];

/** A hollow cube: value 0 on the shell of a k^3 grid, 1 inside (an H2 class). */
function hollowCube(k) {
  const out = [];
  for (let z = 0; z < k; z++)
    for (let y = 0; y < k; y++)
      for (let x = 0; x < k; x++) {
        const shell = x === 0 || y === 0 || z === 0 || x === k - 1 || y === k - 1 || z === k - 1;
        out.push(shell ? 0 : 1);
      }
  return out;
}

/** A solid torus tube around the z axis, as low values in a k^3 volume. */
function torusVolume(k) {
  const out = [];
  const c = (k - 1) / 2;
  for (let z = 0; z < k; z++)
    for (let y = 0; y < k; y++)
      for (let x = 0; x < k; x++) {
        const dx = x - c, dy = y - c, dz = z - c;
        const rho = Math.sqrt(dx * dx + dy * dy);
        const tube = (rho - k / 4) * (rho - k / 4) + dz * dz;
        out.push(tube);
      }
  return out;
}

/**
 * T-construction cases for computeCubicalPersistence(dims, data, p) (and,
 * for 2D, computeCubicalPersistence2D). `fields` per case.
 */
export function cubicalCases() {
  const cases = [];
  const add = (name, dims, data, fields = [2, 3]) => cases.push({ name, dims, data, fields });
  add('ring_5x5', [5, 5], RING, [2, 3, 5]);
  add('random_20x30', [20, 30], grid([20, 30], 2030), [2, 3, 5, 11, MAX_PRIME]);
  add('random_64x48', [64, 48], grid([64, 48], 6448));
  add('levels4_30x30_ties', [30, 30], grid([30, 30], 3030, 4));
  add('levels2_17x13_ties', [17, 13], grid([17, 13], 1713, 2));
  add('row_1x40', [1, 40], grid([1, 40], 140));
  add('column_40x1', [40, 1], grid([40, 1], 401));
  add('single_pixel', [1, 1], [0.25]);
  add('constant_plateau_6x7', [6, 7], new Array(42).fill(3));
  add('negative_and_zero_values_8x8', [8, 8], grid([8, 8], 88).map((v, i) => (i % 3 === 0 ? -v : i % 7 === 0 ? 0 : v)));
  add('checkerboard_9x9', [9, 9], Array.from({ length: 81 }, (_, i) => ((i % 9) + Math.floor(i / 9)) % 2));
  add('random_8x9x10', [8, 9, 10], grid([8, 9, 10], 8910), [2, 3, 5, 11, MAX_PRIME]);
  add('levels3_12x12x12_ties', [12, 12, 12], grid([12, 12, 12], 1212, 3), [2, 3]);
  add('hollow_cube_6', [6, 6, 6], hollowCube(6), [2, 3]);
  add('torus_volume_14', [14, 14, 14], torusVolume(14), [2, 3]);
  add('slab_5x5x1', [5, 5, 1], grid([5, 5, 1], 551));
  add('slab_1x6x7', [1, 6, 7], grid([1, 6, 7], 167));
  add('single_voxel', [1, 1, 1], [7]);
  add('random_16x16x16', [16, 16, 16], grid([16, 16, 16], 1616), [2, 3]);
  add('line_50_stays_on_gudhi', [50], grid([50], 50));
  add('hypercube_4x4x4x4_stays_on_gudhi', [4, 4, 4, 4], grid([4, 4, 4, 4], 4444));
  return cases;
}

/** V-construction (vertex lower-star) cases for computeCubicalPersistenceFromVertices2D. */
export function vertexCubicalCases() {
  return [
    { name: 'vertex_ring_3x3', width: 3, height: 3, data: [0, 0, 0, 0, 5, 0, 0, 0, 0] },
    { name: 'vertex_random_20x30', width: 20, height: 30, data: grid([20, 30], 92030) },
    { name: 'vertex_levels3_25x25', width: 25, height: 25, data: grid([25, 25], 92525, 3) },
    { name: 'vertex_row_1x30', width: 30, height: 1, data: grid([30], 9130) },
    { name: 'vertex_column_30x1', width: 1, height: 30, data: grid([30], 9301) },
    { name: 'vertex_single', width: 1, height: 1, data: [2] },
    { name: 'vertex_plateau_5x4', width: 5, height: 4, data: new Array(20).fill(1) },
    { name: 'vertex_random_64x64', width: 64, height: 64, data: grid([64, 64], 96464) },
  ];
}

export function cubicalErrorCases() {
  return [
    { name: 'size_mismatch', dims: [3, 3], data: [1, 2, 3] },
    { name: 'nan_value', dims: [2, 2], data: [0, NaN, 1, 2] },
    { name: 'infinite_value', dims: [2, 2], data: [0, Infinity, 1, 2] },
    { name: 'zero_extent', dims: [0, 3], data: [] },
    { name: 'empty_dims', dims: [], data: [1] },
    { name: 'fractional_extent', dims: [2.5, 2], data: [1, 2, 3, 4, 5] },
  ];
}

// ---------------------------------------------------------------------------
// Diagram distances
// ---------------------------------------------------------------------------

function pairs(dim, coords) {
  const out = [];
  for (let i = 0; i < coords.length; i += 2) out.push({ dimension: dim, birth: coords[i], death: coords[i + 1] });
  return out;
}

/** n random finite points above the diagonal, births in [0, 1). */
function randomDiagram(n, seed, dim = 1, spread = 1) {
  const u = uniform(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const b = u();
    out.push(b, b + spread * u() * u());
  }
  return pairs(dim, out);
}

/** Points on a coarse grid: many equal L-infinity distances and half-lives. */
function gridDiagram(n, seed, dim = 1) {
  const r = integers(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const b = r(6) / 4;
    out.push(b, b + (1 + r(5)) / 4);
  }
  return pairs(dim, out);
}

/**
 * Pairs of diagrams for the distance methods. Each case is run through
 * computeBottleneckDistance, computeWassersteinDistance (q in `qs`, Hera's
 * default 1% bound and a tight 1e-6 bound), the ForDimension variants for
 * each dimension present, and the Greedy variants.
 */
export function distanceCases() {
  const cases = [];
  const add = (name, a, b, qs = [1, 2, 3, 1.5, Infinity]) => cases.push({ name, a, b, qs });
  add('both_empty', [], []);
  add('empty_vs_three', [], randomDiagram(3, 3));
  add('one_vs_one', pairs(1, [0.1, 0.9]), pairs(1, [0.15, 0.7]));
  add('random_4_vs_3', randomDiagram(4, 43), randomDiagram(3, 34));
  add('grid_ties_12_vs_10', gridDiagram(12, 1210), gridDiagram(10, 1012));
  add('random_40_vs_35', randomDiagram(40, 4035), randomDiagram(35, 3540));
  add('random_120_vs_100', randomDiagram(120, 120100, 1, 0.5), randomDiagram(100, 100120, 1, 0.5));
  add('grid_ties_150_vs_150', gridDiagram(150, 150150), gridDiagram(150, 150151), [1, 2, Infinity]);
  add('random_400_vs_380', randomDiagram(400, 400380), randomDiagram(380, 380400), [1, 2, Infinity]);
  add('diagonal_points', pairs(1, [0.3, 0.3, 0.5, 0.5, 0.1, 0.6]), pairs(1, [0.2, 0.2, 0.4, 0.9]));
  add('identical', randomDiagram(25, 2525), randomDiagram(25, 2525));
  add('duplicates', pairs(1, [0, 1, 0, 1, 0, 1, 0.5, 0.75]), pairs(1, [0, 1, 0.5, 0.75, 0.5, 0.75]));
  add('essential_equal_counts', [...pairs(0, [0, Infinity, 0.2, Infinity]), ...randomDiagram(10, 1010, 0)],
    [...pairs(0, [0.05, Infinity, 0.3, Infinity]), ...randomDiagram(8, 808, 0)]);
  add('essential_count_mismatch', [...pairs(0, [0, Infinity, 0.2, Infinity]), ...randomDiagram(5, 55, 0)],
    [...pairs(0, [0.05, Infinity]), ...randomDiagram(5, 56, 0)]);
  add('multi_dimension', [...randomDiagram(15, 150, 0), ...randomDiagram(10, 151, 1), ...randomDiagram(4, 152, 2), ...pairs(0, [0, Infinity])],
    [...randomDiagram(12, 160, 0), ...randomDiagram(11, 161, 1), ...randomDiagram(6, 162, 2), ...pairs(0, [0, Infinity])]);
  add('large_values', pairs(1, [1e6, 1e6 + 3, 2e6, 2e6 + 0.5]), pairs(1, [1e6 + 1, 1e6 + 2.5]));
  add('negative_births', pairs(1, [-2, -1, -0.5, 0.25]), pairs(1, [-1.5, -1, 0, 1]));
  return cases;
}

/** Invalid diagrams; what the unmodified engine did is recorded. */
export function distanceErrorCases() {
  return [
    { name: 'nan_birth', a: pairs(1, [NaN, 1]), b: pairs(1, [0, 1]) },
    { name: 'nan_death', a: pairs(1, [0, NaN]), b: pairs(1, [0, 1]) },
    { name: 'death_before_birth', a: pairs(1, [1, 0]), b: pairs(1, [0, 1]) },
    { name: 'negative_infinite_death', a: pairs(1, [0, -Infinity]), b: pairs(1, [0, 1]) },
    { name: 'negative_infinite_birth', a: pairs(1, [-Infinity, 1]), b: pairs(1, [0, 1]) },
    { name: 'infinite_birth', a: pairs(1, [Infinity, Infinity]), b: pairs(1, [0, 1]) },
  ];
}

export const INVALID_EXPONENTS = [0.5, 0, -1, NaN];

// ---------------------------------------------------------------------------
// Persistence of an explicit simplex list
// ---------------------------------------------------------------------------

const S = (vertices, filtration) => ({ vertices, filtration });

/** All faces of a simplex, each with the given value. */
function closure(vertices, value) {
  const out = [];
  const k = vertices.length;
  for (let mask = 1; mask < 1 << k; mask++) {
    const face = vertices.filter((_, i) => mask & (1 << i));
    out.push(S(face, value));
  }
  return out;
}

/** RP^2: the 6-vertex triangulation (10 triangles). Torsion in H1 over Z. */
const RP2_TRIANGLES = [
  [0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5], [0, 5, 1],
  [1, 2, 4], [2, 3, 5], [3, 4, 1], [4, 5, 2], [5, 1, 3],
];

/** Boundary of the octahedron: a 2-sphere. */
const OCTAHEDRON = [
  [0, 2, 4], [0, 4, 3], [0, 3, 5], [0, 5, 2], [1, 2, 4], [1, 4, 3], [1, 3, 5], [1, 5, 2],
];

/** Random pure 2-complex on `n` vertices: `m` triangles, random values. */
function randomTriangles(n, m, seed) {
  const r = integers(seed);
  const u = uniform(seed + 1);
  const out = [];
  for (let i = 0; i < m; i++) {
    const a = r(n), b = r(n), c = r(n);
    if (a === b || b === c || a === c) continue;
    out.push(S([a, b, c], u()));
  }
  return out;
}

/** Random closed complex: every face listed, values monotone by construction. */
function randomClosed(n, m, seed, dim) {
  const r = integers(seed);
  const u = uniform(seed + 7);
  const value = new Map();
  for (let i = 0; i < m; i++) {
    const vs = new Set();
    while (vs.size < dim + 1) vs.add(r(n));
    const top = [...vs].sort((a, b) => a - b);
    const t = u();
    for (let mask = 1; mask < 1 << top.length; mask++) {
      const face = top.filter((_, j) => mask & (1 << j));
      const key = face.join(',');
      // faces enter at the minimum over the cofaces listed so far
      value.set(key, Math.min(value.get(key) ?? Infinity, t * face.length / top.length));
    }
  }
  return [...value].map(([key, f]) => S(key.split(',').map(Number), f));
}

/**
 * Simplex lists for computePersistence / computePersistenceFlat, each with
 * the fields to run. Covers what GUDHI's insert_simplex_and_subfaces and
 * Persistent_cohomology do with them.
 */
export function simplexListCases() {
  const cases = [];
  const add = (name, simplices, fields = [2, 3, 5, 11, MAX_PRIME]) => cases.push({ name, simplices, fields });
  add('single_vertex', [S([0], 0)]);
  add('two_vertices_no_edge', [S([0], 0), S([1], 0.5)]);
  add('edge_closed', [S([0], 0), S([1], 0), S([0, 1], 1)]);
  add('edge_only_faces_implied', [S([0, 1], 1)]);
  add('triangle_boundary_then_fill', [...closure([0, 1, 2], 0).filter((s) => s.vertices.length < 3), S([0, 1, 2], 2)]);
  add('triangles_only_non_closed', [S([0, 1, 2], 1), S([1, 2, 3], 2), S([2, 3, 4], 3), S([0, 3, 4], 4)]);
  add('non_monotone_faces_lowered', [S([0], 5), S([1], 0), S([2], 0), S([0, 1], 3), S([1, 2], 1), S([0, 2], 1), S([0, 1, 2], 2)]);
  add('duplicate_simplices_min_wins', [S([0, 1], 3), S([0, 1], 1), S([1, 2], 2), S([0, 2], 2), S([2, 1], 0.5), S([0, 1, 2], 4), S([0, 1, 2], 2.5)]);
  add('repeated_vertex_in_simplex', [S([0, 0, 1], 1), S([1, 2, 2], 2), S([2, 0], 3)]);
  add('unsorted_vertex_lists', [S([2, 0, 1], 1), S([3, 1, 2], 2), S([1, 0], 0.5), S([3, 2, 1, 0], 3)]);
  add('large_vertex_ids', [S([2147483646, 7, 1000000], 1), S([7, 2147483646], 0.5), S([0, 2147483646], 2), S([0, 7], 2)]);
  add('negative_vertex_ids', [S([-5, -2, 3], 1), S([-5, 3], 0.5), S([-2, 10], 2), S([10, 3], 2.5)]);
  add('empty_simplex_ignored', [S([], 0), S([0], 0), S([1], 0), S([0, 1], 1), S([], 7)]);
  add('only_empty_simplices', [S([], 0), S([], 1)]);
  add('infinite_values', [S([0], 0), S([1], 0), S([2], Infinity), S([0, 1], 1), S([1, 2], Infinity), S([0, 2], Infinity), S([0, 1, 2], Infinity)]);
  add('negative_infinite_value', [S([0], -Infinity), S([1], 0), S([0, 1], 1)]);
  add('signed_zero_values', [S([0], -0), S([1], 0), S([2], -0), S([0, 1], 0), S([1, 2], -0), S([0, 2], 0)]);
  add('equal_values_everywhere', closure([0, 1, 2, 3], 1));
  add('six_simplex_closure', [S([0, 1, 2, 3, 4, 5, 6], 1)]);
  add('rp2', RP2_TRIANGLES.map((t, i) => S(t, 1 + i / 10)));
  add('rp2_all_at_once', RP2_TRIANGLES.map((t) => S(t, 0)));
  add('octahedron_sphere', OCTAHEDRON.map((t, i) => S(t, i)));
  add('disjoint_components_and_loops', [
    ...closure([0, 1], 0), S([1, 2], 1), S([0, 2], 1),
    ...closure([10, 11], 2), S([11, 12], 3), S([10, 12], 3), S([10, 11, 12], 4),
    S([20], 5),
  ]);
  add('random_triangles_40v_150t', randomTriangles(40, 150, 40150));
  add('random_closed_3d_30v_200', randomClosed(30, 200, 30200, 3), [2, 3, 5]);
  add('random_closed_2d_200v_3000', randomClosed(200, 3000, 2003000, 2), [2, 3]);
  return cases;
}

/** Simplex lists the engine must refuse (or, for NaN, what it did is recorded). */
export function simplexListErrorCases() {
  return [
    { name: 'empty_list', simplices: [] },
    { name: 'vertex_minus_one', simplices: [S([-1, 0], 1), S([0], 0)] },
    { name: 'nan_value', simplices: [S([0], 0), S([1], NaN), S([0, 1], 1)] },
  ];
}

// ---------------------------------------------------------------------------
// Builders: the complexes behind computePersistence / Pipeline / Handle
// ---------------------------------------------------------------------------

/**
 * One call per builder. `run(g, form)` calls the builder in the given form:
 * 'object' (compute*), 'pipeline' (compute*Pipeline), 'handle' (build*Handle).
 * Arguments are the same in every form.
 */
export function builderCases() {
  const circle = dataset('noisy_circle_2d');
  const sphere = dataset('sphere_3d', 70);
  const rings = dataset('dense_ring_sparse_ring_3d', 80);
  const kfoldPts = cloud(18, 3, 1818);
  const wingPts = noisyCircle(40, 4040, 0.05);
  const boxPts = noisyCircle(30, 3030, 0.1);
  const witnessPts = noisySphere(120, 120, 0.05);
  return [
    { name: 'rips_circle', builder: 'rips', args: [circle.points, 2, 0.8, 2] },
    { name: 'rips_sphere_k3', builder: 'rips', args: [sphere.points, 3, 0.7, 3] },
    { name: 'cech_circle', builder: 'cech', args: [circle.points, 2, 0.45, 2] },
    { name: 'cech_sphere_k3', builder: 'cech', args: [sphere.points, 3, 0.4, 3] },
    { name: 'cech_rings', builder: 'cech', args: [rings.points, 3, 0.25, 2] },
    { name: 'rips_type_ellipsoid_circle', builder: 'ripsTypeEllipsoid', args: [circle.points, 2, 8, 2, 2, 1.5] },
    { name: 'rips_type_ellipsoid_pca_rings', builder: 'ripsTypeEllipsoid', args: [rings.points, 3, 8, 'pca', 2, 0.8] },
    { name: 'ellipsoidal_cech_circle', builder: 'ellipsoidalCech', args: [circle.points, 2, 8, 2, 2, 1.5] },
    { name: 'wing_circle', builder: 'wing', args: [wingPts, 1 / 3, Math.PI / 2, 6, 2, 1.0] },
    { name: 'box_circle_2d', builder: 'box', args: [boxPts, 2, 0.05, 0.5, 20, 2, false] },
    { name: 'kfold_k2', builder: 'kfold', args: [kfoldPts, 2, undefined, 3] },
    { name: 'alpha_cloud', builder: 'alpha', args: [witnessPts.reduce((acc, v, i) => { if (i % 3 === 0) acc.push({ x: v, y: witnessPts[i + 1], z: witnessPts[i + 2], weight: 0 }); return acc; }, [])] },
    { name: 'witness_sphere', builder: 'witness', args: [witnessPts, 3, 30, 0.1, 2] },
  ];
}
