// Seeded inputs for the witness / volume-optimal-cycle oracle
// (test/witness_voc.test.mjs).
//
// The oracle (oracle.json, written by record.mjs) describes the engine BEFORE
// computeEuclideanWitnessComplex and the volume-optimal-cycle methods were
// rewritten for speed. Every case here is run through the public API of that
// build and its outputs are recorded; the test runs the same cases through
// the build under test.
//
// Deterministic on every platform: the 32-bit PRNG and the clouds of
// ../engine_routing/inputs.mjs, and only +, -, *, / and Math.sqrt on their
// output. Volume-optimal-cycle inputs are either written out here or are the
// weighted alpha complex of a seeded cloud; for the latter the oracle also
// records a digest of the complex, so a change in the alpha builder reads as
// "input changed", not as a volume-optimal-cycle regression. Changing a case
// changes its recorded digests: re-record with record.mjs against the build
// the oracle describes, never against the build under test.

import { cloud, uniform } from '../engine_routing/inputs.mjs';

export const GENERATOR_VERSION = 1;

// ---------------------------------------------------------------------------
// point clouds
// ---------------------------------------------------------------------------

/** k^d integer grid, row-major (massive distance ties). */
function grid(k, d) {
  const out = [];
  const total = k ** d;
  for (let i = 0; i < total; i++) {
    let r = i;
    for (let j = 0; j < d; j++) {
      out.push(r % k);
      r = Math.floor(r / k);
    }
  }
  return out;
}

/** Every point of a cloud twice, the copy right after the original. */
function doubled(points, dim) {
  const out = [];
  for (let i = 0; i < points.length; i += dim) {
    const p = points.slice(i, i + dim);
    out.push(...p, ...p);
  }
  return out;
}

/** n points near the unit sphere in R^3 (as engine_routing's noisySphere). */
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

/** n points on the segment t * (1, 2, 3), t on a 1/1024 grid (exact ties). */
function collinear3(n, seed) {
  const u = uniform(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const t = Math.round(u() * 1024) / 1024;
    out.push(t, 2 * t, 3 * t);
  }
  return out;
}

// ---------------------------------------------------------------------------
// witness complex: [points, dimension, numLandmarks, maxAlphaSquare, maxSimplexDimension]
// ---------------------------------------------------------------------------

/**
 * `full: true` records the whole complex (simplices and value bits) besides
 * its digests; `typed: true` also runs the case with a Float64Array.
 */
export function witnessCases() {
  const c300 = cloud(300, 3, 300);
  const c200 = cloud(200, 3, 200);
  const sphere = noisySphere(120, 120, 0.05);
  const cases = [
    // hand-checked in test/witness.test.mjs
    { name: 'right_triangle_a5', args: [[0, 0, 3, 0, 0, 4], 2, 3, 5, 3], full: true },
    { name: 'right_triangle_a9', args: [[0, 0, 3, 0, 0, 4], 2, 3, 9, 3], full: true },
    // the benchmark shapes (S: 300 points / 30 landmarks, L: 10,000 / 300)
    { name: 'cube3d_300_L30', args: [c300, 3, 30, 0.05, 3], typed: true },
    { name: 'cube3d_10000_L300', args: [cloud(10000, 3, 10000), 3, 300, 0.005, 3], typed: true },
    // relaxation sweep (W2)
    { name: 'cube3d_200_L20_a0', args: [c200, 3, 20, 0, 3], full: true },
    { name: 'cube3d_200_L20_a001', args: [c200, 3, 20, 0.01, 3] },
    { name: 'cube3d_200_L20_a01', args: [c200, 3, 20, 0.1, 3] },
    { name: 'cube3d_200_L20_a1', args: [c200, 3, 20, 1, 3] },
    { name: 'cube3d_200_L10_ainf', args: [c200, 3, 10, Infinity, 3] },
    // dimension cap sweep, including past the landmark count (W2, W6)
    { name: 'cube3d_200_L12_d0', args: [c200, 3, 12, 0.2, 0] },
    { name: 'cube3d_200_L12_d1', args: [c200, 3, 12, 0.2, 1] },
    { name: 'cube3d_200_L12_d2', args: [c200, 3, 12, 0.2, 2] },
    { name: 'cube3d_200_L12_d5', args: [c200, 3, 12, 0.2, 5] },
    { name: 'cube3d_200_L6_d9', args: [c200, 3, 6, 0.5, 9] },
    // landmark sweep (W2, W8, W13)
    { name: 'cube3d_200_L1', args: [c200, 3, 1, 0.5, 3] },
    { name: 'cube3d_200_L2', args: [c200, 3, 2, 0.5, 3] },
    { name: 'all_landmarks_40', args: [cloud(40, 3, 4040), 3, 40, 0.3, 3] },
    { name: 'more_landmarks_than_points', args: [cloud(12, 3, 1212), 3, 50, 0.3, 3], full: true },
    // dimensions with and without a kd-tree (W4)
    { name: 'line_1d', args: [cloud(80, 1, 81), 1, 12, 0.002, 2] },
    { name: 'square_2d', args: [cloud(400, 2, 402), 2, 40, 0.01, 2], typed: true },
    { name: 'hypercube_4d', args: [cloud(300, 4, 404), 4, 25, 0.05, 3] },
    { name: 'hypercube_5d', args: [cloud(200, 5, 505), 5, 20, 0.1, 3] },
    { name: 'hypercube_8d', args: [cloud(150, 8, 808), 8, 15, 0.2, 3] },
    // exact ties (W1, W8)
    { name: 'grid2d_7_a0', args: [grid(7, 2), 2, 10, 0, 2], full: true },
    { name: 'grid2d_7_a1', args: [grid(7, 2), 2, 10, 1, 2] },
    { name: 'grid2d_7_a2', args: [grid(7, 2), 2, 10, 2, 3] },
    { name: 'grid3d_4_a1', args: [grid(4, 3), 3, 12, 1, 3] },
    { name: 'grid4d_3_a1', args: [grid(3, 4), 4, 9, 1, 3] },
    { name: 'doubled_cloud', args: [doubled(cloud(50, 3, 5050), 3), 3, 15, 0.1, 3] },
    { name: 'doubled_cloud_all_landmarks', args: [doubled(cloud(10, 2, 1010), 2), 2, 20, 0.2, 3] },
    // degenerate clouds (W13)
    { name: 'one_point', args: [[0.5, 0.25, 0.125], 3, 1, 1, 3], full: true },
    { name: 'two_points', args: [[0, 0, 0, 1, 1, 1], 3, 2, 4, 3], full: true },
    { name: 'identical_points_a0', args: [Array.from({ length: 20 }, () => [1, 2, 3]).flat(), 3, 5, 0, 3], full: true },
    { name: 'identical_points_a1', args: [Array.from({ length: 20 }, () => [1, 2, 3]).flat(), 3, 5, 1, 3], full: true },
    { name: 'collinear_3d', args: [collinear3(40, 4141), 3, 8, 0.5, 3] },
    // rounding (W3)
    { name: 'offset_1e6', args: [cloud(300, 3, 6006, 1, 1e6), 3, 25, 0.05, 3] },
    { name: 'tiny_1e-6', args: [cloud(200, 3, 7007, 1e-6), 3, 20, 1e-14, 3] },
    { name: 'negative_2d', args: [cloud(400, 2, 8008, 10, -5), 2, 40, 0.5, 2] },
    // dense: many re-witnessed simplices, hash expansion (W5, W7)
    { name: 'dense_3d_d4', args: [cloud(2000, 3, 2002), 3, 100, 0.02, 4] },
    { name: 'sphere_L30', args: [sphere, 3, 30, 0.1, 2] },
    { name: 'small_relaxed', args: [cloud(60, 3, 6060), 3, 8, 3, 3], full: true },
    // NaN relaxation: every comparison false (W14)
    { name: 'nan_alpha', args: [cloud(30, 3, 3030), 3, 5, NaN, 3], full: true },
  ];
  return cases;
}

/** Arguments the old engine refused (W12). */
export function witnessErrorCases() {
  return [
    { name: 'dimension_0', args: [[0, 0], 0, 1, 0, 3] },
    { name: 'dimension_negative', args: [[0, 0], -1, 1, 0, 3] },
    { name: 'length_not_multiple', args: [[0, 0, 0, 1, 1], 3, 2, 1, 2] },
    { name: 'no_points', args: [[], 3, 2, 1, 2] },
    { name: 'landmarks_0', args: [[0, 0, 0, 1, 1, 1], 3, 0, 1, 2] },
    { name: 'alpha_negative', args: [[0, 0, 0, 1, 1, 1], 3, 2, -1, 2] },
    { name: 'max_dim_negative', args: [[0, 0, 0, 1, 1, 1], 3, 2, 1, -1] },
    { name: 'nan_coordinate', args: [[0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, NaN, 0, 0, 2, 2, 2], 3, 3, 4, 3] },
    { name: 'infinite_coordinate', args: [[0, 0, Infinity, 1], 2, 1, 1, 2] },
  ];
}

// ---------------------------------------------------------------------------
// volume-optimal cycles
// ---------------------------------------------------------------------------

const S = (vertices, filtration) => ({ vertices, filtration });

/** The four faces of a tetrahedron and its edges and vertices. */
function tetraBoundary(a, b, c, d, values) {
  const [v, e, t, tet] = values;
  const out = [a, b, c, d].map((x) => S([x], v));
  for (const [x, y] of [[a, b], [a, c], [a, d], [b, c], [b, d], [c, d]]) out.push(S([x, y], e));
  out.push(S([a, b, c], t), S([a, b, d], t), S([a, c, d], t), S([b, c, d], t + 1));
  out.push(S([a, b, c, d], tet));
  return out;
}

/** Deterministic shuffle (Fisher-Yates on the seeded PRNG). */
function shuffled(list, seed) {
  const u = uniform(seed);
  const out = list.slice();
  for (let i = out.length - 1; i > 0; i--) {
    const j = Math.floor(u() * (i + 1));
    [out[i], out[j]] = [out[j], out[i]];
  }
  return out;
}

/** n points on a line with values, joined in order by edges (ambientDim 1). */
function lineComplex(n, seed) {
  const u = uniform(seed);
  const out = [];
  const vertexValue = [];
  for (let i = 0; i < n; i++) {
    vertexValue.push(Math.round(u() * 1000) / 1000);
    out.push(S([i], vertexValue[i]));
  }
  for (let i = 0; i + 1 < n; i++) {
    out.push(S([i, i + 1], Math.max(vertexValue[i], vertexValue[i + 1]) + 1 + Math.round(u() * 1000) / 1000));
  }
  return out;
}

/** Triangles of a k x k grid of unit squares (each split on its diagonal) with seeded values. */
function gridTriangulation(k, seed) {
  const u = uniform(seed);
  const id = (x, y) => y * (k + 1) + x;
  const tris = [];
  for (let y = 0; y < k; y++) {
    for (let x = 0; x < k; x++) {
      tris.push([id(x, y), id(x + 1, y), id(x + 1, y + 1)], [id(x, y), id(x, y + 1), id(x + 1, y + 1)]);
    }
  }
  // Values: vertices 0, edges in [1, 2), triangles in [2, 3) on a coarse grid
  // so ties happen; every face <= its cofaces.
  const value = new Map();
  const key = (s) => s.join(',');
  for (let v = 0; v < (k + 1) * (k + 1); v++) value.set(key([v]), 0);
  for (const t of tris) {
    for (const [a, b] of [[t[0], t[1]], [t[0], t[2]], [t[1], t[2]]]) {
      const e = [a, b].sort((p, q) => p - q);
      if (!value.has(key(e))) value.set(key(e), 1 + Math.floor(u() * 8) / 8);
    }
  }
  for (const t of tris) {
    const s = t.slice().sort((p, q) => p - q);
    let m = 0;
    for (const [a, b] of [[s[0], s[1]], [s[0], s[2]], [s[1], s[2]]]) m = Math.max(m, value.get(key([a, b])));
    value.set(key(s), Math.max(m, 2 + Math.floor(u() * 8) / 8));
  }
  return [...value.entries()].map(([kk, f]) => S(kk.split(',').map(Number), f));
}

/** Point3D[] from a flat xyz cloud. */
export function point3D(flat) {
  const out = [];
  for (let i = 0; i < flat.length; i += 3) out.push({ x: flat[i], y: flat[i + 1], z: flat[i + 2], weight: 0 });
  return out;
}

/**
 * Volume-optimal-cycle cases. `simplices` is an explicit list; `alpha` is a
 * Point3D[] whose weighted alpha complex (computeWeightedAlphaComplexFlat) is
 * the input. `pairs` are single-pair queries [birth, death] besides the
 * recorded most persistent pair and its perturbations.
 */
export function vocCases() {
  const triangle = [S([0], 0), S([1], 0), S([2], 0), S([0, 1], 1), S([1, 2], 1), S([0, 2], 2), S([0, 1, 2], 3)];
  const tetra = tetraBoundary(0, 1, 2, 3, [0, 1, 2, 4]);
  const square = [
    S([0], 0), S([1], 0), S([2], 0), S([3], 0),
    S([0, 1], 1), S([1, 2], 1), S([2, 3], 1), S([0, 3], 1), S([0, 2], 1.5),
    S([0, 1, 2], 2), S([0, 2, 3], 3),
  ];
  const twin = [...tetraBoundary(0, 1, 2, 3, [0, 1, 2, 4]), ...tetraBoundary(4, 5, 6, 7, [0, 1, 2, 4])];
  const planar = cloud(300, 2, 2300).reduce((acc, v, i, a) => { if (i % 2 === 0) acc.push({ x: v, y: a[i + 1], z: 0, weight: 0 }); return acc; }, []);
  return [
    { name: 'triangle_r2', ambientDim: 2, simplices: triangle, pairs: [[2, 3]] },
    { name: 'tetra_r3', ambientDim: 3, simplices: tetra, pairs: [[3, 4]] },
    { name: 'square_r2', ambientDim: 2, simplices: square, pairs: [[1.5, 2], [1, 3]] },
    // V1: the same complexes shuffled, vertex lists reversed, duplicates added
    { name: 'tetra_shuffled_reversed', ambientDim: 3, simplices: shuffled(tetra, 11).map((s) => S(s.vertices.slice().reverse(), s.filtration)) },
    { name: 'square_duplicates', ambientDim: 2, simplices: [...square, S([0, 2], 1.5), S([0, 2], 2.5), S([2, 1, 0], 2), S([3], 0)] },
    { name: 'negative_and_large_ids', ambientDim: 2, simplices: triangle.map((s) => S(s.vertices.map((v) => [-7, 1073741824, 5][v]), s.filtration)) },
    // V7, V8: two congruent cavities, equal (birth, death) pairs
    { name: 'twin_cavities', ambientDim: 3, simplices: twin, pairs: [[3, 4]] },
    { name: 'twin_cavities_shuffled', ambientDim: 3, simplices: shuffled(twin, 12), pairs: [[3, 4]] },
    // V12: ambientDim 1
    { name: 'line_r1', ambientDim: 1, simplices: lineComplex(30, 3131) },
    // V6: tied values on a triangulated grid
    { name: 'grid_triangulation_ties', ambientDim: 2, simplices: gridTriangulation(6, 6161) },
    { name: 'grid_triangulation_ties_shuffled', ambientDim: 2, simplices: shuffled(gridTriangulation(6, 6161), 13) },
    // V3, V14: alpha complexes
    { name: 'alpha_cube3d_200', ambientDim: 3, alpha: point3D(cloud(200, 3, 200)) },
    { name: 'alpha_sphere_120', ambientDim: 3, alpha: point3D(noisySphere(120, 121, 0.05)) },
    { name: 'alpha_planar_300', ambientDim: 2, alpha: planar },
    { name: 'alpha_cube3d_5000', ambientDim: 3, alpha: point3D(cloud(5000, 3, 5000)), large: true },
  ];
}

/** Inputs the old engine refused (V2) and refuses still. */
export function vocErrorCases() {
  const edge = [S([0], 0), S([1], 0), S([0, 1], 1)];
  const triangle = [S([0], 0), S([1], 0), S([2], 0), S([0, 1], 1), S([1, 2], 1), S([0, 2], 2), S([0, 1, 2], 3)];
  return [
    { name: 'missing_face', ambientDim: 2, simplices: [S([0, 1, 2], 1)] },
    { name: 'face_above_coface', ambientDim: 1, simplices: [S([0], 2), S([1], 0), S([0, 1], 1)] },
    { name: 'repeated_vertex', ambientDim: 2, simplices: [...edge, S([0, 0], 1)] },
    { name: 'above_ambient', ambientDim: 1, simplices: [...edge, S([2], 0), S([0, 2], 1), S([1, 2], 1), S([0, 1, 2], 2)] },
    { name: 'empty_simplex', ambientDim: 2, simplices: [...edge, S([], 1)] },
    { name: 'nan_value', ambientDim: 2, simplices: [S([0], 0), S([1], NaN), S([0, 1], 1)] },
    { name: 'infinite_value', ambientDim: 2, simplices: [S([0], 0), S([1], 0), S([0, 1], Infinity)] },
    { name: 'three_cofaces', ambientDim: 2, simplices: [
      S([0], 0), S([1], 0), S([2], 0), S([3], 0), S([4], 0),
      S([0, 1], 1), S([0, 2], 1), S([1, 2], 1), S([0, 3], 1), S([1, 3], 1), S([0, 4], 1), S([1, 4], 1),
      S([0, 1, 2], 2), S([0, 1, 3], 2), S([0, 1, 4], 2)] },
    { name: 'ambient_0', ambientDim: 0, simplices: triangle },
    { name: 'ambient_fractional', ambientDim: 1.5, simplices: triangle },
    { name: 'empty_complex_single', ambientDim: 2, simplices: [], single: [0, 1] },
    { name: 'infinite_death_single', ambientDim: 2, simplices: triangle, single: [2, Infinity] },
    { name: 'death_below_birth_single', ambientDim: 2, simplices: triangle, single: [3, 2] },
  ];
}
