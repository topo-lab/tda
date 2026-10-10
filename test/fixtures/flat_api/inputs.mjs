// Seeded inputs for the flat-API oracle (test/flat_api.test.mjs).
//
// The oracle (oracle.json, written by record.mjs) describes the engine BEFORE
// the builders were moved off GUDHI's simplex tree and before the public API
// switched to typed arrays: a build of feat/engine-routing at 07d79435. Every
// case here is run through that build's public API and its outputs are
// recorded; the test runs the same cases through the new API.
//
// Most cases are the engine-routing ones (../engine_routing/inputs.mjs, the
// same seeded generators); the ones added here cover what that oracle did not
// need: the Rips complexes themselves at every simplex-dimension cap, the
// cubical complexes cell by cell, Betti numbers and curves on every complex,
// and larger complexes for the reducer.
//
// Deterministic on every platform: mulberry32 and only +, -, *, / and
// Math.sqrt on its output. Changing a case changes its recorded digests:
// re-record with record.mjs against the build the oracle describes, never
// against the build under test.

import {
  cloud, uniform, dataset, distanceMatrix, ripsCases as routingRipsCases,
  ripsMatrixCases as routingRipsMatrixCases, cubicalCases as routingCubicalCases,
  simplexListCases, builderCases, FIELDS_SMALL, MAX_PRIME,
} from '../engine_routing/inputs.mjs';

export { simplexListCases, builderCases, FIELDS_SMALL, MAX_PRIME };

export const GENERATOR_VERSION = 1;

/** n points on a torus (R = 1, r = 0.4) in R^3 with uniform noise, from uniform angles mapped without trig. */
function torus(n, seed, noise) {
  const u = uniform(seed);
  const out = [];
  // Points on the unit circle without Math.sin/Math.cos: rejection-sampled
  // directions, normalized with Math.sqrt.
  const direction = () => {
    for (;;) {
      const x = 2 * u() - 1, y = 2 * u() - 1;
      const r2 = x * x + y * y;
      if (r2 <= 1 && r2 > 1e-6) {
        const s = 1 / Math.sqrt(r2);
        return [x * s, y * s];
      }
    }
  };
  for (let i = 0; i < n; i++) {
    const [c1, s1] = direction();
    const [c2, s2] = direction();
    const rr = 1 + 0.4 * c2;
    out.push(
      rr * c1 + noise * (2 * u() - 1),
      rr * s1 + noise * (2 * u() - 1),
      0.4 * s2 + noise * (2 * u() - 1),
    );
  }
  return out;
}

/** k x k integer grid in the plane (massive distance ties). */
function grid2(k) {
  const out = [];
  for (let y = 0; y < k; y++) for (let x = 0; x < k; x++) out.push(x, y);
  return out;
}

/**
 * Rips complex cases: computeRipsComplex(points, dim, threshold, k) for every
 * threshold and every cap k in `ks`. The engine-routing cases plus the caps
 * and sizes the complex builder must get right.
 */
export function ripsComplexCases() {
  const cases = routingRipsCases().map((c) => ({ name: c.name, points: c.points, dim: c.dim, thresholds: c.thresholds, ks: c.ks }));
  const add = (name, points, dim, thresholds, ks) => cases.push({ name, points, dim, thresholds, ks });
  const circle = dataset('noisy_circle_2d');
  add('noisy_circle_2d_caps', circle.points, 2, [0.5, Infinity], [0, 1, 3]);
  add('complete_12_cap_6', cloud(12, 3, 1212), 3, [Infinity], [4, 6, 11, 40]);
  add('complete_20_cap_5', cloud(20, 2, 2020), 2, [Infinity, 0.45], [5]);
  add('integer_grid_8x8_ties', grid2(8), 2, [1, Math.SQRT2, 2, Infinity], [1, 2, 3]);
  add('triplicated_points', [...cloud(15, 2, 1515), ...cloud(15, 2, 1515), ...cloud(15, 2, 1515)], 2, [0, 0.3, Infinity], [3]);
  add('torus_400_r0.5', torus(400, 400, 0.02), 3, [0.5], [3]);
  add('torus_1000_r0.25', torus(1000, 1000, 0.02), 3, [0.25], [2, 3]);
  add('uniform_6d_40', cloud(40, 6, 640), 6, [1.0], [4]);
  add('single_point', [0.5, 0.25, 1], 3, [1, Infinity], [0, 3]);
  return cases;
}

/** Rips builder input every entry point must refuse (or that the old engine accepted); messages recorded. */
export function ripsComplexErrorCases() {
  return [
    { name: 'empty', points: [], dim: 2, threshold: 1, k: 2 },
    { name: 'nan_coordinate', points: [0, 0, NaN, 1], dim: 2, threshold: 1, k: 2 },
    { name: 'infinite_coordinate', points: [0, 0, Infinity, 1], dim: 2, threshold: 1, k: 2 },
    { name: 'length_not_multiple', points: [0, 0, 1], dim: 2, threshold: 1, k: 2 },
    { name: 'dimension_zero', points: [0, 0, 1, 1], dim: 0, threshold: 1, k: 2 },
    { name: 'negative_threshold', points: [0, 0, 1, 1], dim: 2, threshold: -1, k: 2 },
    { name: 'zero_threshold', points: [0, 0, 1, 1], dim: 2, threshold: 0, k: 2 },
    { name: 'nan_threshold', points: [0, 0, 1, 1], dim: 2, threshold: NaN, k: 2 },
    { name: 'negative_cap', points: [0, 0, 1, 1], dim: 2, threshold: 1, k: -1 },
    { name: 'fractional_cap', points: [0, 0, 1, 1, 2, 2], dim: 2, threshold: 5, k: 1.5 },
  ];
}

/** Distance-matrix Rips complex cases: the engine-routing ones plus caps and ties. */
export function ripsMatrixComplexCases() {
  const cases = routingRipsMatrixCases().map((c) => ({ name: c.name, matrix: c.matrix, n: c.n, thresholds: c.thresholds, ks: c.ks }));
  const add = (name, matrix, n, thresholds, ks) => cases.push({ name, matrix, n, thresholds, ks });
  const sphere = dataset('sphere_3d', 50);
  add('sphere_3d_50_matrix_caps', distanceMatrix(sphere.points, 3), 50, [0.7, Infinity], [0, 1, 4]);
  {
    // All off-diagonal distances equal: every simplex ties with every other of its dimension.
    const n = 9;
    const m = new Array(n * n).fill(1);
    for (let i = 0; i < n; i++) m[i * n + i] = 0;
    add('all_distances_equal_9', m, n, [1, Infinity], [3]);
  }
  return cases;
}

export function ripsMatrixComplexErrorCases() {
  return [
    { name: 'one_point', matrix: [0], n: 1 },
    { name: 'size_mismatch', matrix: [0, 1, 1, 0, 0], n: 2 },
    { name: 'nan_entry', matrix: [0, NaN, NaN, 0], n: 2 },
    { name: 'negative_entry', matrix: [0, -1, -1, 0], n: 2 },
    { name: 'negative_entry_upper_only', matrix: [0, -1, 2, 0], n: 2 },
    { name: 'empty', matrix: [], n: 0 },
  ];
}

/** Cubical complex cases: the engine-routing grids (1D to 4D) plus signed zeros and larger grids. */
export function cubicalComplexCases() {
  const cases = routingCubicalCases().map((c) => ({ name: c.name, dims: c.dims, data: c.data }));
  const u = uniform(4242);
  const signed = Array.from({ length: 36 }, (_, i) => (i % 3 === 0 ? -0 : i % 3 === 1 ? 0 : 1));
  cases.push({ name: 'signed_zeros_6x6', dims: [6, 6], data: signed });
  cases.push({ name: 'signed_zeros_3x3x4', dims: [3, 3, 4], data: Array.from({ length: 36 }, (_, i) => ((i * 7) % 5 === 0 ? -0 : (i * 7) % 5 === 1 ? 0 : 2)) });
  cases.push({ name: 'infinite_negative_values', dims: [5, 4], data: Array.from({ length: 20 }, (_, i) => (i % 4 === 0 ? -1e300 : u())) });
  cases.push({ name: 'random_128x96', dims: [128, 96], data: Array.from({ length: 128 * 96 }, () => u()) });
  cases.push({ name: 'levels5_40x30x20', dims: [40, 30, 20], data: Array.from({ length: 40 * 30 * 20 }, () => Math.floor(5 * u())) });
  cases.push({ name: 'line_2', dims: [2], data: [1, 0] });
  cases.push({ name: 'five_d_3x2x2x2x3', dims: [3, 2, 2, 2, 3], data: Array.from({ length: 72 }, () => u()) });
  return cases;
}

export function cubicalComplexErrorCases() {
  return [
    { name: 'size_mismatch', dims: [3, 3], data: [1, 2, 3] },
    { name: 'nan_value', dims: [2, 2], data: [0, NaN, 1, 2] },
    { name: 'infinite_value', dims: [2, 2], data: [0, Infinity, 1, 2] },
    { name: 'zero_extent', dims: [0, 3], data: [] },
    { name: 'empty_dims', dims: [], data: [1] },
    { name: 'fractional_extent', dims: [2.5, 2], data: [1, 2, 3, 4, 5] },
  ];
}

/**
 * Larger explicit complexes for computePersistence and the Betti functions:
 * Rips complexes of the bench's torus at a smaller size, built by the old
 * computeRipsComplex and handed back as simplex lists.
 */
export function largeComplexCases() {
  return [
    { name: 'rips_torus_300_k3', points: torus(300, 300, 0.02), dim: 3, threshold: 0.55, k: 3, fields: [2, 3] },
    { name: 'rips_circle_k2', points: dataset('noisy_circle_2d').points, dim: 2, threshold: 1.2, k: 2, fields: [2, 3, 5, 11, MAX_PRIME] },
    { name: 'rips_uniform_4d_60_k4', points: cloud(60, 4, 4060), dim: 4, threshold: 0.7, k: 4, fields: [2, 3] },
  ];
}

/**
 * Filtration values at which to evaluate Betti numbers: below the smallest
 * value, every distinct value up to `limit` of them (birth == t counts,
 * death == t does not), midpoints, the largest value and +Infinity.
 */
export function bettiValues(values, limit = 12) {
  const finite = [...new Set(values.filter((v) => Number.isFinite(v)))].sort((a, b) => a - b);
  if (finite.length === 0) return [Infinity];
  const out = [finite[0] - 1];
  const step = Math.max(1, Math.floor(finite.length / limit));
  for (let i = 0; i < finite.length; i += step) {
    out.push(finite[i]);
    if (i + 1 < finite.length) out.push((finite[i] + finite[i + 1]) / 2);
  }
  out.push(finite[finite.length - 1], Infinity);
  return out;
}

/** A Betti-curve grid from the values above, finite only, in a scrambled order. */
export function bettiGrid(values) {
  const finite = bettiValues(values, 20).filter((v) => Number.isFinite(v));
  const out = [];
  for (let i = 0; i < finite.length; i += 2) out.push(finite[i]);
  for (let i = finite.length - 1 - (finite.length % 2 === 0 ? 0 : 1); i >= 1; i -= 2) out.push(finite[i]);
  return out;
}
