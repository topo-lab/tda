// Seeded inputs for the no-GUDHI oracle (test/no_gudhi.test.mjs).
//
// The oracle (oracle.json, written by record.mjs) describes the engine BEFORE
// GUDHI was taken out of the WebAssembly module: the integration build
// `integrate/engine-2026-10` at f99fed34, where GUDHI's simplex tree still
// held the k-fold, ellipsoid, wing, box, Čech, ellipsoidal Čech and witness
// complexes (and every handle of them), GUDHI's Persistent_cohomology served
// getPersistentPairs, computePersistentBettiNumbers and cubical grids that
// are neither 2D nor 3D, GUDHI's Zigzag_persistence served
// computeZigzagPersistence and computeFilteredZigzagPersistence, and the
// reducer's dimension-0 pass transcribed GUDHI's union-find. Every case here
// is run through the public API of that build and its outputs are recorded;
// the test runs the same cases through the build under test.
//
// Deterministic on every platform: the generators of
// ../engine_routing/inputs.mjs (mulberry32, only +, -, *, /, Math.sqrt on its
// output) and the committed clouds in ../datasets. Changing a case changes its
// recorded digests: re-record with record.mjs against the build the oracle
// describes, never against the build under test.

import {
  cloud, dataset, uniform, simplexListCases, INVALID_FIELDS, MAX_PRIME,
} from '../engine_routing/inputs.mjs';

export const GENERATOR_VERSION = 1;

/** The coefficient fields every persistence call is recorded over. */
export const FIELDS = [2, 3, 5, 11, MAX_PRIME];

export { INVALID_FIELDS, MAX_PRIME };

/** Uniform integer in [0, k) from a seeded stream. */
function integers(seed) {
  const u = uniform(seed);
  return (k) => Math.floor(u() * k);
}

/** n points near the unit circle (rejection-sampled directions, radial noise). */
export function noisyCircle(n, seed, noise) {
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
export function noisySphere(n, seed, noise) {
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

/** A k^d lattice with spacing h (coordinates i * h, exact for h = 1 or dyadic h). */
export function lattice(k, d, h) {
  const out = [];
  const n = k ** d;
  for (let i = 0; i < n; i++) {
    let rest = i;
    for (let a = 0; a < d; a++) {
      out.push((rest % k) * h);
      rest = Math.floor(rest / k);
    }
  }
  return out;
}

/** A k x k grid of spacing h in the plane, embedded by `emb(x, y)`. */
export function embeddedGrid(k, h, emb) {
  const out = [];
  for (let j = 0; j < k; j++) for (let i = 0; i < k; i++) out.push(...emb(i * h, j * h));
  return out;
}

/** Unit normals of a noisy circle's points (exact-sampling mode of the wing complex). */
function radialNormals(points) {
  const out = [];
  for (let i = 0; i < points.length; i += 2) {
    const r = Math.sqrt(points[i] * points[i] + points[i + 1] * points[i + 1]);
    out.push(points[i] / r, points[i + 1] / r);
  }
  return out;
}

// ---------------------------------------------------------------------------
// Builders: every form (complex, Pipeline with and without simplices, Handle,
// and the two-call computePersistence of the complex)
// ---------------------------------------------------------------------------

/**
 * Builder cases. `builder` names the family (the recorder knows its three
 * entry points); `args` are the builder's own arguments, without coeffField or
 * options. `fields` defaults to FIELDS.
 */
export function builderCases() {
  const circle = dataset('noisy_circle_2d');
  const sphere40 = dataset('sphere_3d', 40);
  const sphere70 = dataset('sphere_3d', 70);
  const rings = dataset('dense_ring_sparse_ring_3d', 80);
  const dogbone = dataset('dogbone_2d', 50);
  const wingPts = noisyCircle(40, 4040, 0.05);
  const boxPts = noisyCircle(30, 3030, 0.1);
  const box3 = noisySphere(24, 2424, 0.1);
  const witnessPts = noisySphere(120, 120, 0.05);
  const witnessCircle = noisyCircle(200, 7200, 0.1);
  const cases = [];
  const add = (name, builder, args, opts = {}) => cases.push({ name, builder, args, fields: FIELDS, ...opts });

  // k-fold cover (order-k Delaunay mosaic; exact nerve)
  add('kfold_k1_cloud20', 'kfold', [cloud(20, 3, 2020), 1, undefined, 3]);
  add('kfold_k2_cloud18', 'kfold', [cloud(18, 3, 1818), 2, undefined, 3]);
  add('kfold_k3_cloud30_cut', 'kfold', [cloud(30, 3, 3030), 3, 0.15, 2]);
  add('kfold_k2_sphere40', 'kfold', [sphere40.points, 2, undefined, 3]);
  add('kfold_k2_dim1', 'kfold', [cloud(16, 3, 1616), 2, undefined, 1]);
  add('kfold_k4_cloud24_cut', 'kfold', [cloud(24, 3, 2424), 4, 0.3, 3], { fields: [2, 3] });

  // Rips-type ellipsoid complex (flag)
  add('ellipsoid_rips_circle', 'ellipsoidRips', [circle.points, 2, 8, 2, 2, 1.5]);
  add('ellipsoid_rips_pca_rings', 'ellipsoidRips', [rings.points, 3, 8, 'pca', 2, 0.8]);
  add('ellipsoid_rips_dogbone_dim3', 'ellipsoidRips', [dogbone.points, 2, 6, 3, 3, 0.9], { fields: [2, 3] });
  add('ellipsoid_rips_q1_is_rips', 'ellipsoidRips', [cloud(25, 2, 2525), 2, 5, 1, 2, 0.6]);
  add('ellipsoid_rips_dim0', 'ellipsoidRips', [cloud(12, 3, 1212), 3, 4, 2, 0, undefined], { fields: [2] });
  add('ellipsoid_rips_dim1_nocut', 'ellipsoidRips', [cloud(15, 2, 1515), 2, 4, 2, 1, undefined], { fields: [2, 3] });

  // Ellipsoidal Čech complex (nerve)
  add('ellipsoid_cech_circle', 'ellipsoidCech', [circle.points, 2, 8, 2, 2, 1.5]);
  add('ellipsoid_cech_sphere_pca', 'ellipsoidCech', [sphere40.points, 3, 8, 'pca', 2, 0.9], { fields: [2, 3] });
  add('ellipsoid_cech_cloud_dim3', 'ellipsoidCech', [cloud(18, 3, 1818), 3, 6, 2.5, 3, 0.8], { fields: [2, 3] });

  // Wing complex (2D flag)
  add('wing_circle_k6', 'wing', [wingPts, 1 / 3, Math.PI / 2, 6, 2, 1.0]);
  add('wing_circle_normals_dim3', 'wing', [wingPts, 0.5, Math.PI / 3, radialNormals(wingPts), 3, Infinity], { fields: [2, 3] });
  add('wing_dogbone_k5', 'wing', [dogbone.points, 0.25, Math.PI / 4, 5, 2, 0.8], { fields: [2, 3] });
  add('wing_dim0', 'wing', [wingPts.slice(0, 20), 1 / 3, Math.PI / 2, 4, 0, 1.0], { fields: [2] });

  // Box filtration (2D/3D; nerve by Helly)
  add('box_circle_2d', 'box', [boxPts, 2, 0.05, 0.5, 20, 2, false]);
  add('box_circle_2d_boxes', 'box', [boxPts.slice(0, 20), 2, 0.1, 0.5, undefined, 3, true], { fields: [2, 3] });
  add('box_sphere_3d', 'box', [box3, 3, 0.1, 0.5, undefined, 3, false]);
  add('box_alpha1_linf_rips', 'box', [cloud(20, 2, 2002), 2, 0.05, 1, undefined, 2, false], { fields: [2, 3] });
  add('box_alpha0_discrete', 'box', [cloud(10, 2, 1010), 2, 0.1, 0, undefined, 2, false], { fields: [2] });
  add('box_duplicates', 'box', [[0, 0, 0, 0, 1, 0, 1, 0, 0.5, 1], 2, 0.25, 0.5, undefined, 2, false], { fields: [2, 3] });
  add('box_dim1', 'box', [boxPts, 2, 0.05, 0.5, 20, 1, false], { fields: [2] });

  // Full Čech complex (radius); its Pipeline/Handle use Delaunay–Čech in 1-3D
  add('cech_circle', 'cech', [circle.points, 2, 0.45, 2]);
  add('cech_sphere_k3', 'cech', [sphere70.points, 3, 0.4, 3], { fields: [2, 3] });
  add('cech_rings', 'cech', [rings.points, 3, 0.25, 2], { fields: [2, 3] });
  add('cech_grid_9x9_h01', 'cech', [lattice(9, 2, 0.1), 2, 0.12, 3], { fields: [2, 3] });
  add('cech_4d_cloud', 'cech', [cloud(18, 4, 1804), 4, 0.6, 3]);
  add('cech_4d_lattice_h01', 'cech', [lattice(3, 4, 0.1), 4, 0.1, 3], { fields: [2, 3] });
  add('cech_5d_cloud', 'cech', [cloud(14, 5, 1405), 5, 0.7, 2], { fields: [2, 3] });
  // A 0.1-spaced grid embedded in R^4: mathematically equal enclosing balls
  // round apart, so the full Čech complex carried facet/coface inversions
  // (38 and 14 on the recorded build). Since 2026-10-13 the builder raises
  // such a coface to its faces' values (at most a few ulps; a face is never
  // lowered), so the complex is a filtration; these three entries were
  // re-recorded on the fixed build (inversions 0, the two-call leg returns
  // the diagram the refusal hid; the Pipeline diagrams are unchanged, the
  // affected classes being shorter than one ulp).
  add('cech_4d_grid9_rotated', 'cech', [embeddedGrid(9, 0.1, (x, y) => [0.6 * x, 0.8 * x, 0.8 * y, -0.6 * y]), 4, 0.12, 3], { fields: [2, 3] });
  add('cech_4d_grid7_diagonal', 'cech', [embeddedGrid(7, 0.1, (x, y) => [x, y, x, y]), 4, 0.15, 3], { fields: [2, 3, 5] });

  // Euclidean weak witness complex (complex only)
  add('witness_sphere', 'witness', [witnessPts, 3, 30, 0.1, 2]);
  add('witness_circle_dim3', 'witness', [witnessCircle, 2, 40, 0.05, 3]);
  add('witness_grid_ties', 'witness', [lattice(8, 2, 1), 2, 16, 1, 2]);
  add('witness_all_landmarks', 'witness', [cloud(25, 3, 2503), 3, 25, 0.02, 3]);
  add('witness_alpha_zero', 'witness', [cloud(60, 2, 6002), 2, 12, 0, 2]);
  add('witness_4d', 'witness', [cloud(80, 4, 8004), 4, 15, 0.2, 3]);
  add('witness_duplicates', 'witness', [[0, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 1, 0.5, 0.5], 2, 4, 0.5, 2]);

  // Builders whose complexes never went through the simplex tree: the
  // Pipeline / Handle pairs move only through the reducer's dimension-0 pass.
  const alphaPts = (pts) => {
    const out = [];
    for (let i = 0; i < pts.length; i += 3) out.push({ x: pts[i], y: pts[i + 1], z: pts[i + 2], weight: 0 });
    return out;
  };
  add('alpha_sphere_cut_components', 'alpha', [alphaPts(witnessPts.slice(0, 180)), 0.004]);
  add('alpha_cloud_full', 'alpha', [alphaPts(cloud(40, 3, 4003))]);
  add('delaunay_cech_circle_cut', 'delaunayCech', [circle.points, 2, 0.08, 2]);
  add('delaunay_cech_sphere', 'delaunayCech', [sphere70.points, 3, 0.5, 3]);
  add('rips_circle_cut_components', 'rips', [circle.points, 2, 0.12, 2]);
  add('rips_sphere_k3', 'rips', [sphere40.points, 3, 0.7, 3], { fields: [2, 3, 5] });
  return cases;
}

/** Builder inputs that must be refused (messages recorded on every form). */
export function builderErrorCases() {
  return [
    { name: 'kfold_coplanar', builder: 'kfold', args: [[0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0, 2, 3, 0], 1, undefined, 3] },
    { name: 'kfold_duplicate_point', builder: 'kfold', args: [[...cloud(8, 3, 808), 0.1, 0.2, 0.3, 0.1, 0.2, 0.3], 2, undefined, 3] },
    { name: 'kfold_negative_dim', builder: 'kfold', args: [cloud(8, 3, 808), 1, undefined, -1] },
    { name: 'kfold_too_few_points', builder: 'kfold', args: [cloud(4, 3, 404), 2, undefined, 3] },
    { name: 'kfold_bad_k', builder: 'kfold', args: [cloud(8, 3, 808), 0, undefined, 3] },
    { name: 'ellipsoid_rips_bad_dimension', builder: 'ellipsoidRips', args: [cloud(8, 4, 804), 4, 3, 2, 2, undefined] },
    { name: 'ellipsoid_rips_bad_k', builder: 'ellipsoidRips', args: [cloud(8, 2, 802), 2, 1, 2, 2, undefined] },
    { name: 'ellipsoid_rips_bad_ratio', builder: 'ellipsoidRips', args: [cloud(8, 2, 802), 2, 3, 0.5, 2, undefined] },
    { name: 'ellipsoid_cech_negative_dim', builder: 'ellipsoidCech', args: [cloud(8, 2, 802), 2, 3, 2, -1, undefined] },
    { name: 'ellipsoid_cech_bad_cutoff', builder: 'ellipsoidCech', args: [cloud(8, 2, 802), 2, 3, 2, 2, -1] },
    { name: 'wing_odd_length', builder: 'wing', args: [[0, 0, 1], 0.5, 1, 3, 2, Infinity] },
    { name: 'wing_bad_q', builder: 'wing', args: [cloud(8, 2, 802), 2, 1, 3, 2, Infinity] },
    { name: 'wing_bad_normals_length', builder: 'wing', args: [cloud(8, 2, 802), 0.5, 1, [1, 0, 0], 2, Infinity] },
    { name: 'wing_bad_max_eps', builder: 'wing', args: [cloud(8, 2, 802), 0.5, 1, 3, 2, -1] },
    { name: 'box_bad_dimension', builder: 'box', args: [cloud(8, 4, 804), 4, 0.1, 0.5, undefined, 2, false] },
    { name: 'box_bad_step', builder: 'box', args: [cloud(8, 2, 802), 2, 0, 0.5, undefined, 2, false] },
    { name: 'box_bad_alpha', builder: 'box', args: [cloud(8, 2, 802), 2, 0.1, 1.5, undefined, 2, false] },
    { name: 'box_tiny_step', builder: 'box', args: [[0, 0, 1e300, 1e300], 2, 1e-300, 0.5, undefined, 2, false] },
    { name: 'cech_one_point', builder: 'cech', args: [[0, 0], 2, 1, 2] },
    { name: 'cech_bad_radius', builder: 'cech', args: [cloud(8, 2, 802), 2, 0, 2] },
    { name: 'cech_4d_negative_dim', builder: 'cech', args: [cloud(8, 4, 804), 4, 0.5, -1] },
    { name: 'witness_zero_landmarks', builder: 'witness', args: [cloud(8, 2, 802), 2, 0, 0.1, 2] },
    { name: 'witness_negative_alpha', builder: 'witness', args: [cloud(8, 2, 802), 2, 3, -1, 2] },
    { name: 'witness_negative_dim', builder: 'witness', args: [cloud(8, 2, 802), 2, 3, 0.1, -1] },
    { name: 'witness_nan', builder: 'witness', args: [[0, 0, NaN, 1], 2, 1, 0.1, 2] },
  ];
}

// ---------------------------------------------------------------------------
// Explicit complexes: computePersistence, computeBettiNumbers, computeBettiCurve
// ---------------------------------------------------------------------------

const S = (vertices, filtration) => ({ vertices, filtration });

/** Every face of `vertices` at `value`. */
function closure(vertices, value) {
  const out = [];
  const k = vertices.length;
  for (let mask = 1; mask < 1 << k; mask++) out.push(S(vertices.filter((_, j) => mask & (1 << j)), value));
  return out;
}

/**
 * Closed monotone complexes (Simplex[] lists) for the explicit-complex
 * functions: many components with tied values (the dimension-0 pass and the
 * order of the essential classes), torsion, signed zeros and infinities.
 */
export function explicitComplexCases() {
  const cases = [];
  const add = (name, simplices, fields = FIELDS) => cases.push({ name, simplices, fields });
  // Ten components at value 0, merged by edges of tied and distinct values.
  {
    const s = [];
    for (let v = 0; v < 10; v++) s.push(S([v], 0));
    s.push(S([0, 1], 1), S([2, 3], 1), S([4, 5], 1), S([1, 2], 2), S([6, 7], 2), S([3, 4], 3));
    add('ten_components_tied_vertices', s);
  }
  // Vertices born at different values, merged in an order that kills the
  // younger of two components on a tie in the edge value.
  {
    const s = [S([0], 0.5), S([1], 0), S([2], 0.5), S([3], 0.25), S([4], 0), S([5], 1)];
    s.push(S([0, 1], 1), S([2, 3], 1), S([1, 2], 1), S([3, 4], 2), S([4, 5], 2), S([0, 5], 3), S([1, 5], 3));
    s.push(S([0, 1, 5], 3));
    add('elder_rule_ties', s);
  }
  // Signed zeros and infinities.
  add('signed_zero_components', [S([0], -0), S([1], 0), S([2], -0), S([3], 0), S([0, 1], 0), S([2, 3], -0), S([1, 2], 1)]);
  add('infinite_values_components', [S([0], 0), S([1], 0), S([2], Infinity), S([3], -Infinity), S([0, 1], 1), S([1, 3], 2), S([0, 3], Infinity), S([0, 1, 3], Infinity)]);
  // RP^2 (torsion in Z), triangulated with 6 vertices, everything at once and staggered.
  const RP2 = [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 5], [0, 1, 5], [1, 2, 4], [2, 3, 5], [1, 3, 4], [1, 3, 5], [2, 4, 5]];
  const closeAll = (tris, valueOf) => {
    const best = new Map();
    tris.forEach((t, i) => {
      for (const f of closure(t, valueOf(i))) {
        const key = f.vertices.join(',');
        if (!best.has(key) || f.filtration < best.get(key).filtration) best.set(key, f);
      }
    });
    return [...best.values()];
  };
  add('rp2_staggered', closeAll(RP2, (i) => 1 + i / 10));
  add('rp2_all_at_zero', closeAll(RP2, () => 0));
  // Two disjoint spheres (octahedra) and a few loose vertices.
  const OCT = [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 1, 4], [5, 1, 2], [5, 2, 3], [5, 3, 4], [5, 1, 4]];
  add('two_octahedra_and_points', [
    ...closeAll(OCT, (i) => i / 8),
    ...closeAll(OCT.map((t) => t.map((v) => v + 10)), (i) => 0.5 + i / 8),
    S([30], 0.25), S([31], 0.25),
  ]);
  // Random closed complexes with many ties (integer values).
  for (const [nv, nt, seed] of [[30, 120, 30120], [60, 400, 60400]]) {
    const r = integers(seed);
    const tris = [];
    for (let i = 0; i < nt; i++) {
      const a = r(nv), b = r(nv), c = r(nv);
      if (a === b || b === c || a === c) continue;
      tris.push([a, b, c].sort((x, y) => x - y));
    }
    add(`random_triangles_${nv}v_ties`, closeAll(tris, () => 1 + r(4)));
  }
  return cases;
}

/** Betti grids for computeBettiCurve and values for computeBettiNumbers. */
export const BETTI_VALUES = [-Infinity, -0, 0, 0.25, 0.5, 1, 1.5, 2, 3, 4, Infinity];

// ---------------------------------------------------------------------------
// Raw module exports: getPersistentPairs, computePersistentBettiNumbers(+Number)
// ---------------------------------------------------------------------------

/**
 * Simplex lists for the raw exports, which read them as GUDHI's
 * insert_simplex_and_subfaces did (missing faces implied at the smallest
 * value of a listed coface, a face valued above a coface lowered, repeats
 * merged): the engine-routing lists plus the explicit complexes above.
 */
export function rawListCases() {
  const out = [];
  for (const c of simplexListCases()) {
    // The raw exports take embind SimplexData: vertex ids must fit an int.
    out.push({ name: `er_${c.name}`, simplices: c.simplices, fields: c.fields });
  }
  for (const c of explicitComplexCases()) out.push({ name: `ex_${c.name}`, simplices: c.simplices, fields: c.fields });
  return out;
}

/** Persistent Betti windows [birth, death] recorded for every raw list. */
export const PERSISTENT_BETTI_WINDOWS = [[0, 0], [0, 1], [0.5, 2], [1, 1], [1, 3], [2, Infinity], [-Infinity, Infinity]];

// ---------------------------------------------------------------------------
// Cubical persistence on grids that are neither 2D nor 3D (GUDHI's bitmap
// before), with 2D and 3D controls (the Rust core, before and after)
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

export function cubicalCases() {
  const cases = [];
  const add = (name, dims, data, fields = FIELDS) => cases.push({ name, dims, data, fields });
  add('line_1', [1], [0.5]);
  add('line_2', [2], [1, 0]);
  add('line_50_random', [50], grid([50], 50));
  add('line_40_levels3_ties', [40], grid([40], 4040, 3));
  add('line_30_plateau', [30], new Array(30).fill(2));
  add('line_25_negative_zero', [25], grid([25], 2525).map((v, i) => (i % 3 === 0 ? -v : i % 5 === 0 ? 0 : v)));
  add('line_9_signed_zeros', [9], [0, -0, 1, -0, 0, 2, -0, -0, 0]);
  add('hypercube_4x4x4x4_random', [4, 4, 4, 4], grid([4, 4, 4, 4], 4444));
  add('hypercube_3x3x3x3_levels2', [3, 3, 3, 3], grid([3, 3, 3, 3], 3333, 2));
  add('hypercube_2x3x2x3_levels3', [2, 3, 2, 3], grid([2, 3, 2, 3], 2323, 3));
  add('hypercube_1x4x1x5', [1, 4, 1, 5], grid([1, 4, 1, 5], 1415));
  add('hypercube_4d_hollow', [4, 4, 4, 4], (() => {
    const out = [];
    for (let i = 0; i < 256; i++) {
      const c = [i % 4, Math.floor(i / 4) % 4, Math.floor(i / 16) % 4, Math.floor(i / 64)];
      out.push(c.some((x) => x === 0 || x === 3) ? 0 : 1);
    }
    return out;
  })());
  add('penteract_2x2x2x2x2', [2, 2, 2, 2, 2], grid([2, 2, 2, 2, 2], 22222));
  add('penteract_3x2x2x2x3_levels4', [3, 2, 2, 2, 3], grid([3, 2, 2, 2, 3], 32223, 4));
  add('grid_6d_2x2x2x2x2x2', [2, 2, 2, 2, 2, 2], grid([2, 2, 2, 2, 2, 2], 222222), [2, 3]);
  add('control_2d_ring', [5, 5], [100, 100, 100, 100, 100, 100, 0, 0, 0, 100, 100, 0, 100, 0, 100, 100, 0, 0, 0, 100, 100, 100, 100, 100, 100]);
  add('control_3d_random', [5, 6, 7], grid([5, 6, 7], 567));
  return cases;
}

export function cubicalErrorCases() {
  return [
    { name: 'empty_dims', dims: [], data: [1] },
    { name: 'zero_extent_4d', dims: [2, 0, 2, 2], data: [] },
    { name: 'size_mismatch_1d', dims: [5], data: [1, 2, 3] },
    { name: 'size_mismatch_4d', dims: [2, 2, 2, 2], data: new Array(15).fill(0) },
    { name: 'nan_1d', dims: [3], data: [0, NaN, 1] },
    { name: 'nan_4d', dims: [2, 2, 2, 2], data: [...new Array(15).fill(0), NaN] },
    { name: 'fractional_extent', dims: [2.5, 2], data: [0, 1, 2, 3, 4] },
  ];
}

// ---------------------------------------------------------------------------
// Zigzag persistence
// ---------------------------------------------------------------------------

const ins = (cell, boundary, dimension, filtration) => ({ op_type: 0, cell_id: cell, boundary, dimension, filtration });
const rem = (cell, filtration) => ({ op_type: 1, cell_id: cell, boundary: [], dimension: 0, filtration });

/** The Rips complex (dimension <= 2) of a small cloud, faces before cofaces by value. */
function smallRips(points, dim, r) {
  const n = points.length / dim;
  const d = (i, j) => {
    let s = 0;
    for (let a = 0; a < dim; a++) { const t = points[i * dim + a] - points[j * dim + a]; s += t * t; }
    return Math.sqrt(s);
  };
  const out = [];
  for (let i = 0; i < n; i++) out.push({ vertices: [i], filtration: 0 });
  const adj = new Map();
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
    const v = d(i, j);
    if (v <= r) { out.push({ vertices: [i, j], filtration: v }); adj.set(`${i},${j}`, v); }
  }
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) for (let k = j + 1; k < n; k++) {
    const a = adj.get(`${i},${j}`), b = adj.get(`${j},${k}`), c = adj.get(`${i},${k}`);
    if (a !== undefined && b !== undefined && c !== undefined) out.push({ vertices: [i, j, k], filtration: Math.max(a, b, c) });
  }
  return out;
}

function faceIds(simplices) {
  const idOf = new Map(simplices.map((s, i) => [s.vertices.join(','), i]));
  return simplices.map((s) => (s.vertices.length === 1 ? [] : s.vertices.map((_, j) => idOf.get(s.vertices.filter((_, k) => k !== j).join(',')))));
}

/** Sliding-window zigzag (the benchmark's shape). Filtration value = step. */
function windowOps(points, dim, r, w) {
  const simplices = smallRips(points, dim, r);
  const bd = faceIds(simplices);
  const n = points.length / dim;
  const byMax = new Map(), byMin = new Map();
  simplices.forEach((s, i) => {
    const mx = Math.max(...s.vertices), mn = Math.min(...s.vertices);
    if (mx - mn >= w) return;
    if (!byMax.has(mx)) byMax.set(mx, []);
    if (!byMin.has(mn)) byMin.set(mn, []);
    byMax.get(mx).push(i);
    byMin.get(mn).push(i);
  });
  const dimOf = (i) => simplices[i].vertices.length - 1;
  const ops = [];
  let t = 0;
  for (let v = 0; v < w; v++) for (const i of [...(byMax.get(v) ?? [])].sort((a, b) => dimOf(a) - dimOf(b))) ops.push(ins(i, bd[i], dimOf(i), t));
  for (let k = 0; k + w < n; k++) {
    t++;
    for (const i of [...(byMin.get(k) ?? [])].sort((a, b) => dimOf(b) - dimOf(a))) ops.push(rem(i, t));
    t++;
    for (const i of [...(byMax.get(k + w) ?? [])].sort((a, b) => dimOf(a) - dimOf(b))) ops.push(ins(i, bd[i], dimOf(i), t));
  }
  return ops;
}

/** Insert in filtration order, then remove and re-insert the upper part `cycles` times. */
function updownOps(points, dim, r, rLo, cycles) {
  const simplices = smallRips(points, dim, r);
  const bd = faceIds(simplices);
  const dimOf = (i) => simplices[i].vertices.length - 1;
  const order = simplices.map((_, i) => i).sort((a, b) => simplices[a].filtration - simplices[b].filtration || dimOf(a) - dimOf(b));
  const ops = [];
  let t = 0;
  for (const i of order) ops.push(ins(i, bd[i], dimOf(i), t));
  const upper = order.filter((i) => simplices[i].filtration > rLo);
  for (let c = 0; c < cycles; c++) {
    t++;
    for (let j = upper.length - 1; j >= 0; j--) ops.push(rem(upper[j], t));
    if (c + 1 < cycles) {
      t++;
      for (const i of upper) ops.push(ins(i, bd[i], dimOf(i), t));
    }
  }
  return ops;
}

/** Insert-only, values = the Rips values (filtered path: real values). */
function insertOps(points, dim, r) {
  const simplices = smallRips(points, dim, r);
  const bd = faceIds(simplices);
  const dimOf = (i) => simplices[i].vertices.length - 1;
  return simplices.map((_, i) => i)
    .sort((a, b) => simplices[a].filtration - simplices[b].filtration || dimOf(a) - dimOf(b))
    .map((i) => ins(i, bd[i], dimOf(i), simplices[i].filtration));
}

export function zigzagCases() {
  const cases = [];
  const add = (name, ops) => cases.push({ name, ops });
  // GUDHI's documented example (zigzag_persistence user manual, the filtration of its figure).
  add('gudhi_doc_example', [
    ins(0, [], 0, 0.1), ins(1, [], 0, 0.1), ins(2, [], 0, 0.1), ins(3, [0, 1], 1, 0.3), ins(4, [1, 2], 1, 0.4),
    ins(5, [], 0, 0.4), ins(6, [0, 2], 1, 0.4), ins(7, [2, 5], 1, 0.6), ins(8, [1, 5], 1, 0.6),
    ins(9, [6, 3, 4], 2, 0.8), rem(9, 1.0), rem(8, 1.2), rem(7, 1.4), rem(3, 1.6),
  ]);
  add('vertex_only', [ins(0, [], 0, 0), ins(1, [], 0, 1), rem(0, 2), ins(2, [], 0, 3)]);
  add('edge_appears_and_vanishes', [ins(0, [], 0, 0), ins(1, [], 0, 0), ins(2, [0, 1], 1, 1), rem(2, 2), ins(2, [0, 1], 1, 3), rem(2, 4), rem(1, 5)]);
  add('triangle_boundary_unordered', [ins(0, [], 0, 0), ins(1, [], 0, 0), ins(2, [], 0, 0), ins(3, [1, 0], 1, 1), ins(4, [2, 1], 1, 1), ins(5, [0, 2], 1, 1), ins(6, [5, 3, 4], 2, 2), rem(6, 3), rem(5, 4)]);
  add('window_circle_40', windowOps(noisyCircle(40, 4040, 0.1), 2, 0.5, 8));
  add('window_circle_120', windowOps(noisyCircle(120, 1201, 0.05), 2, 0.2, 15));
  add('updown_cloud_30', updownOps(cloud(30, 2, 3002), 2, 0.4, 0.25, 3));
  add('insert_only_cloud_25', insertOps(cloud(25, 2, 2502), 2, 0.45));
  add('repeated_reinsertion', (() => {
    const ops = [ins(0, [], 0, 0), ins(1, [], 0, 0), ins(2, [], 0, 0)];
    let t = 1;
    for (let c = 0; c < 5; c++) {
      ops.push(ins(10, [0, 1], 1, t), ins(11, [1, 2], 1, t), ins(12, [0, 2], 1, t));
      t++;
      ops.push(ins(20, [10, 11, 12], 2, t));
      t++;
      ops.push(rem(20, t), rem(12, t), rem(11, t), rem(10, t));
      t++;
    }
    return ops;
  })());
  return cases;
}

/** Zigzag inputs the engine must refuse (or that the wrapper refuses). */
export function zigzagErrorCases() {
  return [
    { name: 'empty', ops: [] },
    { name: 'bad_op_type', ops: [{ op_type: 2, cell_id: 0, boundary: [], dimension: 0, filtration: 0 }] },
    { name: 'unknown_face', ops: [ins(0, [], 0, 0), ins(1, [5], 1, 1)] },
    { name: 'remove_unknown', ops: [ins(0, [], 0, 0), rem(3, 1)] },
    { name: 'negative_dimension', ops: [ins(0, [], -1, 0)] },
    { name: 'fractional_cell_id', ops: [ins(0.5, [], 0, 0)] },
  ];
}

// ---------------------------------------------------------------------------
// Rips representatives (validity only: unaffected by this change)
// ---------------------------------------------------------------------------

export function representativeCases() {
  const circle = dataset('noisy_circle_2d');
  return [
    { name: 'circle_cycles', points: circle.points, dim: 2, maxDim: 1, threshold: Infinity, kind: 'cycles', fields: [2, 3] },
    { name: 'circle_cocycles', points: circle.points, dim: 2, maxDim: 1, threshold: Infinity, kind: 'cocycles', fields: [2, 5] },
    { name: 'sphere_h2_cycles', points: dataset('sphere_3d', 40).points, dim: 3, maxDim: 2, threshold: Infinity, kind: 'cycles', fields: [2] },
  ];
}
