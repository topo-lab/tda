// Seeded inputs for the weighted alpha oracle (test/alpha_oracle.test.mjs).
//
// Deterministic on every platform: a 32-bit integer PRNG (mulberry32) and only
// +, -, *, / and Math.sqrt (correctly rounded) on its output. No Math.sin,
// Math.cos or Math.log, whose last bits are implementation-defined.
//
// Every case names the failure-list items (F1..F29, listed at the top of
// test/alpha_oracle.test.mjs) it is there to catch. Changing a case changes
// its recorded digests: re-record with record.mjs against the build the
// oracle is meant to describe, never against the build under test.

export const GENERATOR_VERSION = 1;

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
function uniform(seed) {
  const next = mulberry32(seed);
  return () => (next() * 2097152 + (next() >>> 11)) / 9007199254740992;
}

const P = (x, y, z, weight = 0) => ({ x, y, z, weight });

function cube(n, seed, weightMax = 0, scale = 1, offset = 0) {
  const u = uniform(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const x = offset + scale * u();
    const y = offset + scale * u();
    const z = offset + scale * u();
    out.push(P(x, y, z, weightMax * u()));
  }
  return out;
}

/** Points on the unit sphere (rejection-sampled direction, normalized), radial noise. */
function shell(n, seed, noise) {
  const u = uniform(seed);
  const out = [];
  while (out.length < n) {
    const x = 2 * u() - 1, y = 2 * u() - 1, z = 2 * u() - 1;
    const r2 = x * x + y * y + z * z;
    if (r2 > 1 || r2 < 1e-6) continue;
    const s = (1 + noise * (2 * u() - 1)) / Math.sqrt(r2);
    out.push(P(s * x, s * y, s * z));
  }
  return out;
}

function grid(k, weightOf = () => 0) {
  const out = [];
  for (let x = 0; x < k; x++)
    for (let y = 0; y < k; y++)
      for (let z = 0; z < k; z++) out.push(P(x, y, z, weightOf(x, y, z)));
  return out;
}

/** Face-centred cubic: integer points with an even coordinate sum. */
function fcc(k) {
  const out = [];
  for (let x = 0; x < k; x++)
    for (let y = 0; y < k; y++)
      for (let z = 0; z < k; z++) if ((x + y + z) % 2 === 0) out.push(P(x, y, z));
  return out;
}

/** Body-centred cubic: the integer grid plus cube centres. */
function bcc(k) {
  const out = grid(k);
  for (let x = 0; x + 1 < k; x++)
    for (let y = 0; y + 1 < k; y++)
      for (let z = 0; z + 1 < k; z++) out.push(P(x + 0.5, y + 0.5, z + 0.5));
  return out;
}

/** Points on the plane spanned by a, b through o (exactly coplanar in exact
 * arithmetic, and the rank test sees them as coplanar). */
function tiltedPlane(n, seed, weightMax) {
  const u = uniform(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const s = 4 * u() - 2, t = 4 * u() - 2;
    // a = (1, 0, 1), b = (0, 1, 0.5): integer-ish directions keep the points
    // on the plane to within one rounding of s and t.
    out.push(P(s, t, s + 0.5 * t, weightMax * u()));
  }
  return out;
}

const FIELDS = [2, 3, 5, 11];

/**
 * The oracle cases. `maxSquaredRadius` is passed as given (undefined means
 * unbounded). `full: true` stores the whole stream in the oracle file, so the
 * small cases can be read by eye. `deterministic: false` marks input that
 * today's builder does not reproduce from call to call (see the case note);
 * for those only counts are recorded and the test checks invariants instead.
 */
export function oracleCases() {
  const cases = [];
  const add = (name, points, opts = {}) =>
    cases.push({ name, points, maxSquaredRadius: undefined, fields: FIELDS, full: false, deterministic: true, ...opts });

  // --- rank 0: coincident (F7, F10, F5)
  add('one_point', [P(0.5, -1, 2)], { full: true, covers: 'F5 F7 F10 F26' });
  add('one_point_weighted', [P(1, 2, 3, 0.25)], { full: true, covers: 'F7 F8 F10 F26' });
  add('coincident_three_weighted', [P(1, 1, 1, 0.1), P(1, 1, 1, 0.3), P(1, 1, 1, 0.2)], { full: true, covers: 'F7 F11' });
  add('coincident_tied_max_weight', [P(2, 2, 2, 0.2), P(2, 2, 2, 0.2), P(2, 2, 2, 0.1)], { full: true, covers: 'F7 F11 F13' });

  // --- rank 1: collinear (F7, F8, F10, F13)
  add('two_points', [P(0, 0, 0), P(1, 0, 0)], { full: true, covers: 'F7 F10' });
  add('three_collinear_middle_hidden', [P(0, 0, 0, 3), P(1, 0, 0, 0), P(2, 0, 0, 3)], { full: true, covers: 'F7 F8' });
  add('collinear_tilted_weighted_8', (() => {
    const u = uniform(8);
    const out = [];
    for (let i = 0; i < 8; i++) { const t = 3 * u() - 1; out.push(P(t, 2 * t, -t, 0.05 * u())); }
    return out;
  })(), { full: true, covers: 'F7 F8' });
  add('collinear_equal_spacing_10', Array.from({ length: 10 }, (_, i) => P(i, 0, 0)), { full: true, covers: 'F7 F12 F13' });

  // --- rank 2: coplanar (F7, F8, F12)
  add('triangle_only', [P(0, 0, 0), P(1, 0, 0), P(0, 1, 0)], { full: true, covers: 'F7 F10' });
  add('square_cocircular', [P(0, 0, 0), P(1, 0, 0), P(0, 1, 0), P(1, 1, 0)], { full: true, covers: 'F7 F10 F12 F13' });
  add('coplanar_dominant_weight', [P(0, 0, 0, 0), P(1, 0, 0, 0), P(0, 1, 0, 0), P(0.3, 0.3, 0, 4)], { full: true, covers: 'F7 F8' });
  add('coplanar_tilted_weighted_20', tiltedPlane(20, 20, 0.05), { covers: 'F7 F8' });
  add('coplanar_grid_6x6', (() => { const o = []; for (let x = 0; x < 6; x++) for (let y = 0; y < 6; y++) o.push(P(x, y, 0)); return o; })(), { covers: 'F7 F12 F13' });

  // --- rank 3, smallest sizes (F10, F17)
  add('tetra_4', [P(0, 0, 0), P(1, 0, 0), P(0, 1, 0), P(0, 0, 1)], { full: true, covers: 'F10' });
  add('tetra_4_weighted', [P(0, 0, 0, 0.1), P(1, 0, 0, 0), P(0, 1, 0, 0.2), P(0, 0, 1, 0.05)], { full: true, covers: 'F8 F10' });
  // A light point next to a heavy one has an empty power cell (hidden). Hull
  // vertices can never be hidden, so a full-rank cloud always keeps >= 4.
  add('six_points_one_hidden', [P(0, 0, 0), P(4, 0, 0), P(0, 4, 0), P(0, 0, 4), P(1, 1, 1, 2), P(1.1, 1, 1, 0)], { full: true, covers: 'F8 F10' });
  add('tetra_heavy_corner', [P(0, 0, 0, 9), P(1, 0, 0), P(0, 1, 0), P(0, 0, 1)], { full: true, covers: 'F8 F10' });
  // Squared coordinates near 1e300: Geogram's predicates overflowed and the
  // triangulation came back empty, which the builder reported (F17). Since
  // 2026-10-15 the Rust triangulation triangulates it (re-recorded).
  add('extreme_scale_triangulation_fails', cube(30, 3, 0, 1e150), { covers: 'F17' });
  add('five_points_bipyramid', [P(0, 0, 0), P(1, 0, 0), P(0.5, 0.9, 0), P(0.5, 0.3, 0.8), P(0.5, 0.3, -0.8)], { full: true, covers: 'F10' });

  // --- general position (F1-F4, F22, F23)
  add('uniform_unweighted_300', cube(300, 300), { covers: 'F1 F2 F3 F4 F5 F22 F23' });
  add('uniform_weighted_300', cube(300, 301, 0.002), { covers: 'F1 F2 F3 F4 F8 F22 F23' });
  add('uniform_weighted_hidden_400', cube(400, 400, 0.05), { covers: 'F8 F22' });
  add('sphere_shell_500', shell(500, 500, 0.03), { covers: 'F22 F25' });
  add('two_clusters_far_200', [...cube(100, 2001, 0, 1, 0), ...cube(100, 2002, 0, 1, 1000)], { covers: 'F4 F22' });
  add('thin_slab_200', cube(200, 2003).map((p) => ({ ...p, z: p.z * 1e-7 })), { covers: 'F4 F16' });
  add('offset_far_from_origin_200', cube(200, 2004, 0.001, 1, 1e5), { covers: 'F4' });

  // --- cospherical lattices: massive value ties (F12, F13)
  add('integer_grid_5', grid(5), { covers: 'F12 F13 F22' });
  add('integer_grid_5_weighted', grid(5, (x, y, z) => ((x + y + z) % 2 === 0 ? 0 : 0.1)), { covers: 'F8 F12 F13' });
  add('fcc_6', fcc(6), { covers: 'F12 F13' });
  add('bcc_4', bcc(4), { covers: 'F12 F13' });

  // --- size (F14)
  add('uniform_unweighted_3000', cube(3000, 3000), { covers: 'F14 F22 F23' });
  add('uniform_unweighted_10000', cube(10000, 10000), { fields: [2, 3], covers: 'F14 F22 F23' });

  // --- cutoff (F6, F24)
  add('uniform_weighted_300_cut', cube(300, 301, 0.002), { maxSquaredRadius: 0.004, covers: 'F6 F24' });
  add('sphere_shell_500_cut_small', shell(500, 500, 0.03), { maxSquaredRadius: 0.004, covers: 'F6 F24' });
  add('integer_grid_5_cut_edges_only', grid(5), { maxSquaredRadius: 0.3, covers: 'F6 F12 F24' });
  add('fcc_6_cut', fcc(6), { maxSquaredRadius: 0.55, covers: 'F6 F12 F24' });
  add('uniform_unweighted_300_vertices_only', cube(300, 300), { maxSquaredRadius: 1e-12, covers: 'F6 F24 F26' });
  add('two_clusters_far_200_cut_between', [...cube(100, 2001, 0, 1, 0), ...cube(100, 2002, 0, 1, 1000)], { maxSquaredRadius: 10, covers: 'F6 F24' });
  add('uniform_unweighted_3000_cut', cube(3000, 3000), { maxSquaredRadius: 0.0015, covers: 'F6 F24' });
  add('cut_exactly_at_a_value', grid(5), { maxSquaredRadius: 0.25, covers: 'F6' });

  // --- non-finite filtration values from finite input (F16). Infinity orders
  // like any other value; NaN does not (see nanValueCases below).
  add('huge_weights_inf_values_30', cube(30, 30, 1e200), { covers: 'F16' });

  // --- exact duplicate points (F11). Not reproducible today: Geogram breaks
  // the tie between coincident sites with a randomized insertion order, and
  // the simplex set, the values and the diagram all change between two calls
  // in one process (measured: 12 calls, 12 different diagrams).
  add('uniform_with_duplicates_72', (() => { const b = cube(60, 72); return [...b, ...b.filter((_, i) => i % 5 === 0).map((p) => ({ ...p }))]; })(), { deterministic: false, covers: 'F11' });

  return cases;
}

/**
 * Finite input whose alpha filtration has NaN values (weights near 1e200 on a
 * 1e-100 cloud overflow the power-sphere arithmetic). Not an equality case:
 * the unmodified engine sorted those NaNs with std::stable_sort through
 * GUDHI's simplex tree, whose comparator is then not a strict weak order
 * (undefined behaviour; the 2026-10-04 recording saw the fused call trap with
 * "memory access out of bounds" while the object call returned). The
 * recorder notes what that build did; the test pins the refusal that
 * replaces it (F16).
 */
export function nanValueCases() {
  return [{ name: 'huge_weights_nan_values_30', points: cube(30, 31, 1e200, 1e-100), maxSquaredRadius: undefined }];
}

/** Inputs whose every entry point must fail, with the message recorded. */
export function errorCases() {
  return [
    { name: 'nan_coordinate', points: [P(0, 0, 0), P(NaN, 1, 0)], maxSquaredRadius: undefined },
    { name: 'infinite_weight', points: [P(0, 0, 0), P(1, 1, 0, Infinity)], maxSquaredRadius: undefined },
    { name: 'missing_weight', points: [P(0, 0, 0), { x: 1, y: 0, z: 0 }], maxSquaredRadius: undefined },
    { name: 'negative_weight', points: [P(0, 0, 0), P(1, 0, 0, -1)], maxSquaredRadius: undefined },
    { name: 'empty_points', points: [], maxSquaredRadius: undefined },
    { name: 'max_squared_radius_zero', points: [P(0, 0, 0)], maxSquaredRadius: 0 },
    { name: 'max_squared_radius_negative', points: [P(0, 0, 0)], maxSquaredRadius: -1 },
    { name: 'max_squared_radius_nan', points: [P(0, 0, 0)], maxSquaredRadius: NaN },
  ];
}

/** Valid input with an invalid coefficient field. */
export const INVALID_FIELDS = [4, 2.5, 1, 0, 46349];
