// Seeded inputs for the Čech / witness port oracle (test/cech_witness.test.mjs).
//
// The oracle (oracle.json, written by record.mjs) describes the engine BEFORE
// the enclosing ball, the full Čech complex, the kd-tree, farthest-point
// sampling, the witness complex and the power sphere moved from C++
// (src/geom) to Rust (rust/tda-core/src/geometry): it was recorded through the
// public API of a build of main at c1dc2de7. The builders that kept their C++
// but now call the Rust power sphere (alphaComplex, kFoldCoverComplex) or the
// Rust Čech value rule (delaunayCechComplex, cechPersistence in dimensions 1
// to 3) are recorded too.
//
// Deterministic on every platform: a 32-bit PRNG and only +, -, *, / and
// Math.sqrt on its output. Changing a case changes its recorded digests:
// re-record against the build the oracle describes, never against the build
// under test.

export const GENERATOR_VERSION = 1;

/** mulberry32: uniform doubles in [0, 1) from a 32-bit seed. */
export function uniform(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** n uniform points in [0, 1)^d, flat. */
function cube(n, d, seed) {
  const u = uniform(seed);
  return Array.from({ length: n * d }, () => u());
}

/** k^d integer grid, row-major. */
function grid(k, d, step = 1) {
  const out = [];
  for (let i = 0; i < k ** d; i++) {
    let r = i;
    for (let j = 0; j < d; j++) {
      out.push((r % k) * step);
      r = Math.floor(r / k);
    }
  }
  return out;
}

/** The 2^d vertices of the cube [-1, 1]^d (exactly cospherical). */
function hypercube(d) {
  const out = [];
  for (let i = 0; i < 2 ** d; i++) for (let j = 0; j < d; j++) out.push((i >> j) & 1 ? 1 : -1);
  return out;
}

/** The 2d vertices +-e_i of the cross-polytope in R^d. */
function crossPolytope(d) {
  const out = [];
  for (let i = 0; i < d; i++) {
    for (const s of [-1, 1]) {
      const p = new Array(d).fill(0);
      p[i] = s;
      out.push(...p);
    }
  }
  return out;
}

/** Every point twice, the copy right after the original. */
function doubled(points, d) {
  const out = [];
  for (let i = 0; i < points.length; i += d) {
    const p = points.slice(i, i + d);
    out.push(...p, ...p);
  }
  return out;
}

/** Points of R^k placed in R^d (d > k) by a fixed linear map (the first k axes, sheared). */
function embed(points, k, d) {
  const out = [];
  for (let i = 0; i < points.length; i += k) {
    const p = points.slice(i, i + k);
    for (let j = 0; j < d; j++) {
      let x = 0;
      for (let t = 0; t < k; t++) x += p[t] * ((j + t) % 3 === 0 ? 1 : 0.5 * ((j * 7 + t * 3) % 5) - 1);
      out.push(x);
    }
  }
  return out;
}

const affine = (points, scale, offset) => points.map((x) => x * scale + offset);

/** n points on the circle of radius r, angle from a rational multiple of a turn (rounded cos/sin). */
function circle(n, r) {
  const out = [];
  for (let i = 0; i < n; i++) out.push(r * Math.cos((2 * Math.PI * i) / n), r * Math.sin((2 * Math.PI * i) / n));
  return out;
}

/** The half pairwise distances of a cloud, sorted. */
function halfDistances(points, d) {
  const n = points.length / d;
  const out = [];
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      let s = 0;
      for (let t = 0; t < d; t++) {
        const x = points[i * d + t] - points[j * d + t];
        s += x * x;
      }
      out.push(0.5 * Math.sqrt(s));
    }
  }
  return out.sort((a, b) => a - b);
}

/** A radius that keeps the fraction q of the edges. */
function quantileRadius(points, d, q) {
  const h = halfDistances(points, d);
  return h[Math.min(h.length - 1, Math.floor(q * h.length))];
}

// ---------------------------------------------------------------------------
// cechComplex: { name, points, d, maxRadius, maxSimplexDim, full? }
// ---------------------------------------------------------------------------

export function cechCases() {
  const cases = [];
  // Seeded uniform clouds, every dimension 1 to 8 (4 to 8 are the missing
  // value-bits recording of report 02 §7).
  const sizes = { 1: [10, 25, 40], 2: [12, 24, 36], 3: [12, 22, 32], 4: [10, 18, 26], 5: [10, 16, 22], 6: [9, 14, 20], 7: [9, 13, 18], 8: [8, 12, 16] };
  for (let d = 1; d <= 8; d++) {
    sizes[d].forEach((n, k) => {
      const points = cube(n, d, 1000 * d + k);
      const q = [0.35, 0.25, 0.15][k];
      const cap = d >= 4 ? [5, 4, 3][k] : [3, 3, 2][k];
      cases.push({ name: `uniform_d${d}_n${n}`, points, d, maxRadius: quantileRadius(points, d, q), maxSimplexDim: cap, full: d >= 4 });
    });
  }
  // Everything kept (radius above the diameter): the whole simplex up to the cap.
  cases.push({ name: 'all_d5_n9', points: cube(9, 5, 77), d: 5, maxRadius: 10, maxSimplexDim: 8, full: true });
  cases.push({ name: 'vertices_only_d6', points: cube(7, 6, 78), d: 6, maxRadius: 10, maxSimplexDim: 0, full: true });
  // Exactly cospherical, lattice and symmetric inputs.
  cases.push({ name: 'hypercube_d4', points: hypercube(4), d: 4, maxRadius: 2.1, maxSimplexDim: 4, full: true });
  cases.push({ name: 'hypercube_d5', points: hypercube(5), d: 5, maxRadius: 1.5, maxSimplexDim: 3 });
  cases.push({ name: 'cross_polytope_d4', points: crossPolytope(4), d: 4, maxRadius: 1.01, maxSimplexDim: 5, full: true });
  cases.push({ name: 'cross_polytope_d6', points: crossPolytope(6), d: 6, maxRadius: 1.01, maxSimplexDim: 5, full: true });
  cases.push({ name: 'lattice_3_d4', points: grid(3, 4), d: 4, maxRadius: 0.9, maxSimplexDim: 3 });
  cases.push({ name: 'lattice_tenth_d4', points: grid(3, 4, 0.1), d: 4, maxRadius: 0.09, maxSimplexDim: 4 });
  cases.push({ name: 'grid_9x9_tenth_d2', points: grid(9, 2, 0.1), d: 2, maxRadius: 0.08, maxSimplexDim: 3 });
  cases.push({ name: 'grid_5_d3', points: grid(5, 3), d: 3, maxRadius: 0.9, maxSimplexDim: 3 });
  cases.push({ name: 'circle_24', points: circle(24, 1), d: 2, maxRadius: 0.6, maxSimplexDim: 3 });
  cases.push({ name: 'grid_embedded_d6', points: embed(grid(4, 2, 0.1), 2, 6), d: 6, maxRadius: 0.15, maxSimplexDim: 4, full: true });
  cases.push({ name: 'collinear_d5', points: embed(cube(12, 1, 501), 1, 5), d: 5, maxRadius: 0.4, maxSimplexDim: 4, full: true });
  cases.push({ name: 'coplanar_d4', points: embed(cube(14, 2, 502), 2, 4), d: 4, maxRadius: 0.4, maxSimplexDim: 4, full: true });
  cases.push({ name: 'doubled_d4', points: doubled(cube(9, 4, 503), 4), d: 4, maxRadius: 0.5, maxSimplexDim: 4, full: true });
  cases.push({ name: 'all_equal_d4', points: new Array(6 * 4).fill(0.25), d: 4, maxRadius: 1, maxSimplexDim: 5, full: true });
  cases.push({ name: 'scale_1e-9_d4', points: affine(cube(12, 4, 504), 1e-9, 0), d: 4, maxRadius: 4e-10, maxSimplexDim: 4, full: true });
  cases.push({ name: 'offset_1e6_d5', points: affine(cube(12, 5, 505), 1, 1e6), d: 5, maxRadius: 0.5, maxSimplexDim: 4, full: true });
  cases.push({ name: 'offset_1e6_d3', points: affine(cube(16, 3, 506), 1, 1e6), d: 3, maxRadius: 0.45, maxSimplexDim: 3, full: true });
  // Near overflow: squared distances are +inf, radii +inf, balls from scratch NaN.
  cases.push({ name: 'huge_1e154_d4_infinite_radius', points: affine(cube(6, 4, 507), 1e154, 0), d: 4, maxRadius: Infinity, maxSimplexDim: 3 });
  cases.push({ name: 'huge_1e200_d4_finite_radius', points: affine(cube(6, 4, 508), 1e200, 0), d: 4, maxRadius: 1e300, maxSimplexDim: 3 });
  // Squared sides finite (about 1.4e308) but the Gram system of the ball from
  // scratch overflows to infinity: the dropped-point and subset-search
  // branches of the enclosing ball decide these (and std::max's NaN rule in
  // its scale), as recorded from the C++.
  cases.push({ name: 'overflow_gram_triangle_d2', points: [0, 0, 1.2e154, 0, 0.6e154, 1.0392304845413264e154], d: 2, maxRadius: Infinity, maxSimplexDim: 2, full: true });
  cases.push({ name: 'overflow_gram_d4', points: [...cube(5, 4, 509).map((x) => x * 1.1e154)], d: 4, maxRadius: Infinity, maxSimplexDim: 4, full: true });
  // Clouds near 1e154 where a simplex whose facets are all kept has a NaN
  // ball from scratch (found by search): C++ std::max keeps the NaN radius
  // and the simplex is dropped; Rust's f64::max would make it 0 and keep it.
  cases.push({ name: 'nan_radius_d3_n7', points: [2.2602683235946037e+153, 2.7738453326690717e+153, 3.2894836466075796e+153, 2.94999857901959e+151, 7.432077341419143e+153, 8.2737589113509569e+153, 2.6372384381600291e+153, 8.205703592712721e+153, 6.6788776705450857e+153, 7.5632125551943507e+153, 2.9569421825531575e+153, 4.3391271528788846e+153, 3.794603414446379e+153, 7.6864054780598026e+151, 7.7140904158521312e+152, 5.3411213523827167e+153, 3.5567214133546946e+153, 7.1330735800589518e+153, 7.8059864049286854e+153, 8.0305922892845933e+153, 2.119991584194754e+153], d: 3, maxRadius: Infinity, maxSimplexDim: 4, full: true });
  cases.push({ name: 'nan_radius_d5_n7', points: [8.5888535982873013e+153, 1.0716217573749227e+154, 7.0947599404003316e+153, 1.061581843079608e+154, 2.3315090776093297e+153, 5.1047774096086792e+153, 1.0407531658516503e+154, 8.315458805684016e+153, 6.1947586468150896e+153, 8.1192277118931759e+152, 1.1475130656728176e+154, 8.7046704801534663e+153, 5.9397464816397913e+152, 6.3960739933362563e+153, 1.0114744265694564e+154, 2.1633135427702986e+153, 1.9429530774477203e+153, 7.5237048735562237e+153, 2.4691865548074421e+152, 1.1786039632300493e+153, 6.5630148059548664e+151, 4.7056042884990399e+153, 1.073652545300675e+154, 5.9434826033797542e+153, 2.1141344277553987e+152, 2.0871019661107335e+153, 5.1058889695185708e+153, 7.6162088525512136e+153, 1.8939973883302951e+153, 5.1524699341431256e+153, 5.1547972621645512e+152, 7.796461404169509e+153, 8.0954919234057212e+152, 4.3112427558807595e+153, 1.028874184948054e+154], d: 5, maxRadius: Infinity, maxSimplexDim: 4, full: true });
  cases.push({ name: 'nan_radius_d4_n8', points: [1.7254798476399056e+153, 1.2011126158605685e+153, 8.3264426379901945e+153, 8.4487656063909575e+153, 6.2099165352976375e+153, 6.5931593803703447e+153, 5.9876492615854022e+153, 8.2679200307351832e+152, 3.2046248277193724e+153, 2.0168109640683444e+153, 1.6730224819142737e+153, 5.1509848356961169e+153, 2.6999296394146321e+153, 4.3064292186785148e+152, 1.9546513090423244e+153, 7.3688185501419602e+153, 5.7949226786660989e+153, 5.7391089385188733e+153, 4.1345160690042043e+153, 4.9078164096351119e+153, 4.5239344516535541e+153, 8.4749309513651503e+153, 6.750451567822801e+153, 5.4084263751863096e+153, 6.2374192144308698e+153, 4.1632704136163301e+153, 5.9314991124869302e+153, 6.3796136829839683e+153, 6.4701880074629494e+152, 3.0660908938152061e+153, 4.8745116875871151e+153, 6.080716092224382e+153], d: 4, maxRadius: Infinity, maxSimplexDim: 4, full: true });
  return cases;
}

/** cechComplex refusals through the public API (maxRadius Infinity on overflowing input). */
export function cechErrorCases() {
  return [
    { name: 'huge_1e200_d4_infinite_radius', points: affine(cube(6, 4, 508), 1e200, 0), d: 4, maxRadius: Infinity, maxSimplexDim: 3 },
    { name: 'huge_1e200_d2_infinite_radius', points: affine(cube(6, 2, 509), 1e200, 0), d: 2, maxRadius: Infinity, maxSimplexDim: 2 },
  ];
}

/**
 * Refusals of the module's entry points themselves (below the TypeScript
 * checks): [name, export, ...args].
 */
export function rawErrorCases() {
  const p4 = cube(5, 4, 600);
  const p2 = cube(5, 2, 601);
  return [
    ['cech_dimension_0', 'cechComplexFlat', p4, 0, 1, 2],
    ['cech_dimension_negative', 'cechComplexFlat', p4, -3, 1, 2],
    ['cech_length', 'cechComplexFlat', p4.slice(0, 19), 4, 1, 2],
    ['cech_one_point', 'cechComplexFlat', p4.slice(0, 4), 4, 1, 2],
    ['cech_no_point', 'cechComplexFlat', [], 4, 1, 2],
    ['cech_radius_0', 'cechComplexFlat', p4, 4, 0, 2],
    ['cech_radius_negative', 'cechComplexFlat', p4, 4, -1, 2],
    ['cech_dim_negative', 'cechComplexFlat', p4, 4, 1, -1],
    ['cech_pipeline_dimension_0', 'cechPipeline', p4, 0, 1, 2, 2, false],
    ['cech_pipeline_one_point', 'cechPipeline', p4.slice(0, 4), 4, 1, 2, 2, false],
    ['cech_pipeline_radius_0', 'cechPipeline', p4, 4, 0, 2, 2, false],
    ['cech_pipeline_dim_negative', 'cechPipeline', p4, 4, 1, -1, 2, false],
    ['cech_pipeline_field', 'cechPipeline', p4, 4, 1, 2, 4, false],
    ['cech_pipeline_d2_radius_0', 'cechPipeline', p2, 2, 0, 2, 2, false],
    ['cech_pipeline_d2_one_point', 'cechPipeline', p2.slice(0, 2), 2, 1, 2, 2, false],
    ['witness_dimension_0', 'euclideanWitnessComplexFlat', p2, 0, 2, 0.1, 2],
    ['witness_dimension_negative', 'euclideanWitnessComplexFlat', p2, -2, 2, 0.1, 2],
    ['witness_length', 'euclideanWitnessComplexFlat', p2.slice(0, 9), 2, 2, 0.1, 2],
    ['witness_no_point', 'euclideanWitnessComplexFlat', [], 2, 2, 0.1, 2],
    ['witness_landmarks_0', 'euclideanWitnessComplexFlat', p2, 2, 0, 0.1, 2],
    ['witness_landmarks_negative', 'euclideanWitnessComplexFlat', p2, 2, -4, 0.1, 2],
    ['witness_relaxation_negative', 'euclideanWitnessComplexFlat', p2, 2, 2, -0.5, 2],
    ['witness_relaxation_tiny_negative', 'euclideanWitnessComplexFlat', p2, 2, 2, -1e-300, 2],
    ['witness_relaxation_huge_negative', 'euclideanWitnessComplexFlat', p2, 2, 2, -1.5e300, 2],
    ['witness_relaxation_minus_infinity', 'euclideanWitnessComplexFlat', p2, 2, 2, -Infinity, 2],
    ['witness_dim_negative', 'euclideanWitnessComplexFlat', p2, 2, 2, 0.1, -1],
    ['witness_nan_coordinate', 'euclideanWitnessComplexFlat', [...p2.slice(0, 5), NaN, ...p2.slice(6)], 2, 2, 0.1, 2],
    ['witness_infinite_coordinate', 'euclideanWitnessComplexFlat', [...p2.slice(0, 3), -Infinity, ...p2.slice(4)], 2, 2, 0.1, 2],
    ['witness_order_landmarks_before_relaxation', 'euclideanWitnessComplexFlat', p2, 2, 0, -1, -1],
    ['witness_order_relaxation_before_dim', 'euclideanWitnessComplexFlat', p2, 2, 3, -1, -1],
    ['witness_order_dim_before_coordinates', 'euclideanWitnessComplexFlat', [NaN, 0, 1, 1], 2, 3, 1, -1],
  ];
}

/** Results of the module's entry points below the TypeScript checks: [name, export, ...args]. */
export function rawCases() {
  const p2 = cube(30, 2, 610);
  return [
    ['witness_relaxation_nan', 'euclideanWitnessComplexFlat', p2, 2, 6, NaN, 2],
    ['witness_relaxation_minus_zero', 'euclideanWitnessComplexFlat', p2, 2, 6, -0, 2],
    ['cech_radius_nan', 'cechComplexFlat', p2, 2, NaN, 2],
  ];
}

// ---------------------------------------------------------------------------
// cechPersistence: { name, points, d, maxRadius, maxSimplexDim, coeff }
// ---------------------------------------------------------------------------

export function cechPersistenceCases() {
  const cases = [];
  for (const d of [1, 2, 3, 4, 5, 6]) {
    for (const k of [0, 1]) {
      const n = d <= 3 ? [40, 70][k] : [14, 20][k];
      const points = cube(n, d, 2000 + 10 * d + k);
      cases.push({ name: `uniform_d${d}_n${n}`, points, d, maxRadius: quantileRadius(points, d, 0.3), maxSimplexDim: d <= 3 ? 3 : 3, coeff: k === 0 ? 2 : 3 });
    }
  }
  cases.push({ name: 'hypercube_d4', points: hypercube(4), d: 4, maxRadius: 2.1, maxSimplexDim: 4, coeff: 2 });
  cases.push({ name: 'cross_polytope_d5', points: crossPolytope(5), d: 5, maxRadius: 1.01, maxSimplexDim: 4, coeff: 2 });
  cases.push({ name: 'grid_9x9_tenth_d2', points: grid(9, 2, 0.1), d: 2, maxRadius: 0.08, maxSimplexDim: 2, coeff: 2 });
  cases.push({ name: 'grid_4_d3', points: grid(4, 3), d: 3, maxRadius: 0.9, maxSimplexDim: 3, coeff: 2 });
  cases.push({ name: 'doubled_d3', points: doubled(cube(20, 3, 2100), 3), d: 3, maxRadius: 0.4, maxSimplexDim: 3, coeff: 2 });
  cases.push({ name: 'circle_24', points: circle(24, 1), d: 2, maxRadius: 1.1, maxSimplexDim: 2, coeff: 2 });
  return cases;
}

// ---------------------------------------------------------------------------
// delaunayCechComplex: { name, points, d, maxRadius, maxSimplexDim }
// ---------------------------------------------------------------------------

export function delaunayCechCases() {
  const cases = [];
  for (const d of [1, 2, 3]) {
    for (const n of [30, 120]) cases.push({ name: `uniform_d${d}_n${n}`, points: cube(n, d, 3000 + 10 * d + n), d, maxRadius: Infinity, maxSimplexDim: 3 });
  }
  cases.push({ name: 'grid_6_d3', points: grid(6, 3), d: 3, maxRadius: Infinity, maxSimplexDim: 3 });
  cases.push({ name: 'grid_9x9_tenth_d2', points: grid(9, 2, 0.1), d: 2, maxRadius: Infinity, maxSimplexDim: 2 });
  cases.push({ name: 'coplanar_in_d3', points: embed(cube(40, 2, 3100), 2, 3), d: 3, maxRadius: Infinity, maxSimplexDim: 3 });
  cases.push({ name: 'collinear_in_d3', points: embed(cube(25, 1, 3101), 1, 3), d: 3, maxRadius: Infinity, maxSimplexDim: 3 });
  cases.push({ name: 'doubled_d3', points: doubled(cube(30, 3, 3102), 3), d: 3, maxRadius: 0.3, maxSimplexDim: 3 });
  cases.push({ name: 'offset_1e6_d3', points: affine(cube(50, 3, 3103), 1, 1e6), d: 3, maxRadius: Infinity, maxSimplexDim: 3 });
  return cases;
}

// ---------------------------------------------------------------------------
// alphaComplex / alphaPersistence: { name, points, weights? }
// kFoldCoverComplex: { name, points, k }
// ---------------------------------------------------------------------------

export function alphaCases() {
  const u = uniform(4000);
  const weights = Array.from({ length: 60 }, () => 0.01 * u());
  return [
    { name: 'uniform_60', points: cube(60, 3, 4001) },
    { name: 'uniform_300', points: cube(300, 3, 4002) },
    { name: 'weighted_60', points: cube(60, 3, 4003), weights },
    { name: 'grid_5', points: grid(5, 3) },
    { name: 'coplanar', points: embed(cube(50, 2, 4004), 2, 3) },
    { name: 'collinear', points: embed(cube(20, 1, 4005), 1, 3) },
    { name: 'offset_1e6', points: affine(cube(80, 3, 4006), 1, 1e6) },
  ];
}

export function kFoldCases() {
  return [
    { name: 'uniform_24_k1', points: cube(24, 3, 5001), k: 1 },
    { name: 'uniform_24_k2', points: cube(24, 3, 5001), k: 2 },
    { name: 'uniform_30_k3', points: cube(30, 3, 5002), k: 3 },
    { name: 'uniform_40_k2', points: cube(40, 3, 5003), k: 2 },
  ];
}

// ---------------------------------------------------------------------------
// witnessComplex: { name, points, d, landmarks, relaxation, maxSimplexDim, full? }
// ---------------------------------------------------------------------------

export function witnessCases() {
  const cases = [];
  for (let d = 1; d <= 8; d++) {
    const n = d <= 3 ? 200 : 80;
    const points = cube(n, d, 6000 + d);
    cases.push({ name: `uniform_d${d}_l12_zero`, points, d, landmarks: 12, relaxation: 0, maxSimplexDim: 3 });
    cases.push({ name: `uniform_d${d}_l20_small`, points, d, landmarks: 20, relaxation: 0.02 * d, maxSimplexDim: 3 });
  }
  // The kd-tree path: dimension 2 and 3 with more than 64 landmarks.
  cases.push({ name: 'tree_d2_l90', points: cube(600, 2, 6100), d: 2, landmarks: 90, relaxation: 0.001, maxSimplexDim: 3 });
  cases.push({ name: 'tree_d3_l120', points: cube(700, 3, 6101), d: 3, landmarks: 120, relaxation: 0.002, maxSimplexDim: 3 });
  cases.push({ name: 'tree_grid_d2_l70', points: grid(12, 2), d: 2, landmarks: 70, relaxation: 0.5, maxSimplexDim: 2 });
  cases.push({ name: 'tree_grid_d3_l80', points: grid(6, 3), d: 3, landmarks: 80, relaxation: 1, maxSimplexDim: 3 });
  cases.push({ name: 'tree_doubled_d2_l66', points: doubled(cube(150, 2, 6102), 2), d: 2, landmarks: 66, relaxation: 0.002, maxSimplexDim: 2 });
  // Ties: grids and repeated points (farthest-point sampling ties to the smallest index).
  cases.push({ name: 'grid_7_d2_l10', points: grid(7, 2), d: 2, landmarks: 10, relaxation: 1, maxSimplexDim: 3, full: true });
  cases.push({ name: 'grid_3_d4_l9', points: grid(3, 4), d: 4, landmarks: 9, relaxation: 0.5, maxSimplexDim: 3, full: true });
  cases.push({ name: 'identical_d3', points: new Array(10 * 3).fill(1.5), d: 3, landmarks: 4, relaxation: 0, maxSimplexDim: 3, full: true });
  cases.push({ name: 'doubled_d5', points: doubled(cube(25, 5, 6103), 5), d: 5, landmarks: 8, relaxation: 0.05, maxSimplexDim: 3, full: true });
  // Relaxations: +inf (every subset of the landmarks up to the cap).
  cases.push({ name: 'infinite_relaxation_d3_l7', points: cube(40, 3, 6104), d: 3, landmarks: 7, relaxation: Infinity, maxSimplexDim: 4, full: true });
  cases.push({ name: 'landmarks_above_points', points: cube(9, 2, 6105), d: 2, landmarks: 50, relaxation: 0.1, maxSimplexDim: 3, full: true });
  cases.push({ name: 'one_point', points: [0.5, 0.25], d: 2, landmarks: 3, relaxation: 0, maxSimplexDim: 3, full: true });
  cases.push({ name: 'dim_cap_0', points: cube(30, 3, 6106), d: 3, landmarks: 6, relaxation: 0.3, maxSimplexDim: 0, full: true });
  cases.push({ name: 'offset_1e6_d3', points: affine(cube(80, 3, 6107), 1, 1e6), d: 3, landmarks: 15, relaxation: 0.01, maxSimplexDim: 3 });
  cases.push({ name: 'scale_1e-6_d2', points: affine(cube(80, 2, 6108), 1e-6, 0), d: 2, landmarks: 15, relaxation: 1e-14, maxSimplexDim: 3 });
  cases.push({ name: 'huge_1e200_d2', points: affine(cube(30, 2, 6109), 1e200, 0), d: 2, landmarks: 8, relaxation: 1e300, maxSimplexDim: 2, full: true });
  return cases;
}
