// Inputs of the Mapper oracle (test/mapper_oracle.test.mjs, recorded by
// record.mjs from the TypeScript Mapper before its Rust port). Everything is
// generated from fixed seeds, so the oracle stores outputs only: per case a
// SHA-256 of the record as JSON.stringify writes it, a SHA-256 of the record
// with every number written as its IEEE bits (so -0 and NaN count), the node
// and edge counts, and the record itself when it is small; per refused call
// its class and message.
//
// Cases (report 04 §2.4):
//   clouds   seeded uniform, clustered and noisy-circle clouds in 1D, 2D, 3D
//            and 5D, n = 2 to 20,000; repeated points; integer grids, where
//            distances equal to epsilon test the inclusive threshold
//   lenses   every coordinate; user values, including values exactly on the
//            cover's endpoints (computed with the cover formulas), -0 and +0
//   covers   intervals 1 to 40; overlap 0 (shared endpoints), 0.3, 0.5, 0.9
//   epsilon  below the smallest spacing, at it, above the diameter
//   refused  every argument check, with its class and message
import { createHash } from 'node:crypto';

export const GENERATOR_VERSION = 3;

/** mulberry32: a small seeded generator, uniform in [0, 1). */
function rng(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function uniform(n, d, seed, scale = 1) {
  const r = rng(seed);
  return { coords: Float64Array.from({ length: n * d }, () => scale * r()), d };
}

/** Points around k centres, spread `spread`. */
function blobs(n, d, k, spread, seed) {
  const r = rng(seed);
  const centres = Array.from({ length: k * d }, () => 10 * r());
  const coords = new Float64Array(n * d);
  for (let i = 0; i < n; i++) {
    const c = i % k;
    for (let j = 0; j < d; j++) coords[i * d + j] = centres[c * d + j] + spread * (r() - 0.5);
  }
  return { coords, d };
}

/**
 * Two linked unit circles in 3D with noise (the report's benchmark cloud).
 * The circle is parametrized rationally, ((1 - u^2) / (1 + u^2), 2u / (1 +
 * u^2)), not by Math.cos and Math.sin, whose last bits differ between
 * platforms (V8 on arm64 and on x86-64 disagree): every input here must be
 * the same doubles everywhere.
 */
function linkedCircles(n, noise, seed) {
  const r = rng(seed);
  const coords = new Float64Array(3 * n);
  for (let i = 0; i < n; i++) {
    const u = 4 * r() - 2;
    const [c, s] = [(1 - u * u) / (1 + u * u), (2 * u) / (1 + u * u)];
    const [x, y, z] = i % 2 === 0 ? [c, s, 0] : [1 + c, 0, s];
    coords.set([x + noise * (r() - 0.5), y + noise * (r() - 0.5), z + noise * (r() - 0.5)], 3 * i);
  }
  return { coords, d: 3 };
}

/** An integer grid of side k in d dimensions (spacing 1). */
function grid(k, d) {
  const n = k ** d;
  const coords = new Float64Array(n * d);
  for (let i = 0; i < n; i++) {
    let x = i;
    for (let j = 0; j < d; j++) {
      coords[i * d + j] = x % k;
      x = Math.floor(x / k);
    }
  }
  return { coords, d };
}

/** Each point of `p` repeated `times` times, interleaved. */
function repeated(p, times) {
  const n = p.coords.length / p.d;
  const coords = new Float64Array(n * times * p.d);
  for (let t = 0; t < times; t++) for (let i = 0; i < n; i++) coords.set(p.coords.subarray(i * p.d, (i + 1) * p.d), (t * n + i) * p.d);
  return { coords, d: p.d };
}

/** The cover endpoints exactly as the documented formulas give them. */
export function coverEndpoints(min, max, N, g) {
  const L = max - min;
  const length = L / (1 + (N - 1) * (1 - g));
  const step = length * (1 - g);
  const lows = Array.from({ length: N }, (_, i) => (i === 0 ? min : min + i * step));
  const highs = lows.map((lo, i) => (i === N - 1 ? max : lows[i + 1] + g * length));
  return [...lows, ...highs];
}

const coordinate = (axis) => ({ method: 'coordinate', axis });
const user = (values, name) => (name === undefined ? { method: 'user', values } : { method: 'user', values, name });
const opts = (filter, intervals, overlap, epsilon, extra = {}) => ({
  filter,
  cover: { intervals, overlap },
  cluster: { method: 'threshold_components', epsilon },
  ...extra,
});

/** Every case: { name, points(), options(points) }. */
export function allCases() {
  const cases = [];
  const add = (name, points, options) => cases.push({ name, points, options });
  // Clouds of many sizes and dimensions, coordinate lenses, a sweep of covers.
  const sizes = [2, 3, 5, 10, 50, 200, 1000, 5000];
  const covers = [[1, 0.3], [2, 0], [3, 0.5], [5, 0.3], [10, 0.3], [20, 0.9], [40, 0.5]];
  for (const d of [1, 2, 3, 5]) {
    sizes.forEach((n, k) => {
      const [N, g] = covers[(k + d) % covers.length];
      const eps = [0.05, 0.15, 0.3, 0.6][(k + d) % 4];
      add(`uniform_d${d}_n${n}_N${N}_g${g}`, () => uniform(n, d, 10 * d + k), () => opts(coordinate((k + d) % d), N, g, eps));
    });
  }
  for (const [n, N, g, eps] of [[1000, 10, 0.3, 0.15], [10000, 10, 0.3, 0.08], [20000, 20, 0.3, 0.05]]) {
    add(`linked_circles_${n}`, () => linkedCircles(n, 0.05, n), () => opts(coordinate(0), N, g, eps));
  }
  add('blobs_2d_400', () => blobs(400, 2, 5, 0.8, 7), () => opts(coordinate(1), 6, 0.3, 0.2));
  add('blobs_3d_3000', () => blobs(3000, 3, 8, 1.5, 8), () => opts(coordinate(2), 12, 0.5, 0.3));
  // Every overlap with a fixed cloud, and every count of intervals.
  for (const g of [0, 0.3, 0.5, 0.9]) {
    for (const N of [1, 2, 3, 4, 7, 15, 40]) add(`overlap_${g}_N${N}`, () => uniform(300, 2, 99), () => opts(coordinate(0), N, g, 0.12));
  }
  // epsilon around the spacing of an integer grid: below it, at it (the
  // threshold is inclusive), at the diagonal, above the diameter.
  for (const [k, d] of [[6, 1], [8, 2], [5, 3]]) {
    for (const eps of [0.5, 1, Math.SQRT2, 1.5, 100]) {
      add(`grid_${k}^${d}_eps${eps}`, () => grid(k, d), () => opts(coordinate(0), 3, 0.25, eps));
      add(`grid_${k}^${d}_eps${eps}_overlap0`, () => grid(k, d), () => opts(coordinate(d - 1), 4, 0, eps));
    }
  }
  // Repeated points (distance 0).
  add('repeated_x3', () => repeated(uniform(40, 2, 5), 3), () => opts(coordinate(0), 4, 0.3, 0.05));
  add('all_points_equal_but_one', () => ({ coords: Float64Array.of(1, 1, 1, 1, 1, 1, 2, 2), d: 2 }), () => opts(coordinate(0), 2, 0.5, 0.5));
  // User lenses: values on the cover's endpoints, signed zeros, a name.
  for (const [N, g] of [[2, 0], [3, 0], [4, 0.25], [6, 0.3], [9, 0.5], [12, 0.9]]) {
    const ends = coverEndpoints(-1, 3, N, g);
    const values = [-1, 3, ...ends, ...ends.map((x) => x + 1e-12), ...ends.map((x) => x - 1e-12)];
    add(`user_on_endpoints_N${N}_g${g}`, () => uniform(values.length, 2, 300 + N), () => opts(user(values, 'endpoints'), N, g, 0.4));
  }
  add('user_signed_zeros', () => uniform(6, 1, 3), () => opts(user([-0, 0, -0, 1, -1, 0.5]), 3, 0.3, 2));
  add('user_ints', () => uniform(30, 3, 4), () => opts(user(Array.from({ length: 30 }, (_, i) => i % 7)), 7, 0, 0.5));
  add('user_typed', () => uniform(100, 2, 6), () => opts(user(Float64Array.from({ length: 100 }, (_, i) => ((i * 37) % 101) / 101 - 0.5)), 8, 0.3, 0.2));
  add('user_huge_range', () => uniform(20, 2, 8), () => opts(user(Array.from({ length: 20 }, (_, i) => (i - 10) * 1e300)), 5, 0.3, 0.2));
  add('user_tiny_range', () => uniform(20, 2, 9), () => opts(user(Array.from({ length: 20 }, (_, i) => 1 + i * 2 ** -50)), 5, 0.3, 0.2));
  // Coordinates that overflow a squared distance; tiny epsilon.
  add('far_points', () => ({ coords: Float64Array.of(-1e200, 0, 1e200, 0, 0, 1e-200, 0, 2e-200), d: 2 }), () => opts(coordinate(0), 2, 0.5, 1e-150));
  add('tiny_epsilon', () => uniform(100, 2, 12), () => opts(coordinate(0), 3, 0.3, 5e-324));
  // Small random clouds with random covers and thresholds.
  for (let s = 0; s < 40; s++) {
    const n = 2 + ((s * 7) % 60);
    const d = 1 + (s % 4);
    const N = 1 + ((s * 5) % 17);
    const g = [0, 0.1, 0.3, 0.5, 0.75, 0.9][s % 6];
    const eps = [0.01, 0.1, 0.25, 0.5, 1][s % 5];
    add(`random_${s}_n${n}_d${d}_N${N}_g${g}_eps${eps}`, () => uniform(n, d, 500 + s), () => opts(coordinate(s % d), N, g, eps));
  }
  // Version 2, added after the mutation run: cases where only the operation
  // order or the sign of zero tells two implementations apart.
  // Two points whose squared distance summed in axis order is one ulp above
  // epsilon^2 and summed backwards is equal to it: not joined.
  add('axis_order_at_threshold', () => ({ coords: Float64Array.of(0, 0, 0, 0.053689150139689445, 0.1302940605673939, 0.0748321998398751), d: 3 }), () => opts(coordinate(0), 1, 0, 0.15955853219034333));
  // A lens whose smallest value is -0, listed before +0: lo_0 is -0.
  add('lens_min_negative_zero', () => uniform(4, 2, 21), () => opts(user([-0, 0, 1, 0.5]), 3, 0.3, 0.5));
  add('lens_min_positive_zero', () => uniform(4, 2, 21), () => opts(user([0, -0, 1, 0.5]), 3, 0.3, 0.5));
  // A lens range that overflows: the step is infinite (0 * step is NaN).
  add('lens_range_overflow', () => uniform(4, 2, 22), () => opts(user([-1e308, 1e308, 0, 5e307]), 3, 0.3, 1));
  add('lens_range_overflow_overlap0', () => uniform(4, 2, 22), () => opts(user([-1e308, 1e308, 0, 5e307]), 3, 0, 1));
  // Provenance strings are copied.
  add('provenance_given', () => uniform(10, 2, 13), () => opts(coordinate(1), 2, 0.5, 0.5, { provenance: { version: '9.9.9', gitDescribe: 'v9.9.9-1-gabc' } }));
  add('provenance_nulls', () => uniform(10, 2, 13), () => opts(coordinate(1), 2, 0.5, 0.5, { provenance: { version: null } }));
  return cases;
}

/** Refused calls: [name, run(mapper)]. */
export function errorCases() {
  const P = { coords: Float64Array.of(0, 0, 1, 0, 0, 1), d: 2 };
  const good = opts(coordinate(0), 2, 0.3, 0.5);
  const c = (name, points, options) => [name, (mapper) => mapper(points, options)];
  return [
    c('points_not_a_cloud', [[0, 0]], good),
    c('one_point', { coords: Float64Array.of(0, 0), d: 2 }, good),
    c('nan_coordinate', { coords: Float64Array.of(0, 0, Number.NaN, 0), d: 2 }, good),
    c('infinite_coordinate', { coords: Float64Array.of(0, 0, Infinity, 0), d: 2 }, good),
    c('options_null', P, null),
    c('cover_missing', P, { filter: coordinate(0), cluster: good.cluster }),
    c('intervals_string', P, { ...good, cover: { intervals: '2', overlap: 0.3 } }),
    c('intervals_zero', P, { ...good, cover: { intervals: 0, overlap: 0.3 } }),
    c('intervals_fractional', P, { ...good, cover: { intervals: 2.5, overlap: 0.3 } }),
    c('overlap_one', P, { ...good, cover: { intervals: 2, overlap: 1 } }),
    c('overlap_negative', P, { ...good, cover: { intervals: 2, overlap: -0.1 } }),
    c('overlap_nan', P, { ...good, cover: { intervals: 2, overlap: Number.NaN } }),
    c('overlap_string', P, { ...good, cover: { intervals: 2, overlap: '0.3' } }),
    c('provenance_not_object', P, { ...good, provenance: 'x' }),
    c('provenance_version_number', P, { ...good, provenance: { version: 1 } }),
    c('provenance_git_number', P, { ...good, provenance: { gitDescribe: 1 } }),
    c('provenance_absolute_path', P, { ...good, provenance: { gitDescribe: '/home/me/repo' } }),
    c('provenance_windows_path', P, { ...good, provenance: { gitDescribe: 'C:\\repo' } }),
    c('filter_null', P, { ...good, filter: null }),
    c('filter_unknown', P, { ...good, filter: { method: 'pca' } }),
    c('axis_string', P, { ...good, filter: { method: 'coordinate', axis: '0' } }),
    c('axis_out_of_range', P, { ...good, filter: { method: 'coordinate', axis: 2 } }),
    c('axis_fractional', P, { ...good, filter: { method: 'coordinate', axis: 0.5 } }),
    c('user_values_missing', P, { ...good, filter: { method: 'user' } }),
    c('user_values_short', P, { ...good, filter: user([1, 2]) }),
    c('user_value_string', P, { ...good, filter: user([1, '2', 3]) }),
    c('user_value_nan', P, { ...good, filter: user([1, Number.NaN, 3]) }),
    c('user_name_number', P, { ...good, filter: { method: 'user', values: [1, 2, 3], name: 4 } }),
    c('cluster_null', P, { ...good, cluster: null }),
    c('cluster_unknown', P, { ...good, cluster: { method: 'dbscan' } }),
    c('epsilon_string', P, { ...good, cluster: { method: 'threshold_components', epsilon: '1' } }),
    c('epsilon_zero', P, { ...good, cluster: { method: 'threshold_components', epsilon: 0 } }),
    c('epsilon_infinite', P, { ...good, cluster: { method: 'threshold_components', epsilon: Infinity } }),
    c('constant_lens', P, { ...good, filter: user([2, 2, 2]) }),
    c('constant_coordinate', { coords: Float64Array.of(0, 5, 1, 5, 2, 5), d: 2 }, { ...good, filter: coordinate(1) }),
    c('constant_negative_zero', P, { ...good, filter: user([-0, 0, -0]) }),
    c('several_faults_cover_first', { coords: Float64Array.of(0, 0, 1, 1), d: 2 }, { filter: null, cover: { intervals: 0, overlap: 2 }, cluster: null }),
    c('several_faults_lens_before_cluster', P, { ...good, filter: { method: 'pca' }, cluster: null }),
  ];
}

/** The outcome of a call: what it returned, or its refusal. */
export function outcome(run) {
  try {
    return { value: run() };
  } catch (e) {
    return { error: { class: e?.constructor?.name ?? typeof e, message: String(e?.message ?? e) } };
  }
}

const hex = (x) => {
  const b = new DataView(new ArrayBuffer(8));
  b.setFloat64(0, x, false);
  return b.getBigUint64(0, false).toString(16).padStart(16, '0');
};

const sha = (s) => createHash('sha256').update(s).digest('hex');

/**
 * What the oracle keeps of one record. NaN is written as 'NaN' in the bits
 * form: a computed NaN's sign and payload are the host's (x86-64 and arm64
 * differ), and JSON writes every NaN as null anyway.
 */
export function summary(record) {
  const json = JSON.stringify(record);
  const bits = JSON.stringify(record, (_, v) => (typeof v === 'number' ? (Number.isNaN(v) ? 'NaN' : hex(v)) : v));
  const out = { json: sha(json), bits: sha(bits), nodes: record.nodes.length, edges: record.edges.length, length: json.length };
  if (json.length <= 4000) out.record = bits;
  return out;
}
