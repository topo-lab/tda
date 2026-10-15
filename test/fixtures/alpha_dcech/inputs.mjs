// Inputs of the alpha / Delaunay–Čech oracle (record.mjs, test/alpha_dcech_oracle.test.mjs):
// the weighted alpha builder (alphaComplex, alphaPersistence; the module's
// weightedAlphaComplexFlat and weightedAlphaPipeline) and the Delaunay–Čech
// builder (delaunayCechComplex, cechPersistence in dimension 1 to 3; the
// module's delaunayCechComplexFlat and cechPipeline), recorded before they
// moved from C++ to Rust.
//
// Seeded and platform-independent: integers on BigInt, and + - * / and
// Math.sqrt on doubles only (no Math.sin or Math.cos, whose last bits are
// implementation-defined).
//
// `cases()`: { name, fn: 'alpha' | 'dcech', d, coords, opts, covers } for the
// public API. `rawCases()`: { name, fn, args, covers } for the module's own
// entry points, below the TypeScript checks (refusals with their class and
// message, sentinels, NaN values and coefficient fields).
import { rng } from '../triangulation/inputs.mjs';

const uniform = (n, d, seed, scale = 1, offset = 0) => {
  const r = rng(seed);
  return Array.from({ length: n * d }, () => offset + scale * r());
};
const weightsOf = (n, seed, wmax) => {
  const r = rng(seed);
  return Array.from({ length: n }, () => wmax * r());
};
function grid(k, d, step = 1) {
  const out = [];
  const rec = (prefix) => {
    if (prefix.length === d) { out.push(...prefix.map((i) => step * i)); return; }
    for (let i = 0; i < k; i++) rec([...prefix, i]);
  };
  rec([]);
  return out;
}
const fcc = (k) => {
  const out = [];
  for (let x = 0; x < k; x++) for (let y = 0; y < k; y++) for (let z = 0; z < k; z++) if ((x + y + z) % 2 === 0) out.push(x, y, z);
  return out;
};
const bcc = (k) => {
  const out = grid(k, 3);
  for (let x = 0; x + 1 < k; x++) for (let y = 0; y + 1 < k; y++) for (let z = 0; z + 1 < k; z++) out.push(x + 0.5, y + 0.5, z + 0.5);
  return out;
};
/** m points on the unit sphere up to rounding (inverse stereographic projection of rational points). */
const sphere = (m) => {
  const out = [];
  for (let i = 0; i < m; i++) {
    const u = ((i * 37) % 101) / 25 - 2, v = ((i * 59) % 103) / 26 - 2;
    const s = u * u + v * v + 1;
    out.push(2 * u / s, 2 * v / s, (u * u + v * v - 1) / s);
  }
  return out;
};
/** m points on the unit circle up to rounding: t -> ((1 - t^2), 2t) / (1 + t^2). */
const circle = (m) => {
  const out = [];
  for (let i = 0; i < m; i++) {
    const t = i / 4 - m / 8, s = 1 + t * t;
    out.push((1 - t * t) / s, 2 * t / s);
  }
  return out;
};
/** Points of the plane through o spanned by a and b (rank 2 in 3D). */
function tilted(n, seed) {
  const r = rng(seed);
  const o = [0.3, -0.2, 0.5], a = [0.6, 0.48, 0], b = [-0.36, 0.48, 0.8];
  const out = [];
  for (let i = 0; i < n; i++) {
    const s = r(), t = r();
    for (let d = 0; d < 3; d++) out.push(o[d] + s * a[d] + t * b[d]);
  }
  return out;
}
/** Points of the line through o along a (rank 1 in 3D), at random or integer parameters. */
function line(n, seed, integer = false) {
  const r = rng(seed);
  const o = [0.1, 0.2, -0.3], a = [0.48, 0.6, 0.64];
  const out = [];
  for (let i = 0; i < n; i++) {
    const t = integer ? Math.floor(r() * 10) : r();
    for (let d = 0; d < 3; d++) out.push(o[d] + t * a[d]);
  }
  return out;
}
/** `pts` (d per point) with every `every`-th point repeated `times` more times at the end. */
function withCopies(pts, d, every, times = 1) {
  const out = [...pts];
  const n = pts.length / d;
  for (let k = 0; k < times; k++) for (let i = 0; i < n; i += every) out.push(...pts.slice(d * i, d * i + d));
  return out;
}
const scaled = (pts, s, off = 0) => pts.map((x) => off + s * x);
const pad = (pts, from, to) => {
  const out = [];
  for (let i = 0; i < pts.length; i += from) {
    for (let k = 0; k < to; k++) out.push(k < from ? pts[i + k] : 0);
  }
  return out;
};

/** The light sites and the heavy site's position of the five huge-weight inputs. */
export function heavyCases() {
  const cube = Array.from({ length: 8 }, (_, i) => [i & 1 ? 1 : -1, i & 2 ? 1 : -1, i & 4 ? 1 : -1]);
  const lattice = Array.from({ length: 64 }, (_, i) => [i % 4, (i >> 2) % 4, i >> 4]);
  return [[cube, [0, 0, 0]], [cube, [0.5, 0.25, 0]], [lattice, [2.625, 2.25, 1.125]], [lattice, [1.5, 2.625, 2.625]], [lattice, [2.625, 1.5, 2.25]]];
}

export function cases() {
  const out = [];
  const add = (name, fn, d, coords, opts, covers) => out.push({ name, fn, d, coords, opts, covers });
  const alpha = (name, coords, opts = {}, covers = '') => add(name, 'alpha', 3, coords, opts, covers);
  const dc = (name, d, coords, opts = {}, covers = '') => add(name, 'dcech', d, coords, { maxRadius: Infinity, ...opts }, covers);

  // ---- weighted alpha --------------------------------------------------------
  for (const n of [1, 2, 3, 4, 5, 7, 12, 40, 250, 3000]) alpha(`alpha uniform ${n}`, uniform(n, 3, 1000 + n), {}, 'general position');
  for (const [n, w] of [[5, 0.3], [12, 0.05], [60, 0.01], [60, 0.2], [500, 0.002], [500, 0.05]]) {
    alpha(`alpha uniform ${n} weights <= ${w}`, uniform(n, 3, 1100 + n), { weights: weightsOf(n, 1200 + n, w) }, 'weighted, hidden sites');
  }
  {
    const pts = uniform(30, 3, 1300);
    const weights = weightsOf(30, 1301, 0.01);
    weights[7] = 2; // one site so heavy that it hides many others
    alpha('alpha one dominant weight', pts, { weights }, 'weighted, most sites hidden');
  }
  for (const k of [2, 3, 4]) alpha(`alpha integer grid ${k}^3`, grid(k, 3), {}, 'cospherical lattice');
  alpha('alpha fcc 5', fcc(5), {}, 'cospherical lattice');
  alpha('alpha bcc 3', bcc(3), {}, 'cospherical lattice');
  {
    const g = grid(4, 3);
    const weights = [];
    for (let i = 0; i < g.length; i += 3) weights.push((g[i] + g[i + 1] + g[i + 2]) % 2 ? 0.4 : 0);
    alpha('alpha grid 4^3 odd weight 0.4', g, { weights }, 'weighted lattice, hidden sites');
  }
  alpha('alpha sphere 120', sphere(120), {}, 'near-cospherical');
  alpha('alpha 40 + 8 equal copies', withCopies(uniform(40, 3, 1400), 3, 5), {}, 'repeated positions, equal weights');
  {
    const pts = withCopies(uniform(40, 3, 1401), 3, 5);
    alpha('alpha 40 + 8 heavier copies', pts, { weights: [...Array(40).fill(0), ...Array(8).fill(0.02)] }, 'repeated positions, heavier copy');
    alpha('alpha 40 + 8 lighter copies', pts, { weights: [...Array(40).fill(0.02), ...Array(8).fill(0)] }, 'repeated positions, lighter copy');
  }
  alpha('alpha 20 + 3x copies', withCopies(uniform(20, 3, 1402), 3, 4, 3), {}, 'repeated positions, four copies');
  // Rank 2 (coplanar), rank 1 (collinear), rank 0 (coincident).
  for (const n of [3, 4, 9, 80]) alpha(`alpha coplanar ${n}`, tilted(n, 1500 + n), {}, 'rank 2');
  alpha('alpha coplanar 50 weighted', tilted(50, 1550), { weights: weightsOf(50, 1551, 0.03) }, 'rank 2, hidden sites');
  alpha('alpha coplanar 30 + 6 copies', withCopies(tilted(30, 1552), 3, 5), {}, 'rank 2, repeated positions');
  alpha('alpha coplanar integer grid 5x5', pad(grid(5, 2), 2, 3), {}, 'rank 2, cocircular');
  alpha('alpha coplanar circle 16', pad(circle(16), 2, 3), {}, 'rank 2, cocircular up to rounding');
  for (const n of [2, 3, 15]) alpha(`alpha collinear ${n}`, line(n, 1600 + n), {}, 'rank 1');
  alpha('alpha collinear 25 weighted', line(25, 1625), { weights: weightsOf(25, 1626, 0.02) }, 'rank 1, hidden sites');
  alpha('alpha collinear integer 30', line(30, 1630, true), { weights: weightsOf(30, 1631, 0.1) }, 'rank 1, repeated positions');
  // Equal weights at repeated positions on a line: which copy is the vertex
  // (the 1D tie). Above 30 points libc++'s std::sort is not an insertion sort.
  alpha('alpha collinear integer 80 equal copies', line(80, 1640, true), {}, 'rank 1, repeated positions, equal weights');
  {
    const pts = line(70, 1641, true);
    alpha('alpha collinear integer 70 equal-weight copies', pts, { weights: weightsOf(70, 1642, 1).map((w) => Math.floor(2 * w) / 4) }, 'rank 1, repeated positions, weight ties');
  }
  alpha('alpha coincident 5', Array(5).fill([0.25, -1, 3]).flat(), {}, 'rank 0');
  alpha('alpha coincident 6 weighted', Array(6).fill([0.25, -1, 3]).flat(), { weights: [0.1, 0.3, 0.3, 0, 0.2, 0.05] }, 'rank 0, heaviest kept');
  // Near-degenerate, scales.
  {
    const g = grid(4, 3);
    const r = rng(1700);
    alpha('alpha grid 4^3 jittered 1e-13', g.map((x) => x + (r() - 0.5) * 1e-13), {}, 'near-degenerate');
    const slab = uniform(200, 3, 1701);
    for (let i = 2; i < slab.length; i += 3) slab[i] *= 1e-9;
    alpha('alpha thin slab 1e-9', slab, {}, 'slivers');
    const flat = tilted(60, 1702);
    const r2 = rng(1703);
    alpha('alpha nearly coplanar 1e-12', flat.map((x) => x + (r2() - 0.5) * 1e-12), {}, 'rank decided by the tolerance');
  }
  for (const s of [1e-150, 1e-60, 1e60, 1e150]) alpha(`alpha uniform 25 scaled ${s}`, scaled(uniform(25, 3, 1800), s), {}, 'extreme scale');
  alpha('alpha uniform 100 offset 1e7', uniform(100, 3, 1801, 1, 1e7), {}, 'far from the origin');
  alpha('alpha uniform 25 weights 1e100', uniform(25, 3, 1802), { weights: weightsOf(25, 1803, 1e100) }, 'huge weights');
  // One heavy site among weight-0 sites on the cube's corners or the 4^3
  // lattice, W from 2^64 to 2^1022 (the inputs that exposed the overflow of
  // the triangulation's exact lifted test, fixed by its height cap of
  // 2026-10-16): the simplices are those of W = 2^64; the values overflow
  // from about W = 2^512 and turn NaN near 2^1020.
  for (const [ci, [light, heavy]] of heavyCases().entries()) {
    for (const scale of [1, 3.9]) {
      for (const k of [32, 300, 496, 498, 505, 511]) {
        const pts = [...light, heavy].flat();
        const weights = [...light.map(() => 0), scale * 2 ** (2 * k)];
        alpha(`alpha heavy site ${ci} W = ${scale} * 2^${2 * k}`, pts, { weights }, 'weights far above the extent');
      }
    }
  }
  // A few points far from the origin (added 2026-10-16 with the rank fix;
  // test/alpha_rank_far.test.mjs checks them against exact arithmetic): the
  // rounded centroid made their rank too high, and the builders refused.
  alpha('alpha far 3 points 6.6e7', [66000000.277390614, 66000000.53008141, 66000000.64737222, 66000000.35919209, 66000000.8515759, 66000000.861265495, 66000000.29374336, 66000000.61232948, 66000000.5340304], {}, 'far from the origin, rank 2');
  alpha('alpha far 2 points 1e8', uniform(2, 3, 2600, 1, 1e8), {}, 'far from the origin, rank 1');
  alpha('alpha far collinear 1.5e8', [0, 3, 1, 2].flatMap((k) => [1.5e8 + 0.25 * k, 3e8 + 0.5 * k, 4.5e8 + 0.75 * k]), {}, 'far from the origin, exactly collinear');
  alpha('alpha far 3 points 3e7 weighted', uniform(3, 3, 2601, 1, 3e7), { weights: [0.01, 0.02, 0] }, 'far from the origin, rank 2, weighted');
  dc('dcech 2D far 2 points 5.4e7', 2, [54000000.4642027, 54000000.453621276, 54000000.98834312, 54000000.92025982], {}, 'far from the origin, rank 1');
  dc('dcech 3D far 3 points 6.5e7', 3, uniform(3, 3, 2602, 1, 6.5e7), {}, 'far from the origin, rank 2');
  dc('dcech 3D far 2 points 1e7', 3, uniform(2, 3, 2603, 1, 1e7), {}, 'far from the origin, rank 1');
  dc('dcech 2D far 3 points 1e8', 2, uniform(3, 2, 2604, 1, 1e8), {}, 'far from the origin, rank 2');
  dc('dcech 3D far 4 coplanar 1e8', 3, [0, 1, 2, 3].flatMap((k) => { const s = k % 2, t = k >> 1; return [1e8 + s, 1e8 + t, 1e8 + 0.5 * s + 0.25 * t]; }), {}, 'far from the origin, exactly coplanar');
  // Cutoffs.
  for (const c of [1e-4, 0.004, 0.03]) alpha(`alpha uniform 250 cutoff ${c}`, uniform(250, 3, 1900), { maxSquaredRadius: c }, 'cutoff');
  alpha('alpha uniform 60 weighted cutoff 0.001', uniform(60, 3, 1901), { weights: weightsOf(60, 1902, 0.01), maxSquaredRadius: 0.001 }, 'cutoff, negative values');

  // ---- Delaunay–Čech, dimension 1 to 3 ---------------------------------------
  for (const n of [1, 2, 3, 20, 400]) dc(`dcech 1D uniform ${n}`, 1, uniform(n, 1, 2000 + n), {}, 'rank 1');
  dc('dcech 1D integer with repeats', 1, uniform(40, 1, 2050).map((x) => Math.floor(10 * x)), {}, 'rank 1, repeated points');
  for (const n of [2, 3, 4, 30, 600]) dc(`dcech 2D uniform ${n}`, 2, uniform(n, 2, 2100 + n), {}, 'rank 2');
  for (const k of [3, 5, 8]) dc(`dcech 2D integer grid ${k}x${k}`, 2, grid(k, 2), {}, 'rank 2, cocircular');
  dc('dcech 2D circle 20', 2, circle(20), {}, 'rank 2, cocircular up to rounding');
  dc('dcech 2D 50 + 10 copies', 2, withCopies(uniform(50, 2, 2150), 2, 5), {}, 'rank 2, repeated points');
  dc('dcech 2D collinear 12', 2, Array.from({ length: 12 }, (_, i) => [0.5 + 0.25 * i, -1 + 0.5 * i]).flat(), {}, 'rank 1 in 2D');
  dc('dcech 2D all equal 4', 2, Array(4).fill([0.3, 0.7]).flat(), {}, 'rank 0');
  for (const n of [1, 2, 4, 5, 25, 1500]) dc(`dcech 3D uniform ${n}`, 3, uniform(n, 3, 2200 + n), {}, 'rank 3');
  for (const k of [2, 3, 4]) dc(`dcech 3D integer grid ${k}^3`, 3, grid(k, 3), {}, 'cospherical lattice');
  dc('dcech 3D fcc 4', 3, fcc(4), {}, 'cospherical lattice');
  dc('dcech 3D sphere 80', 3, sphere(80), {}, 'near-cospherical');
  dc('dcech 3D 60 + 12 copies', 3, withCopies(uniform(60, 3, 2250), 3, 5), {}, 'repeated points (merged)');
  dc('dcech 3D coplanar 40', 3, tilted(40, 2260), {}, 'rank 2 in 3D');
  dc('dcech 3D collinear 15', 3, line(15, 2261), {}, 'rank 1 in 3D');
  dc('dcech 3D collinear integer 20', 3, line(20, 2262, true), {}, 'rank 1 in 3D, repeated points');
  dc('dcech 3D all equal 5', 3, Array(5).fill([1, 2, 3]).flat(), {}, 'rank 0');
  {
    const slab = uniform(150, 3, 2263);
    for (let i = 2; i < slab.length; i += 3) slab[i] *= 1e-9;
    dc('dcech 3D thin slab 1e-9', 3, slab, {}, 'slivers');
  }
  for (const s of [1e-150, 1e-60, 1e60, 1e150]) dc(`dcech 3D uniform 25 scaled ${s}`, 3, scaled(uniform(25, 3, 2300), s), {}, 'extreme scale');
  dc('dcech 2D uniform 30 scaled 1e150', 2, scaled(uniform(30, 2, 2301), 1e150), {}, 'extreme scale');
  dc('dcech 3D uniform 80 offset 1e6', 3, uniform(80, 3, 2302, 1, 1e6), {}, 'far from the origin');
  // Cutoffs and dimension caps.
  for (const [r, cap] of [[0.05, 3], [0.15, 3], [0.15, 0], [0.15, 1], [0.15, 2], [Infinity, 1], [0.2, 7]]) {
    dc(`dcech 3D uniform 200 radius ${r} dim ${cap}`, 3, uniform(200, 3, 2400), { maxRadius: r, maxSimplexDim: cap }, 'cutoff, dimension cap');
  }
  dc('dcech 2D uniform 200 radius 0.08 dim 1', 2, uniform(200, 2, 2401), { maxRadius: 0.08, maxSimplexDim: 1 }, 'cutoff, dimension cap');
  return out;
}

/**
 * The module's own entry points, below the TypeScript checks: what each
 * refuses (class and message), the cutoff sentinels, NaN values, and the
 * coefficient field. `args` are passed as they are (number arrays become
 * Float64Arrays in record.mjs).
 */
export function rawCases() {
  const out = [];
  const add = (name, fn, args, covers) => out.push({ name, fn, args, covers });
  const p3 = uniform(12, 3, 3000);
  const c4 = pad(p3, 3, 4);
  const withW = (coords, i, w) => coords.map((x, k) => (k === 4 * i + 3 ? w : x));

  // weightedAlphaComplexFlat(coords, maxSquaredRadius); weightedAlphaPipeline(coords, cutoff, coeff, withSimplices)
  add('alpha flat: empty', 'weightedAlphaComplexFlat', [[], 0], 'refusal');
  add('alpha flat: length 7', 'weightedAlphaComplexFlat', [c4.slice(0, 7), 0], 'refusal');
  add('alpha flat: weight -0.5 at 3', 'weightedAlphaComplexFlat', [withW(c4, 3, -0.5), 0], 'refusal, message with %f');
  add('alpha flat: weight -1e-300 at 0', 'weightedAlphaComplexFlat', [withW(c4, 0, -1e-300), 0], 'refusal, message with %f');
  add('alpha flat: weight -1.5e20 at 11', 'weightedAlphaComplexFlat', [withW(c4, 11, -1.5e20), 0], 'refusal, message with %f');
  add('alpha flat: weight -inf', 'weightedAlphaComplexFlat', [withW(c4, 2, -Infinity), 0], 'refusal, message with %f');
  add('alpha flat: weight NaN', 'weightedAlphaComplexFlat', [withW(c4, 2, NaN), 0], 'NaN weight passes the check');
  add('alpha flat: weight +inf', 'weightedAlphaComplexFlat', [withW(c4, 2, Infinity), 0], 'infinite weight');
  add('alpha flat: coordinate NaN', 'weightedAlphaComplexFlat', [c4.map((x, k) => (k === 5 ? NaN : x)), 0], 'non-finite coordinate');
  add('alpha flat: coordinate +inf', 'weightedAlphaComplexFlat', [c4.map((x, k) => (k === 5 ? Infinity : x)), 0], 'non-finite coordinate');
  add('alpha flat: 3 points coordinate +inf', 'weightedAlphaComplexFlat', [c4.slice(0, 12).map((x, k) => (k === 5 ? Infinity : x)), 0], 'non-finite coordinate, below 4 sites');
  add('alpha flat: coplanar coordinate NaN', 'weightedAlphaComplexFlat', [pad(tilted(8, 3001), 3, 4).map((x, k) => (k === 9 ? NaN : x)), 0], 'non-finite coordinate');
  add('alpha flat: weights 1e308', 'weightedAlphaComplexFlat', [pad(p3, 3, 4).map((x, k) => (k % 4 === 3 ? 1e308 * (1 + (k % 3)) / 3 : x)), 0], 'power spheres overflow: NaN values');
  add('alpha flat: coordinates 1e200', 'weightedAlphaComplexFlat', [c4.map((x, k) => (k % 4 === 3 ? 0 : 1e200 * x)), 0], 'squared coordinates overflow');
  add('alpha flat: coordinates 1e160 cutoff 1', 'weightedAlphaComplexFlat', [c4.map((x, k) => (k % 4 === 3 ? 0 : 1e160 * x)), 1], 'the extent overflows');
  add('alpha flat: coordinates 1e154 (NaN values)', 'weightedAlphaComplexFlat', [c4.map((x, k) => (k % 4 === 3 ? 0 : 1e154 * x)), 0], 'refusal: NaN values');
  add('alpha flat: coordinates 1e154 cutoff 1', 'weightedAlphaComplexFlat', [c4.map((x, k) => (k % 4 === 3 ? 0 : 1e154 * x)), 1], 'refusal: NaN values with a cutoff');
  add('alpha flat: coordinates 3e153 weighted', 'weightedAlphaComplexFlat', [c4.map((x, k) => (k % 4 === 3 ? 2.7e306 * (k % 3) : 3e153 * x)), 0], 'refusal: NaN values');
  add('alpha flat: coordinates 3e153', 'weightedAlphaComplexFlat', [c4.map((x, k) => (k % 4 === 3 ? 0 : 3e153 * x)), 0], 'near overflow');
  add('alpha pipeline: coordinates 1e154', 'weightedAlphaPipeline', [c4.map((x, k) => (k % 4 === 3 ? 0 : 1e154 * x)), 0, 2, true], 'refusal: NaN values');
  add('alpha flat: coplanar 1e200', 'weightedAlphaComplexFlat', [pad(tilted(8, 3002), 3, 4).map((x, k) => (k % 4 === 3 ? 0 : 1e200 * x)), 0], 'rank 2, overflow');
  add('alpha flat: collinear 1e200', 'weightedAlphaComplexFlat', [pad(line(6, 3003), 3, 4).map((x, k) => (k % 4 === 3 ? 0 : 1e200 * x)), 0], 'rank 1, overflow');
  add('alpha flat: centroid overflows', 'weightedAlphaComplexFlat', [[1.5e308, 0, 0, 0, 1.6e308, 0, 0, 0, 1.7e308, 0, 0, 0, -1e308, 0, 0, 0], 0], 'finite coordinates, overflowing centroid');
  for (const c of [0, -1, NaN, -Infinity, Infinity, 1e-9, 0.02]) add(`alpha flat: cutoff ${c}`, 'weightedAlphaComplexFlat', [c4, c], 'cutoff sentinel');
  add('alpha pipeline: coeff 2 with simplices', 'weightedAlphaPipeline', [c4, 0, 2, true], 'pipeline');
  add('alpha pipeline: coeff 3', 'weightedAlphaPipeline', [c4, 0, 3, false], 'pipeline');
  add('alpha pipeline: coeff 65521 weighted', 'weightedAlphaPipeline', [pad(uniform(40, 3, 3004), 3, 4).map((x, k) => (k % 4 === 3 ? 0.01 * ((k * 7) % 5) : x)), 0, 65521, true], 'pipeline');
  add('alpha pipeline: coeff 4', 'weightedAlphaPipeline', [c4, 0, 4, false], 'refusal by the reducer');
  add('alpha pipeline: coeff 1', 'weightedAlphaPipeline', [c4, 0, 1, false], 'refusal by the reducer');
  add('alpha pipeline: coeff 0', 'weightedAlphaPipeline', [c4, 0, 0, false], 'refusal by the reducer');
  add('alpha pipeline: weight -2', 'weightedAlphaPipeline', [withW(c4, 1, -2), 0, 2, false], 'refusal');
  add('alpha pipeline: NaN values', 'weightedAlphaPipeline', [pad(p3, 3, 4).map((x, k) => (k % 4 === 3 ? 1e308 * (1 + (k % 3)) / 3 : x)), 0, 2, false], 'NaN values');
  add('alpha pipeline: one point', 'weightedAlphaPipeline', [[1, 2, 3, 0.5], 0, 2, true], 'rank 0');
  add('alpha pipeline: cutoff 1e-9', 'weightedAlphaPipeline', [c4, 1e-9, 2, true], 'cutoff keeps the vertices');
  add('alpha pipeline: rank 0 cutoff below -w', 'weightedAlphaPipeline', [[1, 2, 3, 0.5, 1, 2, 3, 0.25], 1e-9, 2, true], 'rank 0, negative value');

  // delaunayCechComplexFlat(points, dim, maxRadius, maxSimplexDim)
  const q2 = uniform(10, 2, 3100);
  add('dcech flat: dim 0', 'delaunayCechComplexFlat', [q2, 0, 1, 3], 'refusal');
  add('dcech flat: dim -1', 'delaunayCechComplexFlat', [q2, -1, 1, 3], 'refusal');
  add('dcech flat: dim 4', 'delaunayCechComplexFlat', [uniform(8, 4, 3101), 4, 1, 3], 'refusal');
  add('dcech flat: length 7 dim 2', 'delaunayCechComplexFlat', [q2.slice(0, 7), 2, 1, 3], 'refusal');
  add('dcech flat: empty', 'delaunayCechComplexFlat', [[], 2, 1, 3], 'refusal');
  for (const r of [0, -1, NaN, -Infinity]) add(`dcech flat: radius ${r}`, 'delaunayCechComplexFlat', [q2, 2, r, 3], 'refusal, message with %f');
  add('dcech flat: radius -2.5e-7', 'delaunayCechComplexFlat', [q2, 2, -2.5e-7, 3], 'refusal, message with %f');
  add('dcech flat: max dim -1', 'delaunayCechComplexFlat', [q2, 2, 1, -1], 'refusal');
  add('dcech flat: max dim -1 radius 0', 'delaunayCechComplexFlat', [q2, 2, 0, -1], 'refusal, order of checks');
  add('dcech flat: coordinate NaN', 'delaunayCechComplexFlat', [q2.map((x, k) => (k === 3 ? NaN : x)), 2, 1, 3], 'refusal');
  add('dcech flat: coordinate -inf', 'delaunayCechComplexFlat', [q2.map((x, k) => (k === 3 ? -Infinity : x)), 2, 1, 3], 'refusal');
  add('dcech flat: one point dim 1', 'delaunayCechComplexFlat', [[0.5], 1, 1, 3], 'one point');
  add('dcech flat: max dim 0', 'delaunayCechComplexFlat', [q2, 2, 1, 0], 'vertices only');
  add('dcech flat: max dim 100', 'delaunayCechComplexFlat', [q2, 2, Infinity, 100], 'cap above the dimension');
  add('dcech flat: radius 1e-300', 'delaunayCechComplexFlat', [q2, 2, 1e-300, 3], 'vertices only');
  add('dcech flat: 3D 1e200', 'delaunayCechComplexFlat', [uniform(10, 3, 3102, 1e200), 3, Infinity, 3], 'the extent overflows: rank 0');
  add('dcech flat: 3D 1.3e154 (NaN radius)', 'delaunayCechComplexFlat', [uniform(10, 3, 3102, 1.3e154), 3, Infinity, 3], 'refusal: NaN radius');
  add('dcech flat: 3D 1.3e154 radius 1', 'delaunayCechComplexFlat', [uniform(10, 3, 3102, 1.3e154), 3, 1, 3], 'refusal before the cutoff');
  add('dcech flat: 2D 2e154', 'delaunayCechComplexFlat', [uniform(10, 2, 3102, 2e154), 2, Infinity, 3], 'infinite radii');
  add('dcech flat: 2D 1.3e154', 'delaunayCechComplexFlat', [uniform(10, 2, 3102, 1.3e154), 2, Infinity, 3], 'near overflow');
  add('dcech flat: 1D 1.5e308', 'delaunayCechComplexFlat', [[1.5e308, -1.5e308, 0, 1e308], 1, Infinity, 3], 'radius overflow');
  add('dcech flat: 1D 2e154', 'delaunayCechComplexFlat', [uniform(10, 1, 3102, 2e154), 1, Infinity, 3], 'near overflow');

  // cechPipeline(points, dim, maxRadius, maxSimplexDim, coeff, withSimplices), dimension 1 to 3
  add('cech pipeline: dim 0', 'cechPipeline', [q2, 0, 1, 3, 2, false], 'refusal');
  add('cech pipeline: length 7 dim 2', 'cechPipeline', [q2.slice(0, 7), 2, 1, 3, 2, false], 'refusal');
  add('cech pipeline: one point', 'cechPipeline', [[0.5, 0.5], 2, 1, 3, 2, false], 'refusal');
  add('cech pipeline: empty', 'cechPipeline', [[], 3, 1, 3, 2, false], 'refusal');
  for (const r of [0, -1, NaN]) add(`cech pipeline: radius ${r}`, 'cechPipeline', [q2, 2, r, 3, 2, false], 'refusal');
  add('cech pipeline: max dim -1', 'cechPipeline', [q2, 2, 1, -1, 2, false], 'refusal');
  add('cech pipeline: coordinate NaN', 'cechPipeline', [q2.map((x, k) => (k === 0 ? NaN : x)), 2, 1, 3, 2, false], 'refusal');
  add('cech pipeline: coeff 4', 'cechPipeline', [q2, 2, 1, 3, 4, false], 'refusal by the reducer');
  add('cech pipeline: coeff 2 with simplices', 'cechPipeline', [q2, 2, 0.3, 2, 2, true], 'pipeline');
  add('cech pipeline: 1D coeff 3', 'cechPipeline', [uniform(30, 1, 3104), 1, Infinity, 3, 3, true], 'pipeline');
  add('cech pipeline: 3D coeff 5', 'cechPipeline', [uniform(60, 3, 3105), 3, 0.25, 3, 5, true], 'pipeline');
  add('cech pipeline: 3D all equal', 'cechPipeline', [Array(4).fill([1, 1, 1]).flat(), 3, 1, 3, 2, true], 'rank 0');
  add('cech pipeline: 3D 1e200', 'cechPipeline', [uniform(10, 3, 3102, 1e200), 3, Infinity, 3, 2, false], 'the extent overflows: rank 0');
  add('cech pipeline: 3D 1.3e154', 'cechPipeline', [uniform(10, 3, 3102, 1.3e154), 3, Infinity, 3, 2, false], 'refusal: NaN radius');
  add('cech pipeline: 2D 2e154', 'cechPipeline', [uniform(10, 2, 3102, 2e154), 2, Infinity, 3, 2, true], 'infinite radii');
  return out;
}
