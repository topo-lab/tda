// Inputs of the triangulation oracle (record.mjs, test/triangulation_oracle.test.mjs):
// every public function whose result depends on the regular triangulation
// (alphaComplex/alphaPersistence on rank-3 and rank-2 input,
// delaunayCechComplex/cechPersistence on points in dimension 1 to 3,
// orderKDelaunayMosaic/orderKDelaunayMosaicPersistence), on general-position, weighted,
// cospherical, cocircular, near-degenerate, repeated and extreme-scale
// input. Seeded and platform-independent (integer arithmetic on BigInt, and
// + - * / and Math.sqrt on IEEE doubles only: no Math.sin or Math.cos, whose
// last bits are implementation-defined).
//
// Each case is { name, fn, d, coords, opts, covers }: fn is 'alpha', 'dcech'
// or 'kfold'; opts are passed to both functions of the family.

/** xorshift64*, uniform in [0, 1). */
export function rng(seed) {
  let s = (BigInt(seed) * 0x9e3779b97f4a7c15n + 0x2545f4914f6cdd1dn) & 0xffffffffffffffffn;
  return () => {
    s ^= s >> 12n; s ^= (s << 25n) & 0xffffffffffffffffn; s ^= s >> 27n;
    const x = (s * 0x2545f4914f6cdd1dn) & 0xffffffffffffffffn;
    return Number(x >> 11n) / 2 ** 53;
  };
}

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
/**
 * m points on the unit sphere up to rounding, by the inverse stereographic
 * projection of scattered rational (u, v): only + - * /, so every platform
 * gets the same bits (Math.sin and Math.cos do not promise that).
 */
const sphere = (m) => {
  const out = [];
  for (let i = 0; i < m; i++) {
    const u = ((i * 37) % 101) / 25 - 2, v = ((i * 59) % 103) / 26 - 2;
    const s = u * u + v * v + 1;
    out.push(2 * u / s, 2 * v / s, (u * u + v * v - 1) / s);
  }
  return out;
};
/** 24 points on the unit circle up to rounding: t -> ((1 - t^2), 2t) / (1 + t^2). */
const circle24 = () => {
  const out = [];
  for (let i = 0; i < 24; i++) {
    const t = i / 4 - 3, s = 1 + t * t;
    out.push((1 - t * t) / s, 2 * t / s);
  }
  return out;
};
/** n distinct random sites of the side^3 lattice. */
function latticeSubset(side, n, seed) {
  const r = rng(seed);
  const cells = Array.from({ length: side ** 3 }, (_, i) => i);
  for (let i = cells.length - 1; i > 0; i--) {
    const j = Math.floor(r() * (i + 1));
    [cells[i], cells[j]] = [cells[j], cells[i]];
  }
  return cells.slice(0, n).flatMap((q) => [q % side, Math.floor(q / side) % side, Math.floor(q / side / side)]);
}
/** Points on the plane through o spanned by a and b (rank 2 in 3D). */
function tilted(n, seed, grid6 = false) {
  const r = rng(seed);
  const o = [0.3, -0.2, 0.5], a = [0.6, 0.48, 0], b = [-0.36, 0.48, 0.8];
  const out = [];
  for (let i = 0; i < n; i++) {
    const s = grid6 ? i % 6 : r(), t = grid6 ? Math.floor(i / 6) : r();
    for (let d = 0; d < 3; d++) out.push(o[d] + s * a[d] + t * b[d]);
  }
  return out;
}
const scaled = (pts, s, off = 0) => pts.map((x) => off + s * x);
/** n random sites of the side x side integer grid (z = 0 when dim3). */
function planarSubset(side, n, seed, dim3) {
  const r = rng(seed);
  const cells = Array.from({ length: side * side }, (_, i) => i);
  for (let i = cells.length - 1; i > 0; i--) {
    const j = Math.floor(r() * (i + 1));
    [cells[i], cells[j]] = [cells[j], cells[i]];
  }
  return cells.slice(0, n).flatMap((q) => (dim3 ? [q % side, Math.floor(q / side), 0] : [q % side, Math.floor(q / side)]));
}

export function cases() {
  const out = [];
  const add = (name, fn, d, coords, opts = {}, covers = '') => out.push({ name, fn, d, coords, opts, covers });

  // ---- weighted alpha, rank 3 ------------------------------------------------
  for (const n of [4, 5, 6, 10, 30, 100, 300, 1000]) add(`alpha uniform ${n}`, 'alpha', 3, uniform(n, 3, 100 + n), {}, 'general position');
  for (const [n, w] of [[30, 0.002], [100, 0.05], [400, 0.002], [400, 0.05], [400, 0.3]]) {
    add(`alpha uniform ${n} weights <= ${w}`, 'alpha', 3, uniform(n, 3, 200 + n), { weights: weightsOf(n, 300 + n, w) }, 'weighted, hidden sites');
  }
  for (const k of [2, 3, 4, 5, 6]) add(`alpha integer grid ${k}^3`, 'alpha', 3, grid(k, 3), {}, 'cospherical lattice');
  for (const w of [0.1, 0.6, 1.2]) {
    const g = grid(5, 3);
    const weights = [];
    for (let i = 0; i < g.length; i += 3) weights.push((g[i] + g[i + 1] + g[i + 2]) % 2 ? w : 0);
    add(`alpha grid 5^3 odd weight ${w}`, 'alpha', 3, g, { weights }, 'weighted lattice, hidden sites');
  }
  add('alpha fcc 6', 'alpha', 3, fcc(6), {}, 'cospherical lattice');
  add('alpha bcc 4', 'alpha', 3, bcc(4), {}, 'cospherical lattice');
  add('alpha sphere 200', 'alpha', 3, sphere(200), {}, 'near-cospherical');
  {
    const slab = uniform(300, 3, 7);
    for (let i = 2; i < slab.length; i += 3) slab[i] *= 1e-7;
    add('alpha thin slab 1e-7', 'alpha', 3, slab, {}, 'slivers');
  }
  add('alpha offset 1e5', 'alpha', 3, uniform(200, 3, 8, 1, 1e5), { weights: weightsOf(200, 9, 0.001) }, 'far from the origin');
  {
    const g = grid(6, 3);
    const r = rng(10);
    add('alpha grid 6^3 jittered 1e-12', 'alpha', 3, g.map((x) => x + (r() - 0.5) * 1e-12), {}, 'near-degenerate');
  }
  {
    const p = [];
    for (let x = 0; x < 6; x++) for (let y = 0; y < 6; y++) p.push(x, y, 0);
    p.push(2.5, 2.5, 1);
    add('alpha 6x6 plane + apex', 'alpha', 3, p, {}, 'coplanar hull facet');
  }
  add('alpha two clusters', 'alpha', 3, [...uniform(80, 3, 11), ...uniform(80, 3, 12, 1, 1000)], {}, 'two scales');
  for (let s = 0; s < 40; s++) {
    const n = 5 + (s * 7) % 56;
    const pts = latticeSubset(4, n, 400 + s);
    const opts = s % 2 ? { weights: weightsOf(n, 500 + s, 1).map((w) => Math.floor(4 * w) / 4) } : {};
    add(`alpha lattice 4^3 subset ${s}`, 'alpha', 3, pts, opts, 'lattice subset');
  }
  add('alpha uniform 300 cutoff 0.01', 'alpha', 3, uniform(300, 3, 13), { maxSquaredRadius: 0.01 }, 'cutoff');
  // Repeated positions: Geogram kept a copy chosen by its randomized order.
  {
    const base = uniform(60, 3, 14);
    const pts = [...base];
    for (let i = 0; i < 60; i += 5) pts.push(base[3 * i], base[3 * i + 1], base[3 * i + 2]);
    add('alpha 60 + 12 equal copies', 'alpha', 3, pts, {}, 'repeated positions, equal weights');
    const weights = [...Array(60).fill(0), ...Array(12).fill(0.01)];
    add('alpha 60 + 12 heavier copies', 'alpha', 3, pts, { weights }, 'repeated positions, heavier copy');
    const lighter = [...weightsOf(60, 15, 0.01).map((w) => 0.01 + w), ...Array(12).fill(0)];
    add('alpha 60 + 12 lighter copies', 'alpha', 3, pts, { weights: lighter }, 'repeated positions, lighter copy');
  }
  // Extreme scales: Geogram's arithmetic overflowed or underflowed.
  for (const s of [1e-150, 1e-80, 1e80, 1e150]) add(`alpha uniform 30 scaled ${s}`, 'alpha', 3, scaled(uniform(30, 3, 16), s), {}, 'extreme scale');
  for (const s of [1e-40, 1e40]) add(`alpha uniform 30 scaled ${s}`, 'alpha', 3, scaled(uniform(30, 3, 16), s), {}, 'large and small scale');

  // ---- weighted alpha, rank 2 (coplanar: the 2D triangulation) ---------------
  for (const n of [3, 4, 10, 30, 100]) add(`alpha coplanar ${n}`, 'alpha', 3, tilted(n, 600 + n), {}, 'rank 2, general position');
  add('alpha coplanar 30 weighted', 'alpha', 3, tilted(30, 631), { weights: weightsOf(30, 632, 0.05) }, 'rank 2, hidden sites');
  add('alpha coplanar grid 6x6 tilted', 'alpha', 3, tilted(36, 0, true), {}, 'rank 2, cocircular up to rounding');
  {
    const g = [];
    for (let x = 0; x < 6; x++) for (let y = 0; y < 6; y++) g.push(x, y, 0);
    add('alpha coplanar integer grid 6x6', 'alpha', 3, g, {}, 'rank 2, cocircular');
    const g9 = [];
    for (let x = 0; x < 9; x++) for (let y = 0; y < 9; y++) g9.push(x, y, 0);
    add('alpha coplanar integer grid 9x9', 'alpha', 3, g9, {}, 'rank 2, cocircular');
    const c2 = circle24(), p = [];
    for (let i = 0; i < 24; i++) p.push(c2[2 * i], c2[2 * i + 1], 0);
    add('alpha coplanar circle 24', 'alpha', 3, p, {}, 'rank 2, cocircular up to rounding');
  }
  for (const [seed, side, n] of [[9019, 9, 63], [9150, 7, 44], [9151, 8, 60], [9168, 4, 16], [9173, 9, 77], [9216, 10, 93], [9253, 5, 17], [9255, 7, 31]]) {
    add(`alpha coplanar lattice tie ${seed}`, 'alpha', 3, planarSubset(side, n, seed, true), {}, 'rank 2, cocircular: the 2D tie rule decides');
  }
  add('alpha collinear 20', 'alpha', 3, Array.from({ length: 20 }, (_, i) => [i * 0.1, i * 0.2, i * 0.3]).flat(), {}, 'rank 1');

  // ---- Delaunay–Čech and Čech persistence, dimension 1 to 3 -----------------
  const dc = (name, d, coords, covers, opts = {}) => add(name, 'dcech', d, coords, { maxRadius: Infinity, ...opts }, covers);
  dc('dcech 1D uniform 30', 1, uniform(30, 1, 700), 'rank 1');
  for (const n of [3, 4, 10, 50, 300]) dc(`dcech 2D uniform ${n}`, 2, uniform(n, 2, 710 + n), 'rank 2, general position');
  for (const k of [4, 6, 9, 12]) dc(`dcech 2D integer grid ${k}x${k}`, 2, grid(k, 2), 'rank 2, cocircular');
  dc('dcech 2D dyadic grid 8x8', 2, grid(8, 2, 0.125), 'rank 2, cocircular');
  dc('dcech 2D decimal grid 7x7', 2, grid(7, 2, 0.1), 'rank 2, cocircular up to rounding');
  {
    dc('dcech 2D circle 24', 2, circle24(), 'rank 2, cocircular up to rounding');
    const hex = [];
    for (let i = 0; i < 7; i++) for (let j = 0; j < 7; j++) hex.push(i + 0.5 * (j % 2), j * Math.sqrt(3) / 2);
    dc('dcech 2D hexagonal 7x7', 2, hex, 'rank 2, cocircular up to rounding');
    const base = uniform(40, 2, 720);
    const dup = [...base];
    for (let i = 0; i < 10; i++) dup.push(base[2 * i], base[2 * i + 1]);
    dc('dcech 2D 40 + 10 copies', 2, dup, 'rank 2, repeated points');
  }
  for (let s = 0; s < 10; s++) {
    const pts = latticeSubset(5, 6 + 3 * s, 730 + s).filter((_, i) => i % 3 !== 2);
    dc(`dcech 2D lattice 5x5 subset ${s}`, 2, pts.slice(0, 2 * Math.floor(pts.length / 2)), 'rank 2, lattice subset');
  }
  // Cocircular subsets on which Geogram's 2D tie rule and the consistent one
  // pick different triangulations (found by searching seeds 9001-12999).
  for (const [seed, side, n] of [[9019, 9, 63], [9496, 10, 58], [9972, 10, 65], [11026, 7, 20], [11720, 8, 48]]) {
    dc(`dcech 2D lattice tie ${seed}`, 2, planarSubset(side, n, seed, false), 'rank 2, cocircular: the 2D tie rule decides');
  }
  dc('dcech 3D coplanar tilted 40', 3, tilted(40, 740), 'rank 2 in 3D');
  dc('dcech 3D coplanar grid 6x6', 3, tilted(36, 0, true), 'rank 2 in 3D, cocircular up to rounding');
  for (const n of [4, 5, 10, 50, 300]) dc(`dcech 3D uniform ${n}`, 3, uniform(n, 3, 750 + n), 'general position');
  for (const k of [3, 4, 5]) dc(`dcech 3D integer grid ${k}^3`, 3, grid(k, 3), 'cospherical lattice');
  dc('dcech 3D bcc 3', 3, bcc(3), 'cospherical lattice');
  dc('dcech 3D sphere 100', 3, sphere(100), 'near-cospherical');
  {
    const base = uniform(100, 3, 760);
    const dup = [...base];
    for (let i = 0; i < 20; i++) dup.push(base[3 * (4 * i)], base[3 * (4 * i) + 1], base[3 * (4 * i) + 2]);
    dc('dcech 3D 100 + 20 copies', 3, dup, 'repeated points (merged)');
  }
  for (let s = 0; s < 10; s++) dc(`dcech 3D lattice 4^3 subset ${s}`, 3, latticeSubset(4, 8 + 5 * s, 770 + s), 'lattice subset');
  dc('dcech 3D uniform 100 radius 0.2 dim 2', 3, uniform(100, 3, 780), 'cutoff', { maxRadius: 0.2, maxSimplexDim: 2 });
  for (const s of [1e-80, 1e80]) dc(`dcech 3D uniform 30 scaled ${s}`, 3, scaled(uniform(30, 3, 790), s), 'extreme scale');

  // ---- order-k Delaunay mosaic ---------------------------------------------------------
  for (const [n, k] of [[8, 1], [8, 2], [12, 1], [12, 2], [12, 3], [20, 1], [20, 2], [20, 3], [20, 4], [40, 2], [40, 3]]) {
    add(`kfold uniform ${n} k=${k}`, 'kfold', 3, uniform(n, 3, 800 + 10 * n + k), { k }, 'general position');
  }
  add('kfold uniform 30 k=2 cutoff', 'kfold', 3, uniform(30, 3, 830), { k: 2, maxSquaredRadius: 0.05, maxSimplexDim: 2 }, 'cutoff');
  add('kfold integer grid 3^3 k=1', 'kfold', 3, grid(3, 3), { k: 1 }, 'cospherical lattice');
  {
    const g = grid(3, 3);
    const r = rng(840);
    add('kfold grid 3^3 jittered 1e-3 k=2', 'kfold', 3, g.map((x) => x + (r() - 0.5) * 1e-3), { k: 2 }, 'near-lattice');
    const g2 = grid(3, 3);
    const r2 = rng(841);
    add('kfold grid 3^3 jittered 1e-9 k=2', 'kfold', 3, g2.map((x) => x + (r2() - 0.5) * 1e-9), { k: 2 }, 'near-degenerate (exact fallback)');
  }
  add('kfold cube corners k=2', 'kfold', 3, grid(2, 3), { k: 2 }, 'exactly cospherical (refused)');
  add('kfold sphere 30 k=2', 'kfold', 3, sphere(30), { k: 2 }, 'near-cospherical');
  return out;
}
