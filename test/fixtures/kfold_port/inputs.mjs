// Inputs of the k-fold cover oracle (record.mjs, test/kfold_port_oracle.test.mjs),
// recorded before the k-fold cover builder moved from C++ to Rust.
//
// Two kinds of case:
//  * { name, kind: 'api', coords, opts, covers }: kFoldCoverComplex and
//    kFoldCoverPersistence on { coords, d: 3 } with `opts` (persistence also
//    with `coeff: 3` when `opts.coeff3` is set; that key is not passed on);
//  * { name, kind: 'raw', entry, args, covers }: one call of the module's own
//    entry point (`kFoldCoverComplexFlat` or `kFoldCoverPipeline`) below the
//    TypeScript checks, decoded the way the API decodes engine errors.
//
// Seeded and platform-independent: integer arithmetic on BigInt, and
// + - * / and Math.sqrt on IEEE doubles only (no Math.sin or Math.cos, whose
// last bits are implementation-defined).
import { rng } from '../triangulation/inputs.mjs';

const uniform = (n, seed, scale = 1, offset = 0) => {
  const r = rng(seed);
  return Array.from({ length: 3 * n }, () => offset + scale * r());
};
/** A rough Gaussian: the sum of four uniforms, centred. */
const gaussian = (n, seed) => {
  const r = rng(seed);
  return Array.from({ length: 3 * n }, () => r() + r() + r() + r() - 2);
};
function grid(k, step = 1) {
  const out = [];
  for (let x = 0; x < k; x++) for (let y = 0; y < k; y++) for (let z = 0; z < k; z++) out.push(step * x, step * y, step * z);
  return out;
}
const fcc = (k) => {
  const out = [];
  for (let x = 0; x < k; x++) for (let y = 0; y < k; y++) for (let z = 0; z < k; z++) if ((x + y + z) % 2 === 0) out.push(x, y, z);
  return out;
};
const bcc = (k) => {
  const out = grid(k);
  for (let x = 0; x + 1 < k; x++) for (let y = 0; y + 1 < k; y++) for (let z = 0; z + 1 < k; z++) out.push(x + 0.5, y + 0.5, z + 0.5);
  return out;
};
const jitter = (pts, amount, seed) => {
  const r = rng(seed);
  return pts.map((x) => x + (r() - 0.5) * amount);
};
/**
 * m points on the unit sphere up to rounding, by the inverse stereographic
 * projection of scattered rational (u, v).
 */
const sphere = (m, a = 37, b = 59) => {
  const out = [];
  for (let i = 0; i < m; i++) {
    const u = ((i * a) % 101) / 25 - 2, v = ((i * b) % 103) / 26 - 2;
    const s = u * u + v * v + 1;
    out.push(2 * u / s, 2 * v / s, (u * u + v * v - 1) / s);
  }
  return out;
};
/** Rows of a flat [x, y, z] list in a seeded order. */
function shuffled(pts, seed) {
  const r = rng(seed);
  const n = pts.length / 3;
  const idx = Array.from({ length: n }, (_, i) => i);
  for (let i = n - 1; i > 0; i--) {
    const j = Math.floor(r() * (i + 1));
    [idx[i], idx[j]] = [idx[j], idx[i]];
  }
  return idx.flatMap((i) => pts.slice(3 * i, 3 * i + 3));
}
const reversed = (pts) => {
  const out = [];
  for (let i = pts.length / 3 - 1; i >= 0; i--) out.push(...pts.slice(3 * i, 3 * i + 3));
  return out;
};
/** n distinct random sites of the side^3 integer lattice. */
function latticeSubset(side, n, seed) {
  const r = rng(seed);
  const cells = Array.from({ length: side ** 3 }, (_, i) => i);
  for (let i = cells.length - 1; i > 0; i--) {
    const j = Math.floor(r() * (i + 1));
    [cells[i], cells[j]] = [cells[j], cells[i]];
  }
  return cells.slice(0, n).flatMap((c) => [c % side, Math.floor(c / side) % side, Math.floor(c / side / side)]);
}

/**
 * n sites of the side^3 lattice, shuffled with xorshift64 (13, 7, 17) from
 * `seed` (the order kfold/tests.rs TIE_LATTICE was taken in).
 */
function xorshiftLatticeSubset(side, n, seed) {
  const M = (1n << 64n) - 1n;
  let s = seed;
  const cells = Array.from({ length: side ** 3 }, (_, i) => i);
  for (let i = cells.length - 1; i >= 1; i--) {
    s ^= (s << 13n) & M; s ^= s >> 7n; s ^= (s << 17n) & M;
    const j = Number(s % BigInt(i + 1));
    [cells[i], cells[j]] = [cells[j], cells[i]];
  }
  return cells.slice(0, n).flatMap((c) => [c % side, Math.floor(c / side) % side, Math.floor(c / side / side)]);
}

export function cases() {
  const out = [];
  const api = (name, coords, opts, covers) => out.push({ name, kind: 'api', coords, opts, covers });
  const raw = (name, entry, args, covers) => out.push({ name, kind: 'raw', entry, args, covers });

  // --- general position, k = 1..6 ------------------------------------------
  for (const n of [6, 8, 10, 15, 25, 40, 70, 120]) {
    for (let k = 1; k <= 6 && k <= n - 3; k++) {
      api(`uniform ${n} k=${k}`, uniform(n, 1000 + 7 * n), { k, coeff3: n === 40 && k <= 3 }, 'general position');
    }
  }
  for (const k of [1, 2, 3]) api(`uniform 250 k=${k}`, uniform(250, 2250), { k }, 'general position, larger');
  api('uniform 500 k=2', uniform(500, 2500), { k: 2 }, 'general position, larger');
  api('uniform 200 k=6', uniform(200, 2200), { k: 6 }, 'general position, larger k');
  for (const k of [1, 2, 3, 4]) api(`gaussian 60 k=${k}`, gaussian(60, 3060), { k }, 'general position, clustered');
  for (const k of [2, 3]) {
    const a = uniform(40, 1280);
    api(`uniform 40 reversed k=${k}`, reversed(a), { k }, 'input order');
    api(`uniform 40 shuffled k=${k}`, shuffled(a, 41), { k }, 'input order');
  }
  for (const k of [2, 3]) {
    const r = rng(4040);
    const slab = Array.from({ length: 120 }, (_, i) => r() * [1, 1e-3, 1e3][i % 3]);
    api(`anisotropic 40 k=${k}`, slab, { k }, 'anisotropic axes');
  }

  // --- options ------------------------------------------------------------
  const base = uniform(40, 1280);
  for (const cut of [0.005, 0.02, 0.08, 0.3]) api(`uniform 40 k=3 cutoff ${cut}`, base, { k: 3, maxSquaredRadius: cut }, 'cutoff');
  for (const cap of [0, 1, 2]) api(`uniform 40 k=3 maxSimplexDim ${cap}`, base, { k: 3, maxSimplexDim: cap }, 'dimension cap');
  api('uniform 40 k=2 cutoff 0.03 maxSimplexDim 2', base, { k: 2, maxSquaredRadius: 0.03, maxSimplexDim: 2 }, 'cutoff and cap');
  api('uniform 40 k=4 cutoff Infinity', base, { k: 4, maxSquaredRadius: Infinity }, 'cutoff');

  // --- small n, k at its limit ---------------------------------------------
  for (const n of [4, 5, 6, 7]) for (let k = 1; k <= n - 3; k++) api(`tiny ${n} k=${k}`, uniform(n, 500 + n), { k }, 'small n, largest k');

  // --- lattices, cospherical and tied input --------------------------------
  api('grid 3^3 k=1', grid(3), { k: 1 }, 'cospherical lattice');
  api('grid 3^3 k=2', grid(3), { k: 2 }, 'cospherical lattice (refused)');
  api('grid 4^3 k=1', grid(4), { k: 1 }, 'cospherical lattice');
  for (const k of [1, 2, 3, 4]) api(`cube corners k=${k}`, grid(2), { k }, 'exactly cospherical');
  for (const k of [1, 2, 3]) api(`octahedron and centre k=${k}`, [0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1], { k }, 'exactly cospherical, symmetric');
  for (const [amp, ks] of [[1e-3, [2, 3]], [1e-6, [2]], [1e-9, [2, 3]], [1e-12, [2]]]) {
    for (const k of ks) api(`grid 3^3 jittered ${amp} k=${k}`, jitter(grid(3), amp, 77), { k }, 'near-lattice');
  }
  for (const k of [1, 2, 3]) api(`fcc 4 jittered 1e-4 k=${k}`, jitter(fcc(4), 1e-4, 88), { k }, 'near-lattice');
  for (const k of [2, 3]) api(`bcc 3 jittered 1e-5 k=${k}`, jitter(bcc(3), 1e-5, 99), { k }, 'near-lattice');
  for (const k of [1, 2, 3, 4]) api(`sphere 20 k=${k}`, sphere(20), { k }, 'near-cospherical');
  api('sphere 32 k=3', sphere(32, 41, 67), { k: 3 }, 'near-cospherical');
  for (const k of [2, 5]) api(`sphere 24 k=${k}`, sphere(24, 41, 67), { k }, 'near-cospherical');
  api('sphere 130 k=2', sphere(130), { k: 2 }, 'near-cospherical, above the exact-fallback cap');
  for (const k of [1, 2, 3]) api(`lattice subset 5^3 30 k=${k}`, latticeSubset(5, 30, 505), { k }, 'tied coordinates');
  for (const k of [1, 2, 3]) {
    const r = rng(6060);
    const layers = Array.from({ length: 24 }, (_, i) => [r(), r(), i % 2]).flat();
    api(`two planes 24 k=${k}`, layers, { k }, 'coplanar quadruples');
  }
  for (const k of [1, 2]) {
    const line = Array.from({ length: 5 }, (_, i) => [0.1 + 0.2 * i, 0.5, 0.5]).flat();
    api(`uniform 20 with 5 collinear k=${k}`, [...uniform(20, 7070), ...line], { k }, 'collinear subset');
  }
  for (const k of [1, 2, 3]) api(`lattice subset 9^3 40 k=${k}`, latticeSubset(9, 40, 909), { k }, 'tied coordinates');
  // Added 2026-10-16 (recorded with record.mjs --add from the C++ build):
  // exactly zero side signs of both kinds (|A_on| = 3 and 4) whose reading
  // decides values (kfold/tests.rs side_test_ties).
  api('lattice 5^3 xorshift subset k=1', xorshiftLatticeSubset(5, 30, 12345n), { k: 1 }, 'exactly zero side signs');
  // Added 2026-10-16 likewise: 11 integer points inside |p|^2 = 81, then 5
  // on it (no 4 coplanar), 16 points so centring is exact; the exact
  // fallback runs and must not read past k points inside a sphere (an exact
  // zero lies beyond them).
  const zeroBeyondDepth = [0, -1, -2, -4, 4, -5, -6, 1, 3, 4, 6, -3, -4, 4, 4, -3, 2, 0, -2, -3, 5, 5, 3, 4, 4, -5, 4,
    6, -1, 1, -5, 3, 5, -3, -6, 6, 1, 8, -4, 3, 6, 6, -6, -3, 6, 4, 4, -7];
  for (const k of [3, 5]) api(`integer sphere with an exact zero beyond depth k=${k}`, zeroBeyondDepth, { k }, 'exact fallback, zero beyond depth k');
  // Added 2026-10-16 likewise: tied farthest points decide the affine rank
  // near the tolerance (the first of the tied points is the axis).
  api('rank tie, rank 3', [5, 0, 0, 0, 5, 0, -4, -3, 0, -5, 0, 0, 1, 2, 7e-11], { k: 1 }, 'rank check ties');
  api('rank tie, rank 2', [5, 0, 0, -4, -3, 0, 3, -4, 0, -5, 0, 0, 1, 2, 6.2e-11], { k: 1 }, 'rank check ties (refused)');
  api('rank tie, rank 3, second', [5, 0, 0, -3, 4, 0, 3, -4, 0, -5, 0, 0, 1, 2, 7.8230428862e-11], { k: 1 }, 'rank check ties');

  // --- duplicates and flat input (refusals) ---------------------------------
  {
    const u = uniform(20, 9090);
    api('uniform 20 with a copy of point 3 k=1', [...u, ...u.slice(9, 12)], { k: 1 }, 'coincident (refused)');
    api('uniform 20 with two copies k=2', [...u.slice(0, 30), ...u.slice(45, 48), ...u.slice(30), ...u.slice(6, 9)], { k: 2 }, 'coincident (refused)');
    const flat = Array.from({ length: 20 }, (_, i) => [u[3 * i], u[3 * i + 1], 0]).flat();
    api('coplanar 20 k=1', flat, { k: 1 }, 'rank 2 (refused)');
    const line = Array.from({ length: 10 }, (_, i) => [i, 2 * i, 3 * i]).flat();
    api('collinear 10 k=1', line, { k: 1 }, 'rank 1 (refused)');
    api('all equal 6 k=1', Array.from({ length: 18 }, (_, i) => [1, 2, 3][i % 3]), { k: 1 }, 'rank 0 (refused)');
    for (const t of [1e-13, 1e-9, 1e-6]) {
      const slab = Array.from({ length: 20 }, (_, i) => [u[3 * i], u[3 * i + 1], t * u[3 * i + 2]]).flat();
      api(`slab thickness ${t} k=2`, slab, { k: 2 }, 'nearly flat');
    }
  }

  // --- extreme scales and offsets -------------------------------------------
  const u30 = uniform(30, 3030);
  for (const s of [1e-160, 1e-150, 1e-100, 1e-20, 1e20, 1e100, 1e150, 1e153, 1e155, 1e160]) {
    api(`uniform 30 scaled ${s} k=2`, u30.map((x) => s * x), { k: 2 }, 'extreme scale');
  }
  for (const off of [1e6, 1e9, 1e12]) api(`uniform 30 offset ${off} k=2`, u30.map((x) => off + x), { k: 2 }, 'offset');
  api('uniform 30 scaled 1e150 k=1', u30.map((x) => 1e150 * x), { k: 1 }, 'extreme scale');
  api('uniform 30 scaled 1e-150 k=3', u30.map((x) => 1e-150 * x), { k: 3 }, 'extreme scale');

  // --- the module's entry points below the TypeScript checks ---------------
  const u12 = uniform(12, 1212);
  const C = 'kFoldCoverComplexFlat', P = 'kFoldCoverPipeline';
  raw('raw: length not a multiple of 3', C, [[...u12, 0.5], 1, 0, 3], 'refusal order');
  raw('raw: empty points', C, [[], 1, 0, 3], 'refusal');
  raw('raw: negative maxSimplexDim', C, [u12, 1, 0, -1], 'refusal');
  raw('raw: length and maxSimplexDim both wrong', C, [[...u12, 0.5], 1, 0, -1], 'refusal order');
  raw('raw: k = 0', C, [u12, 0, 0, 3], 'refusal');
  raw('raw: k = -5', C, [u12, -5, 0, 3], 'refusal');
  raw('raw: k = 2^31 - 1', C, [u12, 2147483647, 0, 3], 'refusal (no overflow)');
  raw('raw: k = n - 2', C, [u12, 10, 0, 3], 'refusal');
  raw('raw: k = 0 on coplanar input', C, [Array.from({ length: 36 }, (_, i) => (i % 3 === 2 ? 0 : u12[i])), 0, 0, 3], 'refusal order (rank before k)');
  raw('raw: k = 0 with a coincident point', C, [[...u12, ...u12.slice(0, 3)], 0, 0, 3], 'refusal order (coincidence before k)');
  raw('raw: one point', C, [[1, 2, 3], 1, 0, 3], 'refusal');
  raw('raw: NaN coordinate', C, [[...u12.slice(0, 5), NaN, ...u12.slice(6)], 1, 0, 3], 'non-finite');
  raw('raw: Infinity coordinate', C, [[...u12.slice(0, 5), Infinity, ...u12.slice(6)], 1, 0, 3], 'non-finite');
  raw('raw: -Infinity coordinate k=2', C, [[...u12.slice(0, 5), -Infinity, ...u12.slice(6)], 2, 0, 3], 'non-finite');
  raw('raw: cutoff negative is the keep-all sentinel', C, [u12, 2, -1, 3], 'cutoff sentinel');
  raw('raw: cutoff 0 is the keep-all sentinel', C, [u12, 2, 0, 3], 'cutoff sentinel');
  raw('raw: cutoff NaN is the keep-all sentinel', C, [u12, 2, NaN, 3], 'cutoff sentinel');
  raw('raw: cutoff Infinity', C, [u12, 2, Infinity, 3], 'cutoff');
  raw('raw: cutoff 0.05', C, [u12, 2, 0.05, 3], 'cutoff');
  raw('raw: maxSimplexDim 100', C, [u12, 2, 0, 100], 'dimension cap');
  raw('raw: maxSimplexDim 0', C, [u12, 3, 0, 0], 'dimension cap');
  raw('raw: pipeline Z/2 with simplices', P, [u12, 2, 0, 3, 2, true], 'pipeline');
  raw('raw: pipeline Z/5 without simplices', P, [u12, 3, 0.1, 2, 5, false], 'pipeline');
  raw('raw: pipeline coefficient 4', P, [u12, 2, 0, 3, 4, false], 'refusal (coefficient after the build)');
  raw('raw: pipeline coefficient 4 on coplanar input', P, [Array.from({ length: 36 }, (_, i) => (i % 3 === 2 ? 0 : u12[i])), 1, 0, 3, 4, false], 'refusal order');
  raw('raw: pipeline cutoff below every value', P, [u12, 2, 1e-300, 3, 2, true], 'empty complex');
  raw('raw: pipeline NaN coordinate', P, [[NaN, ...u12.slice(1)], 1, 0, 3, 2, false], 'non-finite');
  return out;
}
