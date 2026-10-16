// Inputs of the volume-optimal-cycle oracle (test/volume_optimal_oracle.test.mjs,
// recorded by record.mjs). Everything is generated from fixed seeds, so the
// oracle stores outputs only: per call the result count and a SHA-256 of every
// output array (bytes, little-endian), the births and deaths as hex bits when
// there are few, or the refusal's class and message.
//
// Case groups (report 04 §1.4):
//   alpha    alpha complexes of seeded clouds through tda.alphaComplex: 3D and
//            planar (z = 0), unweighted and weighted, 4 to 2,000 points;
//            some also shuffled with every vertex list reversed, some with
//            their values rounded up to a multiple of 1/8 (exact ties)
//   grid     k x k squares split on a diagonal, edge and triangle values on a
//            1/8 grid (many equal (birth, death)), k = 2 .. 40, 5 seeds each
//   edge     hand-made complexes: +0/-0 duplicates, the tolerance boundary,
//            equal persistence, dim 0, vertices only, tied cavities
// Every case is asked for all pairs, at minPersistence 0, at the median
// persistence and above the largest, and for single pairs: up to four
// results exactly, moved 5e-10 inside the tolerance, moved 2e-9 outside it,
// and an absent pair.
import { createHash } from 'node:crypto';

export const GENERATOR_VERSION = 1;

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

/** A complex as plain arrays, from [vertices, value] rows. */
function fromRows(rows) {
  const vertices = [];
  const offsets = [0];
  const filtrations = [];
  for (const [v, f] of rows) {
    vertices.push(...v);
    offsets.push(vertices.length);
    filtrations.push(f);
  }
  return { vertices: Int32Array.from(vertices), offsets: Uint32Array.from(offsets), filtrations: Float64Array.from(filtrations) };
}

function rowsOf(c) {
  const rows = [];
  for (let i = 0; i + 1 < c.offsets.length; i++) rows.push([Array.from(c.vertices.subarray(c.offsets[i], c.offsets[i + 1])), c.filtrations[i]]);
  return rows;
}

/** The simplices in a seeded random order, each vertex list reversed. */
function shuffled(c, seed) {
  const rows = rowsOf(c);
  const r = rng(seed);
  for (let i = rows.length - 1; i > 0; i--) {
    const j = Math.floor(r() * (i + 1));
    [rows[i], rows[j]] = [rows[j], rows[i]];
  }
  return fromRows(rows.map(([v, f]) => [v.slice().reverse(), f]));
}

/** Values rounded up to a multiple of 1/8 (monotone, so still a filtration). */
function quantized(c) {
  return { vertices: c.vertices, offsets: c.offsets, filtrations: Float64Array.from(c.filtrations, (x) => Math.ceil(x * 8) / 8) };
}

function alphaCase(tda, { n, seed, planar, weighted }) {
  const r = rng(seed);
  const coords = new Float64Array(3 * n);
  for (let i = 0; i < n; i++) {
    coords[3 * i] = r();
    coords[3 * i + 1] = r();
    coords[3 * i + 2] = planar ? 0 : r();
  }
  const weights = weighted ? Float64Array.from({ length: n }, () => 0.002 * r()) : undefined;
  const built = tda.alphaComplex({ coords, d: 3 }, weights ? { weights } : {});
  return { vertices: built.vertices, offsets: built.offsets, filtrations: built.filtrations };
}

/** k x k squares, each split on its diagonal, values on a 1/8 grid (as archive/cpp:test/native/test_volume_optimal_fast.cpp). */
function gridTriangulation(k, seed) {
  const r = rng(seed);
  const step = () => Math.floor(r() * 8);
  const id = (x, y) => y * (k + 1) + x;
  const value = new Map();
  const key = (v) => v.join(',');
  const rows = [];
  for (let v = 0; v < (k + 1) * (k + 1); v++) rows.push([[v], 0]);
  const tris = [];
  for (let y = 0; y < k; y++) {
    for (let x = 0; x < k; x++) {
      tris.push([id(x, y), id(x + 1, y), id(x + 1, y + 1)].sort((a, b) => a - b));
      tris.push([id(x, y), id(x, y + 1), id(x + 1, y + 1)].sort((a, b) => a - b));
    }
  }
  for (const t of tris) {
    for (const e of [[t[0], t[1]], [t[0], t[2]], [t[1], t[2]]]) {
      if (!value.has(key(e))) {
        value.set(key(e), 1 + step() / 8);
        rows.push([e, value.get(key(e))]);
      }
    }
  }
  for (const t of tris) {
    const m = Math.max(value.get(key([t[0], t[1]])), value.get(key([t[0], t[2]])), value.get(key([t[1], t[2]])));
    rows.push([t, Math.max(m, 2 + step() / 8)]);
  }
  return fromRows(rows);
}

/** One triangle cavity per entry of `pairs` ([birth, death]), on fresh vertices. */
function cavities(pairs) {
  const rows = [];
  pairs.forEach(([birth, death], c) => {
    const [a, b, d] = [3 * c, 3 * c + 1, 3 * c + 2];
    const low = Math.min(birth, -1);
    rows.push([[a], low], [[b], low], [[d], low], [[a, b], low], [[b, d], low], [[a, d], birth], [[a, b, d], death]);
  });
  return fromRows(rows);
}

/** Every case: { group, name, dim, complex(tda) }. */
export function allCases() {
  const cases = [];
  const alpha = [];
  for (const n of [4, 5, 6, 8, 10, 15, 20, 30, 50, 80, 120, 200, 300, 500, 800, 1200, 2000]) alpha.push({ n, planar: false, weighted: false });
  for (const n of [4, 6, 10, 20, 50, 100, 300, 1000, 2000]) alpha.push({ n, planar: true, weighted: false });
  for (const n of [6, 20, 60, 200, 600, 1500]) alpha.push({ n, planar: false, weighted: true });
  for (const n of [10, 100, 800]) alpha.push({ n, planar: true, weighted: true });
  alpha.forEach((a, i) => {
    const spec = { ...a, seed: 1000 + i };
    const name = `${a.planar ? 'planar' : '3d'}${a.weighted ? '_weighted' : ''}_${a.n}`;
    const dim = a.planar ? 1 : 2;
    cases.push({ group: 'alpha', name, dim, complex: (tda) => alphaCase(tda, spec) });
    if (i % 3 === 0) cases.push({ group: 'alpha', name: `${name}_shuffled`, dim, complex: (tda) => shuffled(alphaCase(tda, spec), 77 + i) });
    if (i % 4 === 1) cases.push({ group: 'alpha', name: `${name}_eighths`, dim, complex: (tda) => quantized(alphaCase(tda, spec)) });
  });
  for (let k = 2; k <= 40; k++) {
    for (let s = 0; s < 5; s++) {
      const seed = 100 * k + s;
      cases.push({ group: 'grid', name: `grid_${k}_${s}`, dim: 1, complex: () => gridTriangulation(k, seed) });
    }
    if (k % 6 === 0) cases.push({ group: 'grid', name: `grid_${k}_0_shuffled`, dim: 1, complex: () => shuffled(gridTriangulation(k, 100 * k), k) });
  }
  const edge = (name, dim, rows) => cases.push({ group: 'edge', name, dim, complex: () => fromRows(rows) });
  const triangle = [[[0], 0], [[1], 0], [[2], 0], [[0, 1], 1], [[1, 2], 1], [[0, 2], 2], [[0, 1, 2], 3]];
  edge('triangle', 1, triangle);
  edge('vertices_only', 1, [[[0], 0], [[1], 1], [[2], 2]]);
  edge('edges_no_triangles', 1, triangle.slice(0, 6));
  edge('single_triangle_dim2', 2, triangle);
  // a vertex set listed twice, at -0 and +0: the first listed is kept and its sign is the birth's
  const base = [[[0], 0], [[1], 0], [[2], 0], [[0, 1], 0], [[0, 2], 0]];
  edge('dup_minus_plus_zero', 1, [...base, [[1, 2], -0], [[1, 2], 0], [[0, 1, 2], 1]]);
  edge('dup_plus_minus_zero', 1, [...base, [[2, 1], 0], [[1, 2], -0], [[0, 1, 2], 1]]);
  edge('dup_later_value', 1, [...triangle, [[0, 2], 2.5], [[2, 1, 0], 3]]);
  // dim 0: a path, H_0 by the merge tree of its vertices
  const r = rng(3131);
  const line = [];
  const vv = [];
  for (let i = 0; i < 30; i++) {
    vv.push(Math.floor(r() * 1001) / 1000);
    line.push([[i], vv[i]]);
  }
  for (let i = 0; i + 1 < 30; i++) line.push([[i, i + 1], Math.max(vv[i], vv[i + 1]) + 1 + Math.floor(r() * 1001) / 1000]);
  edge('path_dim0', 0, line);
  edge('negative_and_large_ids', 1, triangle.map(([v, f]) => [v.map((x) => [-7, 1073741824, 5][x]), f]));
  cases.push({ group: 'edge', name: 'tolerance_boundary', dim: 1, complex: () => cavities([[0, 1]]), queries: [[1e-9, 1], [1.0000000000000002e-9, 1], [0, 1 + 1e-9], [0, 1.0000000000000002 + 1e-9]] });
  cases.push({ group: 'edge', name: 'equal_persistence', dim: 1, complex: () => cavities([[0.5 + 2 ** -31, 1.5 + 2 ** -31], [0.5, 1.5], [0.5, 1.5 - 2 ** -31]]), queries: [[0.5, 1.5]] });
  cases.push({ group: 'edge', name: 'tied_cavities_80', dim: 1, complex: () => cavities(Array.from({ length: 80 }, (_, c) => [c % 5 === 4 ? 1.5 : 2, 3])), queries: [[2, 3], [1.5, 3]] });
  cases.push({ group: 'edge', name: 'tied_cavities_200_shuffled', dim: 1, complex: () => shuffled(cavities(Array.from({ length: 200 }, (_, c) => [1 + (c % 3) / 4, 4 - (c % 2) / 4])), 9), queries: [[1, 4], [1.5, 3.75]] });
  return cases;
}

/** Refused calls: [name, run(tda)]. */
export function errorCases() {
  const c = (rows) => fromRows(rows);
  const nan = Number.NaN;
  const all = (name, rows, dim) => [name, (tda) => tda.volumeOptimalCycles(c(rows), { dim })];
  const one = (name, rows, dim, pair) => [name, (tda) => tda.volumeOptimalCycles(c(rows), { dim, pair })];
  const tri = [[[0], 0], [[1], 0], [[2], 0], [[0, 1], 1], [[1, 2], 1], [[0, 2], 2], [[0, 1, 2], 3]];
  const threeCofaces = [[[0], 0], [[1], 0], [[2], 0], [[3], 0], [[4], 0], [[0, 1], 1], [[0, 2], 1], [[1, 2], 1], [[0, 3], 1], [[1, 3], 1], [[0, 4], 1], [[1, 4], 1], [[0, 1, 2], 2], [[0, 1, 3], 2], [[0, 1, 4], 2]];
  const list = [
    all('missing_face', [[[0, 1, 2], 1]], 1),
    all('face_above_coface', [[[0], 2], [[1], 0], [[0, 1], 1]], 0),
    all('repeated_vertex', [[[0], 0], [[1], 0], [[0, 1], 1], [[0, 0], 1]], 1),
    all('above_ambient', tri, 0),
    all('empty_simplex', [[[0], 0], [[1], 0], [[0, 1], 1], [[], 1]], 1),
    all('nan', [[[0], 0], [[1], nan], [[0, 1], 1]], 1),
    all('three_cofaces', threeCofaces, 1),
    all('empty_then_nan', [[[], nan], [[0], 0]], 0),
    all('nan_then_repeat', [[[0], nan], [[1, 1], 0]], 0),
    all('above_and_missing', [[[0, 1, 2], 1], [[0, 1], 1]], 0),
    all('missing_and_three', threeCofaces.filter(([v]) => v.join() !== '1,4'), 1),
    one('missing_face_single', [[[0, 1, 2], 1]], 1, [0, 1]),
    one('three_cofaces_single', threeCofaces, 1, [1, 2]),
    one('death_before_birth', tri, 1, [3, 2]),
    one('death_before_birth_on_bad_complex', [[[0, 1, 2], 1]], 1, [3, 2]),
    one('infinite_death', tri, 1, [2, Infinity]),
    one('nan_birth', tri, 1, [nan, 3]),
    one('empty_complex_single', [], 1, [0, 1]),
    ['offsets_too_short', (tda) => tda.volumeOptimalCycles({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 1), filtrations: Float64Array.of(0, 0) }, { dim: 1 })],
    ['offsets_not_ending_at_length', (tda) => tda.volumeOptimalCycles({ vertices: Int32Array.of(0, 1, 2), offsets: Uint32Array.of(0, 1, 2), filtrations: Float64Array.of(0, 0) }, { dim: 1 })],
    ['offsets_decreasing', (tda) => tda.volumeOptimalCycles({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 2, 1, 2), filtrations: Float64Array.of(0, 0, 0) }, { dim: 1 })],
    ['offsets_not_starting_at_0', (tda) => tda.volumeOptimalCycles({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(1, 2), filtrations: Float64Array.of(0) }, { dim: 1 })],
    ['offsets_decreasing_single', (tda) => tda.volumeOptimalCycles({ vertices: Int32Array.of(0, 1), offsets: Uint32Array.of(0, 2, 1, 2), filtrations: Float64Array.of(0, 0, 0) }, { dim: 1, pair: [3, 2] })],
    ['negative_min_persistence', (tda) => tda.volumeOptimalCycles(c(tri), { dim: 1, minPersistence: -1 })],
  ];
  return list;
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

const FIELDS = ['births', 'deaths', 'found', 'volumeOffsets', 'volumeVertices', 'boundaryOffsets', 'boundaryVertices', 'cycleVertexOffsets', 'cycleVertices'];

/** What the oracle keeps of one VolumeOptimalCycles. */
export function summary(v) {
  const out = { dim: v.dim, count: v.births.length };
  const h = createHash('sha256');
  for (const f of FIELDS) {
    const a = v[f];
    h.update(`${f}:${a.constructor.name}:${a.length}:`);
    h.update(new Uint8Array(a.buffer, a.byteOffset, a.byteLength));
  }
  out.sha256 = h.digest('hex');
  if (out.count <= 12) {
    out.births = Array.from(v.births, hex);
    out.deaths = Array.from(v.deaths, hex);
    out.cycleVertices = Array.from(v.cycleVertices);
  }
  out.sizes = FIELDS.slice(3).map((f) => v[f].length);
  return out;
}

const SINGLE = 'single';

/** Every call made on one case, as [label, outcome] in a fixed order. */
export function calls(tda, c) {
  const complex = c.complex(tda);
  const inputHash = createHash('sha256');
  for (const a of [complex.vertices, complex.offsets, complex.filtrations]) inputHash.update(new Uint8Array(a.buffer, a.byteOffset, a.byteLength));
  const res = [['input', { simplices: complex.filtrations.length, sha256: inputHash.digest('hex') }]];
  const run = (opts) => {
    const o = outcome(() => tda.volumeOptimalCycles(complex, { dim: c.dim, ...opts }));
    return o.error ? o : summary(o.value);
  };
  const all = outcome(() => tda.volumeOptimalCycles(complex, { dim: c.dim }));
  res.push(['all', all.error ? all : summary(all.value)]);
  if (all.error) return res;
  const v = all.value;
  const pers = Array.from(v.births, (b, r) => v.deaths[r] - b).sort((a, b) => a - b);
  if (pers.length > 0) {
    const median = pers[Math.floor(pers.length / 2)];
    res.push([`minPersistence ${hex(median)}`, run({ minPersistence: median })]);
    res.push([`minPersistence ${hex(pers[pers.length - 1] + 1)}`, run({ minPersistence: pers[pers.length - 1] + 1 })]);
  }
  const queries = c.queries ? c.queries.slice() : [];
  for (let k = 0; k < 4 && v.births.length > 0; k++) {
    const r = Math.floor((k * (v.births.length - 1)) / 3);
    const [b, d] = [v.births[r], v.deaths[r]];
    queries.push([b, d], [b + 5e-10, d - 5e-10], [b + 2e-9, d]);
  }
  queries.push([1e9, 2e9]);
  const asked = new Set();
  for (const [b, d] of queries) {
    const label = `${SINGLE} ${hex(b)} ${hex(d)}`;
    if (asked.has(label)) continue;
    asked.add(label);
    res.push([label, run({ pair: [b, d] })]);
  }
  return res;
}
