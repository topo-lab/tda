// Inputs of the minPersistence oracle (test/min_persistence_oracle.test.mjs,
// recorded by record.mjs from the TypeScript filters before their Rust
// port: diagram_of.ts longPairs/keepRows/keepEntries and persistence.ts
// representativesOf). Every function that takes minPersistence, on seeded
// inputs, at 0, 1e-12, a small cut, the median finite persistence and above
// the largest. Per call: a SHA-256 of every output array (IEEE bits, byte
// for byte) and the pair count per dimension, or the refusal.
import { createHash } from 'node:crypto';

export const GENERATOR_VERSION = 2;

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

const cloud = (n, d, seed) => {
  const r = rng(seed);
  return { coords: Float64Array.from({ length: n * d }, () => r()), d };
};
/** A triangular lattice: equal edges in exact geometry, one ulp apart in doubles. */
const lattice = () => {
  const rows = [];
  for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) rows.push(i + j / 2, (j * Math.sqrt(3)) / 2);
  return { coords: Float64Array.from(rows), d: 2 };
};
const grid = (shape, seed) => {
  const r = rng(seed);
  const n = shape.reduce((a, b) => a * b, 1);
  return { values: Float64Array.from({ length: n }, () => Math.floor(r() * 16) / 8), shape };
};
const distances = (n, seed) => {
  const p = cloud(n, 3, seed);
  const m = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    let s = 0;
    for (let k = 0; k < 3; k++) s += (p.coords[3 * i + k] - p.coords[3 * j + k]) ** 2;
    m[i * n + j] = Math.sqrt(s);
  }
  return { distances: m, n };
};
const zigzag = (tda, n, seed, valued) => {
  const r = rng(seed);
  const ops = [];
  let cell = 0;
  const alive = [];
  let t = 0;
  for (let i = 0; i < n; i++) {
    t += Math.floor(r() * 4) / 4;
    const value = valued ? t : undefined;
    if (alive.length > 2 && r() < 0.25) {
      // remove a cell no live cell has in its boundary: the newest
      const c = alive.pop();
      ops.push(tda.removeOp(c.id, value));
    } else if (alive.length >= 2 && r() < 0.6) {
      const a = alive.filter((c) => c.dim === 0);
      if (a.length >= 2) {
        const [u, v] = [a[Math.floor(r() * a.length)], a[Math.floor(r() * a.length)]];
        if (u !== v) {
          ops.push(tda.insertOp(cell, [u.id, v.id], 1, value));
          alive.push({ id: cell++, dim: 1 });
          continue;
        }
      }
      ops.push(tda.insertOp(cell, [], 0, value));
      alive.push({ id: cell++, dim: 0 });
    } else {
      ops.push(tda.insertOp(cell, [], 0, value));
      alive.push({ id: cell++, dim: 0 });
    }
  }
  return ops;
};

/** Every case: [name, run(tda, minPersistence)], and the cuts it is asked at. */
export function allCases() {
  const cases = [];
  const add = (name, run) => cases.push({ name, run });
  for (const [n, d, s] of [[12, 2, 1], [40, 3, 2], [80, 2, 3]]) {
    add(`persistence_rips_complex_${n}_${d}`, (tda, minPersistence) => tda.persistence(tda.ripsComplex(cloud(n, d, s), { maxEdgeLength: 0.6, maxSimplexDim: 3 }), { minPersistence }));
    add(`persistence_rips_complex_${n}_${d}_z3`, (tda, minPersistence) => tda.persistence(tda.ripsComplex(cloud(n, d, s), { maxEdgeLength: 0.6, maxSimplexDim: 2 }), { coeff: 3, minPersistence }));
    add(`rips_points_${n}_${d}`, (tda, minPersistence) => tda.ripsPersistence(cloud(n, d, s), { maxDim: 2, minPersistence }));
    add(`rips_cycles_${n}_${d}`, (tda, minPersistence) => tda.ripsPersistence(cloud(n, d, s), { maxDim: 2, representatives: true, minPersistence }));
    add(`rips_cocycles_${n}_${d}`, (tda, minPersistence) => tda.ripsPersistence(cloud(n, d, s), { maxDim: 1, coeff: 5, representatives: { kind: 'cocycles' }, minPersistence }));
    add(`rips_cycles_dim1_${n}_${d}`, (tda, minPersistence) => tda.ripsPersistence(cloud(n, d, s), { maxDim: 2, representatives: { dims: [1] }, minPersistence }));
    add(`alpha_${n}`, (tda, minPersistence) => tda.alphaPersistence(cloud(n, 3, s + 10), { minPersistence }));
    add(`cech_${n}`, (tda, minPersistence) => tda.cechPersistence(cloud(n, 2, s + 20), { maxRadius: 0.4, minPersistence }));
  }
  add('rips_lattice', (tda, minPersistence) => tda.ripsPersistence(lattice(), { maxDim: 1, minPersistence }));
  add('rips_lattice_cycles', (tda, minPersistence) => tda.ripsPersistence(lattice(), { maxDim: 1, representatives: true, minPersistence }));
  add('rips_matrix', (tda, minPersistence) => tda.ripsPersistence(distances(30, 7), { maxDim: 2, minPersistence }));
  add('rips_matrix_cycles', (tda, minPersistence) => tda.ripsPersistence(distances(30, 7), { maxDim: 2, representatives: true, minPersistence }));
  add('rips_matrix_cocycles_maxedge', (tda, minPersistence) => tda.ripsPersistence(distances(30, 8), { maxDim: 1, maxEdgeLength: 0.5, representatives: { kind: 'cocycles', dims: [0, 1] }, minPersistence }));
  for (const shape of [[8, 8], [5, 6, 7], [3, 3, 3, 3]]) {
    add(`cubical_${shape.join('x')}`, (tda, minPersistence) => tda.cubicalPersistence(grid(shape, shape.length), { minPersistence }));
  }
  add('cubical_vertex_2d', (tda, minPersistence) => tda.cubicalPersistence(grid([9, 7], 5), { construction: 'V', minPersistence }));
  add('zigzag_indices', (tda, minPersistence) => tda.zigzagPersistence(zigzag(tda, 60, 3, false), { minPersistence }));
  add('zigzag_values', (tda, minPersistence) => tda.zigzagPersistence(zigzag(tda, 60, 4, true), { minPersistence }));
  // Version 2, added after the mutation run: an essential class born at
  // +Infinity, whose death - birth is NaN, is kept like every essential class.
  add('essential_born_at_infinity', (tda, minPersistence) => tda.persistence(tda.flatten([
    { vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0.5 }, { vertices: [0, 1], filtration: 2 },
    { vertices: [2], filtration: Infinity }, { vertices: [3], filtration: -Infinity },
  ]), { minPersistence }));
  add('prepared', (tda, minPersistence, experimental) => {
    const p = experimental.prepareComplex(tda.ripsComplex(cloud(30, 3, 9), { maxEdgeLength: 0.7, maxSimplexDim: 3 }));
    try {
      return p.persistence({ minPersistence });
    } finally {
      p.dispose();
    }
  });
  return cases;
}

const hex = (x) => {
  const b = new DataView(new ArrayBuffer(8));
  b.setFloat64(0, x, false);
  return b.getBigUint64(0, false).toString(16).padStart(16, '0');
};

/** Every typed array and number of a result, by key path, as one digest. */
export function summary(result) {
  const h = createHash('sha256');
  const walk = (v, path) => {
    if (ArrayBuffer.isView(v)) {
      h.update(`${path}:${v.constructor.name}:${v.length}:`);
      h.update(new Uint8Array(v.buffer, v.byteOffset, v.byteLength));
    } else if (Array.isArray(v)) {
      v.forEach((x, i) => walk(x, `${path}[${i}]`));
    } else if (v !== null && typeof v === 'object') {
      for (const k of Object.keys(v)) walk(v[k], `${path}.${k}`);
    } else {
      h.update(`${path}=${typeof v === 'number' ? hex(v) : String(v)};`);
    }
  };
  walk(result, '');
  const counts = (result.pairs ?? result.indexPairs).map((p) => p.length / 2);
  const out = { sha256: h.digest('hex'), counts };
  if (result.representatives) out.representatives = result.representatives.dims.length;
  return out;
}

/** The cuts: 0, 1e-12, 0.01, the median finite persistence of the diagram at 0, and above its largest. */
export function cuts(result) {
  const pairs = result.pairs ?? result.indexPairs;
  const lengths = [];
  for (const p of pairs) for (let i = 0; i < p.length; i += 2) if (p[i + 1] !== Infinity) lengths.push(p[i + 1] - p[i]);
  lengths.sort((a, b) => a - b);
  const out = [0, 1e-12, 0.01];
  if (lengths.length) out.push(lengths[lengths.length >> 1], lengths[lengths.length - 1] + 1);
  return out;
}

export function outcome(run) {
  try {
    return { value: run() };
  } catch (e) {
    return { error: { class: e?.constructor?.name ?? typeof e, message: String(e?.message ?? e) } };
  }
}

/** All calls of one case: [cut as hex, summary] for each cut. */
export function calls(tda, experimental, c) {
  const base = c.run(tda, 0, experimental);
  return cuts(base).map((cut) => [hex(cut), summary(c.run(tda, cut, experimental))]);
}
