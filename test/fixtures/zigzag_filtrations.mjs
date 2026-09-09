/**
 * Deterministic zigzag filtrations built from Rips complexes, shared by
 * benchmarks/benchmark_zigzag.mjs and test/zigzag_differential.test.mjs.
 *
 * Three shapes, all expressed as ZigzagOperation arrays for the shipped API:
 *
 *   window   Sliding-window Rips zigzag. Vertices are taken in stored order; step
 *            k holds the Rips complex (radius r, dimension <= 2) of the vertices
 *            [k, k + w). Moving the window removes every simplex containing
 *            vertex k (cofaces first) and inserts every simplex whose largest
 *            vertex is k + w (faces first). Every simplex is inserted once and
 *            removed once, so the filtration is non-repetitive in the sense of
 *            Dey and Hou (arXiv:2204.11080). Filtration value = step index.
 *   updown   Oscillating-radius zigzag. The whole complex at radius r is inserted
 *            in filtration order, then the simplices above rLo are removed in
 *            reverse order and re-inserted, `cycles` times. The same cell id is
 *            re-inserted after removal, which the shipped path allows; this is
 *            the repetitive case. Filtration value = phase index.
 *   insert   The complex at radius r inserted once in filtration order and never
 *            removed: standard persistence through the zigzag API, used to put
 *            the zigzag path next to computePersistence on identical input.
 *            Filtration value = the simplex's Rips filtration value.
 *
 * Cell ids are indices into the Rips simplex array. Boundaries list the ids of
 * the codimension-1 faces in the order the vertex omission produces them
 * (largest omitted vertex first); they are not sorted, on purpose, because the
 * shipped path does not require it and a future backend must not either.
 */
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { createInsertOp, createRemoveOp } from '../../dist/types.js';

const DIR = join(dirname(fileURLToPath(import.meta.url)), 'datasets');

/** Committed point cloud: { pts (flat), dim, n }. */
export function loadCloud(file) {
  const raw = JSON.parse(readFileSync(join(DIR, file), 'utf8'));
  return { pts: raw.points, dim: raw.dimension, n: raw.points.length / raw.dimension };
}

/** Deterministic LCG, the same generator benchmark_wasm.mjs uses. */
function lcg(seed) {
  let s = seed;
  return () => {
    s = (s * 9301 + 49297) % 233280;
    return s / 233280;
  };
}

/** n points on the unit circle in stored angular order, jittered by 0.05. */
export function noisyCircle(n, seed = 42) {
  const r = lcg(seed);
  const pts = [];
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    pts.push(Math.cos(t) + 0.05 * (r() - 0.5), Math.sin(t) + 0.05 * (r() - 0.5));
  }
  return { pts, dim: 2, n };
}

/** Index simplices by vertex set and compute boundary ids for each. */
function boundaries(simplices) {
  const key = (v) => v.join(',');
  const idOf = new Map();
  simplices.forEach((s, i) => idOf.set(key(s.vertices), i));
  return simplices.map((s) =>
    s.vertices.length === 1
      ? []
      : s.vertices.map((_, j) => {
          const id = idOf.get(key(s.vertices.filter((_, k) => k !== j)));
          if (id === undefined) throw new Error('Rips complex is not closed under faces');
          return id;
        })
  );
}

const dimOf = (simplices, i) => simplices[i].vertices.length - 1;

/** Sort ids by Rips filtration value, then dimension (faces before cofaces). */
function filtrationOrder(simplices) {
  return simplices
    .map((_, i) => i)
    .sort((a, b) => simplices[a].filtration - simplices[b].filtration || dimOf(simplices, a) - dimOf(simplices, b));
}

export function windowZigzag(simplices, n, w) {
  const bd = boundaries(simplices);
  const byMax = new Map();
  const byMin = new Map();
  simplices.forEach((s, i) => {
    const mx = Math.max(...s.vertices);
    const mn = Math.min(...s.vertices);
    if (mx - mn >= w) return; // never fits in a window
    if (!byMax.has(mx)) byMax.set(mx, []);
    if (!byMin.has(mn)) byMin.set(mn, []);
    byMax.get(mx).push(i);
    byMin.get(mn).push(i);
  });
  const facesFirst = (ids) => [...ids].sort((a, b) => dimOf(simplices, a) - dimOf(simplices, b));
  const cofacesFirst = (ids) => [...ids].sort((a, b) => dimOf(simplices, b) - dimOf(simplices, a));
  const ops = [];
  let size = 0;
  let maxSize = 0;
  let t = 0;
  const ins = (i) => {
    ops.push(createInsertOp(i, bd[i], dimOf(simplices, i), t));
    if (++size > maxSize) maxSize = size;
  };
  const rem = (i) => {
    ops.push(createRemoveOp(i, t));
    size--;
  };
  for (let v = 0; v < w; v++) for (const i of facesFirst(byMax.get(v) ?? [])) ins(i);
  for (let k = 0; k + w < n; k++) {
    t++;
    for (const i of cofacesFirst(byMin.get(k) ?? [])) rem(i);
    t++;
    for (const i of facesFirst(byMax.get(k + w) ?? [])) ins(i);
  }
  return { ops, maxSize, steps: t + 1 };
}

export function updownZigzag(simplices, rLo, cycles) {
  const bd = boundaries(simplices);
  const order = filtrationOrder(simplices);
  const ops = [];
  let t = 0;
  for (const i of order) ops.push(createInsertOp(i, bd[i], dimOf(simplices, i), t));
  const upper = order.filter((i) => simplices[i].filtration > rLo);
  for (let c = 0; c < cycles; c++) {
    t++;
    for (let j = upper.length - 1; j >= 0; j--) ops.push(createRemoveOp(upper[j], t));
    if (c + 1 < cycles) {
      t++;
      for (const i of upper) ops.push(createInsertOp(i, bd[i], dimOf(simplices, i), t));
    }
  }
  return { ops, maxSize: simplices.length, lowSize: simplices.length - upper.length, steps: t + 1 };
}

export function insertOnly(simplices) {
  const bd = boundaries(simplices);
  const ops = filtrationOrder(simplices).map((i) =>
    createInsertOp(i, bd[i], dimOf(simplices, i), simplices[i].filtration)
  );
  return { ops, maxSize: simplices.length, steps: ops.length };
}
