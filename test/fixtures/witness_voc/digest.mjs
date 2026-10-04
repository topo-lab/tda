// Digests shared by the witness / volume-optimal-cycle recorder (record.mjs)
// and its test (test/witness_voc.test.mjs). Built on ../alpha_oracle/digest.mjs
// (same byte layout, same canonical NaN).
//
// A complex is summarized two ways:
//   ordered  complexDigest of the list as returned (simplex order, vertex
//            order inside a simplex, every value bit);
//   set      complexDigest of the canonical form: vertices ascending inside
//            each simplex, simplices sorted by (dimension, vertex list), so two
//            complexes with the same set of (vertices, value) pairs, value bits
//            included, have the same digest whatever their order.
// Volume-optimal cycles are summarized the same two ways, as JSON with every
// double written as its 16 hex bit digits.
import { createHash } from 'node:crypto';
import { complexDigest, hexBits } from '../alpha_oracle/digest.mjs';

export { complexDigest, simplicesToFlat, hexBits, errorMessage } from '../alpha_oracle/digest.mjs';

const byVertexList = (a, b) => {
  if (a.length !== b.length) return a.length - b.length;
  for (let i = 0; i < a.length; i++) if (a[i] !== b[i]) return a[i] - b[i];
  return 0;
};

/** Simplex i of flat arrays as a plain array. */
function simplexAt(flat, i) {
  return Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1]));
}

/** The canonical (set) form of flat simplices, as flat arrays. */
export function canonicalFlat(flat) {
  const n = flat.filtrations.length;
  const rows = [];
  for (let i = 0; i < n; i++) rows.push({ v: simplexAt(flat, i).sort((a, b) => a - b), f: flat.filtrations[i] });
  rows.sort((a, b) => byVertexList(a.v, b.v));
  const offsets = new Uint32Array(n + 1);
  const vertices = [];
  const filtrations = new Float64Array(n);
  rows.forEach((r, i) => {
    vertices.push(...r.v);
    offsets[i + 1] = vertices.length;
    filtrations[i] = r.f;
  });
  return { vertices: Int32Array.from(vertices), offsets, filtrations };
}

export const setDigest = (flat) => complexDigest(canonicalFlat(flat));

/** The whole canonical complex, for small cases: [[vertices, valueBits], ...]. */
export function fullComplex(flat) {
  const c = canonicalFlat(flat);
  const bits = hexBits(c.filtrations);
  const out = [];
  for (let i = 0; i + 1 < c.offsets.length; i++) out.push([simplexAt(c, i), bits[i]]);
  return out;
}

const sha = (value) => createHash('sha256').update(JSON.stringify(value)).digest('hex');

/** One volume-optimal-cycle result with doubles as bit strings, fields in a fixed order. */
export function vocRecord(r) {
  return [
    r.dimension,
    ...hexBits([r.birth, r.death]),
    r.found,
    r.method,
    Array.from(r.cycleVertices),
    r.cycleSimplices.map((s) => Array.from(s)),
    r.volumeSimplices.map((s) => Array.from(s)),
  ];
}

/** The canonical form of one result: simplices sorted, each with ascending vertices. */
function vocCanonical(r) {
  const sortSimplices = (list) => list.map((s) => Array.from(s).sort((a, b) => a - b)).sort(byVertexList);
  return [
    r.dimension,
    ...hexBits([r.birth, r.death]),
    r.found,
    r.method,
    Array.from(r.cycleVertices).sort((a, b) => a - b),
    sortSimplices(r.cycleSimplices),
    sortSimplices(r.volumeSimplices),
  ];
}

/** Ordered and set digests of a list of results. */
export function vocSummary(results, { full = false } = {}) {
  const ordered = results.map(vocRecord);
  const canonical = results.map(vocCanonical).sort((a, b) => {
    for (let i = 0; i < 3; i++) {
      if (a[i] !== b[i]) return a[i] < b[i] ? -1 : 1;
    }
    const x = JSON.stringify(a), y = JSON.stringify(b);
    return x < y ? -1 : x > y ? 1 : 0;
  });
  const out = {
    count: results.length,
    ordered: sha(ordered),
    set: sha(canonical),
    volumeSimplices: results.reduce((s, r) => s + r.volumeSimplices.length, 0),
    cycleSimplices: results.reduce((s, r) => s + r.cycleSimplices.length, 0),
  };
  if (full) out.results = ordered;
  return out;
}
