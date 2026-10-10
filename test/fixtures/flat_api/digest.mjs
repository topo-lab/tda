// Digests for the flat-API oracle (record.mjs) and its test
// (test/flat_api.test.mjs). Built on ../engine_routing/digest.mjs (same byte
// layout, same canonical NaN).
//
// A simplicial complex is compared as a SET: every simplex as its vertex ids
// in increasing order plus the bits of its value, the list sorted by
// (dimension, vertex ids), then hashed. Two complexes with the same simplices
// and the same value bits (the sign of -0 included) have the same set digest,
// whatever order the simplices or their vertices come in.
//
// A cubical complex is compared IN ORDER (cell id, value), since the order of
// GUDHI's bitmap (value, then dimension, then bitmap position) is kept.
import { createHash } from 'node:crypto';
import { hexBits } from '../alpha_oracle/digest.mjs';

export {
  diagramSummary, triples, sortTriples, multisetDigest, bitsOf, restrictByDim, compareDoubles,
} from '../engine_routing/digest.mjs';
export { complexDigest, simplicesToFlat, pairsToFlat, errorMessage, hexBits } from '../alpha_oracle/digest.mjs';

const CANONICAL_NAN = 0x7ff8000000000000n;

function canonicalDoubles(values) {
  const out = Float64Array.from(values);
  const bits = new BigUint64Array(out.buffer);
  for (let i = 0; i < out.length; i++) if (Number.isNaN(out[i])) bits[i] = CANONICAL_NAN;
  return out;
}

function bytesOf(typed) {
  return Buffer.from(typed.buffer, typed.byteOffset, typed.byteLength);
}

/** The simplices of flat CSR arrays as [[ids ascending], value], sorted by (size, ids). */
export function canonicalSimplices(flat) {
  const n = flat.offsets.length - 1;
  const list = new Array(n);
  for (let i = 0; i < n; i++) {
    const ids = Array.from(flat.vertices.subarray
      ? flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])
      : flat.vertices.slice(flat.offsets[i], flat.offsets[i + 1]));
    ids.sort((a, b) => a - b);
    list[i] = [ids, flat.filtrations[i]];
  }
  list.sort((a, b) => {
    if (a[0].length !== b[0].length) return a[0].length - b[0].length;
    for (let j = 0; j < a[0].length; j++) if (a[0][j] !== b[0][j]) return a[0][j] - b[0][j];
    return 0;
  });
  return list;
}

/** sha256 of the canonical set: per simplex Uint32 size, Int32 ids ascending, Float64 value. */
export function setDigest(flat) {
  const list = canonicalSimplices(flat);
  let total = 0;
  for (const [ids] of list) total += ids.length;
  const sizes = new Uint32Array(list.length);
  const ids = new Int32Array(total);
  const values = new Float64Array(list.length);
  let at = 0;
  list.forEach(([v, f], i) => {
    sizes[i] = v.length;
    ids.set(v, at);
    at += v.length;
    values[i] = f;
  });
  return createHash('sha256')
    .update(bytesOf(sizes))
    .update(bytesOf(ids))
    .update(bytesOf(canonicalDoubles(values)))
    .digest('hex');
}

/**
 * The simplex-tree order the builders on GUDHI's simplex tree emitted until
 * 2026-10-05 (value, -0 equal to +0, then reverse lexicographic order of the
 * decreasing vertex lists, a proper prefix first), as flat CSR arrays with
 * decreasing vertex lists: a complex in any order re-sorted into it compares
 * byte for byte with a recording made in it.
 */
export function simplexTreeOrder(flat) {
  const rows = [];
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const ids = Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])).sort((a, b) => b - a);
    rows.push({ ids, value: flat.filtrations[i] });
  }
  rows.sort((a, b) => {
    if (a.value < b.value) return -1;
    if (a.value > b.value) return 1;
    const m = Math.min(a.ids.length, b.ids.length);
    for (let j = 0; j < m; j++) if (a.ids[j] !== b.ids[j]) return a.ids[j] - b.ids[j];
    return a.ids.length - b.ids.length;
  });
  const offsets = new Uint32Array(rows.length + 1);
  let total = 0;
  rows.forEach((r, i) => { total += r.ids.length; offsets[i + 1] = total; });
  const vertices = new Int32Array(total);
  const filtrations = new Float64Array(rows.length);
  let at = 0;
  rows.forEach((r, i) => { vertices.set(r.ids, at); at += r.ids.length; filtrations[i] = r.value; });
  return { vertices, offsets, filtrations };
}

/** Simplex count per dimension of flat CSR arrays. */
export function countsByDimension(flat) {
  const counts = {};
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const d = flat.offsets[i + 1] - flat.offsets[i] - 1;
    counts[d] = (counts[d] ?? 0) + 1;
  }
  return counts;
}

/** The canonical set as text, for small complexes (readable diffs). */
export function setListing(flat) {
  return canonicalSimplices(flat).map(([ids, f]) => `${ids.join(',')}:${hexBits([f])[0]}`);
}

/** sha256 of a cubical complex in order: Uint32 cell ids, then Float64 values. */
export function cellsDigest(cells, values) {
  return createHash('sha256')
    .update(bytesOf(Uint32Array.from(cells)))
    .update(bytesOf(canonicalDoubles(values)))
    .digest('hex');
}

/**
 * GUDHI's insert_simplex_and_subfaces semantics, done by hand: repeated
 * vertices merged, empty simplices dropped, every face of every listed simplex
 * present, a face valued at the minimum over the listed simplices containing
 * it (a listed value above a coface's is lowered to it), a repeated simplex at
 * its minimum. Returns flat CSR arrays (simplices in no particular order).
 */
export function closeLikeGudhi(simplices) {
  const value = new Map();
  for (const s of simplices) {
    const ids = [...new Set(s.vertices)].sort((a, b) => a - b);
    if (ids.length === 0) continue;
    const k = ids.length;
    for (let mask = 1; mask < 1 << k; mask++) {
      const face = ids.filter((_, j) => mask & (1 << j));
      const key = face.join(',');
      const old = value.get(key);
      if (old === undefined || s.filtration < old) value.set(key, s.filtration);
    }
  }
  const entries = [...value];
  const offsets = new Uint32Array(entries.length + 1);
  let total = 0;
  entries.forEach(([key], i) => {
    total += key.split(',').length;
    offsets[i + 1] = total;
  });
  const vertices = new Int32Array(total);
  const filtrations = new Float64Array(entries.length);
  let at = 0;
  entries.forEach(([key, f], i) => {
    for (const v of key.split(',').map(Number)) vertices[at++] = v;
    filtrations[i] = f;
  });
  return { vertices, offsets, filtrations };
}

/**
 * Whether flat CSR arrays are closed (every facet present) and monotone (no
 * face valued above a coface). Returns the number of facets missing and the
 * number of face/coface inversions.
 */
export function closureAndMonotonicity(flat) {
  const val = new Map();
  const n = flat.offsets.length - 1;
  const key = (i) => Array.from(flat.vertices.slice(flat.offsets[i], flat.offsets[i + 1])).sort((a, b) => a - b);
  for (let i = 0; i < n; i++) val.set(key(i).join(','), flat.filtrations[i]);
  let missing = 0;
  let inversions = 0;
  for (let i = 0; i < n; i++) {
    const vs = key(i);
    if (vs.length < 2) continue;
    for (let skip = 0; skip < vs.length; skip++) {
      const face = vs.filter((_, j) => j !== skip).join(',');
      const f = val.get(face);
      if (f === undefined) missing++;
      else if (f > flat.filtrations[i]) inversions++;
    }
  }
  return { missing, inversions };
}
