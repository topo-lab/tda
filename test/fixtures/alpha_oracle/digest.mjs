// Digests shared by the alpha oracle recorder (record.mjs) and the test
// (test/alpha_oracle.test.mjs), so both reduce a result to bytes the same way.
//
// A complex is hashed as its flat CSR form: Uint32 offsets, then Int32 vertex
// ids (per simplex in the order the API returns them), then Float64 values.
// Every simplex, its position, its vertex order and every value bit (the sign
// of -0 included) is in the hash. A diagram is hashed as the Float64Array
// [dimension, birth, death] * m in the order the API returns the pairs.
//
// One exception: every NaN is hashed as the same bit pattern. WebAssembly
// leaves the sign and payload of a computed NaN to the host (x86 produces a
// negative quiet NaN where arm64 produces a positive one), so the raw bits of
// a NaN are not a property of the engine.
import { createHash } from 'node:crypto';

const CANONICAL_NAN = 0x7ff8000000000000n;

function bytesOf(typed) {
  return Buffer.from(typed.buffer, typed.byteOffset, typed.byteLength);
}

/** Copy of `values` as a Float64Array with every NaN set to one bit pattern. */
function canonicalDoubles(values) {
  const out = Float64Array.from(values);
  const bits = new BigUint64Array(out.buffer);
  for (let i = 0; i < out.length; i++) if (Number.isNaN(out[i])) bits[i] = CANONICAL_NAN;
  return out;
}

/** sha256 of flat simplices { vertices: Int32Array, offsets: Uint32Array, filtrations: Float64Array }. */
export function complexDigest(flat) {
  const h = createHash('sha256');
  h.update(bytesOf(Uint32Array.from(flat.offsets)));
  h.update(bytesOf(Int32Array.from(flat.vertices)));
  h.update(bytesOf(canonicalDoubles(flat.filtrations)));
  return h.digest('hex');
}

/** The legacy `{ vertices, filtration }[]` list as flat typed arrays. */
export function simplicesToFlat(simplices) {
  const offsets = new Uint32Array(simplices.length + 1);
  let total = 0;
  for (let i = 0; i < simplices.length; i++) {
    total += simplices[i].vertices.length;
    offsets[i + 1] = total;
  }
  const vertices = new Int32Array(total);
  const filtrations = new Float64Array(simplices.length);
  let at = 0;
  for (let i = 0; i < simplices.length; i++) {
    for (const v of simplices[i].vertices) vertices[at++] = v;
    filtrations[i] = simplices[i].filtration;
  }
  return { vertices, offsets, filtrations };
}

/** `PersistencePair[]` as [dimension, birth, death] * m. */
export function pairsToFlat(pairs) {
  const out = new Float64Array(3 * pairs.length);
  pairs.forEach((p, i) => {
    out[3 * i] = p.dimension;
    out[3 * i + 1] = p.birth;
    out[3 * i + 2] = p.death;
  });
  return out;
}

export function pairsDigest(flatPairs) {
  return createHash('sha256').update(bytesOf(canonicalDoubles(flatPairs))).digest('hex');
}

/** Per-dimension simplex counts of flat simplices. */
export function dimensionCounts(flat) {
  const counts = {};
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    const d = flat.offsets[i + 1] - flat.offsets[i] - 1;
    counts[d] = (counts[d] ?? 0) + 1;
  }
  return counts;
}

/** Per-dimension pair counts of flat pairs. */
export function pairCounts(flatPairs) {
  const counts = {};
  for (let i = 0; i < flatPairs.length; i += 3) counts[flatPairs[i]] = (counts[flatPairs[i]] ?? 0) + 1;
  return counts;
}

/** IEEE-754 bit pattern of each double, as 16 hex digits (keeps -0 and Infinity; NaN canonical). */
export function hexBits(values) {
  const f = canonicalDoubles(values);
  const u = new BigUint64Array(f.buffer);
  return Array.from(u, (b) => b.toString(16).padStart(16, '0'));
}

/** Message of whatever `run` throws (JS Error or C++ exception), or null. */
export function errorMessage(module, run) {
  try {
    run();
    return null;
  } catch (error) {
    if (error instanceof Error) return error.message;
    const WasmException = globalThis.WebAssembly?.Exception;
    if (typeof WasmException === 'function' && error instanceof WasmException && module?.getExceptionMessage) {
      try {
        const [, what] = module.getExceptionMessage(error);
        return what;
      } finally {
        module.decrementExceptionRefcount?.(error);
      }
    }
    return String(error);
  }
}

/** Point3D[] as the flat [x, y, z, w] array the low-level exports take. */
export function coordsOf(points) {
  const out = [];
  for (const p of points) out.push(p.x, p.y, p.z, p.weight);
  return out;
}
