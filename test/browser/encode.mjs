/**
 * An exact, JSON-safe encoding of a result, and the comparison of two
 * encodings. Shared by the Node run that records the reference and by the
 * pages that run in a browser, so both sides encode with the same code.
 *
 * Numbers compare as Object.is does: -0 differs from 0, NaN equals NaN
 * (whatever its payload), every other double by its 64 bits. Typed arrays
 * keep their type and, up to DIGEST_FROM elements, every element; longer ones
 * keep two 32-bit FNV-1a digests of their canonical bytes, which catch any
 * change of a single byte.
 */

/** Typed arrays longer than this keep a digest instead of their elements. */
export const DIGEST_FROM = 4096;

const TYPED = [
  'Float64Array', 'Float32Array', 'Int8Array', 'Uint8Array', 'Uint8ClampedArray', 'Int16Array', 'Uint16Array',
  'Int32Array', 'Uint32Array'
];
const f64 = new Float64Array(1);
const u32 = new Uint32Array(f64.buffer);
const CANONICAL_NAN_HI = 0x7ff80000;

/** One number as Object.is sees it: "NaN", "i<decimal>" for integers, else "f<hex bits>" (also for -0). */
function num(x) {
  if (Number.isNaN(x)) return 'NaN';
  if (Number.isInteger(x) && !Object.is(x, -0) && Math.abs(x) <= Number.MAX_SAFE_INTEGER) return `i${x}`;
  f64[0] = x;
  const hex = (n) => n.toString(16).padStart(8, '0');
  // Little-endian hosts (every target of this package); the page and Node agree on it.
  return `f${hex(u32[1])}${hex(u32[0])}`;
}

function fnv(bytes, seed) {
  let h = seed >>> 0;
  for (let i = 0; i < bytes.length; i++) h = Math.imul(h ^ bytes[i], 16777619) >>> 0;
  return h;
}

function digest(a, type) {
  let view;
  if (type === 'Float64Array' || type === 'Float32Array') {
    // Canonical bytes: every NaN the same, so a NaN payload is not a difference.
    const c = new Float64Array(a.length);
    for (let i = 0; i < a.length; i++) {
      const x = a[i];
      if (Number.isNaN(x)) { f64[0] = NaN; u32[1] = CANONICAL_NAN_HI; u32[0] = 0; c[i] = f64[0]; } else c[i] = x;
    }
    view = new Uint8Array(c.buffer);
  } else {
    view = new Uint8Array(a.buffer, a.byteOffset, a.byteLength);
  }
  return [fnv(view, 2166136261), fnv(view, 0x9747b28c)];
}

/** The JSON-safe, exact encoding of `v`. Throws on a value it cannot compare (a function, a symbol, a module). */
export function encode(v) {
  if (v === undefined) return { $: 'undefined' };
  if (v === null || typeof v === 'boolean' || typeof v === 'string') return v;
  if (typeof v === 'number') return { $: 'num', v: num(v) };
  if (typeof v === 'bigint') return { $: 'big', v: String(v) };
  if (Array.isArray(v)) return { $: 'array', v: v.map(encode) };
  if (ArrayBuffer.isView(v) || v instanceof ArrayBuffer) {
    const type = v instanceof ArrayBuffer ? 'ArrayBuffer' : v.constructor.name;
    if (type === 'ArrayBuffer') return { $: 'ArrayBuffer', n: v.byteLength, digest: digest(new Uint8Array(v), 'Uint8Array') };
    if (!TYPED.includes(type)) throw new TypeError(`encode: unsupported view ${type}`);
    if (v.length > DIGEST_FROM) return { $: type, n: v.length, digest: digest(v, type) };
    return { $: type, n: v.length, v: Array.from(v, num) };
  }
  if (v instanceof Error) return { $: 'error', name: v.name, message: v.message };
  const proto = Object.getPrototypeOf(v);
  if (typeof v === 'object' && (proto === Object.prototype || proto === null)) {
    const out = {};
    for (const k of Object.keys(v).sort()) out[k] = encode(v[k]);
    return { $: 'object', v: out };
  }
  throw new TypeError(`encode: unsupported value ${Object.prototype.toString.call(v)}`);
}

const isTag = (x) => x !== null && typeof x === 'object' && typeof x.$ === 'string';

/** The path of the first difference between two encodings ("$", "$.key", "$[3]", "$.length"), `null` when equal. */
export function firstDifference(a, b, path = '$') {
  if (!isTag(a) || !isTag(b)) return a === b ? null : path;
  if (a.$ !== b.$) return path;
  switch (a.$) {
    case 'undefined': return null;
    case 'num': case 'big': return a.v === b.v ? null : path;
    case 'error': return a.name === b.name && a.message === b.message ? null : path;
    case 'array': {
      const n = Math.min(a.v.length, b.v.length);
      for (let i = 0; i < n; i++) {
        const d = firstDifference(a.v[i], b.v[i], `${path}[${i}]`);
        if (d !== null) return d;
      }
      return a.v.length === b.v.length ? null : `${path}.length`;
    }
    case 'object': {
      for (const k of [...new Set([...Object.keys(a.v), ...Object.keys(b.v)])].sort()) {
        if (!(k in a.v) || !(k in b.v)) return `${path}.${k}`;
        const d = firstDifference(a.v[k], b.v[k], `${path}.${k}`);
        if (d !== null) return d;
      }
      return null;
    }
    default: {
      // a typed array or an ArrayBuffer
      if (a.n !== b.n) return path;
      if (a.digest || b.digest) return a.digest && b.digest && a.digest[0] === b.digest[0] && a.digest[1] === b.digest[1] ? null : path;
      for (let i = 0; i < a.v.length; i++) if (a.v[i] !== b.v[i]) return `${path}[${i}]`;
      return null;
    }
  }
}
