// Values that test inputs take from V8's Math.log, Math.sin, Math.cos, Math.exp
// or `**`, frozen so that the inputs are the same bits on every Node.
//
// Those functions are not correctly rounded, and V8 changed them between
// versions: on the same arguments, Node 20 differs from Node 22 and 24 in log,
// sin, cos, exp and pow, and Node 22 from Node 24 in pow. An oracle that
// records outputs bit for bit (test/landscape.test.mjs,
// test/sweep_sizes.test.mjs) then fails on another Node although the module is
// unchanged. The generators therefore read such values from a JSON file that
// their freeze.mjs writes once, on the Node that recorded the oracle.

import { readFileSync, writeFileSync } from 'node:fs';

/** Float64 values as base64 of their little-endian bytes (exact, any platform). */
export function encodeF64(values) {
  const view = new DataView(new ArrayBuffer(values.length * 8));
  for (let i = 0; i < values.length; i++) view.setFloat64(i * 8, values[i], true);
  return Buffer.from(view.buffer).toString('base64');
}

/** The inverse of encodeF64, as a plain array. */
export function decodeF64(text) {
  const bytes = Buffer.from(text, 'base64');
  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
  return Array.from({ length: bytes.byteLength / 8 }, (_, i) => view.getFloat64(i * 8, true));
}

/**
 * A store of frozen values for one generator. In live mode (freeze.mjs) it
 * computes each value with this Node's Math and remembers it; otherwise it
 * reads the file, and refuses a key it does not hold or a file written for
 * another generator version.
 */
export function frozenStore(url, generatorVersion) {
  let live = null;
  let values = null;
  const read = (key) => {
    if (!values) {
      const file = JSON.parse(readFileSync(url, 'utf8'));
      if (file.generatorVersion !== generatorVersion) {
        throw new Error(`${url.pathname}: frozen for generator version ${file.generatorVersion}, not ${generatorVersion}; run its freeze.mjs`);
      }
      values = file.values;
    }
    if (!(key in values)) throw new Error(`${url.pathname}: no frozen value ${key}; run its freeze.mjs`);
    return decodeF64(values[key]);
  };
  const remember = (key, value) => {
    live.set(key, value);
    return value;
  };
  return {
    /** The numbers under `key` as a plain array: frozen, or `compute()` in live mode. */
    array(key, compute) {
      return live ? remember(key, Array.from(compute())) : read(key);
    },
    /** The number under `key`: frozen, or `compute()` in live mode. */
    number(key, compute) {
      return live ? remember(key, [compute()])[0] : read(key)[0];
    },
    /** Compute values with this Node's Math from now on (freeze.mjs). */
    goLive() {
      live = new Map();
    },
    /** Write the values computed since goLive(), and leave live mode. */
    write(note) {
      const out = {};
      for (const [key, value] of live) out[key] = encodeF64(value);
      writeFileSync(url, JSON.stringify({ note, node: process.version, generatorVersion, values: out }, null, 1) + '\n');
      live = null;
      values = null;
    },
  };
}

/** Deep equality with Object.is on numbers (so -0 and NaN count), for freeze.mjs's check. */
export function sameBits(a, b) {
  if (typeof a === 'number' || typeof b === 'number') return Object.is(a, b);
  if (Array.isArray(a) || ArrayBuffer.isView(a)) {
    return (Array.isArray(b) || ArrayBuffer.isView(b)) && a.length === b.length && Array.prototype.every.call(a, (v, i) => sameBits(v, b[i]));
  }
  if (a && b && typeof a === 'object') {
    const ka = Object.keys(a);
    return ka.length === Object.keys(b).length && ka.every((k) => sameBits(a[k], b[k]));
  }
  return a === b;
}
