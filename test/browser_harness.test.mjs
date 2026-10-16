/**
 * The exact comparison the browser tests use (test/browser/encode.mjs): a
 * result recorded in Node and the same call in a browser must be equal by
 * Object.is, element by element, and any difference must be reported.
 *
 * FAILURE LIST, written before the code:
 *  H1 -0 and 0 encoded alike (Object.is tells them apart)
 *  H2 NaN not equal to NaN, or a NaN of another payload reported as a difference
 *  H3 a one-ulp difference in a Float64Array element missed
 *  H4 Float64Array and Float32Array, or an Array and a typed array, encoded alike
 *  H5 a missing key, an extra key or a length difference missed
 *  H6 the first difference not located by its path
 *  H7 a long typed array compared by a digest that misses a one-bit change
 *  H8 an Error encoded by identity instead of by name and message
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { encode, firstDifference } from './browser/encode.mjs';

const same = (a, b) => firstDifference(encode(a), encode(b));

test('equal values have no difference', () => {
  const v = { a: [1, 2.5, -0, NaN, Infinity], b: new Float64Array([0.1, 0.2]), s: 'x', t: true, n: null, u: undefined };
  assert.equal(same(v, structuredClone(v)), null);
});

test('-0 and 0 differ (H1)', () => {
  assert.equal(same(0, -0), '$');
  assert.equal(same([0], [-0]), '$[0]');
  assert.equal(same(new Float64Array([0]), new Float64Array([-0])), '$[0]');
});

test('NaN equals NaN whatever its payload (H2)', () => {
  const other = new Float64Array(new BigUint64Array([0x7ff8000000000001n]).buffer)[0];
  assert.ok(Number.isNaN(other));
  assert.equal(same(NaN, other), null);
  assert.equal(same(new Float64Array([NaN]), new Float64Array([other])), null);
});

test('a one-ulp difference is found (H3)', () => {
  const x = 1.4142135623730951;
  const y = new Float64Array(new BigUint64Array([new BigUint64Array(new Float64Array([x]).buffer)[0] + 1n]).buffer)[0];
  assert.notEqual(x, y);
  assert.equal(same(x, y), '$');
  assert.equal(same(new Float64Array([1, x]), new Float64Array([1, y])), '$[1]');
});

test('types are part of the value (H4)', () => {
  assert.equal(same(new Float64Array([1]), new Float32Array([1])), '$');
  assert.equal(same([1], new Float64Array([1])), '$');
  assert.equal(same(new Int32Array([1]), new Uint32Array([1])), '$');
  assert.equal(same('1', 1), '$');
  assert.equal(same(null, undefined), '$');
});

test('keys and lengths are compared (H5, H6)', () => {
  assert.equal(same({ a: 1 }, { a: 1, b: 2 }), '$.b');
  assert.equal(same({ a: 1, b: 2 }, { a: 1 }), '$.b');
  assert.equal(same([1, 2], [1, 2, 3]), '$.length');
  assert.equal(same({ a: { b: [1, { c: 'x' }] } }, { a: { b: [1, { c: 'y' }] } }), '$.a.b[1].c');
});

test('a long typed array is compared by digest and a one-bit change shows (H7)', () => {
  const a = new Float64Array(100000);
  for (let i = 0; i < a.length; i++) a[i] = Math.fround(i * 0.37);
  const b = a.slice();
  assert.equal(same(a, b), null);
  new Uint8Array(b.buffer)[b.byteLength - 1] ^= 1;
  assert.equal(same(a, b), '$');
  const c = a.slice(0, a.length - 1);
  assert.equal(same(a, c), '$');
  assert.ok(JSON.stringify(encode(a)).length < 1000, 'the digest, not the elements, is kept');
});

test('errors are compared by name and message (H8)', () => {
  assert.equal(same(new RangeError('x'), new RangeError('x')), null);
  assert.equal(same(new RangeError('x'), new Error('x')), '$');
  assert.equal(same(new RangeError('x'), new RangeError('y')), '$');
});

test('the encoding is JSON, so a page can return it', () => {
  const e = encode({ a: new Float64Array([-0, NaN, 1.5]), b: [undefined, 3n] });
  assert.deepEqual(JSON.parse(JSON.stringify(e)), e);
});
