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
 *  H9 a module of Node imported by name from the package's code (the .js files under dist/): esbuild
 *     cannot resolve `import('node:fs/promises')`, webpack 5 fails on the scheme and
 *     Vite warns, in every browser bundle (found by test/browser/run.mjs, 2026-10-16)
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readdirSync, readFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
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

test('the built code names no module of Node: no import, require or dynamic import of node:* or a builtin (H9)', () => {
  const dist = fileURLToPath(new URL('../dist/', import.meta.url));
  const files = [];
  const walk = (dir) => {
    for (const e of readdirSync(dir, { withFileTypes: true })) {
      if (e.isDirectory()) walk(`${dir}${e.name}/`);
      else if (e.name.endsWith('.js')) files.push(`${dir}${e.name}`);
    }
  };
  walk(dist);
  assert.ok(files.length > 20, 'dist/ is built');
  const BUILTIN = '(?:node:[\\w/]+|fs|fs/promises|path|url|os|module|child_process|worker_threads|crypto|util|perf_hooks)';
  const re = new RegExp(`(?:\\bfrom\\s*|\\bimport\\s*\\(?\\s*|\\brequire\\s*\\(\\s*)['"]${BUILTIN}['"]`);
  const found = [];
  for (const f of files) {
    // Comments may mention them; strip block and line comments before looking.
    const code = readFileSync(f, 'utf8').replace(/\/\*[\s\S]*?\*\//g, '').replace(/^\s*\/\/.*$/gm, '');
    if (re.test(code)) found.push(f.slice(dist.length));
  }
  assert.deepEqual(found, []);
});

// POST transport must preserve the existing canonical encoding without rounding.
const { serve } = await import('./browser/server.mjs');
const { browserDisposition } = await import('./browser/availability.mjs');
test('missing optional browser is SKIP; explicit selection is required', () => {
  assert.equal(browserDisposition(false, false), 'SKIP');
  assert.equal(browserDisposition(false, true), 'FAIL');
  assert.equal(browserDisposition(true, false), 'RUN');
});
test('POST-back preserves exact encoding and detects one ulp', async () => {
  const server = await serve(process.cwd());
  try {
    const expected = encode({ values: new Float64Array([-0, NaN, Infinity, 1]) });
    const waiting = server.waitForResult(1000);
    const response = await fetch(`${server.url}/__tda_result`, { method: 'POST', body: JSON.stringify(expected) });
    assert.equal(response.status, 204);
    const actual = await waiting;
    assert.equal(firstDifference(expected, actual), null);
    const mutant = encode({ values: new Float64Array([-0, NaN, Infinity, 1 + Number.EPSILON]) });
    const next = server.waitForResult(1000);
    await fetch(`${server.url}/__tda_result`, { method: 'POST', body: JSON.stringify(mutant) });
    assert.equal(firstDifference(expected, await next), '$.values[3]');
  } finally { await server.close(); }
});
test('POST-back timeout rejects and late results cannot satisfy another wait', async () => {
  const server = await serve(process.cwd());
  try {
    await assert.rejects(server.waitForResult(10), /timed out/);
    const late = await fetch(`${server.url}/__tda_result`, { method: 'POST', body: '{}' });
    assert.equal(late.status, 409);
  } finally { await server.close(); }
});
