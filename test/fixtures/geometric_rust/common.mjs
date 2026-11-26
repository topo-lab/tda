// The recording and replay of the geometric builders' oracles (box, ellipsoid,
// ellipsoidal Čech and wing): what a build of @topolab/tda returns
// through its public API, written so that the Rust ports
// (rust/tda-core/tests/*_fixtures.rs, which have no JSON parser) and the API
// tests (test/*_oracle.test.mjs) read the same file.
//
// A fixture file is UTF-8 text: a first line naming the format, `#`
// comments, then per case
//   case <name>
//   api <the function of the public API>
//   options <its options, as JSON>
//   d <dimension>
//   points <coordinates>
//   args <the engine's arguments, for the Rust test; see each record.mjs;
//        `-` when the TypeScript checks refuse the call before the engine>
// then either
//   error <RangeError | Error | TypeError> <message>
// (an engine refusal with the engine's message, which names the Rust routine
// that refused; the public functions name themselves there instead, and
// `apiLines` gives the lines they return)
// or the result, flattened by `flatten` below (one line per array of
// numbers, keyed by its path, in the result's own key order), and `end`.
// Numbers are the shortest decimal that reads back to the same double (so
// equal text is equal bits), with `inf`, `-inf` and `-0` spelled out; NaN
// is refused (its bits differ between platforms).
//
// Inputs are generated once, when a file is recorded, and stored in it: the
// replay reads the points back instead of generating them, so the test does
// not depend on Math.sin, Math.cos or Math.hypot, which differ between arm64
// and x86-64.
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { apiMessage } from '../../api_messages.mjs';
import { dirname, join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

export const FORMAT = 'tda-wasm geometric oracle, format 2';

const here = dirname(fileURLToPath(import.meta.url));
export const checkout = resolve(here, '..', '..', '..');

// ---- numbers -----------------------------------------------------------------

/** The shortest decimal of `x` that reads back to it, `inf`, `-inf` or `-0`. */
export function decimal(x) {
  assert.equal(typeof x, 'number', `not a number: ${x}`);
  assert.ok(!Number.isNaN(x), 'NaN in an oracle');
  if (x === Infinity) return 'inf';
  if (x === -Infinity) return '-inf';
  if (Object.is(x, -0)) return '-0';
  const s = String(x);
  assert.ok(Object.is(Number(s), x), `${s} does not read back`);
  return s;
}

/** The double a fixture's decimal names. */
export function parseDecimal(s) {
  if (s === 'inf') return Infinity;
  if (s === '-inf') return -Infinity;
  if (s === '-0') return -0;
  const x = Number(s);
  assert.ok(s !== '' && !Number.isNaN(x), `not a number: ${s}`);
  return x;
}

const isNumbers = (v) =>
  ArrayBuffer.isView(v) || (Array.isArray(v) && v.every((x) => typeof x === 'number'));

/**
 * The result as `key values` lines: an array of numbers (or a typed array)
 * is one line, a number one line, any other scalar `key =<JSON>`, an array
 * of anything else `key []<length>` and then its items as `key.<i>`, an
 * object its own keys in order. Two results flatten to the same lines
 * exactly when they have the same structure, keys, order and bits.
 */
export function flatten(value, key = 'out', out = []) {
  if (typeof value === 'number') out.push(`${key} ${decimal(value)}`);
  else if (isNumbers(value)) out.push(value.length === 0 ? key : `${key} ${Array.from(value, decimal).join(' ')}`);
  else if (Array.isArray(value)) {
    out.push(`${key} []${value.length}`);
    value.forEach((v, i) => flatten(v, `${key}.${i}`, out));
  } else if (value !== null && typeof value === 'object') {
    for (const k of Object.keys(value)) flatten(value[k], `${key}.${k}`, out);
  } else out.push(`${key} =${JSON.stringify(value)}`);
  return out;
}

/** A case's lines as `pkg[c.api]` returns them: an engine refusal names the API function, not the Rust routine. */
export function apiLines(c) {
  const m = /^error (\w+) (.*)$/s.exec(c.lines[0] ?? '');
  return m === null ? c.lines : [`error ${m[1]} ${apiMessage(c.api, m[2])}`, ...c.lines.slice(1)];
}

/** What a call returned, as lines: the flattened result, or its refusal. */
export function outcome(run) {
  try {
    return flatten(run());
  } catch (e) {
    const cls = e instanceof RangeError ? 'RangeError' : e instanceof TypeError ? 'TypeError' : e.constructor === Error ? 'Error' : null;
    assert.ok(cls !== null, `unexpected exception ${e}`);
    return [`error ${cls} ${e.message}`];
  }
}

// ---- seeded inputs -----------------------------------------------------------

/** mulberry32: a small seeded generator, uniform in [0, 1). */
export function rng(seed) {
  let a = seed >>> 0;
  const next = () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  return { next, below: (n) => Math.floor(next() * n), range: (lo, hi) => lo + (hi - lo) * next() };
}

/** The first `count` points of a dataset of test/fixtures/datasets. */
export function dataset(name, count) {
  const d = JSON.parse(readFileSync(join(checkout, 'test', 'fixtures', 'datasets', `${name}.json`), 'utf8'));
  return { coords: count === undefined ? d.points : d.points.slice(0, count * d.dimension), d: d.dimension };
}

export const uniform = (seed, n, d, scale = 1) => {
  const r = rng(seed);
  return { coords: Array.from({ length: n * d }, () => scale * (2 * r.next() - 1)), d };
};

/** n points on a circle (with optional noise); uses Math.cos/sin, so only at recording time. */
export const circle = (n, radius = 1, noise = 0, seed = 1) => {
  const r = rng(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const a = (2 * Math.PI * i) / n;
    out.push(radius * Math.cos(a) + noise * (2 * r.next() - 1), radius * Math.sin(a) + noise * (2 * r.next() - 1));
  }
  return { coords: out, d: 2 };
};

export const sphere = (n, seed) => {
  const r = rng(seed);
  const out = [];
  for (let i = 0; i < n; i++) {
    const z = 2 * r.next() - 1;
    const t = 2 * Math.PI * r.next();
    const s = Math.sqrt(1 - z * z);
    out.push(s * Math.cos(t), s * Math.sin(t), z);
  }
  return { coords: out, d: 3 };
};

export const grid = (nx, ny, step = 1) => {
  const out = [];
  for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) out.push(i * step, j * step);
  return { coords: out, d: 2 };
};

export const grid3 = (n) => {
  const out = [];
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) for (let k = 0; k < n; k++) out.push(i, j, k);
  return { coords: out, d: 3 };
};

export const line2 = (n, step = 0.7) => ({ coords: Array.from({ length: n }, (_, i) => [i * step, 0]).flat(), d: 2 });

/** Every `every`-th point repeated right after itself. */
export const withDuplicates = (cloud, every) => {
  const rows = [];
  for (let i = 0; i < cloud.coords.length / cloud.d; i++) {
    const row = cloud.coords.slice(i * cloud.d, (i + 1) * cloud.d);
    rows.push(row);
    if (i % every === 0) rows.push(row.slice());
  }
  return { coords: rows.flat(), d: cloud.d };
};

export const affine = (cloud, scale, shift) => ({ coords: cloud.coords.map((x) => scale * x + shift), d: cloud.d });

// ---- files -------------------------------------------------------------------

/**
 * Records `cases` ({ name, api, options, cloud, args }) by calling
 * `api[c.api](points, options)` on the loaded package `pkg`; returns the
 * file's text.
 */
export function record(pkg, cases, header) {
  const names = new Set();
  const blocks = cases.map((c) => {
    assert.ok(!names.has(c.name), `case ${c.name} twice`);
    names.add(c.name);
    const lines = [`case ${c.name}`, `api ${c.api}`, `options ${JSON.stringify(c.options)}`, `d ${c.cloud.d}`,
      c.cloud.coords.length === 0 ? 'points' : `points ${c.cloud.coords.map(decimal).join(' ')}`,
      c.args === null ? 'args -' : `args ${c.args.map(decimal).join(' ')}`];
    for (const l of outcome(() => call(pkg, c.api, c.cloud.coords, c.cloud.d, c.options))) lines.push(l);
    lines.push('end');
    return lines.join('\n');
  });
  return [FORMAT, ...header.map((h) => `# ${h}`), ...blocks, ''].join('\n');
}

/** `pkg[api]({ coords, d }, options)`, the options parsed back from JSON. */
export function call(pkg, api, coords, d, options) {
  return pkg[api]({ coords: Float64Array.from(coords), d }, JSON.parse(JSON.stringify(options)));
}

/** The cases of a fixture file: { name, api, options, d, coords, lines }. */
export function readCases(path) {
  const text = readFileSync(path, 'utf8').split('\n');
  assert.equal(text[0], FORMAT, `${path}: not a ${FORMAT} file`);
  const cases = [];
  let c = null;
  for (const raw of text.slice(1)) {
    if (raw === '' || raw.startsWith('#')) continue;
    const sp = raw.indexOf(' ');
    const key = sp < 0 ? raw : raw.slice(0, sp);
    const rest = sp < 0 ? '' : raw.slice(sp + 1);
    if (key === 'case') c = { name: rest, lines: [] };
    else if (key === 'api') c.api = rest;
    else if (key === 'options') c.options = JSON.parse(rest);
    else if (key === 'd') c.d = Number(rest);
    else if (key === 'points') c.coords = rest === '' ? [] : rest.split(' ').map(parseDecimal);
    else if (key === 'args') c.args = rest;
    else if (key === 'end') {
      cases.push(c);
      c = null;
    } else c.lines.push(raw);
  }
  assert.equal(c, null, `${path}: last case has no end`);
  return cases;
}
