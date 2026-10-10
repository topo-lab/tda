// Inputs of the persistence-landscape oracle (record.mjs, test/landscape.test.mjs).
//
// Every case is { name, diagram: [dimension, birth, death][], level, points,
// form } where form says how the diagram is passed: 'objects'
// (PersistencePair[]) or 'flat' (Float64Array [dimension, birth, death] * m).
// Deterministic: the random cases use mulberry32 with fixed seeds, never
// Math.random, and their exponential draws -Math.log(1 - u) come from
// exp_draws.json (freeze.mjs; see ../frozen_math/f64.mjs): V8's Math.log is
// not the same on every Node. The cases are the failure list of test/landscape.test.mjs, one
// group per way a landscape engine could be wrong.

import { createHash } from 'node:crypto';
import { hexBits } from '../alpha_oracle/digest.mjs';
import { frozenStore } from '../frozen_math/f64.mjs';

export const GENERATOR_VERSION = 2;

function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** The exponential draws, frozen by freeze.mjs (exported for it). */
export const draws = frozenStore(new URL('./exp_draws.json', import.meta.url), GENERATOR_VERSION);

/** -Math.log(1 - u) for the uniforms the diagram of `seed` draws after each birth. */
function expDraws(seed, n) {
  const rand = mulberry32(seed);
  return Array.from({ length: n }, () => {
    rand();
    return -Math.log(1 - rand());
  });
}

/**
 * The benchmark's diagram generator: half H0, half H1, births in [0, 0.9),
 * exponential persistence. Each pair takes two uniforms of mulberry32(seed),
 * the birth and the uniform behind its exponential draw.
 */
function diagram(seed, n) {
  const rand = mulberry32(seed);
  const exp = draws.array(`diagram ${seed} ${n}`, () => expDraws(seed, n));
  const out = [];
  for (let i = 0; i < n; i++) {
    const b = rand() * 0.9;
    rand();
    const e = exp[i] * 0.08;
    out.push([i < n - Math.floor(n / 2) ? 0 : 1, b, b + Math.min(e, 0.999 - b) + 1e-4]);
  }
  return out;
}

function linspace(a, b, g) {
  const out = [];
  for (let i = 0; i < g; i++) out.push(g === 1 ? a : a + ((b - a) * i) / (g - 1));
  return out;
}

const nextUp = (x) => {
  const f = new Float64Array([x]);
  const u = new BigInt64Array(f.buffer);
  if (x === 0) return Number.MIN_VALUE;
  u[0] += x > 0 ? 1n : -1n;
  return f[0];
};
const nextDown = (x) => -nextUp(-x);

export function landscapeCases() {
  const cases = [];
  const add = (name, diagram, level, points, forms = ['objects', 'flat']) => {
    for (const form of forms) cases.push({ name: `${name} [${form}]`, diagram, level, points, form });
  };

  // 1. Strict support: grid points at a birth, a death, the midpoint, outside.
  add('one pair, grid through b, mid, d', [[0, 0, 1]], 1, [-1, 0, 0.25, 0.5, 0.75, 1, 2]);
  add('one pair, level 2 is zero', [[0, 0, 1]], 2, [0.25, 0.5, 0.75]);
  // 2. The min at and around the midpoint (x - b against d - x, one ulp apart).
  add('midpoint and its neighbours', [[1, 0.1, 0.3]], 1,
    [nextDown(0.2), 0.2, nextUp(0.2), nextDown(nextDown(0.2)), nextUp(nextUp(0.2))]);
  add('midpoints of awkward pairs', [[0, 0.1, 0.7], [0, 1 / 3, 2 / 3], [1, 0.3, 0.6000000000000001]], 1,
    [0.4, 0.5, 0.45, 0.4000000000000001, nextDown(0.5)]);
  // 3. Ties: identical pairs, equal tents.
  add('two identical pairs', [[0, 0, 1], [1, 0, 1]], 2, linspace(0, 1, 11));
  const ties = [];
  for (let i = 0; i < 50; i++) ties.push([0, 0, 1]);
  for (let i = 0; i < 50; i++) ties.push([1, 0.25, 0.75]);
  for (const level of [1, 2, 3, 16, 17, 50, 51, 99, 100, 101]) add(`100 tied pairs, level ${level}`, ties, level, linspace(0, 1, 21));
  // 4. Essential and zero-length pairs are ignored; the dimension is ignored.
  add('essential only', [[0, 0, Infinity], [1, 0.5, Infinity]], 1, [0, 0.5, 1, 100]);
  add('essential mixed in', [[0, 0, Infinity], [1, 0.2, 0.8], [2, 0.4, Infinity], [0, 0.3, 0.5]], 2, linspace(0, 1, 9));
  add('zero-length pairs', [[0, 0.5, 0.5], [1, 0.5, 0.5], [0, 0.2, 0.9]], 1, [0.2, 0.5, 0.6]);
  add('zero-length only', [[0, 0.5, 0.5]], 1, [0.4, 0.5, 0.6]);
  add('mixed dimensions', [[0, 0, 0.4], [3, 0.1, 0.9], [7, 0.2, 0.3]], 2, linspace(0, 1, 13));
  add('empty diagram', [], 1, [0, 1, 2]);
  // 5. Grids: unsorted, descending, duplicates, one point, all outside.
  const mix = diagram(5, 40);
  add('unsorted grid', mix, 2, [0.9, 0.1, 0.5, 0.5, -3, 0.3, 0.30000000000000004, 0.75, 0.2]);
  add('descending grid', mix, 1, linspace(1, 0, 25));
  add('duplicate grid points', mix, 3, [0.2, 0.2, 0.2, 0.6, 0.6, 0.1]);
  add('one grid point', mix, 2, [0.45]);
  add('grid left of every pair', mix, 1, [-2, -1, -0.5]);
  add('grid right of every pair', mix, 1, [5, 6]);
  add('grid between supports', [[0, 0, 0.1], [0, 0.9, 1]], 1, [0.1, 0.5, 0.9]);
  // 6. Magnitudes: negative values, overflow of d - b, subnormal gaps, signed zeros.
  add('negative values', [[0, -5, -1], [1, -3, 2], [0, -0.5, -0.25]], 2, [-4, -3, -2, -1, -0.375, 0, 1]);
  add('huge values (d - b overflows)', [[0, -1.7e308, 1.7e308], [0, -1e308, 1e308]], 2, [-1e308, 0, 1e308, 1.6e308]);
  add('subnormal gaps', [[0, 0, 1e-323], [0, 0, 5e-324], [1, 5e-324, 2e-323]], 1, [5e-324, 1e-323, 1.5e-323]);
  add('signed zeros', [[0, -0, 1], [0, -1, 0], [1, 0, 2]], 1, [-0, 0, 1e-300, -1e-300, 0.5]);
  // 7. Levels: 1, 2, the top-k range, past it, more than the pairs, the largest.
  const big = diagram(7, 300);
  for (const level of [1, 2, 3, 4, 8, 16, 17, 32, 64, 150, 299, 300, 301, 2147483647]) {
    add(`300 pairs, level ${level}`, big, level, linspace(0, 1, 101));
  }
  // 8. Random diagrams at the benchmark's sizes, uniform / random sorted / random unsorted grids.
  let seed = 100;
  for (const [n, g] of [[10, 17], [30, 33], [100, 66], [200, 100], [1000, 258], [3000, 492]]) {
    const d = diagram(seed++, n);
    const r = mulberry32(seed++);
    const sorted = Array.from({ length: g }, () => r() * 1.2 - 0.1).sort((a, b) => a - b);
    const unsorted = Array.from({ length: g }, () => r() * 1.2 - 0.1);
    for (const level of [1, 2, 5]) {
      add(`random ${n} pairs, uniform grid ${g}, level ${level}`, d, level, linspace(0, 1, g));
    }
    add(`random ${n} pairs, random sorted grid ${g}, level 2`, d, 2, sorted);
    add(`random ${n} pairs, random unsorted grid ${g}, level 3`, d, 3, unsorted);
    add(`random ${n} pairs, uniform grid ${g}, level 20`, d, 20, linspace(0, 1, g));
  }
  // the L size of the benchmark: 10,000 pairs, 1,000 points, level 2 (and 1)
  const L = diagram(999, 10000);
  add('random 10000 pairs, uniform grid 1000, level 2', L, 2, linspace(0, 1, 1000));
  add('random 10000 pairs, uniform grid 1000, level 1', L, 1, linspace(0, 1, 1000), ['flat']);
  return cases;
}

/**
 * Calls that must be refused, with the same message as before. `diagram` is
 * passed as given (it may be invalid itself); `form: 'flat'` converts a valid
 * triple list to a Float64Array first.
 */
export function landscapeErrorCases() {
  const ok = [[0, 0, 1], [1, 0.2, 0.5]];
  const cases = [];
  const add = (name, diagram, level, points, form = 'objects') => cases.push({ name, diagram, level, points, form });
  add('diagram null', null, 1, [0.5], 'raw');
  add('diagram a string', 'pairs', 1, [0.5], 'raw');
  add('diagram an object', { birth: 0, death: 1 }, 1, [0.5], 'raw');
  add('flat length not a multiple of 3', [0, 0, 1, 1], 1, [0.5], 'rawFlat');
  add('Float32Array diagram', [0, 0, 1], 1, [0.5], 'float32');
  for (const level of [0, -1, 1.5, NaN, Infinity, 2147483648, '2']) add(`level ${String(level)}`, ok, level, [0.5]);
  for (const [name, points] of [['NaN point', [0.1, NaN]], ['Infinity point', [Infinity]], ['-Infinity point', [0, -Infinity]],
    ['string point', ['0.5']], ['null point', [null]]]) add(name, ok, 1, points);
  add('no evaluation points', ok, 1, []);
  const bad = [
    ['negative dimension', [-1, 0, 1]], ['fractional dimension', [0.5, 0, 1]], ['NaN dimension', [NaN, 0, 1]],
    ['NaN birth', [0, NaN, 1]], ['Infinity birth', [0, Infinity, Infinity]], ['-Infinity birth', [0, -Infinity, 1]],
    ['death before birth', [0, 1, 0.5]], ['NaN death', [0, 0, NaN]], ['-Infinity death', [0, 0, -Infinity]],
  ];
  for (const [name, pair] of bad) {
    for (const form of ['objects', 'flat']) add(`${name} at index 2 [${form}]`, [...ok, pair, [0, 0, 2]], 1, [0.5], form);
  }
  // precedence: the level is checked before the points, the points before the pairs, the pairs before emptiness
  add('bad level and bad pair', [[0, 1, 0]], 0, [0.5]);
  add('bad point and bad pair', [[0, 1, 0]], 1, [NaN]);
  add('bad pair and no points', [[0, 1, 0]], 1, []);
  add('bad level and bad flat length', [0, 0], 0, [0.5], 'rawFlat');
  // inputs outside the declared types, refused the way they were
  add('a null pair', [null], 1, [0.5], 'raw');
  add('a hole in the pair array', [{ dimension: 0, birth: 0, death: 1 }, , { dimension: 0, birth: 0, death: 1 }], 1, [0.5], 'raw'); // eslint-disable-line no-sparse-arrays
  add('points a number', ok, 1, 0.5);
  add('points an array-like object', ok, 1, { length: 1, 0: 0.5 });
  add('points null', ok, 1, null);
  add('points a string', ok, 1, '0.5');
  add('points with a hole', ok, 1, [0.5, , 0.25]); // eslint-disable-line no-sparse-arrays
  return cases;
}

/**
 * Calls of the module's own vector export (VectorPersistencePair in, VectorDouble
 * out), which the wrapper used until 2026-10-05: its values are recorded too.
 */
export function rawExportCases() {
  return landscapeCases().filter((c) => c.form === 'objects' && c.diagram.length <= 300 && c.points.length <= 128).slice(0, 40);
}

/** The arguments of a case as the method takes them (the diagram in the case's form). */
export function argumentsOf(c) {
  if (c.form === 'raw') return c.diagram;
  if (c.form === 'rawFlat') return new Float64Array(c.diagram);
  if (c.form === 'float32') return new Float32Array(c.diagram);
  if (c.form === 'flat') return Float64Array.from(c.diagram.flat());
  return c.diagram.map(([dimension, birth, death]) => ({ dimension, birth, death }));
}

/** A result as the oracle keeps it (see record.mjs). */
export function summary(values) {
  const out = { length: values.length, isArray: Array.isArray(values) };
  const f = Float64Array.from(values);
  if (f.length <= 128) {
    out.bits = hexBits(f);
  } else {
    out.sha256 = createHash('sha256').update(Buffer.from(f.buffer)).digest('hex');
    out.head = hexBits(f.subarray(0, 8));
    out.tail = hexBits(f.subarray(f.length - 8));
  }
  return out;
}


/** The module's vector export on a case (objects form): values as a plain array; vectors freed. */
export function rawExport(module, c) {
  const pairs = new module.VectorPersistencePair();
  const points = new module.VectorDouble();
  let out = null;
  try {
    for (const [dimension, birth, death] of c.diagram) pairs.push_back({ dimension, birth, death });
    for (const x of c.points) points.push_back(x);
    out = module.computePersistenceLandscape(pairs, c.level, points);
    const values = [];
    for (let i = 0; i < out.size(); i++) values.push(out.get(i));
    return values;
  } finally {
    pairs.delete();
    points.delete();
    if (out) out.delete();
  }
}
