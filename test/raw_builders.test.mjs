/**
 * Edge cases for the raw builder bindings: weighted alpha, Delaunay–Čech
 * (and cechPipeline in dimensions 1 to 3), the order-k Delaunay mosaic, both ellipsoid
 * complexes, the wing complex, the box filtration, the two drawing-geometry
 * exports and the getPersistentPairs test hook. Below the TypeScript checks:
 * negative and out-of-range integers, NaN and infinite numbers, empty and
 * mis-shaped arrays, plain arrays, flag values whose JavaScript truthiness
 * differs from ToInt32(x) != 0, and inputs the engines refuse.
 *
 * Checks that each call returns or throws a RangeError or an Error: none traps.
 */
import { test, before } from 'node:test';
import assert from 'node:assert/strict';
import { load, call } from '../dist/load.js';

before(async () => { await load(); });

/** Calls m[name](...args) through load.js's call(), as the package does; a throw must be a RangeError or an Error. */
function attempt(name, ...args) {
  try {
    return call((m) => m[name](...args));
  } catch (e) {
    assert.ok(e instanceof RangeError || e.constructor === Error, `${name} threw ${e}`);
    return undefined;
  }
}

const F = (...v) => Float64Array.from(v);
const I = (...v) => Int32Array.from(v);
const U = (...v) => Uint32Array.from(v);
/** Flag arguments: booleans and the values whose JavaScript truthiness differs from ToInt32(x) != 0. */
const FLAGS = [true, false, 1, 0, 'x', '', '0', 0.5, -0.5, 2 ** 32, -0, NaN, {}, [], null, undefined];
const FIELDS = [2, 3, 4, 0, -1, 1, 2147483647];
/** Integer arguments: ordinary, zero, negative, beyond int32 (ToInt32 wraps), fractional. */
const INTS = [0, 1, 2, 3, -1, -2147483648, 2147483647, 2147483648, 4294967297, 2.7, NaN, Infinity];

/** n pseudo-random coordinates in [lo, hi) (a fixed LCG, no Math.random). */
function cloud(n, d, seed, lo = -1, hi = 1) {
  const out = new Float64Array(n * d);
  let s = seed >>> 0;
  for (let i = 0; i < out.length; i++) {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    out[i] = lo + ((hi - lo) * s) / 4294967296;
  }
  return out;
}

test('weightedAlphaComplexFlat and weightedAlphaPipeline', () => {
  const tetra = F(0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 1, 1, 1, 0.25);
  const random = cloud(12, 4, 7, 0, 1);
  for (let i = 3; i < random.length; i += 4) random[i] *= 0.05;
  const inputs = [tetra, random, F(), F(0, 0, 0), F(0, 0, 0, -1), F(0, 0, 0, 0), F(0, 0, 0, 0, 0, 0, 0, 0),
    F(0, 0, 0, 0, 1, 0, 0, 0), F(0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0), F(0, NaN, 0, 0, 1, 0, 0, 0), F(0, Infinity, 0, 0, 1, 0, 0, 0),
    F(0, 0, 0, NaN, 1, 0, 0, 0), F(0, 0, 0, 1e300, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0), [0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0]];
  for (const coords of inputs) {
    for (const r2 of [0, -1, 0.3, 1, Infinity, NaN, 1e-300]) {
      attempt('weightedAlphaComplexFlat', coords, r2);
      attempt('weightedAlphaPipeline', coords, r2, 2, true, NaN, 0);
    }
    for (const coeff of FIELDS) attempt('weightedAlphaPipeline', coords, 0, coeff, false, NaN, 0);
  }
  for (const flag of FLAGS) attempt('weightedAlphaPipeline', tetra, 0, 3, flag, NaN, 0);
});

test('weightedAlphaPipeline requires minPersistence and groups both output modes', () => {
  const points = F(0, 0, 0, 0, 1, 0, 0, 0);
  for (const withComplex of [false, true]) {
    const run = (...threshold) => call((m) => m.weightedAlphaPipeline(points, 0, 2, withComplex, NaN, ...threshold));
    assert.throws(() => run(), /minPersistence/);
    for (const threshold of [NaN, -1, Infinity]) {
      assert.throws(() => run(threshold), { name: 'RangeError', message: /minPersistence/ });
    }
    const result = run(1);
    assert.deepEqual(Object.keys(result).sort(), withComplex ? ['groupedPairs', 'simplices'] : ['groupedPairs']);
    assert.deepEqual(result.groupedPairs, [F(-0, Infinity), F(), F(), F()]);
    assert.equal(run(0).groupedPairs[0].length, 4);
  }
});

test('delaunayCechComplexFlat and cechPipeline in dimensions 1 to 3', () => {
  const inputs = [[cloud(9, 1, 3), 1], [cloud(14, 2, 4), 2], [cloud(16, 3, 5), 3], [F(0, 0, 0, 0, 1, 1), 2], [F(0, 0, 1, 0, 2, 0, 3, 0), 2],
    [F(0, 0, 0, 1, 0, 0, 2, 0, 0), 3], [F(), 2], [F(0, 0, 1), 2], [F(0, 0), 2], [F(0), 1], [F(0, NaN, 1, 1), 2], [F(0, Infinity, 1, 1), 2],
    [cloud(8, 2, 6), 0], [cloud(8, 2, 6), -1], [cloud(8, 4, 6), 4], [[0, 0, 1, 0, 0, 1], 2]];
  for (const [pts, d] of inputs) {
    for (const [r, k] of [[0.5, 2], [Infinity, 3], [1, 1], [0, 2], [-1, 2], [NaN, 2], [1, -1], [1, 0], [1, 40], [1e-300, 2]]) {
      attempt('delaunayCechComplexFlat', pts, d, r, k);
      attempt('cechPipeline', pts, d, r, k, 2, true);
    }
    for (const coeff of FIELDS) attempt('cechPipeline', pts, d, Infinity, 2, coeff, false);
  }
  for (const flag of FLAGS) attempt('cechPipeline', cloud(10, 2, 8), 2, 0.7, 2, 2, flag);
  for (const d of INTS) attempt('delaunayCechComplexFlat', cloud(6, 3, 9), d, 1, 2);
});

test('orderKDelaunayMosaicFlat and orderKDelaunayMosaicPipeline', () => {
  const inputs = [cloud(9, 3, 11), cloud(12, 3, 12), F(0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1), F(0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1),
    F(0, 0, 0, 1, 0, 0, 2, 0, 0, 3, 0, 0), F(), F(0, 0), F(0, 0, 0), F(0, NaN, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1), [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]];
  for (const pts of inputs) {
    for (const [k, r2, dim] of [[1, 0, 3], [2, 0, 3], [3, 0, 2], [2, 0.5, 3], [2, -1, 3], [2, Infinity, 3], [2, NaN, 3], [0, 0, 3], [-1, 0, 3],
      [2, 0, -1], [2, 0, 0], [2, 0, 40], [100, 0, 3], [2147483647, 0, 3]]) {
      attempt('orderKDelaunayMosaicFlat', pts, k, r2, dim);
      attempt('orderKDelaunayMosaicPipeline', pts, k, r2, dim, 2, true);
    }
    for (const coeff of FIELDS) attempt('orderKDelaunayMosaicPipeline', pts, 2, 0, 3, coeff, false);
  }
  for (const flag of FLAGS) attempt('orderKDelaunayMosaicPipeline', cloud(9, 3, 11), 2, 0, 3, 2, flag);
});

test('ripsTypeEllipsoid, ellipsoidalCech (flat and pipeline) and computeEllipsoidGeometry', () => {
  const inputs = [[cloud(10, 2, 21), 2], [cloud(12, 3, 22), 3], [F(0, 0, 1, 0, 2, 0, 3, 0), 2], [F(0, 0, 0, 0, 1, 1), 2], [F(), 2],
    [F(0, 0, 1), 2], [cloud(6, 4, 23), 4], [cloud(6, 2, 24), 1], [cloud(6, 2, 24), -1], [F(0, NaN, 1, 1, 2, 0), 2], [[0, 0, 1, 0, 0, 1, 1, 1], 2]];
  for (const [pts, d] of inputs) {
    for (const [k, ratio] of [[3, 2], [4, 1], [5, 0], [5, -1], [3, 1e8], [0, 2], [1, 2], [-1, 2], [100, 2], [3, NaN], [3, Infinity], [3, 0.5]]) {
      attempt('computeEllipsoidGeometry', pts, d, k, ratio);
      for (const [dim, cut] of [[2, 0], [1, 0.8], [3, -1], [-1, 0], [0, 0], [2, NaN], [2, Infinity], [40, 0]]) {
        attempt('ripsTypeEllipsoidComplexFlat', pts, d, k, ratio, dim, cut);
        attempt('ellipsoidalCechComplexFlat', pts, d, k, ratio, dim, cut);
        attempt('ripsTypeEllipsoidPipeline', pts, d, k, ratio, dim, cut, 2, true);
        attempt('ellipsoidalCechPipeline', pts, d, k, ratio, dim, cut, 2, true);
      }
    }
    for (const coeff of FIELDS) {
      attempt('ripsTypeEllipsoidPipeline', pts, d, 3, 2, 2, 0, coeff, false);
      attempt('ellipsoidalCechPipeline', pts, d, 3, 2, 2, 0, coeff, false);
    }
  }
  for (const flag of FLAGS) {
    attempt('ripsTypeEllipsoidPipeline', cloud(10, 2, 21), 2, 3, 2, 2, 0, 2, flag);
    attempt('ellipsoidalCechPipeline', cloud(10, 2, 21), 2, 3, 2, 2, 0, 2, flag);
  }
  for (const n of INTS) attempt('computeEllipsoidGeometry', cloud(8, 3, 25), n, 3, 2);
});

test('wingComplexFlat, wingPipeline and computeWingGeometry', () => {
  const ring = cloud(12, 2, 31);
  const normals = new Float64Array(ring.length);
  for (let i = 0; i < ring.length; i += 2) {
    const r = Math.hypot(ring[i], ring[i + 1]) || 1;
    normals[i] = ring[i] / r;
    normals[i + 1] = ring[i + 1] / r;
  }
  const inputs = [[ring, F(3)], [ring, F(2)], [ring, normals], [ring, F(1)], [ring, F(0)], [ring, F(-2)], [ring, F(2.5)], [ring, F(NaN)], [ring, F(100)],
    [ring, F(0, 0)], [ring, normals.subarray(0, 6)], [F(0, 0, 1, 0), F(0, 0, 1, 0)], [F(0, 0, 1, 0), F(0, 1, 0, 1)], [F(), F(3)], [F(0, 0), F(3)],
    [F(0, 0, 1), F(3)], [F(0, NaN, 1, 1, 2, 0), F(2)], [[0, 0, 1, 0, 0, 1, 1, 1], [2]]];
  for (const [pts, nk] of inputs) {
    for (const [q, theta] of [[0, Math.PI / 2], [0.5, 1], [1, 0.3], [-1, 1], [0.5, 0], [0.5, Math.PI], [0.5, 4], [NaN, 1], [0.5, NaN], [Infinity, 1]]) {
      attempt('computeWingGeometry', pts, q, theta, nk);
      for (const [dim, eps] of [[2, Infinity], [3, 0.5], [1, 1], [-1, Infinity], [0, Infinity], [2, 0], [2, -1], [2, NaN], [40, Infinity]]) {
        attempt('wingComplexFlat', pts, q, theta, nk, dim, eps);
        attempt('wingPipeline', pts, q, theta, nk, dim, eps, 2, true);
      }
    }
    for (const coeff of FIELDS) attempt('wingPipeline', pts, 0.5, 1, nk, 2, Infinity, coeff, false);
  }
  for (const flag of FLAGS) attempt('wingPipeline', ring, 0.5, 1, F(3), 2, Infinity, 2, flag);
});

test('boxFiltrationFlat and boxFiltrationPipeline', () => {
  const inputs = [[cloud(8, 2, 41), 2], [cloud(8, 3, 42), 3], [F(0, 0, 1, 0, 0, 1), 2], [F(0, 0, 0, 0), 2], [F(), 2], [F(0, 0, 1), 2],
    [cloud(4, 4, 43), 4], [cloud(4, 2, 43), 1], [cloud(4, 2, 43), -1], [F(0, NaN, 1, 1), 2], [F(0, Infinity, 1, 1), 2], [[0, 0, 1, 0, 0, 1], 2]];
  for (const [pts, d] of inputs) {
    for (const [step, alpha, steps, dim] of [[0.25, 0.5, 0, 2], [0.5, 1, 0, 3], [0.1, 0, 5, 2], [0.25, 0.5, -1, 2], [0.25, 0.5, 3, 1],
      [0, 0.5, 0, 2], [-0.1, 0.5, 0, 2], [NaN, 0.5, 0, 2], [Infinity, 0.5, 0, 2], [1e-10, 0.5, 0, 2], [2.5e-8, 0.5, 0, 2], [0.25, -0.5, 0, 2],
      [0.25, 1.5, 0, 2], [0.25, NaN, 0, 2], [0.25, 0.5, 0, -1], [0.25, 0.5, 0, 0], [0.25, 0.5, 0, 40], [0.25, 0.5, 2147483647, 2]]) {
      for (const extents of [false, true]) {
        attempt('boxFiltrationFlat', pts, d, step, alpha, steps, dim, extents);
        attempt('boxFiltrationPipeline', pts, d, step, alpha, steps, dim, extents, 2, true);
      }
    }
    for (const coeff of FIELDS) attempt('boxFiltrationPipeline', pts, d, 0.25, 0.5, 0, 2, false, coeff, false);
  }
  for (const flag of FLAGS) {
    attempt('boxFiltrationFlat', cloud(8, 2, 41), 2, 0.25, 0.5, 0, 2, flag);
    attempt('boxFiltrationPipeline', cloud(8, 2, 41), 2, 0.25, 0.5, 0, 2, flag, 2, true);
    attempt('boxFiltrationPipeline', cloud(8, 2, 41), 2, 0.25, 0.5, 0, 2, false, 2, flag);
  }
});

test('getPersistentPairs', () => {
  // A triangle listed as its 2-simplex only, a hollow square, repeats,
  // empty and long simplices, NaN, malformed offsets.
  const lists = [
    [I(0, 1, 2), U(0, 3), F(1)],
    [I(0, 1, 1, 2, 2, 3, 3, 0), U(0, 2, 4, 6, 8), F(1, 2, 3, 4)],
    [I(0, 1, 0, 1, 1, 0, 2), U(0, 2, 4, 7), F(2, 1, 3)],
    [I(0, 0, 0), U(0, 3), F(5)],
    [I(), U(0), F()],
    [I(), U(0, 0), F(1)],
    [I(0, 1, 2), U(0, 3), F(NaN)],
    [I(0, 1, 2), U(0, 3), F(-0)],
    [I(0, 1, 2, 3, 4), U(0, 2, 5), F(Infinity, -Infinity)],
    [Int32Array.from({ length: 25 }, (_, i) => i), U(0, 25), F(1)],
    [Int32Array.from({ length: 12 }, (_, i) => i), U(0, 12), F(1)],
    [I(-1, 5, 2147483647), U(0, 3), F(0.5)],
    [I(0, 1, 2), U(0, 3, 4), F(1)],
    [I(0, 1, 2), U(1, 3), F(1)],
    [I(0, 1, 2), U(0, 2), F(1)],
    [I(0, 1, 2), U(0, 3, 2), F(1, 2)],
    [I(0, 1, 2), U(), F()],
    [[0, 1, 2], [0, 3], [1]],
  ];
  for (const [v, o, f] of lists) {
    for (const coeff of FIELDS) attempt('getPersistentPairs', v, o, f, coeff);
  }
});

test('getPersistentPairs distinguishes a missing offset from an empty simplex and recovers', () => {
  const pairs = (v, o, f) => call(m => m.getPersistentPairs(v, o, f, 3));
  assert.throws(() => pairs(I(0), U(0), F(0)), {
    name: 'RangeError',
    message: 'getPersistentPairs: offsets must have one entry more than filtrations'
  });
  assert.deepEqual(pairs(I(), U(0,0), F(0)), {pairs:F(), simplexOffsets:U(0), vertices:I()});
  // The two vertices are born together. The edge at 2 kills the later
  // vertex, and the first one has no death simplex.
  assert.deepEqual(pairs(I(0,1,0,1), U(0,1,2,4), F(0,0,2)), {
    pairs:F(0,0,2,0,0,Infinity), simplexOffsets:U(0,1,3,4,4), vertices:I(1,0,1,0)
  });
});
