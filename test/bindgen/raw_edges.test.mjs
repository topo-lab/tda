/**
 * Edge cases for the raw bindings, below the TypeScript checks: negative
 * integers, NaN and infinite numbers, empty and mis-shaped arrays, values
 * the engines refuse. The public API never passes most of these (src/check.ts
 * refuses them first), so the rest of the suite does not reach them.
 *
 * Run by scripts/test_wasm_bindgen.sh in the parity build (dist-parity/),
 * where every call goes to the Emscripten module and to the wasm-bindgen
 * shadow and the two outcomes are compared (rust/tda-wasm/js/parity-load.ts);
 * the comparison is what this file is for. On its own it only checks that
 * each call returns or throws a RangeError or an Error. Not part of npm test
 * (test/bindgen/ is not matched by test/*.test.mjs).
 */
import { test, before } from 'node:test';
import assert from 'node:assert/strict';
import { load, module } from '../../dist/load.js';

before(async () => { await load(); });

/** Calls m[name](...args); a throw must be a RangeError or an Error. */
function attempt(name, ...args) {
  const m = module();
  try {
    return m[name](...args);
  } catch (e) {
    // The Emscripten module throws a WebAssembly.Exception here (src/load.ts's
    // call() decodes it); the shadow throws the JS error itself.
    const ok = e instanceof Error || (WebAssembly.Exception && e instanceof WebAssembly.Exception);
    assert.ok(ok, `${name} threw ${e}`);
    return undefined;
  }
}

const F = (...v) => Float64Array.from(v);
const I = (...v) => Int32Array.from(v);
const U = (...v) => Uint32Array.from(v);
/** Flag arguments: booleans and the values whose JavaScript truthiness differs from ToInt32(x) != 0. */
const FLAGS = [true, false, 1, 0, 'x', '', '0', 0.5, -0.5, 2 ** 32, -0, NaN, {}, [], null, undefined];
const NUMBERS = [0, -0, 1, -1, 0.5, 2.5, 1e-7, 1e21, 1e300, -1e300, 4294967295, 4294967296, 2147483648, NaN, Infinity, -Infinity];
const square = F(0, 0, 1, 0, 0, 1, 1, 1);
const squareMatrix = F(0, 1, 1, Math.SQRT2, 1, 0, Math.SQRT2, 1, 1, Math.SQRT2, 0, 1, Math.SQRT2, 1, 1, 0);
const triangle = { v: I(0, 1, 2, 0, 1, 1, 2, 0, 2, 0, 1, 2), o: U(0, 1, 2, 3, 5, 7, 9, 12), f: F(0, 0, 0, 1, 1, 2, 3) };

test('version', () => {
  assert.equal(typeof attempt('version'), 'string');
});

test('ripsPersistenceFlat and the matrix form: integers, thresholds, shapes', () => {
  for (const [d, k, mod] of [[2, 1, 2], [-1, 1, 2], [2, -1, 2], [2, 1, -1], [-1, -1, -1], [0, 1, 2], [3, 1, 2], [2, 1, 4], [2, 1, 0],
    [2, 1, 1], [2, 2147483647, 2], [2, 1, 2147483647], [2, 1, 2147483648], [2.7, 1.9, 3.2]]) {
    attempt('ripsPersistenceFlat', square, d, k, Infinity, mod);
    attempt('ripsPersistenceFromDistanceMatrixFlat', squareMatrix, d === 2 ? 4 : d, k, Infinity, mod);
  }
  for (const t of NUMBERS) {
    attempt('ripsPersistenceFlat', square, 2, 1, t, 2);
    attempt('ripsPersistenceFromDistanceMatrixFlat', squareMatrix, 4, 1, t, 2);
  }
  attempt('ripsPersistenceFlat', F(), 2, 1, Infinity, 2);
  attempt('ripsPersistenceFlat', F(0, 0, 1), 2, 1, Infinity, 2);
  attempt('ripsPersistenceFlat', F(0, NaN, 1, 0), 2, 1, Infinity, 2);
  attempt('ripsPersistenceFlat', F(0, Infinity, 1, 0), 2, 1, Infinity, 2);
  attempt('ripsPersistenceFlat', [0, 0, 1, 0, 0, 1], 2, 1, Infinity, 2);
  attempt('ripsPersistenceFromDistanceMatrixFlat', F(0, 1, 1), 2, 1, Infinity, 2);
  attempt('ripsPersistenceFromDistanceMatrixFlat', F(0, -1, -1, 0), 2, 1, Infinity, 2);
  attempt('ripsPersistenceFromDistanceMatrixFlat', F(0, NaN, NaN, 0), 2, 1, Infinity, 2);
});

test('ripsComplexFlat and the matrix form', () => {
  for (const [d, k] of [[2, 2], [-1, 2], [2, -1], [-1, -1], [0, 2], [2, 0], [2, 40]]) {
    attempt('ripsComplexFlat', square, d, 1.5, k);
    attempt('ripsComplexFromMatrixFlat', squareMatrix, d === 2 ? 4 : d, 1.5, k);
  }
  for (const t of NUMBERS) {
    attempt('ripsComplexFlat', square, 2, t, 2);
    attempt('ripsComplexFromMatrixFlat', squareMatrix, 4, t, 2);
  }
  attempt('ripsComplexFlat', F(), 2, 1, 2);
  attempt('ripsComplexFlat', F(0, 0, 1), 2, 1, 2);
  attempt('ripsComplexFromMatrixFlat', F(), 0, 1, 2);
});

test('ripsRepresentativesFlat and the matrix form', () => {
  for (const [kind, dims] of [[0, 2], [1, 3], [2, 2], [-1, 2], [0, -1], [1, 0], [0, 4294967295]]) {
    for (const minp of [0, 0.1, -1, NaN, Infinity]) {
      attempt('ripsRepresentativesFlat', square, 2, 1, Infinity, 2, kind, dims, minp);
      attempt('ripsRepresentativesFromDistanceMatrixFlat', squareMatrix, 4, 1, Infinity, 3, kind, dims, minp);
    }
  }
  attempt('ripsRepresentativesFlat', square, -1, 1, Infinity, 2, 0, 2, 0);
  attempt('ripsRepresentativesFlat', square, 2, 1, Infinity, -1, 0, 2, 0);
  attempt('ripsRepresentativesFlat', square, 2, 1, NaN, 2, 0, 2, 0);
  attempt('ripsRepresentativesFromDistanceMatrixFlat', squareMatrix, -4, 1, Infinity, 2, 0, 2, 0);
});

test('cubicalComplexFlat', () => {
  attempt('cubicalComplexFlat', U(2, 2), F(1, 2, 3, 4));
  attempt('cubicalComplexFlat', U(3), F(1, 0, 2));
  attempt('cubicalComplexFlat', U(), F());
  attempt('cubicalComplexFlat', U(0), F());
  attempt('cubicalComplexFlat', U(2, 2), F(1, 2, 3));
  attempt('cubicalComplexFlat', U(2, 2), F(1, NaN, 3, 4));
  attempt('cubicalComplexFlat', U(2, 2), F(-0, 0, 0, -0));
  attempt('cubicalComplexFlat', new Uint32Array(17).fill(1), F(5));
  attempt('cubicalComplexFlat', U(2, 1, 2, 1), F(4, 3, 2, 1));
});

test('cubicalPersistenceFlat and cubicalVertexPersistenceFlat', () => {
  const grid = F(3, 1, 4, 1, 5, 9, 2, 6, 5);
  for (const coeff of [2, 3, 4, 0, 1, -1, 2147483647, 2147483648]) {
    attempt('cubicalPersistenceFlat', U(3, 3), grid, coeff);
    attempt('cubicalPersistenceFlat', U(3, 3, 1), grid, coeff);
    attempt('cubicalPersistenceFlat', U(9), grid, coeff);
    attempt('cubicalPersistenceFlat', U(3, 1, 3, 1), grid, coeff);
  }
  attempt('cubicalPersistenceFlat', U(), grid, 2);
  attempt('cubicalPersistenceFlat', U(9), F(), 2);
  attempt('cubicalPersistenceFlat', U(3, 0, 3, 1), grid, 2);
  attempt('cubicalPersistenceFlat', U(4, 1, 2, 1), grid, 2);
  attempt('cubicalPersistenceFlat', new Uint32Array(17).fill(1), F(5), 2);
  attempt('cubicalPersistenceFlat', U(3, 3), F(1, 2), 2);
  attempt('cubicalPersistenceFlat', U(2, 2, 2), F(1, 2), 2);
  attempt('cubicalPersistenceFlat', U(3, 3), F(3, 1, NaN, 1, 5, 9, 2, 6, 5), 2);
  attempt('cubicalPersistenceFlat', U(3, 3), F(3, 1, Infinity, 1, -Infinity, 9, 2, 6, 5), 2);
  attempt('cubicalPersistenceFlat', U(0, 3), F(), 2);
  for (const [w, h] of [[3, 3], [9, 1], [1, 9], [2, 4], [-1, 3], [0, 0], [4294967295, 1]]) {
    attempt('cubicalVertexPersistenceFlat', grid, w, h);
  }
  attempt('cubicalVertexPersistenceFlat', F(), 0, 0);
});

test('persistenceFlat and PreparedComplex', () => {
  for (const coeff of [2, 3, 4, 0, -1, 2147483647]) {
    attempt('persistenceFlat', triangle.v, triangle.o, triangle.f, coeff);
  }
  attempt('persistenceFlat', I(), U(0), F(), 2);
  attempt('persistenceFlat', I(), U(), F(), 2);
  attempt('persistenceFlat', I(), U(0), F(), 4);
  attempt('persistenceFlat', I(0, 1), U(0, 2), F(1), 2);
  attempt('persistenceFlat', I(0, 1, 0, 1), U(0, 1, 2, 4), F(0, 0, 1), 2);
  attempt('persistenceFlat', I(0, 1, 0, 1), U(0, 1, 2, 4), F(0, 2, 1), 2);
  attempt('persistenceFlat', I(0, 0), U(0, 1, 2), F(0, 0), 2);
  attempt('persistenceFlat', I(0, -1), U(0, 1, 2), F(0, 0), 2);
  attempt('persistenceFlat', I(0, 1, 0, 1), U(0, 1, 2, 4), F(0, 0, NaN), 2);
  attempt('persistenceFlat', [0, 1, 0, 1], [0, 1, 2, 4], [0, 0, 1], 2);
  const P = module().PreparedComplex;
  const before = P.liveCount();
  for (const [v, o, f] of [[triangle.v, triangle.o, triangle.f], [I(), U(0), F()], [I(0, 1), U(0, 2), F(1)], [I(0, 1, 0, 1), U(0, 1, 2, 4), F(0, 2, 1)]]) {
    let p;
    try {
      p = new P(v, o, f);
    } catch (e) {
      assert.ok(e instanceof Error || e instanceof WebAssembly.Exception);
      continue;
    }
    for (const coeff of [2, 3, 4, -1]) {
      try {
        p.persistence(coeff);
      } catch (e) {
        assert.ok(e instanceof Error || e instanceof WebAssembly.Exception);
      }
    }
    p.delete();
  }
  assert.equal(P.liveCount(), before);
});

test('zigzagPersistenceFlat', () => {
  // insert vertices 0, 1, edge 2 = {0, 1}, remove the edge, remove vertex 1
  const ok = F(0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 2, 1, 2, 2, 0, 1, 1, 2, 0, 3, 0, 1, 1, 0, 4, 0);
  // The record is valid, so the flag is read (JavaScript truthiness, as Embind's bool).
  assert.ok(attempt('zigzagPersistenceFlat', ok, true)?.values instanceof Float64Array);
  for (const withValues of FLAGS) attempt('zigzagPersistenceFlat', ok, withValues);
  attempt('zigzagPersistenceFlat', F(), true);
  attempt('zigzagPersistenceFlat', F(0, 0, 0, NaN, 0), true);
  attempt('zigzagPersistenceFlat', F(0, 0, 0, 1, 0, 0, 1, 0, 0, 0), true);
  attempt('zigzagPersistenceFlat', F(1, 0, 0, 0, 0), true);
  attempt('zigzagPersistenceFlat', F(0, 0, 1, 0, 1, 5), false);
  attempt('zigzagPersistenceFlat', F(7, 0, 0, 0, 0), false);
  attempt('zigzagPersistenceFlat', F(0, 0, 0, 2, 0, 0, 1, 0, 1, 0), true);
  attempt('zigzagPersistenceFlat', [0, 0, 0, 0, 0], true);
});

test('volumeOptimalCyclesFlat', () => {
  const { v, o, f } = triangle;
  for (const [ambient, single, b, d, minp] of [[2, false, 0, 0, 0], [2, true, 2, 3, 0], [2, false, 0, 0, 1], [2, true, 5, 6, 0],
    [2, true, 3, 2, 0], [0, false, 0, 0, 0], [-1, false, 0, 0, 0], [1, false, 0, 0, 0], [5, false, 0, 0, 0], [2, true, NaN, NaN, 0],
    [2, false, 0, 0, NaN], [2, false, 0, 0, -Infinity], [2, 1, 2, 3, 0]]) {
    attempt('volumeOptimalCyclesFlat', v, o, f, ambient, single, b, d, minp);
  }
  // min_persistence 1: the list is empty, the single cycle (2, 3) is not, so the readings differ.
  for (const single of FLAGS) attempt('volumeOptimalCyclesFlat', v, o, f, 2, single, 2, 3, 1);
  attempt('volumeOptimalCyclesFlat', I(0, 1), U(0, 1), F(0, 0), 2, false, 0, 0, 0);
  attempt('volumeOptimalCyclesFlat', I(0, 1, 2), U(0, 3), F(1), 2, false, 0, 0, 0);
  attempt('volumeOptimalCyclesFlat', I(), U(0), F(), 2, true, 3, 2, 0);
  attempt('volumeOptimalCyclesFlat', I(), U(0), F(), 2, false, 0, 0, 0);
});

test('diagramBottleneckFlat and diagramWassersteinFlat', () => {
  const D = F(0, 1, 0.5, 2, 1, Infinity);
  const E = F(0, 1.25, 0.25, Infinity);
  const shapes = [[D, E], [F(), F()], [D, F()], [F(0), E], [F(0, NaN), E], [F(1, 0), E], [F(0, -Infinity), E], [F(Infinity, Infinity), E],
    [F(0, 1, 2, 3), F(0, 1, 2, 3)], [F(-0, 0), F(0, -0)], [F(1e300, 1e301), F(-1e300, 1e300)], [[0, 1], [0, 2]]];
  for (const [a, b] of shapes) {
    attempt('diagramBottleneckFlat', a, b);
    attempt('diagramWassersteinFlat', a, b, 2, 2);
  }
  for (const order of NUMBERS) attempt('diagramWassersteinFlat', D, E, order, 2);
  for (const p of NUMBERS) attempt('diagramWassersteinFlat', D, E, 1, p);
  for (const [order, p] of [[1, 1], [3, Infinity], [1.5, 0.75], [2, 3], [0.5, 1]]) {
    attempt('diagramWassersteinFlat', F(0, 1, 0.3, 0.9, 0.1, 0.7), F(0.05, 1.1, 0.2, 0.5), order, p);
  }
});

test('representations: landscape, image, Betti', () => {
  const pairs = F(0, 4, 1, 3, 2, Infinity);
  const grid = F(0, 1, 2, 3, 4);
  for (const [first, last] of [[1, 2], [0, 2], [1, 1], [2, 1], [-1, 2], [1, -1], [1, 4294967295], [1, 2147483647]]) {
    attempt('persistenceLandscapeFlat', pairs, first, last, grid);
  }
  attempt('persistenceLandscapeFlat', F(0, 4, 1), 1, 1, grid);
  attempt('persistenceLandscapeFlat', pairs, 1, 1, F());
  attempt('persistenceLandscapeFlat', pairs, 1, 1, F(NaN, Infinity, -Infinity, -0));
  attempt('persistenceLandscapeFlat', F(NaN, 1), 1, 1, grid);
  for (const [rows, cols] of [[2, 3], [0, 3], [-1, 3], [3, -1], [1, 1], [100000, 100000]]) {
    attempt('persistenceImageFlat', pairs, rows, cols, true, 0, 0, 0, 0, 0.5, 1);
  }
  // auto_bounds: with explicit bounds [0, 4] x [0, 4] the two readings differ.
  for (const auto of FLAGS) attempt('persistenceImageFlat', F(0, 4, 1, 3), 3, 3, auto, 0, 4, 0, 4, 0.5, 1);
  for (const sigma of [0.5, 0, -1, NaN, Infinity, 1e-300, 1e300]) attempt('persistenceImageFlat', pairs, 4, 4, true, 0, 0, 0, 0, sigma, 1);
  for (const wp of [1, 0, -1, 0.5, 2.5, NaN, Infinity]) attempt('persistenceImageFlat', pairs, 4, 4, true, 0, 0, 0, 0, 0.5, wp);
  for (const b of [[0, 4, 0, 4], [4, 0, 0, 4], [0, 0, 0, 0], [NaN, 1, 0, 1], [-Infinity, 1, 0, 1]]) {
    attempt('persistenceImageFlat', pairs, 3, 3, false, ...b, 0.5, 1);
  }
  attempt('persistenceImageFlat', F(), 3, 3, true, 0, 0, 0, 0, 0.5, 1);
  attempt('persistenceImageFlat', F(1, 1), 3, 3, true, 0, 0, 0, 0, 0.5, 1);
  attempt('persistenceImageFlat', F(0, 1, 2), 3, 3, true, 0, 0, 0, 0, 0.5, 1);
  attempt('persistenceImageFlat', F(0, NaN), 3, 3, true, 0, 0, 0, 0, 0.5, 1);
  // A wide spread of pixel values: exp() and pow() of many arguments.
  const many = new Float64Array(200);
  for (let i = 0; i < 100; i++) { many[2 * i] = (i * 0.37) % 5; many[2 * i + 1] = many[2 * i] + 0.01 + ((i * 0.53) % 3); }
  for (const [sigma, wp] of [[0.1, 1], [0.3, 0.5], [0.05, 2], [1, 1.7], [0.02, 1]]) attempt('persistenceImageFlat', many, 40, 40, true, 0, 0, 0, 0, sigma, wp);
  const packed = F(2, 4, 2, 0, 4, 1, 3, 2, Infinity);
  for (const g of [grid, F(), F(Infinity, -Infinity, -0), F(NaN)]) attempt('bettiCurveFlat', packed, g);
  for (const bad of [F(), F(1), F(1.5, 0), F(1, 2.5, 0, 1), F(1, 4, 0, 1), F(-1), F(0)]) {
    attempt('bettiCurveFlat', bad, grid);
    attempt('bettiNumbersFlat', bad, 1);
  }
  for (const t of NUMBERS) attempt('bettiNumbersFlat', packed, t);
});

test('longPairsFlat', () => {
  const flat = F(0, 0, 1, 0, 0.5, 0.5, 1, 1, Infinity, 1, 2, 2.0000001, 0, NaN, 1);
  for (const m of NUMBERS) attempt('longPairsFlat', flat, m);
  attempt('longPairsFlat', F(), 0);
  attempt('longPairsFlat', F(0, 1), 0);
});

test('mapperFlat', () => {
  const pts = F(0, 1, 2, 3, 4, 5);
  const lens = F(0, 1, 2, 3, 4, 5);
  for (const intervals of [1, 2, 3, 0, 0.5, -1, 2.5, 4294967295, 4294967296, 1e10, 1e300, NaN, Infinity, -Infinity]) {
    attempt('mapperFlat', pts, 1, lens, intervals, 0.2, 1.5);
  }
  for (const d of [1, 2, 3, 0, -1, 6, 7]) attempt('mapperFlat', pts, d, lens, 2, 0.2, 1.5);
  for (const overlap of [0, 0.5, 0.99, 1, -0.1, NaN, Infinity]) attempt('mapperFlat', pts, 1, lens, 3, overlap, 1.5);
  for (const eps of [0, 1, -1, NaN, Infinity, 1e-300]) attempt('mapperFlat', pts, 1, lens, 3, 0.25, eps);
  attempt('mapperFlat', pts, 1, F(0, 1), 2, 0.2, 1.5);
  attempt('mapperFlat', pts, 1, F(2, 2, 2, 2, 2, 2), 2, 0.2, 1.5);
  attempt('mapperFlat', pts, 1, F(0, 1, NaN, 3, 4, 5), 2, 0.2, 1.5);
  attempt('mapperFlat', F(), 1, F(), 2, 0.2, 1.5);
  attempt('mapperFlat', F(0, 0, 1, 0, 0, 1, 5, 5), 2, F(0, 1, 1, 10), 2, 0.5, 1.2);
});

test('cechComplexFlat, cechPipeline (dimension 4 and up) and euclideanWitnessComplexFlat', () => {
  // A 4-simplex's vertices in R^4 and R^5, and a few planar points.
  const simplex4 = F(0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1);
  const simplex5 = F(0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 1);
  const plane = F(0, 0, 1, 0, 0, 1, 1, 1, 0.5, 0.4);
  for (const [pts, d] of [[simplex4, 4], [simplex5, 5], [plane, 2], [simplex4, 0], [simplex4, -1], [simplex4, 3], [F(), 4], [F(0, 0, 0, 0), 4],
    [F(0, 0, 0, NaN, 1, 1, 1, 1), 4], [simplex4, 7]]) {
    for (const [r, k] of [[1, 2], [0.75, 3], [Infinity, 4], [0, 1], [-1, 2], [NaN, 2], [1, -1], [1, 0], [1, 40]]) {
      attempt('cechComplexFlat', pts, d, r, k);
      for (const [coeff, withSimplices] of [[2, true], [3, false], [4, false], [-1, true], [2, 'x'], [2, 0.5], [2, {}], [2, '']]) {
        attempt('cechPipeline', pts, d, r, k, coeff, withSimplices);
      }
    }
  }
  for (const [pts, d] of [[plane, 2], [simplex4, 4], [plane, 0], [plane, -1], [F(), 2], [F(0, 0, 1), 2], [F(0, NaN, 1, 1), 2]]) {
    for (const [landmarks, a2, k] of [[3, 1, 2], [5, 0.5, 2], [100, 1, 3], [0, 1, 2], [-1, 1, 2], [1, 1, 2], [3, 0, 2], [3, -1, 2],
      [3, NaN, 2], [3, Infinity, 2], [3, 1, -1], [3, 1, 0], [2147483647, 1, 2]]) {
      attempt('euclideanWitnessComplexFlat', pts, d, landmarks, a2, k);
    }
  }
});

test('coupledAlphaComplex2DFlat', () => {
  const pts = F(0, 0, 1, 0, 0, 1, 1, 1, 0.5, 0.5, 2, 0.3);
  const colors = F(0, 1, 0, 1, 0, 1);
  for (const [r2, k] of [[Infinity, 2], [0.3, 2], [1, 3], [0, 1], [-1, 2], [NaN, 2], [1, -1], [1, 0], [1, 4], [1, 40]]) {
    attempt('coupledAlphaComplex2DFlat', pts, colors, r2, k);
  }
  attempt('coupledAlphaComplex2DFlat', pts, F(0, 1, 2, 1, 0, 1), Infinity, 2);
  attempt('coupledAlphaComplex2DFlat', pts, F(0, 1, 0.5, 1, 0, 1), Infinity, 2);
  attempt('coupledAlphaComplex2DFlat', pts, F(0, 1, 0), Infinity, 2);
  attempt('coupledAlphaComplex2DFlat', F(0, 0, 1), F(0, 1), Infinity, 2);
  attempt('coupledAlphaComplex2DFlat', F(), F(), Infinity, 2);
  attempt('coupledAlphaComplex2DFlat', F(0, 0, 0, 0, 1, 1), F(0, 1, 0), Infinity, 2);
  attempt('coupledAlphaComplex2DFlat', F(0, NaN, 1, 1), F(0, 1), Infinity, 2);
  attempt('coupledAlphaComplex2DFlat', F(0, 0, 1e300, 0, 0, 1e300), F(0, 1, 0), Infinity, 2);
  attempt('coupledAlphaComplex2DFlat', F(0, 0, 1, 0, 2, 0, 3, 0), F(0, 1, 0, 1), Infinity, 2);
});
