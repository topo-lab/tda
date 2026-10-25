/**
 * A result object is built in JavaScript by the module, key by key
 * (Reflect.set on a fresh plain object). A setter that a page put on
 * Object.prototype runs during that call and may call the package again:
 * the nested call and the outer one must both complete, with the results
 * of calls made without the setter, and the module must stay loaded.
 *
 * FAILURE LIST, written before the fix (external review of
 * perf/bindgen-compute-gap, 2026-10-16):
 *  K1 the module's cache of key strings stays mutably borrowed while a key
 *     is set, so the nested call's borrow panics (RuntimeError: unreachable)
 *     and call() unloads the module
 *  K2 the same through a builder's extra keys (the k-fold cover's
 *     `mosaicVertices`), which are set on the complex's object afterwards
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as tda from '@topolab/tda-wasm';
import { module } from '../dist/load.js';

const square = () => tda.pointCloud([[0, 0], [1, 0], [1, 1], [0, 1]]);
/** 20 points in 3D in general position (a fixed LCG, as the benchmarks). */
function cloud() {
  const coords = new Float64Array(60);
  let s = 5;
  for (let i = 0; i < coords.length; i++) {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    coords[i] = -1 + (2 * s) / 4294967296;
  }
  return { coords, d: 3 };
}

/**
 * Installs a one-shot setter for `key` on Object.prototype: it removes
 * itself, runs `nested()` (a call into the package), and stores the value
 * as an own data property, as an assignment without the setter would.
 * Returns what the nested call returned (or threw), once the outer call ran.
 */
function oneShotSetter(key, nested) {
  const box = {};
  Object.defineProperty(Object.prototype, key, {
    configurable: true,
    set(value) {
      delete Object.prototype[key];
      try {
        box.result = nested();
      } catch (e) {
        box.error = e;
      }
      Object.defineProperty(this, key, { value, writable: true, enumerable: true, configurable: true });
    },
  });
  return box;
}

test('K1: a setter on Object.prototype that calls the package again while a result is built', async () => {
  await tda.load();
  const instance = module();
  const opts = { maxEdgeLength: 1.5, maxSimplexDim: 2 };
  const wantOuter = tda.ripsComplex(square(), opts);
  const wantNested = tda.ripsComplex(tda.pointCloud([[0, 0], [2, 0]]), { maxEdgeLength: 3, maxSimplexDim: 1 });
  const box = oneShotSetter('vertices', () => tda.ripsComplex(tda.pointCloud([[0, 0], [2, 0]]), { maxEdgeLength: 3, maxSimplexDim: 1 }));
  let outer;
  try {
    outer = tda.ripsComplex(square(), opts);
  } finally {
    delete Object.prototype.vertices;
  }
  assert.equal(box.error, undefined, String(box.error));
  assert.deepEqual(box.result, wantNested);
  assert.deepEqual(outer, wantOuter);
  assert.equal(tda.isLoaded(), true);
  assert.equal(module(), instance, 'the module was not reloaded');
  assert.deepEqual(tda.ripsComplex(square(), opts), wantOuter);
});

test('K2: the same through a builder\'s extra keys', async () => {
  await tda.load();
  const instance = module();
  const want = tda.kFoldCoverComplex(cloud(), { k: 2 });
  const wantNested = tda.ripsComplex(square(), { maxEdgeLength: 1.5, maxSimplexDim: 2 });
  assert.ok('mosaicVertices' in want, 'the k-fold cover returns mosaicVertices');
  const box = oneShotSetter('mosaicVertices', () => tda.ripsComplex(square(), { maxEdgeLength: 1.5, maxSimplexDim: 2 }));
  let outer;
  try {
    outer = tda.kFoldCoverComplex(cloud(), { k: 2 });
  } finally {
    delete Object.prototype.mosaicVertices;
  }
  assert.equal(box.error, undefined, String(box.error));
  assert.deepEqual(box.result, wantNested);
  assert.deepEqual(outer, want);
  assert.equal(module(), instance, 'the module was not reloaded');
});
