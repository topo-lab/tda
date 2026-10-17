/**
 * Filtration values below the normal range, end to end
 * (research/rust-port-2026-10/33-filtration-accuracy.md).
 *
 * Outside the normal range the accuracy contract of the alpha and k-fold
 * values is the nearest double. Codex's review of c757fd1a found a k-fold
 * edge whose squared radius, (1/2 + 2^-56) 2^-1074, came out as 0: the
 * builder rounded it in the cloud's scaled units (to a tie, 2^-1075) and
 * then rounded again when scaling back. Its nearest double is 2^-1074,
 * Number.MIN_VALUE.
 */
import { test } from 'node:test';
import assert from 'node:assert';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const s = 2 ** -537;
const flat = [0, 0, 0, s, s, s * 2 ** -27, 0, 4 * s, 0, 0, 0, 4 * s];
const cloud = { coords: Float64Array.from(flat), d: 3 };

const valueOf = (cx, want) => {
  for (let i = 0; i + 1 < cx.offsets.length; i++) {
    const v = Array.from(cx.vertices.subarray(cx.offsets[i], cx.offsets[i + 1]));
    if (v.length === want.length && v.every((x, j) => x === want[j])) return cx.filtrations[i];
  }
  throw new Error(`no simplex ${want}`);
};

test('k-fold, k = 1: the edge [0, 1] of the four points is born at Number.MIN_VALUE', () => {
  const cx = tda.kFoldCoverComplex(cloud, { k: 1 });
  assert.deepStrictEqual(cx.mosaicVertices, [[0], [1], [2], [3]]);
  assert.strictEqual(valueOf(cx, [0, 1]), Number.MIN_VALUE);
});

test('alpha: the same edge is born at Number.MIN_VALUE', () => {
  const cx = tda.alphaComplex(cloud);
  assert.strictEqual(valueOf(cx, [0, 1]), Number.MIN_VALUE);
});

test('no value of either complex is NaN', () => {
  for (const cx of [tda.kFoldCoverComplex(cloud, { k: 1 }), tda.alphaComplex(cloud)]) {
    for (const v of cx.filtrations) assert.ok(!Number.isNaN(v));
  }
});
