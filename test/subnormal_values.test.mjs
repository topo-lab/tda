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

test('no value is NaN on the inputs that were refused for NaN values until 2026-10-17', () => {
  // Coordinates near 1e154 (squared distances beyond the double range) and
  // one heavy weight (3.9 * 2^1022 on a unit cloud, 1e200 on one of extent
  // 1e-100, WASM_HONESTY's example): the power sphere's arithmetic
  // overflowed to NaN and every alpha entry point refused the input. The
  // values are now the nearest doubles of the exact ones (+-Infinity
  // beyond the range); F16 of alpha_oracle.test.mjs checks its own cases.
  let x = 0x2545f491;
  const unit = () => ((x = (x * 1103515245 + 12345) >>> 0) / 2 ** 32);
  for (const [scale, heavy] of [[1e154, 0], [3e153, 0], [1, 3.9 * 2 ** 1022], [1e-100, 1e200]]) {
    const n = 30;
    // With a heavy weight the triangulation's exact predicates need short
    // coordinates (it refuses fine bits below such a weight): an 1/8 grid.
    const coords = Float64Array.from({ length: 3 * n }, () => scale * (heavy ? Math.floor(64 * unit()) / 8 : unit()));
    const weights = Float64Array.from({ length: n }, (_, i) => (i === 0 ? heavy : 0));
    const cloudN = { coords, d: 3 };
    const cx = tda.alphaComplex(cloudN, { weights });
    assert.ok(cx.filtrations.length > 0);
    for (const v of cx.filtrations) assert.ok(!Number.isNaN(v), `scale ${scale}`);
    const p = tda.alphaPersistence(cloudN, { weights });
    for (const pairs of p.pairs) for (const v of pairs) assert.ok(!Number.isNaN(v), `scale ${scale}: pairs`);
    if (!heavy) {
      const k = tda.kFoldCoverComplex(cloudN, { k: 2 });
      for (const v of k.filtrations) assert.ok(!Number.isNaN(v), `scale ${scale}: k-fold`);
    }
  }
});
