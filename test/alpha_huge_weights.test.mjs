/**
 * Weighted alpha with one site far heavier than the cloud is wide: W from
 * 2^64 to 2^1022 among weight-0 sites on the cube's corners and the 4^3
 * lattice (the inputs on which the regular triangulation's exact lifted
 * test overflowed until its height cap of 2026-10-16; the Geogram stack's
 * `weights_far_above_the_extent_give_the_moderate_weight_triangulation`).
 *
 * FAILURE LIST, written before the check:
 *  H1  other simplices than at W = 2^64. From 2^64 on every exact sign is
 *      that of a W + b with a, b fixed, so the triangulation, and with it
 *      the set of alpha simplices, cannot change ............... sets
 *  H2  a value that is not the value of the input scaled by 2^-s
 *      (coordinates) and 4^-s (weights), times 4^s: power-of-two scaling
 *      is exact, so where both are finite they agree bit for bit .. values
 *  H3  a refusal anywhere but where the values overflow to NaN (from about
 *      W = 2^1020) ................................................ errors
 * (The build of 0cc7cf3e, before the height cap, fails H1 on four of the ten
 * inputs, from W = 2^996 on.)
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { alphaComplex, load } from '@topolab/tda-wasm';
import { heavyCases } from './fixtures/alpha_dcech/inputs.mjs';

await load();

function input(light, heavy, scale, k, s) {
  const c = 2 ** -s, w = 4 ** -s;
  const pts = [...light, heavy].flatMap((p) => p.map((x) => c * x));
  const weights = [...light.map(() => 0), w * scale * 2 ** (2 * k)];
  return { points: { coords: Float64Array.from(pts), d: 3 }, weights };
}

/** simplex (vertex list) -> value. */
function complex(x) {
  const cx = alphaComplex(x.points, { weights: x.weights });
  const out = new Map();
  for (let i = 0; i + 1 < cx.offsets.length; i++) {
    out.set(Array.from(cx.vertices.slice(cx.offsets[i], cx.offsets[i + 1])).join(','), cx.filtrations[i]);
  }
  return out;
}

const bits = (v) => Buffer.from(Float64Array.of(v).buffer).toString('hex');

for (const [ci, [light, heavy]] of heavyCases().entries()) {
  for (const scale of [1, 3.9]) {
    test(`heavy site ${ci}, W = ${scale} * 4^k for k = 32 .. 511`, () => {
      const base = complex(input(light, heavy, scale, 32, 0));
      for (const k of [100, 255, 256, 300, 400, 480, 490, 494, 495, 496, 497, 498, 499, 500, 505, 508, 509, 510, 511]) {
        let got;
        try {
          got = complex(input(light, heavy, scale, k, 0));
        } catch (e) {
          assert.ok(k >= 509 && /filtration value\(s\) are NaN/.test(e.message), `H3: k = ${k}: ${e.message}`);
          continue;
        }
        assert.deepEqual([...got.keys()].sort(), [...base.keys()].sort(), `H1: k = ${k}`);
        const s = k - 32;
        const rescaled = complex(input(light, heavy, scale, k, s));
        assert.deepEqual([...rescaled.keys()].sort(), [...base.keys()].sort(), `H1: rescaled, k = ${k}`);
        for (const [simplex, v] of got) {
          const want = rescaled.get(simplex) * 4 ** s;
          if (Number.isFinite(v) || Number.isFinite(want)) assert.equal(bits(v), bits(want), `H2: k = ${k}, simplex ${simplex}`);
        }
      }
    });
  }
}
