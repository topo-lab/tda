/**
 * Weighted alpha with one site far heavier than the cloud is wide: W from
 * 2^64 to 2^1022 among weight-0 sites on the cube's corners and the 4^3
 * lattice.
 *
 * Checks:
 *  H1  other simplices than at W = 2^64. From 2^64 on every exact sign is
 *      that of a W + b with a, b fixed, so the triangulation, and with it
 *      the set of alpha simplices, cannot change ............... sets
 *  H2  a value that is not the value of the input scaled by 2^-s
 *      (coordinates) and 4^-s (weights), times 4^s: power-of-two scaling
 *      is exact, so where both are finite they agree bit for bit .. values
 *  H3  a refusal exactly when a rescaled value overflows in the original units
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { alphaComplex, load } from '@topolab/tda';
import { heavyCases } from './fixtures/alpha_dcech/inputs.mjs';

await load();

function input(light, heavy, scale, k, s) {
  const c = 2 ** -s;
  const pts = [...light, heavy].flatMap((p) => p.map((x) => c * x));
  const weights = [...light.map(() => 0), scale * 2 ** (2 * (k - s))];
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
        const s = k + 10;
        const rescaled = complex(input(light, heavy, scale, k, s));
        const build = () => complex(input(light, heavy, scale, k, 0));
        if ([...rescaled.values()].some(v => !Number.isFinite(v * 2 ** s * 2 ** s))) {
          assert.throws(build, { name: 'RangeError', message: /squared radius overflows.*rescale the points/ });
          continue;
        }
        const got = build();
        assert.deepEqual([...got.keys()].sort(), [...base.keys()].sort(), `H1: k = ${k}`);
        assert.deepEqual([...rescaled.keys()].sort(), [...base.keys()].sort(), `H1: rescaled, k = ${k}`);
        for (const [simplex, v] of got) {
          const want = rescaled.get(simplex) * 2 ** s * 2 ** s;
          if (Number.isFinite(v) || Number.isFinite(want)) assert.equal(bits(v), bits(want), `H2: k = ${k}, simplex ${simplex}`);
        }
      }
    });
  }
}
