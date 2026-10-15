/**
 * Mapper M1: the one-dimensional cubical cover and its pull-back.
 *
 * Since 2026-10-15 the cover, the pull-back and the lens range are computed
 * inside the Rust core's one Mapper call (rust/tda-core/src/mapper); these
 * tests observe them through the public `mapper` (helpers in
 * test/fixtures/mapper_rust/stages.mjs).
 *
 * The endpoint rule under test (docs/MAPPER_INSTRUMENT.md):
 *
 *   ℓ = L / (1 + (N − 1)(1 − g)),  s = ℓ (1 − g),
 *   lo_i = min + i·s,  hi_i = lo_{i+1} + g·ℓ,  hi_{N−1} = max.
 *
 * Nothing here uses another Mapper implementation as an oracle; the rule and
 * hand-built values are the oracle.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { load } from '@topolab/tda-wasm';
import { mapper } from '@topolab/tda-wasm/mapper';
import { buildIntervalCover, pullBack, lensRange } from './fixtures/mapper_rust/stages.mjs';

await load();

const REL = 1e-12;
/** |a − b| within REL of `scale` (default: the magnitudes themselves, floor 1). */
const close = (a, b, msg, scale = Math.max(Math.abs(a), Math.abs(b), 1)) => {
  assert.ok(Math.abs(a - b) <= REL * scale, `${msg}: ${a} vs ${b}`);
};

// Deterministic PRNG (mulberry32) for the sampling test.
const mulberry32 = (a) => () => {
  a |= 0; a = (a + 0x6D2B79F5) | 0;
  let t = Math.imul(a ^ (a >>> 15), 1 | a);
  t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
};

test('cover - hand-computed endpoints for N=4, g=0.25 on [0, 10]', () => {
  // L = 10, ℓ = 10 / (1 + 3·0.75) = 10 / 3.25, s = 0.75 ℓ.
  const ell = 10 / 3.25;
  const s = 0.75 * ell;
  const cover = buildIntervalCover(0, 10, 4, 0.25);
  assert.strictEqual(cover.sets.length, 4);
  const expected = [
    [0, ell],
    [s, s + ell],
    [2 * s, 2 * s + ell],
    [3 * s, 10],
  ];
  for (let i = 0; i < 4; i++) {
    assert.strictEqual(cover.sets[i].id, i);
    assert.strictEqual(cover.sets[i].bounds.length, 1, 'one axis');
    close(cover.sets[i].bounds[0][0], expected[i][0], `lo_${i}`);
    close(cover.sets[i].bounds[0][1], expected[i][1], `hi_${i}`);
  }
  // The first and last endpoints are the range exactly, not approximately.
  assert.strictEqual(cover.sets[0].bounds[0][0], 0);
  assert.strictEqual(cover.sets[3].bounds[0][1], 10);
});

test('cover - union is the whole range and consecutive overlaps are g·ℓ, over a parameter sweep', () => {
  const ranges = [[0, 1], [-1, 1], [0.1, 0.7], [-3.25, 12.5], [1e-3, 1e-3 + 1e-9], [-1e6, 1e6]];
  const Ns = [1, 2, 3, 5, 8, 13, 50];
  const gs = [0, 0.1, 0.25, 0.3, 0.5, 0.75, 0.999];
  let cases = 0;
  for (const [min, max] of ranges) {
    for (const N of Ns) {
      for (const g of gs) {
        const cover = buildIntervalCover(min, max, N, g);
        const L = max - min;
        const ell = L / (1 + (N - 1) * (1 - g));
        assert.strictEqual(cover.sets.length, N);
        // Exact endpoints of the union: no off-by-one in the last interval.
        assert.strictEqual(cover.sets[0].bounds[0][0], min, `lo_0 == min (N=${N}, g=${g})`);
        assert.strictEqual(cover.sets[N - 1].bounds[0][1], max, `hi_{N-1} == max (N=${N}, g=${g})`);
        for (let i = 0; i < N; i++) {
          const [lo, hi] = cover.sets[i].bounds[0];
          assert.ok(lo >= min && hi <= max, 'interval inside the range');
          assert.ok(hi > lo, 'interval has positive length');
          // Endpoints are sums of magnitude up to |min| + L, so that is the
          // scale rounding acts on; lengths and overlaps are differences of
          // such endpoints.
          const scale = Math.abs(min) + L;
          close(hi - lo, ell, `length of interval ${i} (N=${N}, g=${g})`, scale);
          if (i + 1 < N) {
            const nextLo = cover.sets[i + 1].bounds[0][0];
            assert.ok(nextLo > lo, 'intervals are ordered');
            // No gap: the next interval starts at or before this one ends.
            assert.ok(nextLo <= hi, `gap between ${i} and ${i + 1} (N=${N}, g=${g})`);
            // Overlap length is the requested fraction of the interval length.
            close(hi - nextLo, g * ell, `overlap ${i}/${i + 1} (N=${N}, g=${g})`, scale);
          }
        }
        cases++;
      }
    }
  }
  assert.strictEqual(cases, ranges.length * Ns.length * gs.length);
});

test('cover - g = 0 gives intervals that meet at shared endpoints, and the shared value is in both', () => {
  const cover = buildIntervalCover(0.1, 0.7, 7, 0);
  for (let i = 0; i + 1 < 7; i++) {
    const hi = cover.sets[i].bounds[0][1];
    const nextLo = cover.sets[i + 1].bounds[0][0];
    assert.strictEqual(hi, nextLo, `intervals ${i} and ${i + 1} share an endpoint exactly`);
    // A lens value at the shared endpoint belongs to both closed intervals.
    const members = pullBack([hi], 0.1, 0.7, 7, 0);
    assert.deepStrictEqual(members[i], [0]);
    assert.deepStrictEqual(members[i + 1], [0]);
    for (let j = 0; j < 7; j++) {
      if (j !== i && j !== i + 1) assert.deepStrictEqual(members[j], []);
    }
  }
});

test('cover - N = 1 is the whole range regardless of g', () => {
  for (const g of [0, 0.3, 0.9]) {
    const cover = buildIntervalCover(-2, 3, 1, g);
    assert.deepStrictEqual(cover.sets, [{ id: 0, bounds: [[-2, 3]] }]);
  }
});

test('pull-back - every sampled value is in at least one interval, and in two exactly when it sits in an overlap', () => {
  const rnd = mulberry32(2024);
  const cover = buildIntervalCover(-1, 1, 9, 0.3);
  const n = 10000;
  const values = new Float64Array(n);
  for (let i = 0; i < n; i++) values[i] = -1 + 2 * rnd();
  values[0] = -1; values[1] = 1; // the range endpoints themselves
  const members = pullBack(values, -1, 1, 9, 0.3);
  const count = new Int32Array(n);
  for (let i = 0; i < 9; i++) {
    let prev = -1;
    for (const p of members[i]) {
      assert.ok(p > prev, 'pull-back lists indices ascending');
      prev = p;
      count[p]++;
    }
  }
  const bounds = cover.sets.map((s) => s.bounds[0]);
  for (let p = 0; p < n; p++) {
    assert.ok(count[p] >= 1, `value ${values[p]} is in no interval`);
    // With g = 0.3 < 0.5 only consecutive intervals overlap, so a value is
    // in two intervals exactly when it lies in some [lo_{i+1}, hi_i].
    let inOverlap = false;
    for (let i = 0; i + 1 < 9; i++) {
      if (values[p] >= bounds[i + 1][0] && values[p] <= bounds[i][1]) inOverlap = true;
    }
    assert.strictEqual(count[p], inOverlap ? 2 : 1, `value ${values[p]} membership count`);
  }
});

test('pull-back - a point in an overlap is listed under both intervals', () => {
  // N = 2, g = 0.5 on [0, 2]: ℓ = 2 / 1.5, s = ℓ / 2 = 2/3.
  // Intervals [0, 4/3] and [2/3, 2]; the value 1 is in both, 0.5 and 1.5 in one each.
  const members = pullBack([0.5, 1, 1.5], 0, 2, 2, 0.5);
  assert.deepStrictEqual(members, [[0, 1], [1, 2]]);
});

test('lensRange - min and max of the values; a constant lens has no cover', () => {
  assert.deepStrictEqual(lensRange([3, -1, 2.5]), { min: -1, max: 3 });
  assert.throws(() => lensRange(new Float64Array([0.25, 0.25])), {
    name: 'RangeError',
    message: 'filter: the lens values are all equal (0.25); Mapper needs a lens with a range to cover',
  });
});

test('cover - argument validation', () => {
  const range = (message) => ({ name: 'RangeError', message });
  const type = (message) => ({ name: 'TypeError', message });
  // A range of length zero is a constant lens (the range is always finite: the lens values are).
  assert.throws(() => buildIntervalCover(0, 0, 3, 0.2), range(/^filter: the lens values are all equal \(0\); Mapper needs a lens with a range to cover$/));
  assert.throws(() => buildIntervalCover(0, 1, 0, 0.2), range(/^cover\.intervals must be a positive integer, got 0$/));
  assert.throws(() => buildIntervalCover(0, 1, 2.5, 0.2), range(/^cover\.intervals must be a positive integer, got 2\.5$/));
  assert.throws(() => buildIntervalCover(0, 1, '3', 0.2), type(/^cover\.intervals must be a number, got string$/));
  assert.throws(() => buildIntervalCover(0, 1, 3, 1), range(/^cover\.overlap must lie in \[0, 1\), got 1$/));
  assert.throws(() => buildIntervalCover(0, 1, 3, -0.1), range(/^cover\.overlap must lie in \[0, 1\), got -0\.1$/));
  assert.throws(() => buildIntervalCover(0, 1, 3, NaN), range(/^cover\.overlap must lie in \[0, 1\), got NaN$/));
  assert.throws(() => buildIntervalCover(0, 1, 3, undefined), type(/^cover\.overlap must be a number, got undefined$/));
  // No cover fits in memory above 2^32 - 1 intervals (the TypeScript failed allocating its arrays).
  assert.throws(() => mapper({ coords: new Float64Array(2), d: 1 }, {
    filter: { method: 'user', values: [0, 1] }, cover: { intervals: 2 ** 32, overlap: 0 }, cluster: { method: 'threshold_components', epsilon: 1 },
  }), { name: 'Error', message: /^input too large: mapper: a cover of 4294967296/ });
});
