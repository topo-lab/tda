/**
 * Unit tests of the interval approximation figure's data and helpers
 * (src/tda-docs/examples/ladder-approximation-example.ts). Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DEFAULT_DIM,
  DEFAULT_KEEP_STEP,
  DEFAULT_N,
  KEEP_STEPS,
  LA_POINTS,
  LENGTH_FIRST,
  LENGTH_LAST,
  N_MAX,
  N_MIN,
  clampPick,
  courseOf,
  edgeLengths,
  intervalCount,
  keepEvery,
  nextPick,
  reaches,
  vertexText,
} from "../../src/tda-docs/examples/ladder-approximation-example.ts";

test("sixteen distinct 3-decimal points near the unit circle, in angular order", () => {
  assert.equal(LA_POINTS.length, 16);
  let last = -Infinity;
  for (const [x, y] of LA_POINTS) {
    assert.equal(Math.round(x * 1000) / 1000, x);
    assert.equal(Math.round(y * 1000) / 1000, y);
    const r = Math.hypot(x, y);
    assert.ok(r > 0.91 && r < 1.09, `radius ${r}`);
    const a = Math.atan2(y, x) < -1e-9 ? Math.atan2(y, x) + 2 * Math.PI : Math.atan2(y, x);
    assert.ok(a > last);
    last = a;
  }
  assert.equal(new Set(LA_POINTS.map((p) => p.join())).size, 16);
});

test("edgeLengths: n strictly increasing lengths from the first to the last, 2 decimals", () => {
  for (let n = N_MIN; n <= N_MAX; n++) {
    const ls = edgeLengths(n);
    assert.equal(ls.length, n);
    assert.equal(ls[0], LENGTH_FIRST);
    assert.equal(ls[n - 1], LENGTH_LAST);
    for (let i = 1; i < n; i++) assert.ok(ls[i]! > ls[i - 1]!);
    for (const l of ls) assert.equal(Math.round(l * 100) / 100, l);
  }
  assert.deepEqual(edgeLengths(5), [0.3, 0.7, 1.1, 1.5, 1.9]);
});

test("keepEvery keeps the multiples of the step; defaults are in range", () => {
  assert.deepEqual(
    KEEP_STEPS.map((k) => keepEvery(k).filter(Boolean).length),
    [8, 6, 4],
  );
  assert.equal(keepEvery(3)[15], true);
  assert.equal(keepEvery(3)[14], false);
  assert.ok(DEFAULT_N >= N_MIN && DEFAULT_N <= N_MAX);
  assert.ok((KEEP_STEPS as readonly number[]).includes(DEFAULT_KEEP_STEP));
  assert.ok([0, 1].includes(DEFAULT_DIM));
});

test("reaches follows the arrows of CL(n): right and up", () => {
  assert.ok(reaches([1, 1], [3, 2]));
  assert.ok(reaches([2, 1], [2, 1]));
  assert.ok(!reaches([3, 1], [2, 2]));
  assert.ok(!reaches([1, 2], [3, 1]));
});

test("courseOf, nextPick and clampPick build the reader's course", () => {
  assert.deepEqual(courseOf([2, 1], [2, 1]), [[2, 1]]);
  assert.deepEqual(courseOf([2, 1], [4, 2]), [
    [2, 1],
    [4, 2],
  ]);
  // A complete pick starts again at the click.
  assert.deepEqual(nextPick({ from: [3, 1], to: [4, 2] }, [1, 1]), { from: [1, 1], to: null });
  // One vertex picked: a reachable click completes it, another starts again.
  assert.deepEqual(nextPick({ from: [1, 1], to: null }, [3, 2]), { from: [1, 1], to: [3, 2] });
  assert.deepEqual(nextPick({ from: [3, 2], to: null }, [1, 1]), { from: [1, 1], to: null });
  assert.deepEqual(clampPick({ from: [7, 1], to: [8, 2] }, 5), { from: [5, 1], to: [5, 2] });
  assert.deepEqual(clampPick({ from: [2, 1], to: null }, 5), { from: [2, 1], to: null });
});

test("intervalCount is n(n + 1) + C(n + 3, 4); vertexText writes [c, r]", () => {
  assert.deepEqual([1, 2, 3, 4, 5, 8].map(intervalCount), [3, 11, 27, 55, 100, 402]);
  assert.equal(vertexText([3, 1]), "[3, 1]");
});
