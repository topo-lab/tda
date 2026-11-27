/**
 * Unit tests of the vineyard figure's pure helpers (src/tda-docs/examples/vineyard-example.ts).
 * Run by `npm run test:unit` (Node's test runner; Node strips the TypeScript types).
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  FRAMES,
  SAMPLES,
  cellX,
  signal,
  signalAt,
  vineAt,
  type Vines,
} from "../../src/tda-docs/examples/vineyard-example.ts";

test("signal: SAMPLES values per frame, rounded to three decimals", () => {
  for (const m of [0, 12, FRAMES - 1]) {
    const f = signal(m);
    assert.equal(f.length, SAMPLES);
    for (const v of f) assert.equal(Math.round(v * 1000) / 1000, v);
  }
});

test("signalAt: the frames themselves at integer t, the midpoint halfway", () => {
  const frames = Array.from({ length: FRAMES }, (_, m) => signal(m));
  assert.deepEqual(signalAt(frames, 0), frames[0]);
  assert.deepEqual(signalAt(frames, FRAMES - 1), frames[FRAMES - 1]);
  const mid = signalAt(frames, 3.5);
  mid.forEach((v, i) => assert.ok(Math.abs(v - (frames[3]![i]! + frames[4]![i]!) / 2) < 1e-12));
});

test("cellX: pixel p is the cell 2p + 1 at the pixel's centre, vertex 2p at its left edge", () => {
  assert.equal(cellX(2 * 5 + 1), 5.5);
  assert.equal(cellX(2 * 5), 5);
});

test("vineAt: linear between knots, the cells of the knot at or before t", () => {
  const V: Vines = {
    dims: [0],
    offsets: [0, 3],
    times: [0, 0.5, 1],
    births: [1, 0.5, 1],
    deaths: [2, 2, null],
    birthCells: [1, 0, 0],
    deathCells: [2, 2, -1],
    transpositions: 1,
    switches: 1,
  };
  const p = vineAt(V, 0, 0.25);
  assert.equal(p.birth, 0.75);
  assert.equal(p.death, 2);
  assert.equal(p.birthCell, 1);
  assert.equal(vineAt(V, 0, 0.75).birthCell, 0);
  assert.equal(vineAt(V, 0, 1).death, Infinity);
});
