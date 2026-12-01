/**
 * Unit tests of the helpers shared by the compact live figures (src/tda-docs/examples/live-figure.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  cellsByDim,
  countsAt,
  diagramPairs,
  fmt,
  fmtMs,
  linear,
  longest,
  parkMiller,
  planarView,
  round,
} from "../../src/tda-docs/examples/live-figure.ts";

test("fmt: decimals, infinities and no negative zero", () => {
  assert.equal(fmt(1.23456), "1.235");
  assert.equal(fmt(1.23456, 1), "1.2");
  assert.equal(fmt(Infinity), "∞");
  assert.equal(fmt(-Infinity), "−∞");
  assert.equal(fmt(-0), "0.000");
  assert.equal(fmt(-0.0001), "0.000");
  assert.equal(fmtMs(0.123), "0.12");
  assert.equal(fmtMs(12.34), "12.3");
});

test("linear maps the ends and is affine", () => {
  const f = linear(0, 2, 10, 30);
  assert.equal(f(0), 10);
  assert.equal(f(2), 30);
  assert.equal(f(1), 20);
  assert.equal(linear(1, 0, 0, 1)(0.25), 0.75);
});

test("diagramPairs keeps dimensions up to maxDim in order; longest sorts by persistence", () => {
  const pairs = diagramPairs(
    [Float64Array.of(0, 1, 0, Infinity), Float64Array.of(0.5, 2, 1, 1.2), Float64Array.of(3, 4)],
    1,
  );
  assert.deepEqual(pairs, [
    { dim: 0, birth: 0, death: 1 },
    { dim: 0, birth: 0, death: Infinity },
    { dim: 1, birth: 0.5, death: 2 },
    { dim: 1, birth: 1, death: 1.2 },
  ]);
  assert.deepEqual(
    longest(pairs, 0).map((p) => p.death),
    [Infinity, 1],
  );
  assert.deepEqual(
    longest(pairs, 1).map((p) => p.birth),
    [0.5, 1],
  );
  assert.equal(diagramPairs([Float64Array.of(0, 1)], 0).length, 1);
});

test("cellsByDim groups simplices by dimension and countsAt counts those entered by t", () => {
  const complex = {
    vertices: [0, 1, 2, 0, 1, 1, 2, 0, 2, 0, 1, 2],
    offsets: [0, 1, 2, 3, 5, 7, 9, 12],
    filtrations: [0, 0, 0, 1, 2, 3, 4],
  };
  const cells = cellsByDim(complex);
  assert.equal(cells.length, 3);
  assert.deepEqual(
    cells.map((c) => c.length),
    [3, 3, 1],
  );
  assert.deepEqual(cells[2]![0], { vertices: [0, 1, 2], value: 4 });
  assert.deepEqual(countsAt(cells, 2), [3, 2, 0]);
  assert.deepEqual(countsAt(cells, Infinity), [3, 3, 1]);
  assert.deepEqual(cellsByDim({ vertices: [], offsets: [0], filtrations: [] }), []);
});

test("planarView keeps the aspect ratio, centres the points and puts y up", () => {
  const v = planarView(
    [
      [0, 0],
      [2, 1],
    ],
    220,
    120,
    10,
  );
  assert.equal(v.k, 100);
  assert.equal(v.x(0), 10);
  assert.equal(v.x(2), 210);
  assert.equal(v.y(0), 110);
  assert.equal(v.y(1), 10);
  const m = planarView(
    [
      [0, 0],
      [1, 1],
    ],
    100,
    100,
    0,
    0.5,
  );
  assert.equal(m.k, 50);
  assert.equal(m.x(0), 25);
});

test("parkMiller is the minimal standard generator; round rounds half up", () => {
  const r = parkMiller(1);
  assert.equal(r(), 48271 / 2147483647);
  assert.equal(r(), ((48271 * 48271) % 2147483647) / 2147483647);
  assert.equal(round(1.23456), 1.235);
  assert.equal(round(-0.0004), -0);
  assert.equal(round(2.5, 0), 3);
});
