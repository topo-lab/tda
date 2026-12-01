/**
 * Unit tests of the cubical cells figure's data and helpers (src/tda-docs/examples/cubical-cells-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  LEVELS,
  PRESETS,
  PRESET_OPTIONS,
  THIN,
  byValue,
  WIDE,
  cellText,
  cycled,
  extent,
  place,
  span,
} from "../../src/tda-docs/examples/cubical-cells-example.ts";

test("every preset has one value from 0 to 3 per pixel, and a button", () => {
  for (const [name, im] of Object.entries(PRESETS)) {
    assert.equal(im.values.length, im.shape[0] * im.shape[1], name);
    assert.ok(
      im.values.every((v) => Number.isInteger(v) && v >= 0 && v < LEVELS),
      name,
    );
  }
  assert.deepEqual(PRESET_OPTIONS.map((o) => o.value).sort(), Object.keys(PRESETS).sort());
});

test("cycled raises one pixel by one level, 3 back to 0, and leaves the input unchanged", () => {
  const im = { values: [0, 3, 1, 2], shape: [2, 2] as [number, number] };
  assert.deepEqual(cycled(im, 0).values, [1, 3, 1, 2]);
  assert.deepEqual(cycled(im, 1).values, [0, 0, 1, 2]);
  assert.deepEqual(im.values, [0, 3, 1, 2]);
  assert.deepEqual(cycled(im, 3).shape, [2, 2]);
});

test("place splits a bitmap position into row and column", () => {
  assert.deepEqual(place(0, 5), [0, 0]);
  assert.deepEqual(place(12, 5), [2, 2]);
  assert.deepEqual(place(24, 5), [4, 4]);
});

test("span and extent lay even positions thin and odd ones wide", () => {
  assert.deepEqual(span(0), [0, THIN]);
  assert.deepEqual(span(1), [THIN, WIDE]);
  assert.deepEqual(span(2), [THIN + WIDE, THIN]);
  assert.deepEqual(span(3), [2 * THIN + WIDE, WIDE]);
  assert.equal(extent(2), 3 * THIN + 2 * WIDE);
  const [x, w] = span(4);
  assert.equal(x + w, extent(2));
});

test("cellText names the dimension, the bitmap position and the value", () => {
  assert.equal(cellText({ r: 3, c: 3, dim: 2, value: 0, order: 7 }), "square (3, 3) at 0");
  assert.equal(cellText({ r: 0, c: 1, dim: 1, value: 3, order: 9 }), "edge (0, 1) at 3");
  assert.equal(cellText({ r: 2, c: 2, dim: 0, value: 1, order: 0 }), "vertex (2, 2) at 1");
});

test("byValue groups consecutive cells of one value and counts them by dimension", () => {
  const cells = [
    { r: 0, c: 0, dim: 0, value: 0, order: 0 },
    { r: 0, c: 1, dim: 1, value: 0, order: 1 },
    { r: 1, c: 1, dim: 2, value: 0, order: 2 },
    { r: 0, c: 2, dim: 0, value: 2, order: 3 },
  ];
  assert.deepEqual(byValue(cells), [
    { value: 0, counts: [1, 1, 1], first: 0, last: 2 },
    { value: 2, counts: [1, 0, 0], first: 3, last: 3 },
  ]);
  assert.deepEqual(byValue([]), []);
});
