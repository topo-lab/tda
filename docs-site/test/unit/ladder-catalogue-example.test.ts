/**
 * Unit tests of the catalogue figure's helpers (src/tda-docs/examples/ladder-catalogue-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  CATALOGUE_NS,
  DEFAULT_CATALOGUE_N,
  rowsOf,
  totalDim,
} from "../../src/tda-docs/examples/ladder-catalogue-example.ts";

test("rowsOf splits a dimension vector (index (row − 1)·n + column − 1) into row 1 and row 2", () => {
  assert.deepEqual(rowsOf([0, 1, 1, 1, 2, 1], 3), [
    [0, 1, 1],
    [1, 2, 1],
  ]);
  assert.deepEqual(rowsOf([1, 0], 1), [[1], [0]]);
});

test("totalDim sums every vertex; the default n is offered", () => {
  assert.equal(
    totalDim([
      [0, 1, 1],
      [1, 2, 1],
    ]),
    6,
  );
  assert.deepEqual([...CATALOGUE_NS], [1, 2, 3, 4]);
  assert.ok((CATALOGUE_NS as readonly number[]).includes(DEFAULT_CATALOGUE_N));
});
