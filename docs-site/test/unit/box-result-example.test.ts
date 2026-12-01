/**
 * Unit tests of the box filtration result figure's data and helpers (src/tda-docs/examples/box-result-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  BOX_POINTS,
  DEFAULT_GROWTH,
  DEFAULT_STEP_SIZE,
  GROWTH_MAX,
  GROWTH_MIN,
  GROWTH_STEP,
  MAX_STEPS,
  STEP_SIZES,
  cumulative,
  labelSteps,
  staircasePath,
  stepOf,
} from "../../src/tda-docs/examples/box-result-example.ts";
import { DEFAULT_POINTS } from "../../src/tda-docs/examples/box-filtration-example.ts";

test("the figure uses the twelve points of the guide's first figure", () => {
  assert.equal(BOX_POINTS, DEFAULT_POINTS);
  assert.equal(BOX_POINTS.length, 12);
});

test("the controls hold their defaults", () => {
  assert.ok((STEP_SIZES as readonly number[]).includes(DEFAULT_STEP_SIZE));
  assert.ok(GROWTH_MIN <= DEFAULT_GROWTH && DEFAULT_GROWTH <= GROWTH_MAX && GROWTH_STEP > 0);
  assert.deepEqual([...MAX_STEPS], [0, 8]);
});

test("stepOf recovers the step of a value j · stepSize, the double product included", () => {
  assert.equal(stepOf(14 * 0.1, 0.1), 14);
  assert.equal(stepOf(1.4000000000000001, 0.1), 14);
  assert.equal(stepOf(0.30000000000000004, 0.05), 6);
  assert.equal(stepOf(0, 0.2), 0);
});

test("cumulative sums and staircasePath steps through every count", () => {
  assert.deepEqual(cumulative([0, 2, 0, 3]), [0, 2, 2, 5]);
  assert.deepEqual(cumulative([]), []);
  const id = (v: number) => v;
  assert.equal(staircasePath([1, 2, 0], id, id), "M0.0,1.0H1.0V3.0H2.0V3.0");
});

test("labelSteps keeps at most five labelled intervals", () => {
  assert.equal(labelSteps(8), 2);
  assert.equal(labelSteps(10), 2);
  assert.equal(labelSteps(19), 5);
  assert.equal(labelSteps(38), 10);
  assert.equal(labelSteps(4), 1);
});
