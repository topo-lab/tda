/**
 * Unit tests of the bifiltration and FIRep figure's inputs and helpers
 * (src/tda-docs/examples/bifiltration-firep-example.ts). Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DEFAULT_FIRST,
  DEFAULT_SECOND,
  FORMS,
  GRADE_MAX,
  PLANE,
  below,
  expectedDimension,
  gradesText,
  inputText,
  triangleBifiltration,
  triangleFirep,
} from "../../src/tda-docs/examples/bifiltration-firep-example.ts";

test("the forms name the two functions; the defaults are incomparable grades on the grid", () => {
  assert.deepEqual(
    FORMS.map((f) => f.label),
    ["bifiltrationPresentation", "firepPresentation"],
  );
  for (const g of [DEFAULT_FIRST, DEFAULT_SECOND])
    for (const c of g) assert.ok(Number.isInteger(c) && c >= 0 && c <= GRADE_MAX);
  assert.ok(!below(DEFAULT_FIRST, DEFAULT_SECOND) && !below(DEFAULT_SECOND, DEFAULT_FIRST));
  assert.ok(PLANE.x0 < 0 && PLANE.x1 > GRADE_MAX && PLANE.y0 < 0 && PLANE.y1 > GRADE_MAX);
});

test("the bifiltration: three vertices, three edges with their facets, the triangle with both grades", () => {
  const b = triangleBifiltration([3, 1], [1, 2]);
  assert.deepEqual(Array.from(b.dims), [0, 0, 0, 1, 1, 1, 2]);
  assert.deepEqual(Array.from(b.gradeOffsets), [0, 1, 2, 3, 4, 5, 6, 8]);
  assert.deepEqual(Array.from(b.grades.slice(12)), [3, 1, 1, 2]);
  assert.ok(Array.from(b.grades.slice(0, 12)).every((v) => v === 0));
  const facets = (k: number) => Array.from(b.facets.slice(b.offsets[k], b.offsets[k + 1]));
  assert.deepEqual([0, 1, 2].map(facets), [[], [], []]);
  assert.deepEqual([3, 4, 5, 6].map(facets), [
    [0, 1],
    [1, 2],
    [0, 2],
    [3, 4, 5],
  ]);
});

test("the FIRep: C2 one column per filling over all three edges, C1 the edges over their vertices", () => {
  const f = triangleFirep([3, 1], [1, 2]);
  assert.deepEqual(Array.from(f.high.grades), [3, 1, 1, 2]);
  assert.deepEqual(Array.from(f.high.offsets), [0, 3, 6]);
  assert.deepEqual(Array.from(f.high.rows), [0, 1, 2, 0, 1, 2]);
  assert.deepEqual(Array.from(f.low.offsets), [0, 2, 4, 6]);
  assert.deepEqual(Array.from(f.low.rows), [0, 1, 1, 2, 0, 2]);
  assert.equal(f.lowRank, 3);
});

test("inputText lists the argument as passed", () => {
  assert.deepEqual(inputText("bifiltration", [3, 1], [1, 2]), [
    "dims: [0, 0, 0, 1, 1, 1, 2]",
    "grades: [0,0, 0,0, 0,0, 0,0, 0,0, 0,0, 3,1, 1,2]",
    "gradeOffsets: [0, 1, 2, 3, 4, 5, 6, 8]",
    "offsets: [0, 0, 0, 0, 2, 4, 6, 9]",
    "facets: [0, 1, 1, 2, 0, 2, 3, 4, 5]",
  ]);
  assert.deepEqual(inputText("firep", [2, 0], [0, 3]), [
    "high.grades: [2,0, 0,3]",
    "high.offsets: [0, 3, 6]",
    "high.rows: [0, 1, 2, 0, 1, 2]",
    "low.grades: [0,0, 0,0, 0,0]",
    "low.offsets: [0, 2, 4, 6]",
    "low.rows: [0, 1, 1, 2, 0, 2]",
    "lowRank: 3",
  ]);
});

test("gradesText, below and expectedDimension", () => {
  assert.equal(gradesText([3, 1, 1, 2]), "(3, 1), (1, 2)");
  assert.equal(gradesText([]), "none");
  assert.ok(below([1, 1], [1, 2]) && !below([2, 1], [1, 2]));
  assert.equal(expectedDimension([3, 1], [1, 2], 0, 0), 1);
  assert.equal(expectedDimension([3, 1], [1, 2], 2, 1), 1);
  assert.equal(expectedDimension([3, 1], [1, 2], 3, 1), 0);
  assert.equal(expectedDimension([3, 1], [1, 2], 1, 2), 0);
  assert.equal(expectedDimension([3, 1], [1, 2], -1, 0), 0);
});
