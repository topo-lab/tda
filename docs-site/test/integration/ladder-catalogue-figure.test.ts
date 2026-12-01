/**
 * Integration test of the catalogue figure (LadderCatalogueExample.tsx): its own computation (computeCatalogue)
 * through @topolab/tda/ladder, checked against the counts the guide states and against the definitions: an
 * interval's dimension vector is the indicator of its interval, a non-interval N[upper/lower] is named by its
 * dimension vector, and the extension by zero pads the first 4 − n columns with 0.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as ladder from "@topolab/tda/ladder";
import { computeCatalogue } from "../../src/tda-docs/examples/ladder-catalogue-example.ts";
import { intervalCount } from "../../src/tda-docs/examples/ladder-approximation-example.ts";

await ladder.load();

test("3, 11, 29 and 76 indecomposables; the intervals are all intervals of CL(n); 76 courses", () => {
  const counts = [1, 2, 3, 4].map((n) => computeCatalogue(ladder, n));
  assert.deepEqual(
    counts.map((r) => r.items.length),
    [3, 11, 29, 76],
  );
  assert.deepEqual(
    counts.map((r) => r.intervals),
    [1, 2, 3, 4].map(intervalCount),
  );
  assert.deepEqual(
    counts.map((r) => r.nonIntervals),
    [0, 0, 2, 21],
  );
  for (const r of counts) {
    assert.equal(r.cl4Indecomposables, 76);
    assert.equal(r.cl4Courses, 76);
  }
});

test("an interval's dimension vector is its indicator; a non-interval of CL(3) is named by its dimension vector", () => {
  for (const n of [1, 2, 3, 4]) {
    for (const x of computeCatalogue(ladder, n).items) {
      if (x.isInterval) {
        const want = [1, 2].map((row) =>
          Array.from({ length: n }, (_, c) => {
            const spans = [...x.name.matchAll(/\[(\d+),(\d+)\]_(\d)/g)].filter((m) => Number(m[3]) === row);
            return spans.some((m) => Number(m[1]) <= c + 1 && c + 1 <= Number(m[2])) ? 1 : 0;
          }),
        );
        assert.deepEqual(x.dims, want, x.name);
      } else if (n === 3) {
        assert.equal(x.name, `N[${x.dims[1]!.join("")}/${x.dims[0]!.join("")}]`);
      } else {
        assert.match(x.name, /^N\d+$/);
      }
    }
  }
  assert.deepEqual(
    computeCatalogue(ladder, 3)
      .items.filter((x) => !x.isInterval)
      .map((x) => `${x.name} ${x.cl4Name}`),
    ["N[121/011] N1", "N[110/121] N9"],
  );
});

test("the extension by zero pads the first 4 − n columns with 0 and keeps the rest", () => {
  for (const n of [1, 2, 3, 4])
    for (const x of computeCatalogue(ladder, n).items) {
      for (const row of [0, 1]) {
        assert.deepEqual(x.cl4Dims[row]!.slice(0, 4 - n), Array(4 - n).fill(0), `${x.name} row ${row + 1}`);
        assert.deepEqual(x.cl4Dims[row]!.slice(4 - n), x.dims[row], `${x.name} row ${row + 1}`);
      }
      if (n === 4) assert.equal(x.cl4Name, x.name);
    }
});
