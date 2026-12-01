/**
 * Integration test of the degree-Rips figure (DegreeRipsExample.tsx): the module its own call
 * (computeDegreeRips) gets from degreeRipsPresentation, read through the Hilbert function of bigradedBetti at
 * points (−k, r) of the plane, against the complex at (−k, r) built here from the definition: H0 by counting
 * components, H1 from the Rips diagram of the kept points.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as tda from "@topolab/tda";
import {
  DR_POINTS,
  K_MAX,
  complexAt,
  components,
  computeDegreeRips,
} from "../../src/tda-docs/examples/degree-rips-example.ts";
import { dimensionAt } from "../../src/tda-docs/examples/two-parameter-example.ts";

await tda.load();

const h0 = computeDegreeRips(tda, 0);
const h1 = computeDegreeRips(tda, 1);
const at = (res: typeof h0, k: number, r: number) =>
  dimensionAt(res.betti.xs, res.betti.ys, res.betti.hilbert, -k, r);
/** Scales between 0.05 and 2 that are no pairwise distance, so the complex at r is not on a grid line. */
const SCALES = Array.from({ length: 40 }, (_, i) => 0.0503 + i * 0.05);

test("H0 at (−k, r) is the number of components of the complex at (−k, r), for every k and r", () => {
  for (let k = 0; k <= K_MAX; k++)
    for (const r of SCALES) {
      const c = complexAt(DR_POINTS, k, r);
      assert.equal(at(h0, k, r), components(c.active, c.edges), `k=${k} r=${r}`);
    }
});

test("H1 at (−k, r) is the Rips H1 at r of the kept points", () => {
  for (let k = 0; k <= K_MAX; k++)
    for (const r of SCALES) {
      const c = complexAt(DR_POINTS, k, r);
      const rows = DR_POINTS.filter((_, i) => c.active[i]);
      const expected =
        rows.length < 3
          ? 0
          : (tda.bettiNumbers(tda.ripsPersistence(tda.pointCloud(rows), { maxDim: 1 }), r)[1] ?? 0);
      assert.equal(at(h1, k, r), expected, `k=${k} r=${r}`);
    }
});

test("what the caption and the readouts say: five components at (0, 0.5), one at (−1, 0.5)", () => {
  assert.equal(at(h0, 0, 0.5), 5);
  assert.equal(at(h0, 1, 0.5), 1);
  assert.equal(at(h1, 1, 0.75), 2);
  assert.deepEqual([h0.generators, h0.relations], [51, 55]);
  assert.deepEqual([h1.generators, h1.relations], [10, 10]);
  const c = complexAt(DR_POINTS, 1, 0.75);
  assert.deepEqual([c.active.filter(Boolean).length, c.edges.length], [18, 29]);
  // At k = 1 an outlier enters at the distance to its nearest neighbour.
  const d = (i: number, j: number) =>
    Math.hypot(DR_POINTS[i]![0] - DR_POINTS[j]![0], DR_POINTS[i]![1] - DR_POINTS[j]![1]);
  for (let i = 16; i < 20; i++) {
    const nearest = Math.min(...DR_POINTS.map((_, j) => (j === i ? Infinity : d(i, j))));
    assert.equal(complexAt(DR_POINTS, 1, nearest - 1e-9).active[i], false);
    assert.equal(complexAt(DR_POINTS, 1, nearest).active[i], true);
  }
});
