/**
 * Unit tests of describeRivetInput (src/tda-docs/examples/two-parameter-example.ts), the line under the RIVET
 * tab's file that says what parseRivetInput read. Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { describeRivetInput } from "../../src/tda-docs/examples/two-parameter-example.ts";

test("a point cloud with values, --maxdist and flags", () => {
  assert.equal(
    describeRivetInput({
      datatype: "points_fn",
      flags: { datatype: "points_fn", maxdist: "2", xreverse: true },
      points: { coords: new Float64Array(6), d: 2 },
      values: new Float64Array(3),
      maxDistance: 2,
    }),
    "datatype points_fn · 3 points in 2 dimensions · 3 function values · --maxdist 2 · --xreverse",
  );
});

test("a metric space, a bifiltration and a FIRep", () => {
  assert.equal(
    describeRivetInput({
      datatype: "metric",
      flags: { datatype: "metric" },
      distances: { distances: new Float64Array(16) },
      maxDistance: Infinity,
    }),
    "datatype metric · a 4 × 4 distance matrix",
  );
  assert.equal(
    describeRivetInput({
      datatype: "bifiltration",
      flags: { datatype: "bifiltration" },
      bifiltration: { dims: Uint8Array.of(0, 0, 1), grades: new Float64Array(8) },
      maxDistance: Infinity,
    }),
    "datatype bifiltration · 3 cells (2 vertices, 1 edge) with 4 grades",
  );
  assert.equal(
    describeRivetInput({
      datatype: "firep",
      flags: { datatype: "firep" },
      firep: {
        high: { offsets: Uint32Array.of(0, 3, 6) },
        low: { offsets: Uint32Array.of(0, 2, 4, 6) },
        lowRank: 3,
      },
      maxDistance: Infinity,
    }),
    "datatype firep · C2 → C1 2 columns, C1 → C0 3 columns, C0 rank 3",
  );
});

test("a dimension with no cells is counted as 0", () => {
  assert.equal(
    describeRivetInput({
      datatype: "bifiltration",
      flags: { datatype: "bifiltration" },
      bifiltration: { dims: Uint8Array.of(0, 2), grades: new Float64Array(4) },
      maxDistance: Infinity,
    }),
    "datatype bifiltration · 2 cells (1 vertex, 0 edges, 1 triangle) with 2 grades",
  );
});
