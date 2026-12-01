/**
 * Integration test of the parseRivetInput readout of the two-parameter figure's RIVET tab: what
 * describeRivetInput says for each preset, from the data parseRivetInput reads.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { load, parseRivetInput } from "@topolab/tda";
import { RIVET_PRESETS, describeRivetInput } from "../../src/tda-docs/examples/two-parameter-example.ts";

await load();

test("each preset's readout", () => {
  const said = Object.fromEntries(
    RIVET_PRESETS.map((p) => [p.id, describeRivetInput(parseRivetInput(p.text))]),
  );
  assert.deepEqual(said, {
    points: "datatype points · 10 points in 2 dimensions · --function balldensity[]",
    bifiltration: "datatype bifiltration · 24 cells (6 vertices, 11 edges, 7 triangles) with 25 grades",
    firep: "datatype firep · C2 → C1 2 columns, C1 → C0 3 columns, C0 rank 3",
  });
});

test("a metric file with values and --maxdist", () => {
  const text = `--datatype metric_fn\n--maxdist 2.5\n0 1 2\n1 2\n3`;
  const input = parseRivetInput(text);
  assert.equal(
    describeRivetInput(input),
    "datatype metric_fn · a 3 × 3 distance matrix · 3 function values · --maxdist 2.5",
  );
});
