/**
 * Integration test of the vineyard figure: its own input (vineyard-example.ts) through the vendored
 * package, checked independently. At every frame the vines present (death > birth) are the diagram that
 * cubicalPersistence gives the frame's image, and between frames each vine moves continuously.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { load, cubicalVineyard, cubicalPersistence } from "@topolab/tda";
import {
  FRAMES,
  MIN_PERSISTENCE,
  exampleImages,
  plainVines,
  signal,
  vineAt,
} from "../../src/tda-docs/examples/vineyard-example.ts";

await load();
const V = plainVines(cubicalVineyard(exampleImages(), { minPersistence: MIN_PERSISTENCE }));
const frames = Array.from({ length: FRAMES }, (_, m) => signal(m));

/** The H0 pairs of an image with persistence above minPersistence, sorted. */
function h0(values: number[]): number[][] {
  const d = cubicalPersistence({ values: Float64Array.from(values), shape: [values.length] });
  const out: number[][] = [];
  const p = d.pairs[0]!;
  for (let i = 0; i < p.length; i += 2) if (p[i + 1]! - p[i]! > MIN_PERSISTENCE) out.push([p[i]!, p[i + 1]!]);
  return out.sort((a, b) => a[0]! - b[0]! || a[1]! - b[1]!);
}
function vinesAt(t: number): number[][] {
  return V.dims
    .map((_, v) => vineAt(V, v, t))
    .filter((p) => p.death - p.birth > MIN_PERSISTENCE)
    .map((p) => [p.birth, p.death])
    .sort((a, b) => a[0]! - b[0]! || a[1]! - b[1]!);
}

test("the figure's vines are the cubical diagram of every frame", () => {
  for (let m = 0; m < FRAMES; m++) assert.deepEqual(vinesAt(m), h0(frames[m]!), `frame ${m}`);
});

test("between frames the vines move continuously from one frame's diagram to the next", () => {
  // The values between frames are the vineyard's own (each cell's value on a straight line); their
  // diagrams are checked against GUDHI in test/vineyard_gudhi.test.mjs of the package. Here: no vine
  // jumps, so what the figure animates is a path, not a sequence of unrelated diagrams.
  for (let v = 0; v < V.dims.length; v++) {
    for (let t = 0; t < FRAMES - 1; t += 0.05) {
      const a = vineAt(V, v, t);
      const b = vineAt(V, v, t + 0.05);
      assert.ok(Math.abs(a.birth - b.birth) < 0.05, `vine ${v} birth jumps at t = ${t.toFixed(2)}`);
      if (Number.isFinite(a.death) && Number.isFinite(b.death)) {
        assert.ok(Math.abs(a.death - b.death) < 0.05, `vine ${v} death jumps at t = ${t.toFixed(2)}`);
      } else assert.equal(a.death, b.death);
    }
  }
});

test("the figure's story holds: 3 classes, and at least one switch", () => {
  assert.equal(V.dims.length, 3);
  assert.ok(V.switches >= 1);
});
