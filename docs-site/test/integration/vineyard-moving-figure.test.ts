/**
 * Integration test of the moving-points vineyard figure (VineyardMovingExample.tsx): its own computation
 * (computeMovingVineyard) through @topolab/tda. The vines of ripsVineyard and of vineyard on ripsComplex with the
 * longest edges as the frame are the same; at time 0 and time 1 the vines off the diagonal are the pairs of
 * ripsPersistence of each cloud.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as tda from "@topolab/tda";
import {
  DEFAULT_STRETCH,
  MV_POINTS,
  STRETCH_MAX,
  STRETCH_MIN,
  STRETCH_STEP,
  computeMovingVineyard,
  stretched,
  type Vine,
} from "../../src/tda-docs/examples/vineyard-moving-example.ts";

await tda.load();

const grid: number[] = [];
for (let k = Math.round(STRETCH_MIN / STRETCH_STEP); k <= Math.round(STRETCH_MAX / STRETCH_STEP); k++)
  grid.push(k / 10);

const sorted = (pairs: number[][]) =>
  pairs.slice().sort((a, b) => a[0]! - b[0]! || a[1]! - b[1]! || a[2]! - b[2]!);
function at(vines: Vine[], end: 0 | 1): number[][] {
  return sorted(
    vines
      .map((v) =>
        end === 0 ? [v.dim, v.births[0]!, v.deaths[0]!] : [v.dim, v.births.at(-1)!, v.deaths.at(-1)!],
      )
      .filter((p) => p[2]! > p[1]!),
  );
}
function rips(points: readonly (readonly number[])[]): number[][] {
  const D = tda.ripsPersistence(tda.pointCloud(points), { maxDim: 1 });
  const out: number[][] = [];
  D.pairs.forEach((a, k) => {
    for (let i = 0; i < a.length; i += 2) out.push([k, a[i]!, a[i + 1]!]);
  });
  return sorted(out);
}

test("ripsVineyard and vineyard on ripsComplex give the same H0 and H1 vines at every stretch on the slider", () => {
  for (const s of grid) {
    const a = computeMovingVineyard(tda, "rips", s);
    const b = computeMovingVineyard(tda, "general", s);
    assert.deepEqual(a.vines, b.vines, `stretch ${s}`);
    assert.equal(a.transpositions, b.transpositions);
    assert.equal(a.switches, b.switches);
    assert.equal(a.higher, 0);
    assert.equal(b.higher, 35);
    assert.equal(a.simplices, 92);
  }
});

test("at time 0 and time 1 the vines off the diagonal are the Rips pairs of each cloud", () => {
  for (const s of grid) {
    const r = computeMovingVineyard(tda, "rips", s);
    assert.deepEqual(at(r.vines, 0), rips(MV_POINTS), `stretch ${s}, time 0`);
    assert.deepEqual(at(r.vines, 1), rips(stretched(s)), `stretch ${s}, time 1`);
  }
});

test("from a stretch of 1.8 a second H1 vine starts on the diagonal and leaves it", () => {
  for (const s of grid) {
    const h1 = computeMovingVineyard(tda, "rips", s).vines.filter((v) => v.dim === 1);
    assert.equal(h1.length, s >= 1.8 ? 2 : 1, `stretch ${s}`);
    if (h1.length === 2) {
      assert.equal(h1[1]!.births[0], h1[1]!.deaths[0]);
      assert.ok(h1[1]!.deaths.at(-1)! > h1[1]!.births.at(-1)!);
    }
  }
});

test("the default view", () => {
  const r = computeMovingVineyard(tda, "rips", DEFAULT_STRETCH);
  assert.equal(r.vines.length, 10);
  assert.equal(r.transpositions, 1041);
  assert.equal(r.switches, 13);
  const h1 = r.vines.filter((v) => v.dim === 1);
  assert.deepEqual(
    h1.map((v) => [v.births[0], v.deaths[0], v.births.at(-1), v.deaths.at(-1)].map((x) => x!.toFixed(3))),
    [
      ["0.884", "1.826", "2.075", "2.482"],
      ["1.999", "1.999", "2.008", "2.319"],
    ],
  );
});
