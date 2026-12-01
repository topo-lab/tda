/**
 * Integration test of the box filtration result figure (BoxResultExample.tsx): its own computation
 * (computeBoxResult) through @topolab/tda, checked against the result's documented fields (values on the grid of
 * steps, expansions = boxes · steps, numEdges), against the ℓ∞ Rips filtration on the grid at growth 1, and against
 * boxFiltrationPersistence.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as tda from "@topolab/tda";
import {
  BOX_POINTS,
  DEFAULT_GROWTH,
  DEFAULT_STEP_SIZE,
  MAX_STEPS,
  STEP_SIZES,
  computeBoxResult,
} from "../../src/tda-docs/examples/box-result-example.ts";

await tda.load();

const GROWTHS = [0, 0.25, 0.5, 0.75, 1];
const h1 = (r: ReturnType<typeof computeBoxResult>) =>
  r.pairs.filter((p) => p.dim === 1).map((p) => [p.birth, p.death]);

test("every edge value is a whole number of steps, up to numSteps; the fields agree with each other", () => {
  for (const s of STEP_SIZES)
    for (const g of GROWTHS)
      for (const m of MAX_STEPS) {
        const r = computeBoxResult(tda, s, g, m);
        const f = tda.boxFiltration(tda.pointCloud(BOX_POINTS), {
          stepSize: s,
          growth: g,
          maxSimplexDim: 2,
          ...(m > 0 ? { maxSteps: m } : {}),
        });
        for (let i = 0; i < f.filtrations.length; i++) {
          const j = Math.round(f.filtrations[i]! / s);
          assert.equal(f.filtrations[i], j * s, `value ${f.filtrations[i]} at stepSize ${s}`);
          assert.ok(j <= r.numSteps);
        }
        assert.equal(r.edgesByStep.length, r.numSteps + 1);
        assert.equal(
          r.edgesByStep.reduce((a, b) => a + b, 0),
          r.numEdges,
        );
        assert.equal(r.expansions, BOX_POINTS.length * r.numSteps);
        assert.equal(r.iterationCapHits, 0);
        if (m > 0) assert.equal(r.numSteps, m);
        const last = r.edgesByStep.findLastIndex((c) => c > 0);
        assert.equal(r.maxBirthStep, Math.max(0, last));
      }
});

test("at growth 0 no box grows: no edge, twelve essential components", () => {
  for (const s of STEP_SIZES) {
    const r = computeBoxResult(tda, s, 0, 0);
    assert.equal(r.numEdges, 0);
    assert.equal(r.descentSteps, 0);
    assert.equal(r.pairs.filter((p) => p.dim === 0 && p.death === Infinity).length, 12);
  }
});

test("at growth 1 an edge enters at the first step whose two boxes reach half the ℓ∞ distance", () => {
  for (const s of STEP_SIZES) {
    const r = computeBoxResult(tda, s, 1, 0);
    const expected = new Array<number>(r.numSteps + 1).fill(0);
    for (let i = 0; i < 12; i++)
      for (let k = i + 1; k < 12; k++) {
        const [p, q] = [BOX_POINTS[i]!, BOX_POINTS[k]!];
        const d = Math.max(Math.abs(p[0] - q[0]), Math.abs(p[1] - q[1]));
        expected[Math.ceil(d / (2 * s) - 1e-9)]!++;
      }
    assert.deepEqual(r.edgesByStep, expected, `stepSize ${s}`);
  }
});

test("the diagram equals boxFiltrationPersistence's", () => {
  for (const s of STEP_SIZES)
    for (const g of GROWTHS) {
      const r = computeBoxResult(tda, s, g, 0);
      const D = tda.boxFiltrationPersistence(tda.pointCloud(BOX_POINTS), {
        stepSize: s,
        growth: g,
        maxSimplexDim: 2,
      });
      assert.deepEqual(
        r.pairs.map((p) => [p.dim, p.birth, p.death]),
        [0, 1].flatMap((k) => {
          const out: number[][] = [];
          const a = D.pairs[k] ?? [];
          for (let i = 0; i < a.length; i += 2) out.push([k, a[i]!, a[i + 1]!]);
          return out;
        }),
      );
    }
});

test("the default view and the values the caption relies on", () => {
  const r = computeBoxResult(tda, DEFAULT_STEP_SIZE, DEFAULT_GROWTH, 0);
  assert.equal(r.numSteps, 19);
  assert.equal(r.maxBirthStep, 16);
  assert.equal(r.numEdges, 66);
  assert.equal(r.expansions, 228);
  assert.equal(r.simplices, 298);
  assert.deepEqual(h1(r), [[0.9, 1.4000000000000001]]);
  // A smaller step takes more steps and solves more subproblems, 12 per step.
  assert.equal(computeBoxResult(tda, 0.05, DEFAULT_GROWTH, 0).expansions, 12 * 38);
  // maxSteps 8 stops the growth: at growth 1 the loop then persists to ∞.
  assert.deepEqual(h1(computeBoxResult(tda, 0.1, 1, 8)), [[0.30000000000000004, Infinity]]);
});
