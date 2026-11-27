/**
 * Integration tests of the Coupled alpha (2D) figure: builds the exact input of CoupledAlphaExample.tsx
 * through `@topolab/tda` across the default colouring, every single-point toggle, all-survivors and
 * all-deleted, and verifies every displayed quantity and both core theorems independently.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  alphaPersistence,
  bettiNumbers,
  coupledAlphaComplex,
  flatten,
  load,
  materialize,
  persistence,
  pointCloud,
} from "@topolab/tda";
import {
  COUPLED_POINTS,
  DEFAULT_COLORS,
  DEFAULT_T,
  T_MAX,
  activeSimplices,
  barsOf,
  coupledRows,
  fmt3,
  toggleColor,
  type Bar,
  type SimplexEntry,
} from "../../src/tda-docs/examples/coupled-alpha-example.ts";

await load();

/** Runs the exact pipeline of CoupledAlphaExample.tsx for a given colouring. */
function runFigure(colors: readonly (0 | 1)[]) {
  const upper = coupledAlphaComplex(pointCloud(coupledRows()), {
    colors: [...colors],
    maxSimplexDim: 2,
  });
  const matUpper = materialize(upper);
  const simplices: SimplexEntry[] = matUpper.map((s) => ({
    vertices: s.vertices,
    filtration: s.filtration,
    survivorOnly: s.vertices.every((v) => colors[v] === 0),
  }));
  const lowerList = matUpper.filter((s) => s.vertices.every((v) => colors[v] === 0));
  const lower = flatten(lowerList, "squaredRadius");
  const upperDiagram = persistence(upper);
  const lowerDiagram = persistence(lower);
  return {
    simplices,
    lowerList,
    upperList: matUpper,
    lowerBars: barsOf(lowerDiagram.pairs),
    upperBars: barsOf(upperDiagram.pairs),
    lowerDiagram,
    upperDiagram,
  };
}

/** Squared 2D Euclidean distance. */
function distSq2(a: readonly [number, number], b: readonly [number, number]): number {
  const dx = a[0] - b[0];
  const dy = a[1] - b[1];
  return dx * dx + dy * dy;
}

/** Squared circumradius of a 2D triangle (a, b, c) computed directly from coordinates. */
function triangleCircumradiusSq2(
  a: readonly [number, number],
  b: readonly [number, number],
  c: readonly [number, number],
): number {
  const ab2 = distSq2(a, b);
  const bc2 = distSq2(b, c);
  const ca2 = distSq2(c, a);
  const twiceArea = Math.abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]));
  return (ab2 * bc2 * ca2) / (4 * twiceArea * twiceArea);
}

/** Independently counts Betti numbers at t from bars: birth <= t < death. */
function independentBetti(bars: readonly Bar[], t: number, dimCount: number): number[] {
  const counts = Array.from({ length: dimCount }, () => 0);
  for (const b of bars) {
    if (b.dim < dimCount && b.birth <= t && t < b.death) counts[b.dim]!++;
  }
  return counts;
}

/** Compares H0 and H1 bar lists up to numerical tolerance. */
function assertSameH0H1(actual: readonly Bar[], expected: readonly Bar[], label: string) {
  const pick = (bars: readonly Bar[]) =>
    bars
      .filter((b) => b.dim === 0 || b.dim === 1)
      .sort((a, b) => a.dim - b.dim || a.birth - b.birth || a.death - b.death);
  const a = pick(actual);
  const e = pick(expected);
  assert.equal(a.length, e.length, `${label}: bar count`);
  for (let i = 0; i < a.length; i++) {
    assert.equal(a[i]!.dim, e[i]!.dim, `${label}[${i}] dim`);
    assert.ok(Math.abs(a[i]!.birth - e[i]!.birth) < 1e-11, `${label}[${i}] birth`);
    if (Number.isFinite(e[i]!.death)) {
      assert.ok(Math.abs(a[i]!.death - e[i]!.death) < 1e-11, `${label}[${i}] death`);
    } else {
      assert.equal(a[i]!.death, Infinity, `${label}[${i}] infinite death`);
    }
  }
}

// Reference planar alpha diagram of all 9 points via alphaPersistence (independent builder).
const allPointsAlphaBars = barsOf(
  alphaPersistence(pointCloud(COUPLED_POINTS.map(([x, y]) => [x, y, 0]))).pairs,
);

const defaultRun = runFigure(DEFAULT_COLORS);

test("whole coupled complex H0/H1 diagram is invariant under every colouring and matches alphaPersistence of all points", () => {
  const colourings: { name: string; colors: (0 | 1)[] }[] = [
    { name: "default", colors: [...DEFAULT_COLORS] },
    ...COUPLED_POINTS.map((_, idx) => ({
      name: `toggle-${idx}`,
      colors: toggleColor(DEFAULT_COLORS, idx),
    })),
    { name: "all-deleted", colors: Array(COUPLED_POINTS.length).fill(1) as (0 | 1)[] },
    { name: "two-deleted-0-7", colors: toggleColor(toggleColor(DEFAULT_COLORS, 0), 7) },
  ];

  for (const { name, colors } of colourings) {
    const out = runFigure(colors);
    assertSameH0H1(out.upperBars, allPointsAlphaBars, `${name} upper vs alphaPersistence(all)`);

    // For every colouring with >= 3 survivors, the colour-0 subcomplex matches alphaPersistence of the survivors alone.
    const survivorPts = COUPLED_POINTS.filter((_, i) => colors[i] === 0);
    if (survivorPts.length >= 3) {
      const survAlphaBars = barsOf(
        alphaPersistence(pointCloud(survivorPts.map(([x, y]) => [x, y, 0]))).pairs,
      );
      assertSameH0H1(out.lowerBars, survAlphaBars, `${name} lower vs alphaPersistence(survivors)`);
    }
  }
});

test("Betti numbers match independent bar counts and simplicial Euler characteristic at slider positions", () => {
  const sampleTs = [0, 0.15, 0.25, DEFAULT_T, 0.45, T_MAX];
  const runs = [
    { name: "default", run: defaultRun },
    { name: "toggle-5", run: runFigure(toggleColor(DEFAULT_COLORS, 5)) },
    { name: "toggle-0", run: runFigure(toggleColor(DEFAULT_COLORS, 0)) },
    { name: "toggle-7", run: runFigure(toggleColor(DEFAULT_COLORS, 7)) },
    { name: "all-deleted", run: runFigure(Array(COUPLED_POINTS.length).fill(1) as (0 | 1)[]) },
  ];

  for (const { name, run } of runs) {
    for (const t of sampleTs) {
      const lb = Array.from(bettiNumbers(run.lowerDiagram, t));
      const ub = Array.from(bettiNumbers(run.upperDiagram, t));
      assert.deepEqual(lb, independentBetti(run.lowerBars, t, lb.length), `${name} lowerBetti at t=${t}`);
      assert.deepEqual(ub, independentBetti(run.upperBars, t, ub.length), `${name} upperBetti at t=${t}`);

      // Simplicial Euler characteristic chi = V - E + F must equal beta_0 - beta_1 + beta_2 for both complexes.
      const eulerOf = (list: { vertices: number[]; filtration: number }[]) => {
        const f = [0, 0, 0];
        for (const s of list) if (s.filtration <= t) f[s.vertices.length - 1]!++;
        return f[0]! - f[1]! + f[2]!;
      };
      const chiLower = lb.reduce((acc, v, d) => acc + (d % 2 === 0 ? v : -v), 0);
      const chiUpper = ub.reduce((acc, v, d) => acc + (d % 2 === 0 ? v : -v), 0);
      assert.equal(chiLower, eulerOf(run.lowerList), `${name} lower Euler characteristic at t=${t}`);
      assert.equal(chiUpper, eulerOf(run.upperList), `${name} upper Euler characteristic at t=${t}`);
    }
  }
});

test("leading H1 births and deaths equal exact hand-computed half-edge lengths and triangle circumradii", () => {
  const lowerH1 = defaultRun.lowerBars.filter((b) => b.dim === 1);
  // Left survivor loop (0.292, 0.522) and right loop (0.218, 0.378):
  for (const bar of [lowerH1[0]!, lowerH1[1]!]) {
    let foundBirth = false;
    for (let i = 0; i < COUPLED_POINTS.length; i++) {
      for (let j = i + 1; j < COUPLED_POINTS.length; j++) {
        if (Math.abs(distSq2(COUPLED_POINTS[i]!, COUPLED_POINTS[j]!) / 4 - bar.birth) < 1e-12) {
          foundBirth = true;
        }
      }
    }
    assert.ok(foundBirth, `H1 birth ${bar.birth} equals a squared half-edge length`);

    let foundDeath = false;
    for (let i = 0; i < COUPLED_POINTS.length; i++) {
      for (let j = i + 1; j < COUPLED_POINTS.length; j++) {
        for (let k = j + 1; k < COUPLED_POINTS.length; k++) {
          const r2 = triangleCircumradiusSq2(COUPLED_POINTS[i]!, COUPLED_POINTS[j]!, COUPLED_POINTS[k]!);
          if (Math.abs(r2 - bar.death) < 1e-12) foundDeath = true;
        }
      }
    }
    assert.ok(foundDeath, `H1 death ${bar.death} equals a triangle squared circumradius`);
  }
});

test("the figure's story and e2e displayed values hold across controls", () => {
  // Default state at t = 0.35: survivors have 2 open H1 loops, whole complex has 1 (point 5 fills left ring).
  assert.deepEqual(Array.from(bettiNumbers(defaultRun.lowerDiagram, DEFAULT_T)), [1, 2, 0]);
  assert.deepEqual(Array.from(bettiNumbers(defaultRun.upperDiagram, DEFAULT_T)), [1, 1, 0]);
  assert.equal(defaultRun.lowerList.length, 29);
  assert.equal(defaultRun.upperList.length, 52);
  const actDef = activeSimplices(defaultRun.simplices, DEFAULT_T);
  assert.equal(actDef.activeSurvCount, 21);
  assert.equal(actDef.active.length, 32);

  // H1 table entries in default state: 4 Colour-0 rows, 7 Whole coupled rows.
  const lowerH1 = defaultRun.lowerBars.filter((b) => b.dim === 1);
  const upperH1 = defaultRun.upperBars.filter((b) => b.dim === 1);
  assert.equal(lowerH1.length, 4);
  assert.equal(upperH1.length, 7);
  assert.equal(`(${fmt3(lowerH1[0]!.birth)}, ${fmt3(lowerH1[0]!.death)})`, "(0.292, 0.522)");
  assert.equal(`(${fmt3(lowerH1[1]!.birth)}, ${fmt3(lowerH1[1]!.death)})`, "(0.218, 0.378)");
  assert.equal(`(${fmt3(upperH1[0]!.birth)}, ${fmt3(upperH1[0]!.death)})`, "(0.218, 0.378)");

  // Slider extremes & intermediate position in default state.
  assert.deepEqual(Array.from(bettiNumbers(defaultRun.lowerDiagram, 0)), [8, 0, 0]);
  assert.deepEqual(Array.from(bettiNumbers(defaultRun.upperDiagram, 0)), [9, 0, 0]);
  assert.equal(activeSimplices(defaultRun.simplices, 0).activeSurvCount, 8);
  assert.equal(activeSimplices(defaultRun.simplices, 0).active.length, 9);

  assert.deepEqual(Array.from(bettiNumbers(defaultRun.lowerDiagram, 0.45)), [1, 1, 0]);
  assert.deepEqual(Array.from(bettiNumbers(defaultRun.upperDiagram, 0.45)), [1, 0, 0]);

  assert.deepEqual(Array.from(bettiNumbers(defaultRun.lowerDiagram, T_MAX)), [1, 0, 0]);
  assert.deepEqual(Array.from(bettiNumbers(defaultRun.upperDiagram, T_MAX)), [1, 0, 3]);
  assert.equal(activeSimplices(defaultRun.simplices, T_MAX).activeSurvCount, 29);
  assert.equal(activeSimplices(defaultRun.simplices, T_MAX).active.length, 42);

  // Toggling point 5 to survivor: lower equals upper (35 / 35 total, 32 / 32 active, [1, 1, 0] both).
  const allSurv = runFigure(toggleColor(DEFAULT_COLORS, 5));
  assert.equal(allSurv.lowerList.length, 35);
  assert.equal(allSurv.upperList.length, 35);
  assert.deepEqual(Array.from(bettiNumbers(allSurv.lowerDiagram, DEFAULT_T)), [1, 1, 0]);
  assert.deepEqual(Array.from(bettiNumbers(allSurv.upperDiagram, DEFAULT_T)), [1, 1, 0]);
  assert.equal(activeSimplices(allSurv.simplices, DEFAULT_T).activeSurvCount, 32);
  assert.equal(activeSimplices(allSurv.simplices, DEFAULT_T).active.length, 32);

  // Toggling shared point 0 to deleted: survivors merge the two rings into one larger loop (0.294, 0.721).
  const tog0 = runFigure(toggleColor(DEFAULT_COLORS, 0));
  assert.equal(tog0.lowerList.length, 23);
  assert.equal(tog0.upperList.length, 49);
  assert.deepEqual(Array.from(bettiNumbers(tog0.lowerDiagram, DEFAULT_T)), [1, 1, 0]);
  assert.deepEqual(Array.from(bettiNumbers(tog0.upperDiagram, DEFAULT_T)), [1, 1, 0]);
  assert.equal(activeSimplices(tog0.simplices, DEFAULT_T).activeSurvCount, 14);
  assert.equal(activeSimplices(tog0.simplices, DEFAULT_T).active.length, 32);
  const tog0LowerH1 = tog0.lowerBars.filter((b) => b.dim === 1);
  assert.equal(`(${fmt3(tog0LowerH1[0]!.birth)}, ${fmt3(tog0LowerH1[0]!.death)})`, "(0.294, 0.721)");

  // All deleted: 0 survivor simplices, empty lowerBetti, whole complex unchanged.
  const allDel = runFigure(Array(COUPLED_POINTS.length).fill(1) as (0 | 1)[]);
  assert.equal(allDel.lowerList.length, 0);
  assert.deepEqual(Array.from(bettiNumbers(allDel.lowerDiagram, DEFAULT_T)), []);
  assert.deepEqual(Array.from(bettiNumbers(allDel.upperDiagram, DEFAULT_T)), [1, 1, 0]);
});
