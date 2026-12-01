/**
 * The data and the computation of the box filtration result figure (BoxResultExample.tsx): the twelve points of
 * the guide's first figure, `boxFiltration` at the reader's `stepSize`, `growth` and `maxSteps`, the edges entered
 * by each step, and `persistence` of the filtration. Pure apart from the module passed in, so the integration test
 * runs the figure's own call.
 */
import type * as Tda from "@topolab/tda";
import { DEFAULT_POINTS } from "./box-filtration-example.ts";
import { cellsByDim, diagramPairs, type Pair } from "./live-figure.ts";

export const BOX_POINTS = DEFAULT_POINTS;

export const STEP_SIZES = [0.05, 0.1, 0.2] as const;
export const DEFAULT_STEP_SIZE = 0.1;
export const GROWTH_MIN = 0;
export const GROWTH_MAX = 1;
export const GROWTH_STEP = 0.05;
export const DEFAULT_GROWTH = 0.5;
/** `maxSteps` choices: 0 stands for the default (the option left out: the paper's m). */
export const MAX_STEPS = [0, 8] as const;
export const DIAGRAM_MAX = 2;

export interface BoxResult {
  numSteps: number;
  stepSize: number;
  growth: number;
  maxBirthStep: number;
  numEdges: number;
  expansions: number;
  descentSteps: number;
  iterationCapHits: number;
  /** `edgesByStep[j]`: the edges whose value is `j · stepSize`, for j = 0 … numSteps. */
  edgesByStep: number[];
  /** The number of simplices of the filtration. */
  simplices: number;
  /** The pairs of `persistence(filtration)`, H0 and H1. */
  pairs: Pair[];
}

/** The step `j` of a value `j · stepSize` (values are whole multiples of the step, up to the double product). */
export function stepOf(value: number, stepSize: number): number {
  return Math.round(value / stepSize);
}

export function computeBoxResult(tda: typeof Tda, stepSize: number, growth: number, maxSteps: number): BoxResult {
  const f = tda.boxFiltration(tda.pointCloud(BOX_POINTS), {
    stepSize,
    growth,
    maxSimplexDim: 2,
    ...(maxSteps > 0 ? { maxSteps } : {}),
  });
  const edgesByStep = new Array<number>(f.numSteps + 1).fill(0);
  for (const e of cellsByDim(f)[1] ?? []) edgesByStep[stepOf(e.value, f.stepSize)]!++;
  return {
    numSteps: f.numSteps,
    stepSize: f.stepSize,
    growth: f.growth,
    maxBirthStep: f.maxBirthStep,
    numEdges: f.numEdges,
    expansions: f.diagnostics.expansions,
    descentSteps: f.diagnostics.descentSteps,
    iterationCapHits: f.diagnostics.iterationCapHits,
    edgesByStep,
    simplices: f.filtrations.length,
    pairs: diagramPairs(tda.persistence(f).pairs, 1),
  };
}

/** Running totals: `out[j]` the edges entered by step j. */
export function cumulative(counts: readonly number[]): number[] {
  let s = 0;
  return counts.map((c) => (s += c));
}

/** The staircase of `cumulative(counts)` as an SVG path through `x(j)` and `y(count)`, ending at the last step. */
export function staircasePath(counts: readonly number[], x: (j: number) => number, y: (c: number) => number): string {
  const run = cumulative(counts);
  let d = `M${x(0).toFixed(1)},${y(run[0] ?? 0).toFixed(1)}`;
  for (let j = 1; j < run.length; j++) d += `H${x(j).toFixed(1)}V${y(run[j]!).toFixed(1)}`;
  return d;
}

/** Label every k-th step, k the smallest of 1, 2, 5, 10, 20 that leaves at most five intervals. */
export function labelSteps(steps: number): number {
  return [1, 2, 5, 10, 20].find((k) => steps / k <= 5) ?? 50;
}
