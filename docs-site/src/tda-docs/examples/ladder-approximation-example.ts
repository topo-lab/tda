/**
 * The data and the computation of the interval approximation figure (LadderApproximationExample.tsx): sixteen
 * points near a circle, the Rips thinning ladder CL(n) that keeps every k-th point in the lower row, its
 * `intervalApproximation`, the `connectedPersistenceDiagram` record, the dimension at every vertex and the
 * `courseRank` of the course the reader picks. Pure apart from the modules passed in, so the integration test
 * runs the figure's own calls.
 */
import type * as Tda from "@topolab/tda";
import type * as Ladder from "@topolab/tda/ladder";
import { parkMiller, round } from "./live-figure.ts";

/** Sixteen points near the unit circle: angles 2π(i + 0.3 u) / 16 and radii 1 + 0.15 (v − ½), u and v from Park–Miller seed 11, rounded to 3 decimals. */
export const LA_POINTS: readonly (readonly [number, number])[] = (() => {
  const random = parkMiller(11);
  const out: [number, number][] = [];
  for (let i = 0; i < 16; i++) {
    const a = (2 * Math.PI * (i + 0.3 * random())) / 16;
    const r = 1 + 0.15 * (random() - 0.5);
    out.push([round(r * Math.cos(a)), round(r * Math.sin(a))]);
  }
  return out;
})();

export const N_MIN = 2;
export const N_MAX = 8;
export const DEFAULT_N = 5;
/** The first and last edge length; the n lengths are evenly spaced between them, rounded to 2 decimals. */
export const LENGTH_FIRST = 0.3;
export const LENGTH_LAST = 1.9;
export const KEEP_STEPS = [2, 3, 4] as const;
export const DEFAULT_KEEP_STEP = 2;
export const DEFAULT_DIM = 1;

/** The n edge lengths of CL(n). */
export function edgeLengths(n: number): number[] {
  return Array.from({ length: n }, (_, i) => round(LENGTH_FIRST + ((LENGTH_LAST - LENGTH_FIRST) * i) / (n - 1), 2));
}

/** Point i is kept in the lower row when i is a multiple of `step`. */
export function keepEvery(step: number): boolean[] {
  return LA_POINTS.map((_, i) => i % step === 0);
}

/** A vertex of CL(n) as `[column, row]`, row 1 the lower row. */
export type Vertex = readonly [column: number, row: number];

/** Whether `a → b` is a map of the ladder: `b` is right of or above `a`, or both. */
export function reaches(a: Vertex, b: Vertex): boolean {
  return a[0] <= b[0] && a[1] <= b[1];
}

/** The course of the reader's pick: one vertex (its dimension), or `a → b`. */
export function courseOf(from: Vertex, to: Vertex): Vertex[] {
  return from[0] === to[0] && from[1] === to[1] ? [from] : [from, to];
}

/**
 * The pick after a click on `v`: a click after a complete pick starts a new one at `v`; with one vertex picked,
 * a vertex it reaches completes the pick, any other starts again at `v`.
 */
export function nextPick(pick: { from: Vertex; to: Vertex | null }, v: Vertex): { from: Vertex; to: Vertex | null } {
  if (pick.to !== null) return { from: v, to: null };
  return reaches(pick.from, v) ? { from: pick.from, to: v } : { from: v, to: null };
}

/** The pick clamped to CL(n) when n shrinks. */
export function clampPick(pick: { from: Vertex; to: Vertex | null }, n: number): { from: Vertex; to: Vertex | null } {
  const c = (v: Vertex): Vertex => [Math.min(v[0], n), v[1]];
  return { from: c(pick.from), to: pick.to ? c(pick.to) : null };
}

export interface LadderPoint {
  birth: number;
  death: number;
  multiplicity: number;
}

export interface LadderCoupling {
  upper: { birth: number; death: number };
  lower: { birth: number; death: number };
  multiplicity: number;
}

export interface LadderApproximationResult {
  n: number;
  lengths: number[];
  simplices: number;
  intervals: number;
  nonZero: number;
  hasNegative: boolean;
  upper: LadderPoint[];
  lower: LadderPoint[];
  couplings: LadderCoupling[];
  /** `dims[row − 1][column − 1]`: `courseRank` of the one-vertex course, the dimension of H_q there. */
  dims: number[][];
  /** `courseRank` of the reader's course. */
  rank: number;
  course: Vertex[];
}

export function computeLadderApproximation(
  tda: typeof Tda,
  ladder: typeof Ladder,
  n: number,
  step: number,
  dim: number,
  course: readonly Vertex[],
): LadderApproximationResult {
  const lengths = edgeLengths(n);
  const f = ladder.ripsThinningLadder(tda.pointCloud(LA_POINTS), { keep: keepEvery(step), edgeLengths: lengths });
  const a = ladder.intervalApproximation(f, { dim });
  const record = ladder.connectedPersistenceDiagram(a, {
    title: "Thinning ladder of sixteen points near a circle",
    provenance: `Rips thinning ladder of sixteen points near a circle, points 0, ${step}, ${2 * step}, … kept, edge lengths ${lengths.join(", ")}.`,
    rows: { 1: "the points kept", 2: "all sixteen points" },
  });
  const dims = [1, 2].map((row) =>
    Array.from({ length: n }, (_, c) => ladder.courseRank(f, [[c + 1, row]], { dim })),
  );
  return {
    n,
    lengths,
    simplices: f.lower.length,
    intervals: a.intervals.length,
    nonZero: Array.from(a.delta).filter((x) => x !== 0).length,
    hasNegative: a.hasNegative,
    upper: record.upper.map(({ birth, death, multiplicity }) => ({ birth, death, multiplicity })),
    lower: record.lower.map(({ birth, death, multiplicity }) => ({ birth, death, multiplicity })),
    couplings: record.couplings.map(({ upper, lower, multiplicity }) => ({ upper, lower, multiplicity })),
    dims,
    rank: ladder.courseRank(f, course, { dim }),
    course: [...course],
  };
}

/** `[c, r]` as the guide writes a vertex. */
export function vertexText(v: Vertex): string {
  return `[${v[0]}, ${v[1]}]`;
}

/** The number of intervals of CL(n): n(n + 1) one-row and C(n + 3, 4) two-row. */
export function intervalCount(n: number): number {
  return n * (n + 1) + ((n + 3) * (n + 2) * (n + 1) * n) / 24;
}
