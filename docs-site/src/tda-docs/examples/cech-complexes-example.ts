/**
 * The data and the computation of the Čech and Delaunay–Čech figure (CechComplexesExample.tsx): twelve points
 * near a circle, `cechComplex` and `delaunayCechComplex` at the reader's `maxRadius`, and `persistence` of the
 * complex shown. Pure apart from the module passed in, so the integration test runs the figure's own call.
 */
import type * as Tda from "@topolab/tda";
import { cellsByDim, countsAt, diagramPairs, parkMiller, round, type Cell, type Pair } from "./live-figure.ts";

/** Twelve points near the unit circle: angles 2π(i + 0.35 u) / 12 and radii 1 + 0.12 (v − ½), u and v from Park–Miller seed 7, rounded to 3 decimals. */
export const CC_POINTS: readonly (readonly [number, number])[] = (() => {
  const random = parkMiller(7);
  const out: [number, number][] = [];
  for (let i = 0; i < 12; i++) {
    const a = (2 * Math.PI * (i + 0.35 * random())) / 12;
    const r = 1 + 0.12 * (random() - 0.5);
    out.push([round(r * Math.cos(a)), round(r * Math.sin(a))]);
  }
  return out;
})();

export const RADIUS_MIN = 0.05;
export const RADIUS_MAX = 1.2;
export const RADIUS_STEP = 0.01;
export const DEFAULT_RADIUS = 0.75;
export const DIAGRAM_MAX = 1.2;

export type Builder = "cech" | "delaunayCech";
export const BUILDERS: readonly { value: Builder; label: string }[] = [
  { value: "cech", label: "cechComplex" },
  { value: "delaunayCech", label: "delaunayCechComplex" },
];
export const SIMPLEX_DIMS = [1, 2, 3] as const;
export const DEFAULT_SIMPLEX_DIM = 2;

export interface CechComplexesResult {
  /** The shown complex's simplices by dimension. */
  cells: Cell[][];
  /** Simplex counts by dimension of both complexes at the same options. */
  counts: Record<Builder, number[]>;
  /** The pairs of `persistence(shown complex)`, H0 and H1. */
  pairs: Pair[];
}

/** Both complexes at `maxRadius` and `maxSimplexDim`, and the diagram of the one shown. */
export function computeCechComplexes(
  tda: typeof Tda,
  builder: Builder,
  maxRadius: number,
  maxSimplexDim: number,
): CechComplexesResult {
  const points = tda.pointCloud(CC_POINTS);
  const cech = tda.cechComplex(points, { maxRadius, maxSimplexDim });
  const dc = tda.delaunayCechComplex(points, { maxRadius, maxSimplexDim });
  const shown = builder === "cech" ? cech : dc;
  const cells = cellsByDim(shown);
  const counts = {
    cech: countsAt(cellsByDim(cech), Infinity),
    delaunayCech: countsAt(cellsByDim(dc), Infinity),
  };
  return { cells, counts, pairs: diagramPairs(tda.persistence(shown).pairs, 1) };
}

const NAMES = ["vertices", "edges", "triangles", "tetrahedra"];

/** Counts by dimension in words: `12 vertices, 30 edges, 19 triangles`. */
export function countsText(counts: readonly number[]): string {
  return counts.map((c, k) => `${c} ${NAMES[k] ?? `${k}-simplices`}`).join(", ");
}

/** The total number of simplices. */
export function total(counts: readonly number[]): number {
  return counts.reduce((a, b) => a + b, 0);
}
