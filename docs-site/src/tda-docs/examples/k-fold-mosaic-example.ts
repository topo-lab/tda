/**
 * The data and the computation of the k-fold cover complex figure (KFoldMosaicExample.tsx): the nineteen points of
 * the guide's first figure (k-fold-cover-example.ts), `kFoldCoverComplex` at the reader's `k` and
 * `maxSquaredRadius`, its simplices by dimension and the k-subset each vertex stands for (`mosaicVertices`). Pure
 * apart from the module passed in, so the integration test runs the figure's own call.
 */
import type * as Tda from "@topolab/tda";
import { KFOLD_POINTS, OUTLIER_INDEX } from "./k-fold-cover-example.ts";
import { cellsByDim, countsAt, type Cell } from "./live-figure.ts";

export { KFOLD_POINTS, OUTLIER_INDEX };

export const K_CHOICES = [1, 2, 3, 4] as const;
export const DEFAULT_K = 2;
export const T_MIN = 0.02;
export const T_MAX = 1.05;
export const T_STEP = 0.01;
export const DEFAULT_T = 0.45;

export interface KFoldMosaicResult {
  /** The complex's simplices by dimension; vertex ids index `mosaicVertices`. */
  cells: Cell[][];
  /** Counts by dimension (vertices, edges, triangles, tetrahedra). */
  counts: number[];
  /** `mosaicVertices[i]`: the k-subset of input indices vertex i stands for (every vertex of the mosaic, cut off or not). */
  mosaicVertices: number[][];
  /** Each mosaic vertex drawn at the mean of its k points, in the plane z = 0. */
  positions: [number, number][];
  /** Non-simplicial cells split into tetrahedra (`diagnostics.octahedra`). */
  octahedra: number;
}

/** `kFoldCoverComplex(points, { k, maxSquaredRadius: t })` and what the figure draws of it. */
export function computeKFoldMosaic(tda: typeof Tda, k: number, t: number): KFoldMosaicResult {
  const c = tda.kFoldCoverComplex(tda.pointCloud(KFOLD_POINTS), { k, maxSquaredRadius: t });
  const cells = cellsByDim(c);
  const counts = countsAt(cells, Infinity);
  while (counts.length < 4) counts.push(0);
  return {
    cells,
    counts,
    mosaicVertices: c.mosaicVertices.map((s) => [...s]),
    positions: c.mosaicVertices.map((s) => meanXY(s)),
    octahedra: c.diagnostics.octahedra,
  };
}

/** The mean of the given input points, projected to the plane z = 0. */
export function meanXY(subset: readonly number[]): [number, number] {
  let x = 0;
  let y = 0;
  for (const i of subset) {
    x += KFOLD_POINTS[i]![0];
    y += KFOLD_POINTS[i]![1];
  }
  return [x / subset.length, y / subset.length];
}

/**
 * The vertex the figure points to first: the first vertex of the complex whose k-subset holds the interior point,
 * else the complex's first vertex, else none.
 */
export function defaultVertex(res: KFoldMosaicResult): number | null {
  const present = (res.cells[0] ?? []).map((c) => c.vertices[0]!);
  return present.find((v) => res.mosaicVertices[v]!.includes(OUTLIER_INDEX)) ?? present[0] ?? null;
}

/** The present vertex nearest to `(x, y)` in world coordinates. */
export function nearestVertex(res: KFoldMosaicResult, x: number, y: number): number | null {
  let best: number | null = null;
  let bestD = Infinity;
  for (const c of res.cells[0] ?? []) {
    const v = c.vertices[0]!;
    const [px, py] = res.positions[v]!;
    const d = (px - x) ** 2 + (py - y) ** 2;
    if (d < bestD) {
      bestD = d;
      best = v;
    }
  }
  return best;
}

const PLURAL = ["vertices", "edges", "triangles", "tetrahedra"];
const SINGULAR = ["vertex", "edge", "triangle", "tetrahedron"];

/** `38 vertices, 88 edges, 58 triangles, 8 tetrahedra`. */
export function countsText(counts: readonly number[]): string {
  return counts.map((c, i) => `${c} ${(c === 1 ? SINGULAR : PLURAL)[i]}`).join(", ");
}
