/**
 * The data and the computation of the degree-Rips figure (DegreeRipsExample.tsx): sixteen points near a circle
 * and four outliers, the module `degreeRipsPresentation` computes from them in the degree the reader picks, its
 * Hilbert function and bigraded Betti numbers from `bigradedBetti`, and the complex at the point (−k, r) of the
 * plane the reader picks. Pure apart from the module passed in, so the integration test runs the figure's call.
 */
import type * as Tda from "@topolab/tda";
import { parkMiller, round } from "./live-figure.ts";

/**
 * Sixteen points near the unit circle (angles 2π(i + 0.4 u) / 16, radii 1 + 0.12 (v − ½), u and v from
 * Park–Miller seed 11), then four outliers: two inside the circle and two outside. Rounded to 3 decimals.
 */
export const DR_POINTS: readonly (readonly [number, number])[] = (() => {
  const random = parkMiller(11);
  const out: [number, number][] = [];
  for (let i = 0; i < 16; i++) {
    const a = (2 * Math.PI * (i + 0.4 * random())) / 16;
    const s = 1 + 0.12 * (random() - 0.5);
    out.push([round(s * Math.cos(a)), round(s * Math.sin(a))]);
  }
  out.push([0.15, 0.2], [-0.35, -0.25], [1.75, 0.9], [-1.6, 1.25]);
  return out;
})();

export const K_MIN = 0;
export const K_MAX = 8;
export const DEFAULT_K = 0;
export const R_MIN = 0;
export const R_MAX = 2;
export const R_STEP = 0.01;
export const DEFAULT_R = 0.5;
export const DEGREES = [0, 1] as const;
export const DEFAULT_DEGREE = 0;

/** The part of the plane drawn: −k from −8.5 to 0.5 across, r from 0 to 2 up. */
export const PLANE = { x0: -K_MAX - 0.5, x1: 0.5, y0: 0, y1: R_MAX } as const;

export interface DegreeRipsResult {
  betti: ReturnType<typeof Tda.bigradedBetti>;
  generators: number;
  relations: number;
}

/** The module of the figure's points in homology degree `degree`, and its Betti numbers and Hilbert function. */
export function computeDegreeRips(tda: typeof Tda, degree: number): DegreeRipsResult {
  const p = tda.degreeRipsPresentation(tda.pointCloud(DR_POINTS), { degree });
  return { betti: tda.bigradedBetti(p), generators: p.generators.length / 2, relations: p.relations.length / 2 };
}

/** The Rips complex at scale `r` on the points with at least `k` other points within `r`: its points and edges. */
export function complexAt(
  points: readonly (readonly [number, number])[],
  k: number,
  r: number,
): { active: boolean[]; edges: [number, number][] } {
  const n = points.length;
  const near = (i: number, j: number) => Math.hypot(points[i]![0] - points[j]![0], points[i]![1] - points[j]![1]) <= r;
  const active = points.map((_, i) => {
    let deg = 0;
    for (let j = 0; j < n; j++) if (j !== i && near(i, j)) deg++;
    return deg >= k;
  });
  const edges: [number, number][] = [];
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) if (active[i] && active[j] && near(i, j)) edges.push([i, j]);
  return { active, edges };
}

/** The number of connected components of a graph on the vertices marked `active`. */
export function components(active: readonly boolean[], edges: readonly (readonly [number, number])[]): number {
  const parent = active.map((_, i) => i);
  const find = (i: number): number => (parent[i] === i ? i : (parent[i] = find(parent[i]!)));
  let count = active.filter(Boolean).length;
  for (const [i, j] of edges) {
    const a = find(i);
    const b = find(j);
    if (a !== b) {
      parent[a] = b;
      count--;
    }
  }
  return count;
}
