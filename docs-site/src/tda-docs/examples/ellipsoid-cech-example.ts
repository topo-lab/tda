/**
 * The data and the computation of the ellipsoidal Čech figure (EllipsoidCechExample.tsx): the twelve points of the
 * Ellipsoid complexes guide, their fitted ellipses (`ellipsoids`), the nerve `ellipsoidCechComplex` at radius r and
 * the flag complex `ellipsoidRipsComplex` at edge length 2r on the same ellipses, the flag complex's triangles that
 * are not in the nerve, and the diagram of `ellipsoidCechPersistence`. Pure apart from the module passed in, so
 * the integration test runs the figure's own call.
 */
import type * as Tda from "@topolab/tda";
import { cellsByDim, diagramPairs, type Cell, type Pair } from "./live-figure.ts";

const round5 = (x: number) => Math.round(x * 1e5) / 1e5;
const DELTA = [0, 0.09, -0.1, 0.22, 0.15, -0.07, -0.08, 0.11, -0.19, 0, -0.06, 0.01];

/** The guide's twelve points on the ellipse with semi-axes 2 and 1, at the angles 2π(i + delta[i]) / 12, rounded to 5 decimals. */
export const EC_POINTS: readonly (readonly [number, number])[] = DELTA.map((d, i) => [
  round5(2 * Math.cos((2 * Math.PI * (i + d)) / 12)),
  round5(Math.sin((2 * Math.PI * (i + d)) / 12)),
]);

/** The local PCA neighbourhood of the guide's example. */
export const NEIGHBORS = 4;
/** The largest radius `ellipsoidCechPersistence` is called with, as in the guide. */
export const PERSISTENCE_MAX_RADIUS = 3;

export const RADIUS_MIN = 0.3;
export const RADIUS_MAX = 2.4;
export const RADIUS_STEP = 0.01;
export const DEFAULT_RADIUS = 1.9;

export const AXES_CHOICES = [1, 2, 3] as const;
export const DEFAULT_AXES = 2;

/** minPersistence choices: keep every pair, or leave out the short bars. */
export const MIN_PERSISTENCE_CHOICES = [0, 0.01] as const;
export const DEFAULT_MIN_PERSISTENCE = 0;

export const DIAGRAM_MAX = 3;

/** One fitted ellipse, in world coordinates at unit scale. */
export interface Ellipse {
  center: [number, number];
  /** Angle of the dominant axis from the x axis, in radians. */
  angle: number;
  /** Semi-axes at unit scale, descending. */
  semiAxes: [number, number];
}

export interface EllipsoidCechResult {
  ellipses: Ellipse[];
  /** `ellipsoidCechComplex(maxRadius: r)` by dimension. */
  nerve: Cell[][];
  /** `ellipsoidRipsComplex(maxEdgeLength: 2r)` by dimension. */
  flag: Cell[][];
  /** The flag complex's triangles that the nerve does not have at r (their ellipses meet pairwise, not all three), first entered first. */
  flagOnly: Cell[];
  /** Essential H1 classes of each truncated complex: the loops open at r. */
  loops: { nerve: number; flag: number };
  /** The pairs of `ellipsoidCechPersistence(maxRadius: 3)`, H0 and H1. */
  pairs: Pair[];
}

const key = (c: Cell) => c.vertices.join("-");

function openLoops(tda: typeof Tda, complex: Parameters<typeof Tda.persistence>[0]): number {
  const h1 = tda.persistence(complex).pairs[1] ?? new Float64Array();
  let n = 0;
  for (let i = 1; i < h1.length; i += 2) if (h1[i] === Infinity) n++;
  return n;
}

/** Everything the figure draws at radius `r`, `axes` and `minPersistence`. */
export function computeEllipsoidCech(
  tda: typeof Tda,
  r: number,
  axes: number,
  minPersistence: number,
): EllipsoidCechResult {
  const points = tda.pointCloud(EC_POINTS);
  const fit = { neighbors: NEIGHBORS, axes };
  const ellipses = tda.ellipsoids(points, fit).map((e) => ({
    center: [e.center[0]!, e.center[1]!] as [number, number],
    angle: Math.atan2(e.frame[0]![1]!, e.frame[0]![0]!),
    semiAxes: [e.semiAxes[0]!, e.semiAxes[1]!] as [number, number],
  }));
  const nerveComplex = tda.ellipsoidCechComplex(points, { ...fit, maxRadius: r, maxSimplexDim: 2 });
  const flagComplex = tda.ellipsoidRipsComplex(points, { ...fit, maxEdgeLength: 2 * r, maxSimplexDim: 2 });
  const nerve = cellsByDim(nerveComplex);
  const flag = cellsByDim(flagComplex);
  const inNerve = new Set((nerve[2] ?? []).map(key));
  const flagOnly = (flag[2] ?? []).filter((c) => !inNerve.has(key(c))).sort((a, b) => a.value - b.value);
  const D = tda.ellipsoidCechPersistence(points, {
    ...fit,
    maxRadius: PERSISTENCE_MAX_RADIUS,
    maxSimplexDim: 2,
    minPersistence,
  });
  return {
    ellipses,
    nerve,
    flag,
    flagOnly,
    loops: { nerve: openLoops(tda, nerveComplex), flag: openLoops(tda, flagComplex) },
    pairs: diagramPairs(D.pairs, 1),
  };
}

const plural = (n: number, one: string, many: string) => `${n} ${n === 1 ? one : many}`;

/** The counts of a complex's 1- and 2-simplices in words: `43 edges, 59 triangles`. */
export function edgeTriangleText(cells: readonly Cell[][]): string {
  return `${plural(cells[1]?.length ?? 0, "edge", "edges")}, ${plural(cells[2]?.length ?? 0, "triangle", "triangles")}`;
}
