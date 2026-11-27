/**
 * Pure helpers and sample data for the Ellipsoid complexes guide figure (EllipsoidExample.tsx).
 * Twenty points sampled around an elongated planar ellipse (semi-axes 2.0 and 0.7), rounded to
 * three decimals so every browser and JavaScript engine feeds the exact same coordinates to
 * `@topolab/tda`. No DOM, no colour.
 */

export const POINTS_COUNT = 20;
export const ELLIPSE_A = 2.0;
export const ELLIPSE_B = 0.7;

/** Local PCA neighbourhood size passed to `ellipsoids` and `ellipsoidRipsPersistence`. */
export const NEIGHBORS = 5;

/** Axis ratio slider bounds (`axes` option: semi-axes are `[1, 1 / q]`). */
export const MIN_AXES = 1;
export const MAX_AXES = 3;
export const AXES_STEP = 0.25;
export const DEFAULT_AXES = 2;

/** Edge-length scale slider bounds and initial position. */
export const SCALE_MAX = 4.2;
export const SCALE_STEP = 0.02;
export const DEFAULT_SCALE = 1.6;

/** Diagram axis tick values on `[0, SCALE_MAX]`. */
export const DIAGRAM_TICKS = [0, 1, 2, 3, 4] as const;

/** World bounds for the 360 x 210 geometry viewports (isotropic 60 px per world unit). */
export const WORLD = { xMin: -3.0, xMax: 3.0, yMin: -1.75, yMax: 1.75 } as const;

/** Geometry and persistence diagram SVG viewport dimensions and diagram padding. */
export const GW = 360;
export const GH = 210;
export const DW = 360;
export const DH = 250;
export const DPAD = { l: 38, r: 14, t: 22, b: 34 } as const;

/** Isotropic pixels per world unit in the geometry viewports. */
export const WORLD_SCALE = GW / (WORLD.xMax - WORLD.xMin);

/** Maps world x in `[WORLD.xMin, WORLD.xMax]` to geometry SVG x in `[0, GW]`. */
export function sxWorld(x: number): number {
  return ((x - WORLD.xMin) / (WORLD.xMax - WORLD.xMin)) * GW;
}

/** Maps y-up world y in `[WORLD.yMin, WORLD.yMax]` to y-down geometry SVG y in `[GH, 0]`. */
export function syWorld(y: number): number {
  return ((WORLD.yMax - y) / (WORLD.yMax - WORLD.yMin)) * GH;
}

/** Linear scale mapping `[d0, d1]` to `[r0, r1]`. */
export function linear(d0: number, d1: number, r0: number, r1: number): (x: number) => number {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}

export interface DiagramPair {
  dim: number;
  birth: number;
  death: number;
}

export interface Edge {
  u: number;
  v: number;
  f: number;
}

export interface Triangle {
  a: number;
  b: number;
  c: number;
  f: number;
}

export interface Simplices2D {
  edges: Edge[];
  triangles: Triangle[];
}

export interface FittedEllipsoid {
  center: [number, number];
  frame0: [number, number];
  semiAxes: [number, number];
}

const round3 = (v: number) => Math.round(v * 1000) / 1000;

/** Twenty points around the ellipse `(2 cos t, 0.7 sin t)`, rounded to three decimals. */
export function sampleEllipse(): [number, number][] {
  const rows: [number, number][] = [];
  for (let i = 0; i < POINTS_COUNT; i++) {
    const t = (2 * Math.PI * i) / POINTS_COUNT;
    rows.push([round3(ELLIPSE_A * Math.cos(t)), round3(ELLIPSE_B * Math.sin(t))]);
  }
  return rows;
}

/** Extracts 1-simplices (edges) and 2-simplices (triangles) with their filtration values. */
export function extractSimplices(complex: {
  vertices: ArrayLike<number>;
  offsets: ArrayLike<number>;
  filtrations: ArrayLike<number>;
}): Simplices2D {
  const edges: Edge[] = [];
  const triangles: Triangle[] = [];
  const n = complex.filtrations.length;
  for (let i = 0; i < n; i++) {
    const start = complex.offsets[i]!;
    const end = complex.offsets[i + 1]!;
    const len = end - start;
    const f = complex.filtrations[i]!;
    if (len === 2) {
      edges.push({ u: complex.vertices[start]!, v: complex.vertices[start + 1]!, f });
    } else if (len === 3) {
      triangles.push({
        a: complex.vertices[start]!,
        b: complex.vertices[start + 1]!,
        c: complex.vertices[start + 2]!,
        f,
      });
    }
  }
  return { edges, triangles };
}

/** Flattens H0 and H1 pairs from a persistence diagram's `pairs` arrays, longest first within each dimension. */
export function extractPairs(pairs: readonly ArrayLike<number>[]): DiagramPair[] {
  const out: DiagramPair[] = [];
  const maxDim = Math.min(pairs.length, 2);
  for (let dim = 0; dim < maxDim; dim++) {
    const flat = pairs[dim]!;
    const own: DiagramPair[] = [];
    for (let i = 0; i + 1 < flat.length; i += 2) {
      own.push({ dim, birth: flat[i]!, death: flat[i + 1]! });
    }
    own.sort((a, b) => {
      const pa = a.death === Infinity ? Number.POSITIVE_INFINITY : a.death - a.birth;
      const pb = b.death === Infinity ? Number.POSITIVE_INFINITY : b.death - b.birth;
      return pb - pa;
    });
    out.push(...own);
  }
  return out;
}

/** Longest finite pair in dimension `dim`, or `null` when none exists. */
export function longestFinite(pairs: readonly DiagramPair[], dim: number): DiagramPair | null {
  let best: DiagramPair | null = null;
  let bestLen = -1;
  for (const p of pairs) {
    if (p.dim !== dim || p.death === Infinity) continue;
    const len = p.death - p.birth;
    if (len > bestLen) {
      best = p;
      bestLen = len;
    }
  }
  return best;
}

/**
 * Rotation angle in degrees for an SVG `<ellipse>` whose major axis lies along `frame0` in
 * y-up world coordinates (converted to SVG's y-down coordinate system).
 */
export function ellipsoidSvgAngleDeg(frame0: readonly [number, number]): number {
  return (Math.atan2(-frame0[1], frame0[0]) * 180) / Math.PI;
}

/** Formats a number to `digits` decimals, printing `∞` for Infinity and `0.000` for `-0`. */
export function fmt(x: number, digits = 3): string {
  if (x === Infinity) return "∞";
  if (Object.is(x, -0) || x === 0) return (0).toFixed(digits);
  return x.toFixed(digits);
}

/** Builds one SVG `d` path string for all edges with filtration `<= f`. */
export function edgesPath(
  edges: readonly Edge[],
  points: readonly [number, number][],
  f: number,
  sx: (x: number) => number,
  sy: (y: number) => number,
): string {
  const parts: string[] = [];
  for (const e of edges) {
    if (e.f > f) continue;
    const pu = points[e.u]!;
    const pv = points[e.v]!;
    parts.push(`M${sx(pu[0]).toFixed(1)},${sy(pu[1]).toFixed(1)}L${sx(pv[0]).toFixed(1)},${sy(pv[1]).toFixed(1)}`);
  }
  return parts.join("");
}

/** Builds one SVG `d` path string for all triangles with filtration `<= f`. */
export function trianglesPath(
  triangles: readonly Triangle[],
  points: readonly [number, number][],
  f: number,
  sx: (x: number) => number,
  sy: (y: number) => number,
): string {
  const parts: string[] = [];
  for (const t of triangles) {
    if (t.f > f) continue;
    const pa = points[t.a]!;
    const pb = points[t.b]!;
    const pc = points[t.c]!;
    parts.push(
      `M${sx(pa[0]).toFixed(1)},${sy(pa[1]).toFixed(1)}L${sx(pb[0]).toFixed(1)},${sy(pb[1]).toFixed(1)}L${sx(pc[0]).toFixed(1)},${sy(pc[1]).toFixed(1)}Z`,
    );
  }
  return parts.join("");
}
