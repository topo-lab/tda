/**
 * Pure helpers and sample data for the Wing complex guide figure (WingExample.tsx).
 * Twenty-four planar points sampled along a non-convex bean curve whose curvature varies from sharp
 * convex lobes to a concave top dimple (with two inflection points), rounded to three decimals so
 * every browser and JavaScript engine feeds the exact same coordinates to `@topolab/tda`.
 * No DOM, no colour.
 */

export const POINTS_COUNT = 24;

/** Nearest-neighbour count `k` passed to `wings` and `wingPersistence` for osculating-circle normals. */
export const NORMALS_K = 6;

/** Spine ratio `q` (spine half-length over wing length). */
export const SPINE_RATIO = 1 / 3;

/** Wing angle slider bounds in degrees (`theta` in `(0, π/2]`). */
export const MIN_THETA_DEG = 35;
export const MAX_THETA_DEG = 90;
export const THETA_STEP_DEG = 5;
export const DEFAULT_THETA_DEG = 60;

/** Wing scale slider bounds (`ε`). */
export const EPS_MAX = 1.6;
export const EPS_STEP = 0.01;
export const DEFAULT_EPS = 0.4;

/** Diagram axis ticks on `[0, EPS_MAX]`. */
export const DIAGRAM_TICKS = [0, 0.4, 0.8, 1.2, 1.6] as const;

/** Geometry and persistence diagram SVG viewport dimensions and diagram padding. */
export const W = 360;
export const H = 250;
export const PAD = { l: 38, r: 14, t: 22, b: 34 } as const;

/** Isotropic world-to-SVG projection centered on the bean curve (72 px per world unit). */
export const WORLD_SCALE = 72;
export const WORLD_Y_MID = -0.35;
export const NORMAL_TICK_LEN = 0.2;

/** Maps world x to geometry SVG x. */
export function sxWorld(x: number): number {
  return W / 2 + x * WORLD_SCALE;
}

/** Maps y-up world y to y-down geometry SVG y centered on `WORLD_Y_MID`. */
export function syWorld(y: number): number {
  return H / 2 - (y - WORLD_Y_MID) * WORLD_SCALE;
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

export interface WingRecord {
  point: [number, number];
  normal: [number, number];
  normalSource: string;
  curvatureRadius: number;
  neighborhoodScale: number;
  outline: [number, number][];
}

export interface CurvatureSummary {
  minRadius: number;
  maxRadius: number;
  sources: Record<string, number>;
}

const round3 = (v: number) => Math.round(v * 1000) / 1000;

/**
 * Twenty-four points on `(1.7 cos t, 0.95 sin t + 0.45 cos 2t)`, rounded to three decimals.
 * The two lobes have small radius of curvature, while the upper indentation reverses curvature
 * across two inflection points.
 */
export function sampleBean(): [number, number][] {
  const rows: [number, number][] = [];
  for (let i = 0; i < POINTS_COUNT; i++) {
    const t = (2 * Math.PI * i) / POINTS_COUNT;
    rows.push([round3(1.7 * Math.cos(t)), round3(0.95 * Math.sin(t) + 0.45 * Math.cos(2 * t))]);
  }
  return rows;
}

/** Converts degrees to radians. */
export function degToRad(deg: number): number {
  return (deg * Math.PI) / 180;
}

/** Extracts 1-simplices (edges) and 2-simplices (triangles) with their `ε` filtration values. */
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

/** Flattens H0 and H1 pairs from a persistence diagram, longest first within each dimension. */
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

/** Summarizes the finite curvature radii and normal provenance across all fitted wings. */
export function curvatureSummary(wingList: readonly WingRecord[]): CurvatureSummary {
  let minRadius = Infinity;
  let maxRadius = 0;
  const sources: Record<string, number> = {};
  for (const w of wingList) {
    sources[w.normalSource] = (sources[w.normalSource] ?? 0) + 1;
    if (Number.isFinite(w.curvatureRadius)) {
      if (w.curvatureRadius < minRadius) minRadius = w.curvatureRadius;
      if (w.curvatureRadius > maxRadius) maxRadius = w.curvatureRadius;
    }
  }
  return { minRadius, maxRadius, sources };
}

/** Formats the six vertices `point + eps * outline[v]` as an SVG `<polygon points>` attribute. */
export function wingPolygonPoints(
  wing: WingRecord,
  eps: number,
  sx: (x: number) => number,
  sy: (y: number) => number,
): string {
  return wing.outline
    .map(
      (v) =>
        `${sx(wing.point[0] + eps * v[0]).toFixed(1)},${sy(wing.point[1] + eps * v[1]).toFixed(1)}`,
    )
    .join(" ");
}

/** Builds one SVG `d` path string for all edges with filtration `<= eps`. */
export function edgesPath(
  edges: readonly Edge[],
  points: readonly [number, number][],
  eps: number,
  sx: (x: number) => number,
  sy: (y: number) => number,
): string {
  const parts: string[] = [];
  for (const e of edges) {
    if (e.f > eps) continue;
    const pu = points[e.u]!;
    const pv = points[e.v]!;
    parts.push(`M${sx(pu[0]).toFixed(1)},${sy(pu[1]).toFixed(1)}L${sx(pv[0]).toFixed(1)},${sy(pv[1]).toFixed(1)}`);
  }
  return parts.join("");
}

/** Builds one SVG `d` path string for all triangles with filtration `<= eps`. */
export function trianglesPath(
  triangles: readonly Triangle[],
  points: readonly [number, number][],
  eps: number,
  sx: (x: number) => number,
  sy: (y: number) => number,
): string {
  const parts: string[] = [];
  for (const t of triangles) {
    if (t.f > eps) continue;
    const pa = points[t.a]!;
    const pb = points[t.b]!;
    const pc = points[t.c]!;
    parts.push(
      `M${sx(pa[0]).toFixed(1)},${sy(pa[1]).toFixed(1)}L${sx(pb[0]).toFixed(1)},${sy(pb[1]).toFixed(1)}L${sx(pc[0]).toFixed(1)},${sy(pc[1]).toFixed(1)}Z`,
    );
  }
  return parts.join("");
}

/** Counts edges and triangles present at scale `<= eps`. */
export function countSimplicesAt(simplices: Simplices2D, eps: number): { edges: number; triangles: number } {
  let edges = 0;
  let triangles = 0;
  for (const e of simplices.edges) if (e.f <= eps) edges++;
  for (const t of simplices.triangles) if (t.f <= eps) triangles++;
  return { edges, triangles };
}

/** Formats a number to `digits` decimals, printing `∞` for Infinity and `0.000` for `-0`. */
export function fmt(x: number, digits = 3): string {
  if (x === Infinity) return "∞";
  if (Object.is(x, -0) || x === 0) return (0).toFixed(digits);
  return x.toFixed(digits);
}
