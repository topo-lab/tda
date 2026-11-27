/**
 * Pure data and geometry helpers for the Alpha complex guide figure (AlphaComplexExample.tsx).
 * No DOM, no React, no colour.
 */

/**
 * Fourteen planar points (x, y, 0) in general position: an asymmetric eleven-point loop, one interior
 * point on the right (index 11, whose weight the slider varies), and two close neighbours (indices 12
 * and 13) whose power cells empty as that weight grows.
 */
export const ALPHA_POINTS: readonly (readonly [number, number, number])[] = [
  [1.01, 0.03, 0],
  [0.82, 0.57, 0],
  [0.39, 0.92, 0],
  [-0.17, 0.98, 0],
  [-0.67, 0.74, 0],
  [-0.97, 0.25, 0],
  [-0.94, -0.31, 0],
  [-0.62, -0.78, 0],
  [-0.11, -0.99, 0],
  [0.44, -0.89, 0],
  [0.85, -0.52, 0],
  [0.43, 0.04, 0],
  [0.73, 0.16, 0],
  [0.77, -0.21, 0],
];

/** Index of the point whose weight the reader controls. */
export const WEIGHTED_INDEX = 11;

/** Initial squared radius t (in the middle of the unweighted H1 loop). */
export const DEFAULT_T = 0.25;

/** Initial weight on the highlighted point (0 = unweighted). */
export const DEFAULT_W = 0;

/** Upper bound of the weight slider. */
export const W_MAX = 0.7;

/** Upper bound of the squared-radius slider. */
export const T_MAX = 0.6;

/** Geometry panel viewBox dimensions and coordinate projection parameters. */
export const COMPLEX_W = 320;
export const COMPLEX_H = 260;
export const COMPLEX_PAD = 14;
export const COMPLEX_SPAN = 1.48;
export const COMPLEX_SCALE = (Math.min(COMPLEX_W, COMPLEX_H) / 2 - COMPLEX_PAD) / COMPLEX_SPAN;

/** Linear map from domain `[d0, d1]` to range `[r0, r1]`. */
export function scale(d0: number, d1: number, r0: number, r1: number): (x: number) => number {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}

/** Project a planar point `(x, y)` (or `(x, y, 0)`) into the geometry panel SVG coordinate system. */
export function projectComplexPoint(
  p: readonly [number, number] | readonly [number, number, number],
): [number, number] {
  return [COMPLEX_W / 2 + p[0] * COMPLEX_SCALE, COMPLEX_H / 2 - p[1] * COMPLEX_SCALE];
}

export type PairStatus = "pending" | "active" | "destroyed";

/** Classify a persistence pair relative to squared radius `t` (active when `birth <= t < death`). */
export function pairStatus(p: DiagramPair, t: number): PairStatus {
  if (t < p.birth) return "pending";
  if (p.death === Infinity || t < p.death) return "active";
  return "destroyed";
}

/** Fresh copy of the point rows for `pointCloud()`. */
export function alphaRows(): number[][] {
  return ALPHA_POINTS.map((p) => [p[0], p[1], p[2]]);
}

/** Weight array for `alphaComplex`: `w` on {@link WEIGHTED_INDEX}, 0 elsewhere. */
export function weightsFor(w: number): number[] {
  return ALPHA_POINTS.map((_, i) => (i === WEIGHTED_INDEX ? w : 0));
}

export interface AlphaEdge {
  u: number;
  v: number;
  filtration: number;
}

export interface AlphaTriangle {
  u: number;
  v: number;
  w: number;
  filtration: number;
}

export interface DiagramPair {
  dim: number;
  birth: number;
  death: number;
}

export interface AlphaSnapshot {
  vertexBirth: (number | null)[];
  hidden: number[];
  edges: AlphaEdge[];
  triangles: AlphaTriangle[];
  simplexCount: number;
  pairs: DiagramPair[];
  scale: string;
  ms: number;
}

/** Extract vertices, hidden indices, edges and triangles from the CSR complex of `alphaComplex`. */
export function extractAlphaSimplices(
  complex: {
    vertices: ArrayLike<number>;
    offsets: ArrayLike<number>;
    filtrations: ArrayLike<number>;
  },
  pointCount: number,
): Pick<AlphaSnapshot, "vertexBirth" | "hidden" | "edges" | "triangles" | "simplexCount"> {
  const vertexBirth: (number | null)[] = Array.from({ length: pointCount }, () => null);
  const edges: AlphaEdge[] = [];
  const triangles: AlphaTriangle[] = [];
  const n = complex.filtrations.length;

  for (let i = 0; i < n; i++) {
    const a = complex.offsets[i]!;
    const b = complex.offsets[i + 1]!;
    const f = complex.filtrations[i]!;
    const len = b - a;
    if (len === 1) {
      vertexBirth[complex.vertices[a]!] = f;
    } else if (len === 2) {
      edges.push({ u: complex.vertices[a]!, v: complex.vertices[a + 1]!, filtration: f });
    } else if (len === 3) {
      triangles.push({
        u: complex.vertices[a]!,
        v: complex.vertices[a + 1]!,
        w: complex.vertices[a + 2]!,
        filtration: f,
      });
    }
  }

  const hidden: number[] = [];
  for (let i = 0; i < pointCount; i++) {
    if (vertexBirth[i] === null) hidden.push(i);
  }

  return { vertexBirth, hidden, edges, triangles, simplexCount: n };
}

/** Flatten diagram pair arrays into objects, sorted by dimension then descending persistence. */
export function extractDiagramPairs(pairs: ArrayLike<number>[]): DiagramPair[] {
  const out: DiagramPair[] = [];
  pairs.forEach((flat, dim) => {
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
  });
  return out;
}

/** Count simplices present in the alpha complex at squared radius `t`. */
export function countSimplicesAt(
  snap: Pick<AlphaSnapshot, "vertexBirth" | "edges" | "triangles">,
  t: number,
): { vertices: number; edges: number; triangles: number } {
  let vertices = 0;
  for (const b of snap.vertexBirth) {
    if (b !== null && b <= t) vertices++;
  }
  let edges = 0;
  for (const e of snap.edges) {
    if (e.filtration <= t) edges++;
  }
  let triangles = 0;
  for (const tr of snap.triangles) {
    if (tr.filtration <= t) triangles++;
  }
  return { vertices, edges, triangles };
}

/** Compute clean axis bounds and evenly spaced ticks for the persistence diagram. */
export function diagramAxis(w: number, maxFiniteDeath: number): { lo: number; hi: number; ticks: number[] } {
  const lo = w > 0 ? -Math.ceil(w * 10) / 10 : 0;
  const hi = Math.max(T_MAX, Math.ceil(maxFiniteDeath * 10) / 10);
  const span = hi - lo;
  const step = span <= 0.7 ? 0.2 : span <= 1.1 ? 0.3 : 0.4;
  const ticks: number[] = [];
  const start = Math.ceil((lo - 1e-9) / step) * step;
  for (let v = start; v <= hi + 1e-9; v += step) {
    const rounded = Math.round(v * 100) / 100;
    if (rounded >= lo - 1e-9 && rounded <= hi + 1e-9) ticks.push(Object.is(rounded, -0) ? 0 : rounded);
  }
  if (!ticks.includes(0) && lo < 0 && hi > 0) {
    ticks.push(0);
    ticks.sort((a, b) => a - b);
  }
  return { lo, hi, ticks };
}

/** Format a number rounded to `digits` decimals, turning −0 into 0 and Infinity into ∞. */
export function fmt(x: number, digits = 3): string {
  if (x === Infinity) return "∞";
  if (Object.is(x, -0) || Math.abs(x) < 0.5 * 10 ** -digits) return (0).toFixed(digits);
  return x.toFixed(digits);
}

/** Format a tick label without trailing zeroes. */
export function fmtTick(x: number): string {
  if (Object.is(x, -0) || Math.abs(x) < 1e-9) return "0";
  return Number(x.toFixed(2)).toString();
}
