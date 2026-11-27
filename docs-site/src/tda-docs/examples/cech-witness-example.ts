/**
 * Pure data and geometry helpers for the Čech and witness guide figure (CechWitnessExample.tsx).
 * No DOM, no React, no colour.
 */

/**
 * Forty planar points forming two loops of different radii: 24 points on a larger left ring
 * (radius ~0.94 around (−0.68, 0)) and 16 points on a smaller right ring (radius ~0.52 around
 * (0.88, 0.06)). Stored as literal 3-decimal coordinates so every browser runs on the same input.
 */
export const CW_POINTS: readonly (readonly [number, number])[] = [
  [0.277, 0.067],
  [0.245, 0.319],
  [0.128, 0.545],
  [-0.056, 0.718],
  [-0.277, 0.827],
  [-0.508, 0.885],
  [-0.743, 0.903],
  [-0.983, 0.878],
  [-1.217, 0.795],
  [-1.419, 0.642],
  [-1.556, 0.427],
  [-1.613, 0.181],
  [-1.598, -0.064],
  [-1.532, -0.294],
  [-1.43, -0.506],
  [-1.289, -0.701],
  [-1.1, -0.862],
  [-0.867, -0.961],
  [-0.612, -0.973],
  [-0.37, -0.899],
  [-0.165, -0.763],
  [0, -0.591],
  [0.134, -0.397],
  [0.232, -0.177],
  [1.411, 0.162],
  [1.318, 0.349],
  [1.164, 0.479],
  [0.98, 0.545],
  [0.786, 0.55],
  [0.597, 0.49],
  [0.438, 0.359],
  [0.347, 0.17],
  [0.349, -0.042],
  [0.442, -0.229],
  [0.596, -0.359],
  [0.78, -0.425],
  [0.974, -0.43],
  [1.163, -0.37],
  [1.322, -0.239],
  [1.413, -0.05],
];

/** Default landmark count for the witness complex. */
export const DEFAULT_LANDMARKS = 12;
/** Minimum landmarks on the slider. */
export const LANDMARKS_MIN = 4;
/** Maximum landmarks on the slider. */
export const LANDMARKS_MAX = 24;

/** Default max squared relaxation `a` for the witness complex. */
export const DEFAULT_RELAXATION = 1.0;
/** Minimum relaxation on the slider. */
export const RELAXATION_MIN = 0.05;
/** Maximum relaxation on the slider. */
export const RELAXATION_MAX = 2.2;
/** Step size of the relaxation slider. */
export const RELAXATION_STEP = 0.05;

/** Radius at which Delaunay–Čech simplices are highlighted over the full Delaunay triangulation. */
export const CECH_PREVIEW_RADIUS = 0.3;

/** Fixed upper axis limit for the Delaunay–Čech persistence diagram (radius scale). */
export const CECH_DIAGRAM_MAX = 1.0;

/** Fixed upper axis limit for the witness persistence diagram (squaredRelaxation scale). */
export const WITNESS_DIAGRAM_MAX = 2.2;

/** Fresh copy of the 2D rows for `pointCloud()`. */
export function cwRows(): number[][] {
  return CW_POINTS.map((p) => [p[0], p[1]]);
}

/**
 * Deterministic farthest-point sampling from index 0 on squared Euclidean distances, breaking exact
 * ties to the smallest point index. Matches `witnessComplex`'s internal landmark selection order.
 */
export function farthestPointLandmarks(points: readonly (readonly [number, number])[], count: number): number[] {
  const n = points.length;
  const k = Math.min(Math.max(count, 0), n);
  if (k === 0) return [];
  const chosen: number[] = [0];
  const used = new Uint8Array(n);
  used[0] = 1;
  const dist2 = (a: readonly [number, number], b: readonly [number, number]) => {
    const dx = a[0] - b[0];
    const dy = a[1] - b[1];
    return dx * dx + dy * dy;
  };
  const minD = points.map((p) => dist2(p, points[0]!));

  while (chosen.length < k) {
    let best = -1;
    let bestD = -1;
    for (let i = 0; i < n; i++) {
      if (used[i]) continue;
      if (best === -1 || minD[i]! > bestD) {
        best = i;
        bestD = minD[i]!;
      }
    }
    chosen.push(best);
    used[best] = 1;
    const latest = points[best]!;
    for (let i = 0; i < n; i++) {
      if (used[i]) continue;
      const d = dist2(points[i]!, latest);
      if (d < minD[i]!) minD[i] = d;
    }
  }
  return chosen;
}

export interface Edge2D {
  u: number;
  v: number;
  filtration: number;
}

export interface Triangle2D {
  u: number;
  v: number;
  w: number;
  filtration: number;
}

export interface Pair {
  dim: number;
  birth: number;
  death: number;
}

export interface ComplexSummary {
  edges: Edge2D[];
  triangles: Triangle2D[];
  simplexCount: number;
  pairs: Pair[];
  scale: string;
}

/** Extract edges and triangles from a CSR complex returned by `cechPersistence` or `witnessComplex`. */
export function extractComplex2D(complex: {
  vertices: ArrayLike<number>;
  offsets: ArrayLike<number>;
  filtrations: ArrayLike<number>;
}): { edges: Edge2D[]; triangles: Triangle2D[]; simplexCount: number } {
  const edges: Edge2D[] = [];
  const triangles: Triangle2D[] = [];
  const n = complex.filtrations.length;
  for (let i = 0; i < n; i++) {
    const a = complex.offsets[i]!;
    const b = complex.offsets[i + 1]!;
    const f = complex.filtrations[i]!;
    const len = b - a;
    if (len === 2) {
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
  return { edges, triangles, simplexCount: n };
}

/** Flatten diagram pairs up to `maxDim` (default 1 for planar points, omitting 2-skeleton truncation classes). */
export function extractPairs(pairs: ArrayLike<number>[], maxDim = 1): Pair[] {
  const out: Pair[] = [];
  pairs.forEach((flat, dim) => {
    if (dim > maxDim) return;
    const own: Pair[] = [];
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

/** Format a number rounded to `digits` decimals, turning −0 into 0 and Infinity into ∞. */
export function fmt(x: number, digits = 3): string {
  if (x === Infinity) return "∞";
  if (Object.is(x, -0) || Math.abs(x) < 0.5 * 10 ** -digits) return (0).toFixed(digits);
  return x.toFixed(digits);
}

/** Format an axis tick without trailing zeroes. */
export function fmtTick(x: number): string {
  if (Object.is(x, -0) || Math.abs(x) < 1e-9) return "0";
  return Number(x.toFixed(2)).toString();
}
