/**
 * Pure helpers for the Box filtration guide figure (BoxFiltrationExample.tsx).
 * Holds the default planar point cloud, simplex filtering at a given step,
 * diagram pair grouping, and number formatting. No DOM, no colour.
 */

/**
 * Twelve points around the unit circle, stored as exact 3-decimal literals so every
 * JavaScript engine passes identical coordinates to `boxFiltrationPersistence`.
 */
export const DEFAULT_POINTS: readonly (readonly [number, number])[] = [
  [1, 0],
  [0.866, 0.5],
  [0.5, 0.866],
  [0, 1],
  [-0.5, 0.866],
  [-0.866, 0.5],
  [-1, 0],
  [-0.866, -0.5],
  [-0.5, -0.866],
  [0, -1],
  [0.5, -0.866],
  [0.866, -0.5],
];

/** Default growth increment π (grid spacing). */
export const DEFAULT_STEP_SIZE = 0.1;

/** Default growth aggressiveness α in [0, 1]. */
export const DEFAULT_GROWTH = 0.5;

/** Default step j shown initially: the H1 loop [0.9, 1.4) is created here with asymmetric boxes. */
export const DEFAULT_STEP = 9;

/** Coordinate bounds of the planar viewport. */
export const WORLD_MIN = -1.65;
export const WORLD_MAX = 1.65;

/** Allowed range for dragged point coordinates so boxes stay visible in the plot. */
export const DRAG_LIMIT = 1.25;

/** One persistence pair returned by `boxFiltrationPersistence` in H0 or H1. */
export interface BoxPair {
  dim: 0 | 1;
  birth: number;
  /** `Infinity` for an essential class. */
  death: number;
}

/** Identical `(dim, birth, death)` points collapsed with their multiplicity. */
export interface GroupedBoxPair extends BoxPair {
  count: number;
}

/** Minimal slice of `BoxFiltration` needed to render boxes and nerve simplices. */
export interface BoxComplexSlice {
  vertices: Int32Array;
  offsets: Uint32Array;
  filtrations: Float64Array;
  numSteps: number;
  stepSize: number;
  growth: number;
  maxBirthStep: number;
  numEdges: number;
  boxes: { lower: number[]; upper: number[] }[][];
  iterationCapHits: number;
}

/** Fresh mutable copy of the default planar point cloud. */
export function defaultPoints(): [number, number][] {
  return DEFAULT_POINTS.map(([x, y]) => [x, y]);
}

/** Clamp and round a dragged point coordinate to three decimal places. */
export function clampPoint(x: number, y: number): [number, number] {
  const clamp = (v: number) => Math.round(Math.min(DRAG_LIMIT, Math.max(-DRAG_LIMIT, v)) * 1000) / 1000;
  return [clamp(x), clamp(y)];
}

/** Scale value at integer step `j`: `j · stepSize`, matching the package's double product. */
export function stepValue(step: number, stepSize: number): number {
  return step * stepSize;
}

/** Extract H0 and H1 pairs from a `Diagram`'s flat `pairs` arrays, longest persistence first per dimension. */
export function extractBoxPairs(pairs: readonly ArrayLike<number>[]): BoxPair[] {
  const out: BoxPair[] = [];
  for (const dim of [0, 1] as const) {
    const flat = pairs[dim];
    if (!flat) continue;
    const own: BoxPair[] = [];
    for (let i = 0; i + 1 < flat.length; i += 2) {
      own.push({ dim, birth: flat[i]!, death: flat[i + 1]! });
    }
    own.sort((a, b) => {
      const pa = a.death === Infinity ? Number.POSITIVE_INFINITY : a.death - a.birth;
      const pb = b.death === Infinity ? Number.POSITIVE_INFINITY : b.death - b.birth;
      if (pb !== pa) return pb - pa;
      if (a.birth !== b.birth) return a.birth - b.birth;
      return a.death - b.death;
    });
    out.push(...own);
  }
  return out;
}

/** Group identical `(dim, birth, death)` points with multiplicity count. */
export function groupBoxPairs(pairs: readonly BoxPair[]): GroupedBoxPair[] {
  const map = new Map<string, GroupedBoxPair>();
  for (const p of pairs) {
    const key = `${p.dim}:${p.birth.toFixed(6)}:${p.death === Infinity ? "inf" : p.death.toFixed(6)}`;
    const existing = map.get(key);
    if (existing) existing.count += 1;
    else map.set(key, { ...p, count: 1 });
  }
  return [...map.values()];
}

/** Whether a persistence pair is active at scale `val`: `birth <= val < death` (within floating-point tolerance). */
export function isBoxPairActive(pair: BoxPair, val: number): boolean {
  const eps = 1e-12;
  return pair.birth <= val + eps && (pair.death === Infinity || val < pair.death - eps);
}

/** Extract edges (1-simplices) and triangles (2-simplices) present at integer `step`. */
export function activeSimplicesAt(
  complex: Pick<BoxComplexSlice, "vertices" | "offsets" | "filtrations" | "stepSize">,
  step: number,
): { edges: [number, number][]; triangles: [number, number, number][] } {
  const cutoff = stepValue(step, complex.stepSize) + 1e-12;
  const edges: [number, number][] = [];
  const triangles: [number, number, number][] = [];
  const n = complex.filtrations.length;
  for (let i = 0; i < n; i++) {
    if (complex.filtrations[i]! > cutoff) break;
    const a = complex.offsets[i]!;
    const b = complex.offsets[i + 1]!;
    const len = b - a;
    if (len === 2) {
      edges.push([complex.vertices[a]!, complex.vertices[a + 1]!]);
    } else if (len === 3) {
      triangles.push([complex.vertices[a]!, complex.vertices[a + 1]!, complex.vertices[a + 2]!]);
    }
  }
  return { edges, triangles };
}

/** Format a number rounded to at most 3 decimal places (`∞` for Infinity, `0` for −0). */
export function fmtBoxNum(x: number): string {
  if (x === Infinity) return "∞";
  if (Object.is(x, -0) || Math.abs(x) < 1e-12) return "0";
  return Number(x.toFixed(3)).toString();
}

/** Nice axis ticks on `[0, max]` spaced in multiples of `stepSize`. */
export function gridTicks(numSteps: number, stepSize: number): number[] {
  const stride = numSteps <= 10 ? 2 : numSteps <= 20 ? 4 : Math.ceil(numSteps / 5);
  const ticks: number[] = [];
  for (let j = 0; j <= numSteps; j += stride) {
    ticks.push(stepValue(j, stepSize));
  }
  if (ticks[ticks.length - 1] !== stepValue(numSteps, stepSize)) {
    const last = stepValue(numSteps, stepSize);
    if (last - ticks[ticks.length - 1]! >= stride * stepSize * 0.45) {
      ticks.push(last);
    }
  }
  return ticks;
}

/** Linear scale mapping domain `[d0, d1]` to range `[r0, r1]`. */
export function scale(d0: number, d1: number, r0: number, r1: number): (x: number) => number {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}
