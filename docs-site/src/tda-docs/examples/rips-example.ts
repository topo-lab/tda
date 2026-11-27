/**
 * Pure helpers for the interactive Vietoris–Rips figure (`RipsExample.tsx`).
 * No DOM, no colours: point cloud presets, CSR simplex extraction from `ripsComplex`,
 * barcode preparation from `ripsPersistence`, and axis tick helpers.
 */

export type Point2D = [number, number];
export type RepKind = "cycles" | "cocycles";

export interface RipsEdge {
  u: number;
  v: number;
  filtration: number;
}

export interface RipsTriangle {
  a: number;
  b: number;
  c: number;
  filtration: number;
}

export interface Bar {
  dim: number;
  /** Index of this pair within `diagram.pairs[dim]`, matching `RipsRepresentative.pairIndex`. */
  pairIndex: number;
  birth: number;
  death: number;
}

export interface RepData {
  dim: number;
  pairIndex: number;
  birth: number;
  death: number;
  simplices: [number, number][];
  coefficients: number[];
  vertices: number[];
}

/** Number of points in the cloud. */
export const POINT_COUNT = 20;

/** Initial edge-length threshold: inside the initial cloud's main H1 interval [0.576, 1.609). */
export const INITIAL_SCALE = 0.75;

/** Half-width of the point cloud's coordinate window `[-DOMAIN_HALF, DOMAIN_HALF]`. */
export const DOMAIN_HALF = 1.42;

/** Maximum magnitude of a dragged coordinate so every point stays inside the frame. */
export const DRAG_LIMIT = 1.32;

/**
 * Initial 20-point noisy circle, stored as three-decimal literals so every JavaScript engine
 * passes identical coordinates to WebAssembly and obtains identical persistence pairs.
 */
export const INITIAL_POINTS: readonly (readonly [number, number])[] = [
  [1.147, -0.066],
  [1.088, 0.384],
  [0.974, 0.569],
  [0.514, 0.663],
  [0.467, 1.077],
  [-0.105, 1.006],
  [-0.304, 0.971],
  [-0.667, 0.875],
  [-0.819, 0.521],
  [-1.07, 0.354],
  [-0.993, 0.03],
  [-1.062, -0.242],
  [-0.725, -0.613],
  [-0.755, -0.898],
  [-0.381, -0.907],
  [-0.008, -0.859],
  [0.237, -1.016],
  [0.54, -0.657],
  [0.949, -0.656],
  [0.964, -0.369],
];

/** Fresh mutable copy of {@link INITIAL_POINTS}. */
export function initialPoints(): Point2D[] {
  return INITIAL_POINTS.map(([x, y]) => [x, y]);
}

/** Deterministic PRNG (32-bit LCG) producing a fresh 20-point noisy circle in `[-1.25, 1.25]^2`. */
export function sampleNoisyCircle(seed: number, count = POINT_COUNT): Point2D[] {
  let state = (seed >>> 0) || 1;
  const next = () => {
    state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
    return state / 4294967296;
  };
  const points: Point2D[] = [];
  for (let i = 0; i < count; i++) {
    const theta = (2 * Math.PI * i) / count + (next() - 0.5) * 0.22;
    const r = 1.0 + (next() - 0.5) * 0.36;
    points.push([round3(r * Math.cos(theta)), round3(r * Math.sin(theta))]);
  }
  return points;
}

/** Rounds a number to three decimal places, turning `-0` into `0`. */
export function round3(v: number): number {
  const r = Math.round(v * 1000) / 1000;
  return Object.is(r, -0) ? 0 : r;
}

/** Clamps a dragged coordinate inside `[-DRAG_LIMIT, DRAG_LIMIT]` and rounds to three decimals. */
export function clampCoord(v: number): number {
  return round3(Math.min(DRAG_LIMIT, Math.max(-DRAG_LIMIT, v)));
}

/**
 * Extracts edges (1-simplices) and triangles (2-simplices) directly from the CSR arrays
 * returned by `ripsComplex(..., { maxSimplexDim: 2 })`, keeping each simplex's exact filtration value.
 */
export function extractSimplices(complex: {
  vertices: ArrayLike<number>;
  offsets: ArrayLike<number>;
  filtrations: ArrayLike<number>;
}): { edges: RipsEdge[]; triangles: RipsTriangle[] } {
  const edges: RipsEdge[] = [];
  const triangles: RipsTriangle[] = [];
  const count = complex.filtrations.length;
  for (let i = 0; i < count; i++) {
    const start = complex.offsets[i]!;
    const len = complex.offsets[i + 1]! - start;
    const filtration = complex.filtrations[i]!;
    if (len === 2) {
      edges.push({
        u: complex.vertices[start]!,
        v: complex.vertices[start + 1]!,
        filtration,
      });
    } else if (len === 3) {
      triangles.push({
        a: complex.vertices[start]!,
        b: complex.vertices[start + 1]!,
        c: complex.vertices[start + 2]!,
        filtration,
      });
    }
  }
  return { edges, triangles };
}

/** Converts `diagram.pairs` to {@link Bar} entries, longest first within each dimension. */
export function barsOf(pairs: ArrayLike<number>[]): Bar[] {
  const bars: Bar[] = [];
  pairs.forEach((flat, dim) => {
    const own: Bar[] = [];
    for (let i = 0; i + 1 < flat.length; i += 2) {
      own.push({
        dim,
        pairIndex: i / 2,
        birth: flat[i]!,
        death: flat[i + 1]!,
      });
    }
    own.sort((a, b) => {
      const pa = a.death === Infinity ? Number.POSITIVE_INFINITY : a.death - a.birth;
      const pb = b.death === Infinity ? Number.POSITIVE_INFINITY : b.death - b.birth;
      return pb - pa || a.birth - b.birth || a.pairIndex - b.pairIndex;
    });
    bars.push(...own);
  });
  return bars;
}

/** Returns the `pairIndex` of the longest H1 bar, or `null` when H1 is empty. */
export function longestH1PairIndex(bars: Bar[]): number | null {
  const h1 = bars.find((b) => b.dim === 1);
  return h1 ? h1.pairIndex : null;
}

/** Stable upper bound for the edge-length slider and barcode axis (snaps up in steps of 0.2). */
export function scaleMaxFor(bars: Bar[]): number {
  let maxDeath = 0;
  for (const b of bars) {
    if (Number.isFinite(b.death) && b.death > maxDeath) maxDeath = b.death;
  }
  if (maxDeath <= 0) return 2;
  return Math.max(2, Math.ceil(maxDeath * 1.15 * 5) / 5);
}

/** Round axis ticks (1, 2 or 5 times a power of ten) from 0 up to `max`. */
export function niceTicks(max: number, count = 4): number[] {
  if (!(max > 0) || !Number.isFinite(max)) return [0];
  const raw = max / count;
  const power = 10 ** Math.floor(Math.log10(raw));
  const r = raw / power;
  const step = (r < 1.5 ? 1 : r < 3 ? 2 : r < 7 ? 5 : 10) * power;
  const ticks: number[] = [];
  for (let i = 0; i * step <= max * (1 + 1e-9); i++) {
    ticks.push(Number((i * step).toPrecision(12)));
  }
  return ticks;
}

/** Fixed-decimal formatting, with `∞` for Infinity and `0` for `-0`. */
export function fmt(x: number, decimals = 3): string {
  if (x === Infinity) return "∞";
  const clean = Object.is(x, -0) ? 0 : x;
  return clean.toFixed(decimals);
}

/** Clean numeric tick label without trailing zeroes. */
export function fmtTick(x: number): string {
  const clean = Object.is(x, -0) ? 0 : x;
  return Number(clean.toPrecision(4)).toString();
}
