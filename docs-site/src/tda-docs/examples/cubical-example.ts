/**
 * Pure helpers for the Cubical complexes guide figure (CubicalExample.tsx).
 * Holds the default 16×16 greyscale image, brush painting, diagram pair grouping,
 * and sublevel-set geometry for both T- and V-constructions. No DOM, no colour.
 */

/** Side length of the square 16×16 greyscale image. */
export const GRID_SIZE = 16;

/** Minimum and maximum integer greyscale values in the image. */
export const MIN_VALUE = 0;
export const MAX_VALUE = 9;

/** Default threshold slider value: reveals both rings in T and separates the diagonal vertices in V. */
export const DEFAULT_THRESHOLD = 3;

/** Amount a single brush stroke lowers or raises a pixel value. */
export const BRUSH_STEP = 3;

/** Construction mode accepted by `cubicalPersistence`. */
export type Construction = "T" | "V";

/** Brush action applied while painting on the grid. */
export type BrushMode = "lower" | "raise";

/** One persistence pair returned by `cubicalPersistence`. */
export interface PersistencePair {
  dim: 0 | 1;
  birth: number;
  /** `Infinity` for an essential class. */
  death: number;
}

/** Identical pairs collapsed with their multiplicity for plotting without hidden overlap. */
export interface GroupedPair extends PersistencePair {
  count: number;
}

/**
 * Default 16×16 integer greyscale image (values 0–9, row-major):
 * - Background at 9.
 * - Left: a 4-connected dark ring (value 1, with one pixel at 0) around a bright interior (value 9).
 *   This loop persists as H1 [1, 9) in both T- and V-constructions.
 * - Right: a diagonal diamond ring (8 pixels at value 2 touching only at corners) around a bright
 *   interior (value 8). In T-construction the diagonal corners share a vertex, creating one component
 *   and an H1 loop [2, 8); in V-construction diagonal vertices have no direct edge, so they stay
 *   8 separate H0 components until value 8 fills the interior and no H1 loop is created there.
 */
export function defaultImage(): number[] {
  const values = new Array<number>(GRID_SIZE * GRID_SIZE).fill(MAX_VALUE);
  const set = (r: number, c: number, v: number) => {
    values[r * GRID_SIZE + c] = v;
  };

  for (let r = 3; r <= 11; r++) {
    for (let c = 1; c <= 7; c++) {
      if (r === 3 || r === 11 || c === 1 || c === 7) set(r, c, 1);
    }
  }
  set(7, 1, 0);

  for (let r = 4; r <= 10; r++) {
    for (let c = 9; c <= 15; c++) {
      const dist = Math.abs(r - 7) + Math.abs(c - 12);
      if (dist === 2) set(r, c, 2);
      else if (dist < 2) set(r, c, 8);
    }
  }

  return values;
}

/** Return a copy of `values` with pixel `(row, col)` shifted by `BRUSH_STEP` according to `mode`. */
export function paintPixel(values: readonly number[], row: number, col: number, mode: BrushMode): number[] {
  if (row < 0 || row >= GRID_SIZE || col < 0 || col >= GRID_SIZE) return [...values];
  const idx = row * GRID_SIZE + col;
  const cur = values[idx];
  if (cur === undefined) return [...values];
  const delta = mode === "lower" ? -BRUSH_STEP : BRUSH_STEP;
  const nextVal = Math.min(MAX_VALUE, Math.max(MIN_VALUE, cur + delta));
  if (nextVal === cur) return [...values];
  const out = [...values];
  out[idx] = nextVal;
  return out;
}

/** Convert `cubicalPersistence`'s flat `pairs` arrays for H0 and H1 into sorted pair objects. */
export function extractPairs(pairs: readonly ArrayLike<number>[]): PersistencePair[] {
  const result: PersistencePair[] = [];
  for (const dim of [0, 1] as const) {
    const flat = pairs[dim];
    if (!flat) continue;
    const own: PersistencePair[] = [];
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
    result.push(...own);
  }
  return result;
}

/** Group identical `(dim, birth, death)` points so overlapping points get a clear multiplicity badge. */
export function groupPairs(pairs: readonly PersistencePair[]): GroupedPair[] {
  const map = new Map<string, GroupedPair>();
  for (const p of pairs) {
    const key = `${p.dim}:${p.birth}:${p.death}`;
    const existing = map.get(key);
    if (existing) existing.count += 1;
    else map.set(key, { ...p, count: 1 });
  }
  return [...map.values()];
}

/** Whether a persistence pair is active at threshold `t`: `birth <= t < death`. */
export function isPairActive(pair: PersistencePair, t: number): boolean {
  return pair.birth <= t && (pair.death === Infinity || t < pair.death);
}

/** A horizontal or vertical edge of the 2D V-construction sublevel set. */
export interface GridEdge {
  r1: number;
  c1: number;
  r2: number;
  c2: number;
}

/** Top-left coordinate `(r, c)` of a filled 2-cell square `[r, r+1] × [c, c+1]` in V-construction. */
export interface GridSquare {
  r: number;
  c: number;
}

/**
 * Compute the 1-cells (edges) and 2-cells (squares) present in the V-construction lower-star
 * sublevel set at `threshold`: an edge enters at `max` of its two vertices, a square at `max` of its four.
 */
export function vSublevelCells(
  values: readonly number[],
  threshold: number,
): { edges: GridEdge[]; squares: GridSquare[] } {
  const at = (r: number, c: number) => values[r * GRID_SIZE + c]!;
  const edges: GridEdge[] = [];
  const squares: GridSquare[] = [];

  for (let r = 0; r < GRID_SIZE; r++) {
    for (let c = 0; c < GRID_SIZE; c++) {
      if (at(r, c) > threshold) continue;
      if (c + 1 < GRID_SIZE && at(r, c + 1) <= threshold) {
        edges.push({ r1: r, c1: c, r2: r, c2: c + 1 });
      }
      if (r + 1 < GRID_SIZE && at(r + 1, c) <= threshold) {
        edges.push({ r1: r, c1: c, r2: r + 1, c2: c });
      }
      if (
        r + 1 < GRID_SIZE &&
        c + 1 < GRID_SIZE &&
        at(r, c + 1) <= threshold &&
        at(r + 1, c) <= threshold &&
        at(r + 1, c + 1) <= threshold
      ) {
        squares.push({ r, c });
      }
    }
  }
  return { edges, squares };
}

/** Format a filtration value returned by `cubicalPersistence` (exact integer or up to 3 decimals). */
export function fmtValue(x: number): string {
  if (x === Infinity) return "∞";
  if (Object.is(x, -0) || x === 0) return "0";
  return Number.isInteger(x) ? String(x) : Number(x.toFixed(3)).toString();
}

/** Exact opacity of `--foreground` for a pixel's greyscale intensity (darkest at MIN_VALUE, light at MAX_VALUE). */
export function greyOpacity(v: number): number {
  const ratio = (MAX_VALUE - v) / (MAX_VALUE - MIN_VALUE);
  return 0.04 + 0.78 * Math.min(1, Math.max(0, ratio));
}

/** Linear scale mapping domain `[d0, d1]` to range `[r0, r1]`. */
export function scale(d0: number, d1: number, r0: number, r1: number): (x: number) => number {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}
