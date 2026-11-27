/**
 * Pure helpers for the Vectorizations live figure (VectorizationsExample.tsx).
 * Holds the default 4-point diagram, evaluation grid, clamping, and SVG path builders
 * for the Betti curve and persistence landscape layers. No DOM, no colour.
 */

/** Coordinate bounds of the diagram square `[DOMAIN_MIN, DOMAIN_MAX]²`. */
export const DOMAIN_MIN = 0;
export const DOMAIN_MAX = 4;

/** SVG geometry and axis ticks shared by the four vectorization panels. */
export const W = 360;
export const H = 260;
export const PAD = { l: 38, r: 16, t: 18, b: 36 } as const;
export const TICKS = [0, 1, 2, 3, 4] as const;
export const LANDSCAPE_Y_MAX = 2;
export const LANDSCAPE_Y_TICKS = [0, 0.5, 1, 1.5, 2] as const;
export const HIT_RADIUS_SVG = 22;

/** Linear scale mapping `[d0, d1]` to `[r0, r1]`. */
export function scale(d0: number, d1: number, r0: number, r1: number): (x: number) => number {
  return (x: number) => r0 + ((x - d0) / (d1 - d0)) * (r1 - r0);
}

/** Diagram panel coordinate scales and their inverses. */
export const diagX = scale(DOMAIN_MIN, DOMAIN_MAX, PAD.l, W - PAD.r);
export const diagY = scale(DOMAIN_MIN, DOMAIN_MAX, H - PAD.b, PAD.t);
export const invDiagX = scale(PAD.l, W - PAD.r, DOMAIN_MIN, DOMAIN_MAX);
export const invDiagY = scale(H - PAD.b, PAD.t, DOMAIN_MIN, DOMAIN_MAX);

/** Number of intervals along `[DOMAIN_MIN, DOMAIN_MAX]` for the Betti curve and landscape grid. */
export const GRID_STEPS = 160;

/** Number of persistence landscape layers `λ₁ … λ_k` drawn. */
export const LANDSCAPE_LAYERS = 3;

/** Persistence image slider bounds and defaults. */
export const DEFAULT_SIGMA = 0.35;
export const MIN_SIGMA = 0.1;
export const MAX_SIGMA = 1.0;

export const DEFAULT_RESOLUTION = 16;
export const MIN_RESOLUTION = 8;
export const MAX_RESOLUTION = 24;

/** Fixed `(birth, persistence)` bounds so dragging points moves blobs steadily across the heat map. */
export const IMAGE_BOUNDS = {
  birthMin: DOMAIN_MIN,
  birthMax: DOMAIN_MAX,
  persMin: DOMAIN_MIN,
  persMax: DOMAIN_MAX,
} as const;

/** One finite point `(birth, death)` of the diagram, with `birth <= death`. */
export interface DiagramPoint {
  birth: number;
  death: number;
}

/**
 * Default 4-point diagram on `[0, 4]²`: three nested classes plus one overlapping on the right,
 * so all three landscape layers `λ₁, λ₂, λ₃` are non-zero, `β(t)` reaches 4, and the persistence
 * image shows four distinct Gaussians that merge as `sigma` increases.
 */
export const INITIAL_POINTS: readonly DiagramPoint[] = [
  { birth: 0.3, death: 3.7 },
  { birth: 0.9, death: 3.1 },
  { birth: 1.5, death: 2.7 },
  { birth: 2.2, death: 3.6 },
];

/** Copy a point list into fresh mutable objects. */
export function clonePoints(points: readonly DiagramPoint[]): DiagramPoint[] {
  return points.map((p) => ({ birth: p.birth, death: p.death }));
}

/** Uniform evaluation grid from `DOMAIN_MIN` to `DOMAIN_MAX` with `GRID_STEPS + 1` points. */
export function evaluationGrid(): number[] {
  return Array.from({ length: GRID_STEPS + 1 }, (_, i) => DOMAIN_MIN + (i * (DOMAIN_MAX - DOMAIN_MIN)) / GRID_STEPS);
}

/** Flatten `[{ birth, death }, …]` into `[birth0, death0, …]` for `persistenceLandscape` and `persistenceImage`. */
export function flattenDiagram(points: readonly DiagramPoint[]): number[] {
  const out: number[] = [];
  for (const p of points) out.push(p.birth, p.death);
  return out;
}

/** Round to two decimals and clamp into `DOMAIN_MIN <= birth <= death <= DOMAIN_MAX`. */
export function clampPoint(birth: number, death: number): DiagramPoint {
  const b = Math.round(Math.min(Math.max(birth, DOMAIN_MIN), DOMAIN_MAX) * 100) / 100;
  const d = Math.round(Math.min(Math.max(death, b), DOMAIN_MAX) * 100) / 100;
  return { birth: b, death: d };
}

/** Build an SVG polyline `d` path for `(grid[i], values[i])`. */
export function polylinePath(
  grid: readonly number[],
  values: ArrayLike<number>,
  sx: (x: number) => number,
  sy: (y: number) => number,
): string {
  if (grid.length === 0) return "";
  const parts: string[] = [];
  for (let i = 0; i < grid.length; i++) {
    parts.push(`${i === 0 ? "M" : "L"}${sx(grid[i]!).toFixed(1)},${sy(values[i]!).toFixed(1)}`);
  }
  return parts.join("");
}

/** Build a piecewise-constant step `d` path for the Betti curve `(grid[i], values[i])`. */
export function stepPath(
  grid: readonly number[],
  values: ArrayLike<number>,
  sx: (x: number) => number,
  sy: (y: number) => number,
): string {
  if (grid.length === 0) return "";
  const parts: string[] = [`M${sx(grid[0]!).toFixed(1)},${sy(values[0]!).toFixed(1)}`];
  for (let i = 1; i < grid.length; i++) {
    parts.push(`H${sx(grid[i]!).toFixed(1)}V${sy(values[i]!).toFixed(1)}`);
  }
  return parts.join("");
}

/** Build the closed area `d` path beneath the Betti curve step path down to `y = 0`. */
export function bettiAreaPath(
  grid: readonly number[],
  values: ArrayLike<number>,
  sx: (x: number) => number,
  sy: (y: number) => number,
): string {
  const lineD = stepPath(grid, values, sx, sy);
  if (!lineD) return "";
  return `${lineD}L${sx(DOMAIN_MAX).toFixed(1)},${sy(0).toFixed(1)}L${sx(DOMAIN_MIN).toFixed(1)},${sy(0).toFixed(1)}Z`;
}

/** Find the index of the diagram point closest to SVG `(x, y)` within `HIT_RADIUS_SVG`, or `null`. */
export function findNearestPoint(points: readonly DiagramPoint[], x: number, y: number): number | null {
  let best: number | null = null;
  let bestDist = HIT_RADIUS_SVG;
  points.forEach((p, idx) => {
    const dist = Math.hypot(diagX(p.birth) - x, diagY(p.death) - y);
    if (dist <= bestDist) {
      bestDist = dist;
      best = idx;
    }
  });
  return best;
}

/** Maximum entry of a numeric array, or `0` if empty. */
export function arrayMax(values: ArrayLike<number>): number {
  let m = 0;
  for (let i = 0; i < values.length; i++) {
    const v = values[i]!;
    if (v > m) m = v;
  }
  return m;
}

/** Format a finite number to fixed decimals. */
export function formatFixed(x: number, digits = 3): string {
  return x.toFixed(digits);
}
