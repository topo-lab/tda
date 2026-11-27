/**
 * Pure helpers for the Coupled alpha (2D) live figure (CoupledAlphaExample.tsx).
 * No DOM, no colour literals.
 */

/**
 * Nine planar points arranged as two adjacent rings:
 * - Points 0..4 form the left ring (survivors by default), with point 5 inside it (deleted by default).
 * - Points 0, 1, 4, 6, 7, 8 form the right ring (all survivors by default).
 * At squared radius t = 0.35, the colour-0 subcomplex has two open H1 loops while the whole coupled
 * complex has only the right loop, because deleted point 5 fills the left ring. Toggling any point's
 * colour changes the colour-0 subcomplex while the whole complex's diagram remains unchanged.
 */
export const COUPLED_POINTS: readonly (readonly [number, number])[] = [
  [-0.12, 0.04],
  [-0.5, 0.72],
  [-1.3, 0.56],
  [-1.34, -0.52],
  [-0.48, -0.7],
  [-0.78, 0.02],
  [0.58, 0.62],
  [1.12, 0.02],
  [0.56, -0.6],
];

/** Default colouring: 0 = survivor, 1 = deleted (point 5 inside the left ring). */
export const DEFAULT_COLORS: readonly (0 | 1)[] = [0, 0, 0, 0, 0, 1, 0, 0, 0];

/** Label offsets [dx, dy] in SVG units for points 0..8 so indices stay clear of edges. */
export const POINT_LABEL_OFFSETS: readonly (readonly [number, number])[] = [
  [10, -2],
  [0, -10],
  [-12, -8],
  [-12, 12],
  [0, 14],
  [10, -9],
  [8, -9],
  [10, 3],
  [8, 12],
];

/** Default squared radius on load: inside both survivor loops while the left loop is filled in the whole complex. */
export const DEFAULT_T = 0.35;

/** Fixed upper end of the squared-radius slider and barcode axis. */
export const T_MAX = 0.6;

export interface SimplexEntry {
  vertices: number[];
  filtration: number;
  /** True when every vertex has colour 0 (belongs to the survivors' alpha subcomplex). */
  survivorOnly: boolean;
}

export interface Bar {
  dim: number;
  birth: number;
  death: number;
}

/** Returns fresh mutable 2D rows for `pointCloud()`. */
export function coupledRows(): number[][] {
  return COUPLED_POINTS.map((p) => [p[0], p[1]]);
}

/** Converts flat `[b0, d0, ...]` arrays per dimension into sorted bars (longest first within a dim). */
export function barsOf(pairs: ArrayLike<number>[]): Bar[] {
  const out: Bar[] = [];
  pairs.forEach((flat, dim) => {
    const own: Bar[] = [];
    for (let i = 0; i + 1 < flat.length; i += 2) {
      own.push({ dim, birth: flat[i]!, death: flat[i + 1]! });
    }
    own.sort((a, b) => b.death - b.birth - (a.death - a.birth));
    out.push(...own);
  });
  return out;
}

/** Three-decimal display formatter for squared radii. */
export function fmt3(x: number): string {
  if (x === Infinity) return "∞";
  if (Object.is(x, -0) || x === 0) return "0.000";
  return x.toFixed(3);
}
