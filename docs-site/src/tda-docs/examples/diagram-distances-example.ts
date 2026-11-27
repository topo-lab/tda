/**
 * Pure helpers for the Diagram distances live figure (DiagramDistancesExample.tsx).
 * Holds the default two small diagrams, coordinate clamping, and conversion of the
 * package's `[i0, j0, …]` matchings into drawable segments. No DOM, no colour.
 */

/** Coordinate bounds of the diagram square `[DOMAIN_MIN, DOMAIN_MAX]²`. */
export const DOMAIN_MIN = 0;
export const DOMAIN_MAX = 4;

/** Selectable Wasserstein orders `q` (all finite and ≥ 1). */
export const WASSERSTEIN_ORDERS = [1, 2, 4] as const;
export type WassersteinOrder = (typeof WASSERSTEIN_ORDERS)[number];

/** One finite point `(birth, death)` of a persistence diagram, with `birth <= death`. */
export interface DiagramPoint {
  birth: number;
  death: number;
}

/** Identifies one point across the two diagrams `D` and `E`. */
export interface PointRef {
  side: "D" | "E";
  index: number;
}

/**
 * Default diagrams `D` and `E` (3 points each).
 * Chosen so that under the default `L∞` ground metric:
 * - `diagramBottleneck` pairs D1↔E1 (0.8), D2→diag (0.85, unique attaining segment), D3↔E2 (0.3), E3→diag (0.3), giving distance `0.85`;
 * - `diagramWasserstein(..., { order: 1 })` chooses a different matching: D1→diag (1.3), D2↔E1 (0.3), D3↔E2 (0.3), E3→diag (0.3), giving distance `2.2`;
 * - raising `order` to `2` or `4` switches the Wasserstein matching back to the bottleneck matching as `W_q` decreases toward `d_B`.
 */
export const INITIAL_D: readonly DiagramPoint[] = [
  { birth: 0.3, death: 2.9 },
  { birth: 0.8, death: 2.5 },
  { birth: 1.7, death: 3.7 },
];

export const INITIAL_E: readonly DiagramPoint[] = [
  { birth: 1.1, death: 2.8 },
  { birth: 2.0, death: 3.9 },
  { birth: 2.8, death: 3.4 },
];

/** Copy a point list into fresh mutable objects. */
export function clonePoints(points: readonly DiagramPoint[]): DiagramPoint[] {
  return points.map((p) => ({ birth: p.birth, death: p.death }));
}

/** Flatten `[{ birth, death }, …]` into `[birth0, death0, …]` as accepted by `diagramBottleneck` and `diagramWasserstein`. */
export function flattenDiagram(points: readonly DiagramPoint[]): number[] {
  const out: number[] = [];
  for (const p of points) out.push(p.birth, p.death);
  return out;
}

/** Round to two decimals and clamp into the upper triangle `DOMAIN_MIN <= birth <= death <= DOMAIN_MAX`. */
export function clampPoint(birth: number, death: number): DiagramPoint {
  const b = Math.round(Math.min(Math.max(birth, DOMAIN_MIN), DOMAIN_MAX) * 100) / 100;
  const d = Math.round(Math.min(Math.max(death, b), DOMAIN_MAX) * 100) / 100;
  return { birth: b, death: d };
}

/** Nearest point on the diagonal `y = x` to `(birth, death)` (optimal for every `L_p` with `p >= 1`). */
export function diagonalProjection(p: DiagramPoint): DiagramPoint {
  const mid = (p.birth + p.death) / 2;
  return { birth: mid, death: mid };
}

/** One segment of a matching returned by `diagramBottleneck` or `diagramWasserstein`. */
export interface MatchedSegment {
  /** Index into `D`, or `-1` when an `E` point is matched to the diagonal. */
  dIndex: number;
  /** Index into `E`, or `-1` when a `D` point is matched to the diagonal. */
  eIndex: number;
  from: DiagramPoint;
  to: DiagramPoint;
  toDiagonal: boolean;
  /** `L∞` length of this segment (equals the ground-metric cost when `internalP = Infinity`). */
  linfCost: number;
}

/** Convert a flat `[i0, j0, …]` matching returned by the package into drawable segments. */
export function matchingSegments(
  D: readonly DiagramPoint[],
  E: readonly DiagramPoint[],
  matching: ArrayLike<number>,
): MatchedSegment[] {
  const segments: MatchedSegment[] = [];
  for (let k = 0; k + 1 < matching.length; k += 2) {
    const i = matching[k]!;
    const j = matching[k + 1]!;
    if (i >= 0 && j >= 0) {
      const a = D[i]!;
      const b = E[j]!;
      segments.push({
        dIndex: i,
        eIndex: j,
        from: a,
        to: b,
        toDiagonal: false,
        linfCost: Math.max(Math.abs(a.birth - b.birth), Math.abs(a.death - b.death)),
      });
    } else if (i >= 0 && j === -1) {
      const a = D[i]!;
      const proj = diagonalProjection(a);
      segments.push({
        dIndex: i,
        eIndex: -1,
        from: a,
        to: proj,
        toDiagonal: true,
        linfCost: (a.death - a.birth) / 2,
      });
    } else if (i === -1 && j >= 0) {
      const b = E[j]!;
      const proj = diagonalProjection(b);
      segments.push({
        dIndex: -1,
        eIndex: j,
        from: b,
        to: proj,
        toDiagonal: true,
        linfCost: (b.death - b.birth) / 2,
      });
    }
  }
  return segments;
}

/** Format a finite value to fixed decimals, or `∞` for Infinity. */
export function formatFixed(x: number, digits = 3): string {
  if (x === Infinity) return "∞";
  if (x === -Infinity) return "−∞";
  return x.toFixed(digits);
}

/** Point label `D1`, `D2`, … or `E1`, `E2`, … (1-based for readers). */
export function pointLabel(ref: PointRef): string {
  return `${ref.side}${ref.index + 1}`;
}
