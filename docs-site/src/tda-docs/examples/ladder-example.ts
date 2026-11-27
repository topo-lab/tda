/**
 * Pure helpers and point-cloud configurations for the Commutative ladders guide figure (LadderExample.tsx).
 * No DOM, no colour.
 */

export type LadderPresetId = "square" | "triangle" | "center" | "all";

/**
 * Eight vertices of the unit regular octagon, rounded to four decimals so every JavaScript engine
 * passes identical coordinates to `ripsThinningLadder`.
 */
export const OCTAGON_POINTS: readonly (readonly [number, number])[] = [
  [1, 0],
  [0.7071, 0.7071],
  [0, 1],
  [-0.7071, 0.7071],
  [-1, 0],
  [-0.7071, -0.7071],
  [0, -1],
  [0.7071, -0.7071],
];

/** Optional ninth point at the origin. */
export const CENTER_POINT: readonly [number, number] = [0, 0];

/** The four Vietoris–Rips edge lengths of the CL(4) thinning ladder. */
export const EDGE_LENGTHS: readonly number[] = [0.8, 1.5, 1.9, 2.1];

export interface LadderConfig {
  readonly withCenter: boolean;
  readonly keep: readonly boolean[];
}

export const PRESET_CONFIGS: Readonly<Record<LadderPresetId, LadderConfig>> = {
  // Every other octagon point kept: inscribed square in the lower row.
  square: { withCenter: false, keep: [true, false, true, false, true, false, true, false] },
  // Three octagon points kept: no loop in the lower row.
  triangle: { withCenter: false, keep: [true, false, true, false, false, false, true, false] },
  // Center point in the upper row only: fills the upper loop at col 2, breaking the coupling.
  center: { withCenter: true, keep: [true, false, true, false, true, false, true, false, false] },
  // All eight points kept: lower and upper rows are identical.
  all: { withCenter: false, keep: [true, true, true, true, true, true, true, true] },
};

/** Returns the coordinates array for the current configuration. */
export function cloudPoints(withCenter: boolean): readonly (readonly [number, number])[] {
  return withCenter ? [...OCTAGON_POINTS, CENTER_POINT] : OCTAGON_POINTS;
}

/** Checks whether the current config matches a named preset. */
export function matchingPreset(withCenter: boolean, keep: readonly boolean[]): LadderPresetId | null {
  for (const id of ["square", "triangle", "center", "all"] as const) {
    const preset = PRESET_CONFIGS[id];
    if (
      preset.withCenter === withCenter &&
      preset.keep.length === keep.length &&
      preset.keep.every((v, i) => v === keep[i])
    ) {
      return id;
    }
  }
  return null;
}

export interface PlainLadderFiltration {
  readonly n: number;
  readonly offsets: number[];
  readonly vertices: number[];
  readonly lower: number[];
  readonly upper: number[];
}

export interface PlainSummand {
  readonly name: string;
  readonly cl4Name: string;
  readonly multiplicity: number;
  readonly upper: readonly [number, number] | null;
  readonly lower: readonly [number, number] | null;
  readonly dimensionVector: readonly number[];
  readonly kind: "coupled" | "upper" | "lower" | "non-interval";
}

export interface LadderComplexAtVertex {
  readonly vertices: readonly number[];
  readonly edges: ReadonlyArray<readonly [number, number]>;
  readonly triangles: ReadonlyArray<readonly [number, number, number]>;
}

/** Copies typed arrays from `ripsThinningLadder` into plain arrays. */
export function plainFiltration(f: {
  readonly n: number;
  readonly offsets: ArrayLike<number>;
  readonly vertices: ArrayLike<number>;
  readonly lower: ArrayLike<number>;
  readonly upper: ArrayLike<number>;
}): PlainLadderFiltration {
  return {
    n: f.n,
    offsets: Array.from(f.offsets),
    vertices: Array.from(f.vertices),
    lower: Array.from(f.lower),
    upper: Array.from(f.upper),
  };
}

/** Converts `decomposeCL4`'s summands into plain objects annotated with interval kind. */
export function plainSummands(
  summands: ReadonlyArray<{
    readonly name: string;
    readonly cl4Name: string;
    readonly multiplicity: number;
    readonly interval: {
      readonly upper: readonly [number, number] | null;
      readonly lower: readonly [number, number] | null;
    } | null;
    readonly dimensionVector: ArrayLike<number>;
  }>,
): PlainSummand[] {
  return summands.map((s) => {
    const upper = s.interval?.upper ?? null;
    const lower = s.interval?.lower ?? null;
    const kind: PlainSummand["kind"] =
      s.interval === null ? "non-interval" : upper && lower ? "coupled" : upper ? "upper" : "lower";
    return {
      name: s.name,
      cl4Name: s.cl4Name,
      multiplicity: s.multiplicity,
      upper,
      lower,
      dimensionVector: Array.from(s.dimensionVector),
      kind,
    };
  });
}

/** Extracts the simplicial complex at vertex `(col, row)` of CL(n), `row` 1 = lower, `row` 2 = upper. */
export function complexAtVertex(f: PlainLadderFiltration, col: number, row: 1 | 2): LadderComplexAtVertex {
  const cols = row === 1 ? f.lower : f.upper;
  const vertices: number[] = [];
  const edges: Array<readonly [number, number]> = [];
  const triangles: Array<readonly [number, number, number]> = [];
  for (let i = 0; i < cols.length; i++) {
    const enter = cols[i]!;
    if (enter === 0 || enter > col) continue;
    const a = f.offsets[i]!;
    const b = f.offsets[i + 1]!;
    const len = b - a;
    if (len === 1) vertices.push(f.vertices[a]!);
    else if (len === 2) edges.push([f.vertices[a]!, f.vertices[a + 1]!]);
    else if (len === 3) triangles.push([f.vertices[a]!, f.vertices[a + 1]!, f.vertices[a + 2]!]);
  }
  return { vertices, edges, triangles };
}

/** Total homology dimension at `(col, row)` from the computed indecomposable summands. */
export function dimAtVertex(summands: readonly PlainSummand[], n: number, col: number, row: 1 | 2): number {
  const idx = (row - 1) * n + (col - 1);
  let total = 0;
  for (const s of summands) total += (s.dimensionVector[idx] ?? 0) * s.multiplicity;
  return total;
}

/** Formats a dimension vector on CL(n) as `[upper / lower]`, matching the guide's notation. */
export function formatDimVector(dv: readonly number[], n: number): string {
  const lower = dv.slice(0, n).join("");
  const upper = dv.slice(n, 2 * n).join("");
  return `[${upper}/${lower}]`;
}
