/**
 * Pure helpers and operation sequences for the Zigzag persistence guide figure (ZigzagExample.tsx).
 * No DOM, no colour.
 */

export type ZigzagSequenceId = "break-rebuild" | "cap-puncture" | "merge-loops";

export interface ZigzagStep {
  readonly type: "insert" | "remove";
  readonly cell: number;
  readonly dim: 0 | 1 | 2;
  readonly boundary: readonly number[];
  /** Vertex ids that form this cell, for drawing the geometric complex. */
  readonly verts: readonly number[];
}

export interface ZigzagBar {
  readonly dim: number;
  readonly birth: number;
  readonly death: number;
  readonly birthKind: "insert" | "remove";
  readonly deathKind: "insert" | "remove" | "persists";
}

export interface ComplexSnapshot {
  readonly vertices: readonly number[];
  readonly edges: ReadonlyArray<{ readonly cell: number; readonly verts: readonly [number, number] }>;
  readonly triangles: ReadonlyArray<{ readonly cell: number; readonly verts: readonly [number, number, number] }>;
  readonly changed: ZigzagStep;
}

/** Coordinates of the four vertices in [0, 1] × [0, 1] (top-left, top-right, bottom-right, bottom-left). */
export const VERTEX_POS: Readonly<Record<number, readonly [number, number]>> = {
  0: [0.18, 0.22],
  1: [0.82, 0.22],
  2: [0.82, 0.78],
  3: [0.18, 0.78],
};

const CELL_VERTS: Readonly<Record<number, { readonly dim: 0 | 1 | 2; readonly verts: readonly number[]; readonly boundary: readonly number[] }>> = {
  0: { dim: 0, verts: [0], boundary: [] },
  1: { dim: 0, verts: [1], boundary: [] },
  2: { dim: 0, verts: [2], boundary: [] },
  3: { dim: 0, verts: [3], boundary: [] },
  10: { dim: 1, verts: [0, 1], boundary: [0, 1] },
  11: { dim: 1, verts: [1, 2], boundary: [1, 2] },
  12: { dim: 1, verts: [2, 3], boundary: [2, 3] },
  13: { dim: 1, verts: [3, 0], boundary: [3, 0] },
  14: { dim: 1, verts: [2, 0], boundary: [2, 0] },
  20: { dim: 2, verts: [0, 1, 2], boundary: [10, 11, 14] },
  21: { dim: 2, verts: [0, 2, 3], boundary: [14, 12, 13] },
};

function ins(cell: number): ZigzagStep {
  const info = CELL_VERTS[cell]!;
  return { type: "insert", cell, dim: info.dim, boundary: info.boundary, verts: info.verts };
}

function rem(cell: number): ZigzagStep {
  const info = CELL_VERTS[cell]!;
  return { type: "remove", cell, dim: info.dim, boundary: [], verts: info.verts };
}

/** Three short zigzag sequences on the same four-vertex square. */
export const ZIGZAG_SEQUENCES: Readonly<Record<ZigzagSequenceId, readonly ZigzagStep[]>> = {
  // 4-cycle forms (H1 created by insert), edge removed (H1 destroyed by remove),
  // second edge removed (H0 created by remove), vertex 3 removed (H0 destroyed by remove),
  // vertex 3 and edges reinserted with reused ids (loop forms again and persists).
  "break-rebuild": [
    ins(0),
    ins(1),
    ins(2),
    ins(3),
    ins(10),
    ins(11),
    ins(12),
    ins(13),
    rem(13),
    rem(12),
    rem(3),
    ins(3),
    ins(12),
    ins(13),
  ],
  // All four H1 interval types (insert/remove × insert/remove) by capping and puncturing a triangle.
  "cap-puncture": [
    ins(0),
    ins(1),
    ins(2),
    ins(10),
    ins(11),
    ins(14),
    ins(20),
    rem(20),
    ins(3),
    ins(12),
    ins(13),
    ins(20),
    rem(13),
    rem(20),
    rem(10),
  ],
  // Two loops sharing diagonal {0, 2}; removing the diagonal merges them so one H1 class survives across the removal.
  "merge-loops": [
    ins(0),
    ins(1),
    ins(2),
    ins(3),
    ins(10),
    ins(11),
    ins(14),
    ins(12),
    ins(13),
    rem(14),
    rem(10),
    ins(14),
  ],
};

/** Default starting step for each sequence: right where the defining zigzag event is visible. */
export const DEFAULT_STEP: Readonly<Record<ZigzagSequenceId, number>> = {
  "break-rebuild": 7,
  "cap-puncture": 7,
  "merge-loops": 9,
};

/** Reconstructs the complex immediately after operation `step` (0-based). */
export function complexAt(steps: readonly ZigzagStep[], step: number): ComplexSnapshot {
  const clamped = Math.max(0, Math.min(step, steps.length - 1));
  const present = new Map<number, ZigzagStep>();
  for (let i = 0; i <= clamped; i++) {
    const s = steps[i]!;
    if (s.type === "insert") present.set(s.cell, s);
    else present.delete(s.cell);
  }
  const vertices: number[] = [];
  const edges: Array<{ cell: number; verts: readonly [number, number] }> = [];
  const triangles: Array<{ cell: number; verts: readonly [number, number, number] }> = [];
  for (const s of present.values()) {
    if (s.dim === 0) vertices.push(s.cell);
    else if (s.dim === 1) edges.push({ cell: s.cell, verts: [s.verts[0]!, s.verts[1]!] });
    else triangles.push({ cell: s.cell, verts: [s.verts[0]!, s.verts[1]!, s.verts[2]!] });
  }
  vertices.sort((a, b) => a - b);
  return { vertices, edges, triangles, changed: steps[clamped]! };
}

/** Converts `zigzagPersistence`'s `indexPairs` into sorted bars annotated with operation kinds. */
export function zigzagBarsOf(indexPairs: readonly ArrayLike<number>[], steps: readonly ZigzagStep[]): ZigzagBar[] {
  const bars: ZigzagBar[] = [];
  indexPairs.forEach((flat, dim) => {
    const own: ZigzagBar[] = [];
    for (let i = 0; i + 1 < flat.length; i += 2) {
      const birth = flat[i]!;
      const death = flat[i + 1]!;
      const birthOp = steps[birth];
      const deathOp = Number.isFinite(death) ? steps[death] : undefined;
      own.push({
        dim,
        birth,
        death,
        birthKind: birthOp?.type ?? "insert",
        deathKind: death === Infinity ? "persists" : (deathOp?.type ?? "remove"),
      });
    }
    own.sort((a, b) => a.birth - b.birth || a.death - b.death);
    bars.push(...own);
  });
  return bars;
}

/** Active Betti counts (β0, β1) after operation `step`, read directly from the computed bars. */
export function activeBetti(bars: readonly ZigzagBar[], step: number): readonly [number, number] {
  let b0 = 0;
  let b1 = 0;
  for (const bar of bars) {
    if (bar.birth <= step && step < bar.death) {
      if (bar.dim === 0) b0++;
      else if (bar.dim === 1) b1++;
    }
  }
  return [b0, b1];
}
