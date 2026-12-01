/**
 * The data and the computation of the cubical cells figure (CubicalCellsExample.tsx): a small image of values
 * 0 to 3, `cubicalComplex` of it, and its cells placed on the bitmap of `2 · shape[a] + 1` positions per axis.
 * Pure apart from the module passed in, so the integration test runs the figure's own call.
 */
import type * as Tda from "@topolab/tda";

export interface Image {
  /** Row-major values, `shape[0]` rows of `shape[1]`. */
  values: number[];
  shape: [number, number];
}

export const LEVELS = 4;

export const PRESETS: Record<"ring" | "diagonal" | "ramp", Image> = {
  /** A ring at 0 around a pixel at 3, inside a border at 3 (the guide's 5 × 5 ring with 100 as 3). */
  ring: {
    shape: [5, 5],
    values: [3, 3, 3, 3, 3, 3, 0, 0, 0, 3, 3, 0, 3, 0, 3, 3, 0, 0, 0, 3, 3, 3, 3, 3, 3],
  },
  /** Two pixels at 0 on a diagonal (the guide's T and V example with 9 as 3). */
  diagonal: { shape: [2, 2], values: [0, 3, 3, 0] },
  /** Row plus column, capped at 3. */
  ramp: { shape: [3, 4], values: [0, 1, 2, 3, 1, 2, 3, 3, 2, 3, 3, 3] },
};
export type Preset = keyof typeof PRESETS;
export const PRESET_OPTIONS: readonly { value: Preset; label: string }[] = [
  { value: "ring", label: "Ring (5 × 5)" },
  { value: "diagonal", label: "Diagonal (2 × 2)" },
  { value: "ramp", label: "Ramp (3 × 4)" },
];

/** The image with pixel `i` raised by one level, 3 going back to 0. */
export function cycled(image: Image, i: number): Image {
  const values = image.values.slice();
  values[i] = (values[i]! + 1) % LEVELS;
  return { values, shape: image.shape };
}

/** One cell of the complex, at bitmap row `r` and column `c`, `order` its index in the complex's order. */
export interface PlacedCell {
  r: number;
  c: number;
  dim: number;
  value: number;
  order: number;
}

export interface CubicalCells {
  cells: PlacedCell[];
  /** Cells by dimension: vertices, edges, squares. */
  counts: number[];
}

/** The bitmap row and column of the cell at position `pos` of a bitmap `cols` positions wide. */
export function place(pos: number, cols: number): [number, number] {
  return [Math.floor(pos / cols), pos % cols];
}

export function computeCubicalCells(tda: typeof Tda, image: Image): CubicalCells {
  const c = tda.cubicalComplex({ values: Float64Array.from(image.values), shape: image.shape });
  const cols = 2 * image.shape[1] + 1;
  const counts = [0, 0, 0];
  const cells: PlacedCell[] = [];
  for (let i = 0; i < c.cells.length; i++) {
    const [r, col] = place(c.cells[i]!, cols);
    counts[c.dims[i]!]!++;
    cells.push({ r, c: col, dim: c.dims[i]!, value: c.filtrations[i]!, order: i });
  }
  return { cells, counts };
}

/** Bitmap layout: even positions (vertices, edges across them) narrow, odd positions wide. */
export const THIN = 10;
export const WIDE = 34;

/** The left (top) edge of bitmap position `k` and its width (height). */
export function span(k: number): [number, number] {
  const odd = Math.floor(k / 2);
  const even = k - odd;
  return [even * THIN + odd * WIDE, k % 2 === 0 ? THIN : WIDE];
}

/** The width (height) of a bitmap of `n` pixels along an axis. */
export function extent(n: number): number {
  return (n + 1) * THIN + n * WIDE;
}

const DIM_NAMES = ["vertex", "edge", "square"];

/** A cell as the readout writes it: `square (3, 3) at 0`. */
export function cellText(cell: PlacedCell): string {
  return `${DIM_NAMES[cell.dim]} (${cell.r}, ${cell.c}) at ${cell.value}`;
}

/** The cells of one value: how many of each dimension, and their indices `first..=last` in the complex's order. */
export interface ValueRow {
  value: number;
  counts: number[];
  first: number;
  last: number;
}

/** One row per value present, in increasing value: the order lists every cell of a value before the next value. */
export function byValue(cells: readonly PlacedCell[]): ValueRow[] {
  const rows: ValueRow[] = [];
  for (const cell of cells) {
    let row = rows.at(-1);
    if (!row || row.value !== cell.value) {
      row = { value: cell.value, counts: [0, 0, 0], first: cell.order, last: cell.order };
      rows.push(row);
    }
    row.counts[cell.dim]!++;
    row.last = cell.order;
  }
  return rows;
}
