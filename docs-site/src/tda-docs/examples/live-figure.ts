/**
 * Pure helpers shared by the compact live figures built on LiveFigure.tsx: number formatting, linear maps,
 * a diagram's pairs as objects, a complex's simplices grouped by dimension, and a planar view box. No
 * engine calls and no DOM, so the unit tests import them directly.
 */

/** A finite number to `digits` decimals; `∞` for Infinity, `−∞` for -Infinity, and no negative zero. */
export function fmt(x: number, digits = 3): string {
  if (x === Infinity) return "∞";
  if (x === -Infinity) return "−∞";
  if (Object.is(x, -0) || Math.abs(x) < 0.5 * 10 ** -digits) return (0).toFixed(digits);
  return x.toFixed(digits);
}

/** The affine map that sends `d0` to `r0` and `d1` to `r1` (`d0 !== d1`). */
export function linear(d0: number, d1: number, r0: number, r1: number): (x: number) => number {
  const k = (r1 - r0) / (d1 - d0);
  return (x) => r0 + (x - d0) * k;
}

/** One persistence pair of homology dimension `dim`. */
export interface Pair {
  dim: number;
  birth: number;
  death: number;
}

/** The pairs of `pairs[0..=maxDim]` (each `[birth, death, …]`), in the diagram's order within each dimension. */
export function diagramPairs(pairs: readonly ArrayLike<number>[], maxDim = 1): Pair[] {
  const out: Pair[] = [];
  pairs.forEach((flat, dim) => {
    if (dim > maxDim) return;
    for (let i = 0; i + 1 < flat.length; i += 2) out.push({ dim, birth: flat[i]!, death: flat[i + 1]! });
  });
  return out;
}

/** Pairs of dimension `dim` ordered by persistence, longest first (essential pairs first). */
export function longest(pairs: readonly Pair[], dim: number): Pair[] {
  return pairs
    .filter((p) => p.dim === dim)
    .sort((a, b) => b.death - b.birth - (a.death - a.birth) || a.birth - b.birth);
}

/** One simplex: its vertex ids and its value. */
export interface Cell {
  vertices: number[];
  value: number;
}

/** The simplices of a complex (`vertices`, `offsets`, `filtrations`) grouped by dimension: `out[k]` the k-simplices. */
export function cellsByDim(complex: {
  vertices: ArrayLike<number>;
  offsets: ArrayLike<number>;
  filtrations: ArrayLike<number>;
}): Cell[][] {
  const out: Cell[][] = [];
  for (let i = 0; i < complex.filtrations.length; i++) {
    const a = complex.offsets[i]!;
    const b = complex.offsets[i + 1]!;
    const vertices: number[] = [];
    for (let j = a; j < b; j++) vertices.push(complex.vertices[j]!);
    const k = b - a - 1;
    while (out.length <= k) out.push([]);
    out[k]!.push({ vertices, value: complex.filtrations[i]! });
  }
  return out;
}

/** The number of simplices of each dimension with value at most `t` (`counts[k]` for dimension k). */
export function countsAt(cells: readonly Cell[][], t: number): number[] {
  return cells.map((cs) => cs.filter((c) => c.value <= t).length);
}

/** A planar view: maps world coordinates in `[x0, x1] × [y0, y1]` into a `w × h` box with `pad`, aspect kept, y up. */
export interface View {
  w: number;
  h: number;
  x: (wx: number) => number;
  y: (wy: number) => number;
  /** World length to screen length. */
  k: number;
}

export function planarView(
  points: readonly (readonly number[])[],
  w: number,
  h: number,
  pad: number,
  margin = 0,
): View {
  let x0 = Infinity;
  let x1 = -Infinity;
  let y0 = Infinity;
  let y1 = -Infinity;
  for (const p of points) {
    x0 = Math.min(x0, p[0]!);
    x1 = Math.max(x1, p[0]!);
    y0 = Math.min(y0, p[1]!);
    y1 = Math.max(y1, p[1]!);
  }
  x0 -= margin;
  x1 += margin;
  y0 -= margin;
  y1 += margin;
  const k = Math.min((w - 2 * pad) / (x1 - x0 || 1), (h - 2 * pad) / (y1 - y0 || 1));
  const ox = (w - k * (x1 - x0)) / 2;
  const oy = (h - k * (y1 - y0)) / 2;
  return { w, h, k, x: (wx) => ox + (wx - x0) * k, y: (wy) => h - oy - (wy - y0) * k };
}

/** Park–Miller minimal standard generator from `seed` (1 ≤ seed < 2^31 − 1): a function giving numbers in (0, 1). */
export function parkMiller(seed: number): () => number {
  let s = seed;
  return () => (s = (s * 48271) % 2147483647) / 2147483647;
}

/** `x` rounded to `digits` decimals, so that a figure's input is the same in every engine. */
export function round(x: number, digits = 3): number {
  const f = 10 ** digits;
  return Math.round(x * f) / f;
}

/** Milliseconds as the status lines print them. */
export function fmtMs(ms: number): string {
  return ms < 1 ? ms.toFixed(2) : ms.toFixed(1);
}
