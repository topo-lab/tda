/**
 * Pure helpers for the Getting started live alpha example (`AlphaExample.tsx`).
 * No DOM, no React, no colours: point cloud rows, barcode sorting, number formatting,
 * axis ticks, cloud coordinate scale, and table row selection.
 */

/**
 * The input of the printed example: twelve points around the unit circle at angles 30i degrees, radii
 * 1 + 0.15 sin(3i), in the plane z = 0, to three decimals. Literals, not Math.sin and Math.cos at run
 * time: those can differ in the last bit between JavaScript engines, and so would the printed H1 death.
 */
export const EXAMPLE_ROWS: readonly (readonly number[])[] = [
  [1, 0, 0],
  [0.884, 0.511, 0],
  [0.479, 0.83, 0],
  [0, 1.062, 0],
  [-0.46, 0.796, 0],
  [-0.951, 0.549, 0],
  [-0.887, 0, 0],
  [-0.975, -0.563, 0],
  [-0.432, -0.748, 0],
  [0, -1.143, 0],
  [0.426, -0.738, 0],
  [0.996, -0.575, 0],
];

/** The input of the printed example, as fresh rows. */
export function exampleRows(): number[][] {
  return EXAMPLE_ROWS.map((row) => [...row]);
}

export type Bar = { dim: number; birth: number; death: number };

/** Initial squared radius t for the slider. */
export const INITIAL_T = 0.3;

/** Width and height of the point-cloud SVG viewBox. */
export const CLOUD_SIZE = 320;

/** Padding around the point-cloud SVG so balls at `tMax` are never clipped. */
export const CLOUD_PAD = 16;

/** Upper bound on the example cloud's coordinate magnitude (max |x|, |y| is 1.143). */
export const CLOUD_RADIUS = 1.15;

/** Maximum rows shown in the barcode data table. */
export const TABLE_LIMIT = 50;

/** Pairs `[b0, d0, b1, d1, …]` per dimension to bars, longest first within a dimension. */
export function barsOf(pairs: ArrayLike<number>[]): Bar[] {
  const bars: Bar[] = [];
  pairs.forEach((flat, dim) => {
    const own: Bar[] = [];
    for (let i = 0; i + 1 < flat.length; i += 2) own.push({ dim, birth: flat[i]!, death: flat[i + 1]! });
    own.sort((a, b) => b.death - b.birth - (a.death - a.birth));
    bars.push(...own);
  });
  return bars;
}

/** A number as the page prints it: −0 as 0, ∞ for Infinity, five significant digits otherwise. */
export function fmt(x: number): string {
  if (x === Infinity) return "∞";
  if (Object.is(x, -0) || x === 0) return "0";
  return Number(x.toPrecision(5)).toString();
}

/** Axis ticks at round values (1, 2 or 5 times a power of ten), from 0 up to `max`. */
export function niceTicks(max: number, count = 4): number[] {
  if (!(max > 0) || !Number.isFinite(max)) return [0];
  const raw = max / count;
  const power = 10 ** Math.floor(Math.log10(raw));
  const r = raw / power;
  const step = (r < 1.5 ? 1 : r < 3 ? 2 : r < 7 ? 5 : 10) * power;
  const ticks: number[] = [];
  for (let i = 0; i * step <= max * (1 + 1e-9); i++) ticks.push(Number((i * step).toPrecision(12)));
  return ticks;
}

/** Upper end of the squared-radius slider and barcode axis: 1.15× the largest finite death, or 1 if none. */
export function tMaxFor(bars: Bar[]): number {
  const finite = bars.filter((b) => b.death !== Infinity).map((b) => b.death);
  return finite.length > 0 ? Math.max(...finite) * 1.15 : 1;
}

export interface CloudScale {
  /** Pixels per world unit. */
  s: number;
  /** Ball radius in pixels at squared radius `t`. */
  radius: (t: number) => number;
  /** Horizontal world coordinate to SVG x. */
  x: (v: number) => number;
  /** Vertical world coordinate to SVG y (y increases upward in world space). */
  y: (v: number) => number;
}

/**
 * The scale fits the cloud (radius up to 1.143) with its balls up to the slider's end (`tMax`),
 * so no ball is cut by the SVG frame `[pad, size - pad]`.
 */
export function cloudScale(tMax: number, size = CLOUD_SIZE, pad = CLOUD_PAD): CloudScale {
  const s = (size / 2 - pad) / (CLOUD_RADIUS + Math.sqrt(Math.max(tMax, 0)));
  return {
    s,
    radius: (t: number) => Math.sqrt(Math.max(t, 0)) * s,
    x: (v: number) => size / 2 + v * s,
    y: (v: number) => size / 2 - v * s,
  };
}

/** Persistence `death - birth` of a bar (`Infinity` for an essential bar). */
export function persistenceOf(bar: Bar): number {
  return bar.death === Infinity ? Number.POSITIVE_INFINITY : bar.death - bar.birth;
}

/** Chart order when every bar fits; otherwise the most persistent rows up to `limit`. */
export function rowsForTable(bars: Bar[], limit = TABLE_LIMIT): Bar[] {
  if (bars.length <= limit) return bars;
  return [...bars].sort((a, b) => persistenceOf(b) - persistenceOf(a)).slice(0, limit);
}
