/**
 * The vineyard example of the Vineyards guide: a signal of 48 samples whose three wells change depth over
 * 25 frames, and the vines `cubicalVineyard` follows through them. Shared by the build-time figure
 * (VineyardFigure.astro computes the vines once, in Node) and the live figure (VineyardExample.tsx, which
 * can compute them again in the reader's browser). No colour, no DOM.
 */

/** Samples per frame. */
export const SAMPLES = 48;
/** Frames: image `m` is at time `m`. */
export const FRAMES = 25;
/** Vines whose death − birth stays at most this at every knot are left out (`minPersistence`). */
export const MIN_PERSISTENCE = 0.03;

const well = (x: number, centre: number) => Math.exp(-(((x - centre) / 0.1) ** 2));

/**
 * The signal at frame `m`: the line 1 − 0.4x minus three wells at 0.2, 0.5 and 0.8 of it. The left well
 * keeps its depth (0.45), the middle one deepens (0.15 to 0.65), the right one fills up (0.6 to 0.1). Values are
 * rounded to three decimals, so the input is the same in every JavaScript engine (Math.exp may differ in
 * the last bit) and on the page and at build time.
 */
export function signal(m: number): number[] {
  const s = m / (FRAMES - 1);
  const values: number[] = [];
  for (let i = 0; i < SAMPLES; i++) {
    const x = i / (SAMPLES - 1);
    const v = 1 - 0.4 * x - 0.45 * well(x, 0.2) - (0.15 + 0.5 * s) * well(x, 0.5) - (0.6 - 0.5 * s) * well(x, 0.8);
    values.push(Math.round(v * 1000) / 1000);
  }
  return values;
}

/** Every frame of the example, as `cubicalVineyard` takes them. */
export function exampleImages(): { values: Float64Array; shape: number[] }[] {
  return Array.from({ length: FRAMES }, (_, m) => ({ values: Float64Array.from(signal(m)), shape: [SAMPLES] }));
}

/** The fields of a `CubicalVineyard` the figure draws, as plain arrays (serialisable as island props). */
export interface Vines {
  dims: number[];
  offsets: number[];
  times: number[];
  births: number[];
  /** `null` for Infinity (JSON has no Infinity). */
  deaths: (number | null)[];
  birthCells: number[];
  deathCells: number[];
  transpositions: number;
  switches: number;
}

/** The arrays of a `CubicalVineyard` as {@link Vines}. */
export function plainVines(v: {
  dims: ArrayLike<number>;
  offsets: ArrayLike<number>;
  times: ArrayLike<number>;
  births: ArrayLike<number>;
  deaths: ArrayLike<number>;
  birthCells: ArrayLike<number>;
  deathCells: ArrayLike<number>;
  transpositions: number;
  switches: number;
}): Vines {
  return {
    dims: Array.from(v.dims),
    offsets: Array.from(v.offsets),
    times: Array.from(v.times),
    births: Array.from(v.births),
    deaths: Array.from(v.deaths, (d) => (d === Infinity ? null : d)),
    birthCells: Array.from(v.birthCells),
    deathCells: Array.from(v.deathCells),
    transpositions: v.transpositions,
    switches: v.switches,
  };
}

/** One vine at time `t`: its point, and the cells that carry it from the knot at or before `t`. */
export interface VinePoint {
  vine: number;
  birth: number;
  /** Infinity for an essential class. */
  death: number;
  birthCell: number;
  deathCell: number;
}

/** Vine `v` at time `t` (0 ≤ t ≤ FRAMES − 1): birth and death are linear between consecutive knots. */
export function vineAt(V: Vines, v: number, t: number): VinePoint {
  const a = V.offsets[v]!;
  const b = V.offsets[v + 1]!;
  let k = a;
  while (k + 1 < b - 1 && V.times[k + 1]! <= t) k++;
  const t0 = V.times[k]!;
  const t1 = V.times[k + 1] ?? t0;
  const u = t1 > t0 ? Math.min(Math.max((t - t0) / (t1 - t0), 0), 1) : 0;
  const lerp = (x: number, y: number) => x + (y - x) * u;
  const d0 = V.deaths[k] ?? Infinity;
  const d1 = V.deaths[k + 1] ?? Infinity;
  return {
    vine: v,
    birth: lerp(V.births[k]!, V.births[k + 1] ?? V.births[k]!),
    death: d0 === Infinity ? Infinity : lerp(d0, d1),
    birthCell: V.birthCells[k]!,
    deathCell: V.deathCells[k]!,
  };
}

/** The signal at time `t`: each sample moves on a straight line between two frames, as in the vineyard. */
export function signalAt(frames: number[][], t: number): number[] {
  const m = Math.min(Math.floor(t), FRAMES - 2);
  const u = t - m;
  return frames[m]!.map((x, i) => x + (frames[m + 1]![i]! - x) * u);
}

/** Bitmap position of a cell to its place on the line: pixel p spans [p, p + 1], vertex c sits at c / 2. */
export function cellX(cell: number): number {
  return cell / 2;
}
