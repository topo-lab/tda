/**
 * One-dimensional cubical cover of a scalar lens range, and its pull-back.
 *
 * MIT clean-room code written from the mathematics (Singh–Mémoli–Carlsson
 * 2007, "cover of the parameter space by overlapping intervals"). No
 * third-party Mapper source was consulted.
 */

import type { MapperCoverSet } from './types.js';

/** A built interval cover. `sets[i].bounds` is `[[lo, hi]]`, closed. */
export interface IntervalCover {
  /** Lens range covered, `[min, max]`. */
  min: number;
  max: number;
  /** Number of intervals N. */
  intervals: number;
  /** Overlap fraction g in [0, 1). */
  overlap: number;
  /** Common interval length ℓ. */
  length: number;
  /** Distance between consecutive interval starts, s = ℓ (1 − g). */
  step: number;
  sets: MapperCoverSet[];
}

/**
 * Build N closed intervals of common length over `[min, max]` such that the
 * union is exactly `[min, max]` and consecutive intervals overlap on a
 * segment of length g·ℓ.
 *
 * Endpoint rule (this is the contract, pinned by test/mapper_cover.test.mjs):
 *
 *   L = max − min
 *   ℓ = L / (1 + (N − 1)(1 − g))        common interval length
 *   s = ℓ (1 − g)                        start-to-start step
 *   lo_i = min + i·s                     i = 0 … N−1  (lo_0 = min exactly)
 *   hi_i = lo_{i+1} + g·ℓ                i = 0 … N−2
 *   hi_{N−1} = max                       exactly
 *
 * Derivation: N intervals of length ℓ stepping by s span (N−1)s + ℓ, and
 * that span must equal L; substituting s = ℓ(1 − g) gives ℓ above. In exact
 * arithmetic hi_i = lo_i + s + g·ℓ = lo_i + ℓ, so every interval has length
 * ℓ, and the overlap of intervals i and i+1 is hi_i − lo_{i+1} = g·ℓ.
 *
 * Why hi_i is written as lo_{i+1} + g·ℓ and not lo_i + ℓ: the two are equal
 * in exact arithmetic but differ by an ulp in doubles, and the form used
 * makes the two properties a consumer relies on hold by construction rather
 * than by luck — the union has no gap (hi_i ≥ lo_{i+1} because g·ℓ ≥ 0),
 * and at g = 0 consecutive intervals share their endpoint EXACTLY, so a
 * value sitting on it is in both closed intervals. Pinning hi_{N−1} to `max`
 * rather than computing it is the other guard: the last interval never
 * falls one ulp short of the range (the classic off-by-one).
 *
 * With N = 1 the single interval is `[min, max]` and g is irrelevant.
 *
 * @throws on a non-positive-length range, a non-integer or non-positive N, or
 *         g outside [0, 1)
 */
export function buildIntervalCover(
  min: number,
  max: number,
  intervals: number,
  overlap: number
): IntervalCover {
  if (!Number.isFinite(min) || !Number.isFinite(max)) {
    throw new RangeError(`Cover range must be finite, got [${min}, ${max}]`);
  }
  if (!(max > min)) {
    throw new RangeError(
      `Cover range must have positive length, got [${min}, ${max}] ` +
      `(a constant lens has no cover to scrub)`
    );
  }
  validateCoverOptions(intervals, overlap);

  const N = intervals;
  const g = overlap;
  const L = max - min;
  const length = L / (1 + (N - 1) * (1 - g));
  const step = length * (1 - g);

  const overlapLength = g * length;
  const lows = new Float64Array(N);
  for (let i = 0; i < N; i++) lows[i] = i === 0 ? min : min + i * step;

  const sets: MapperCoverSet[] = new Array<MapperCoverSet>(N);
  for (let i = 0; i < N; i++) {
    const lo = lows[i]!;
    const hi = i === N - 1 ? max : lows[i + 1]! + overlapLength;
    sets[i] = { id: i, bounds: [[lo, hi]] };
  }

  return { min, max, intervals: N, overlap: g, length, step, sets };
}

/**
 * Argument checks shared by `buildIntervalCover` and `mapper`, so the cover
 * parameters are rejected with the same message from either entry.
 */
export function validateCoverOptions(intervals: number, overlap: number): void {
  if (typeof intervals !== 'number') throw new TypeError(`cover.intervals must be a number, got ${typeof intervals}`);
  if (!Number.isInteger(intervals) || intervals < 1) {
    throw new RangeError(`cover.intervals must be a positive integer, got ${intervals}`);
  }
  if (typeof overlap !== 'number') throw new TypeError(`cover.overlap must be a number, got ${typeof overlap}`);
  if (!(overlap >= 0 && overlap < 1)) {
    throw new RangeError(`cover.overlap must lie in [0, 1), got ${overlap}`);
  }
}

/** Smallest and largest lens value; both finite when the input is. */
export function lensRange(values: ArrayLike<number>): { min: number; max: number } {
  let min = Infinity;
  let max = -Infinity;
  for (let i = 0; i < values.length; i++) {
    const v = values[i]!;
    if (v < min) min = v;
    if (v > max) max = v;
  }
  return { min, max };
}

/**
 * Pull the cover back along the lens: `result[i]` lists, in ascending order,
 * the indices of the points whose lens value lies in the closed interval of
 * cover set `i`. A value in an overlap is listed under every interval that
 * contains it; a value at a shared endpoint (g = 0) is listed under both.
 *
 * Cost O(n · N). Deliberately not the arithmetic shortcut
 * (`floor((v − min) / s)`): that shortcut and the closed-interval test can
 * disagree by one ulp at a boundary, and the closed test is the definition.
 */
export function pullBack(values: ArrayLike<number>, cover: IntervalCover): number[][] {
  const N = cover.sets.length;
  const lows = new Float64Array(N);
  const highs = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    const b = cover.sets[i]!.bounds[0]!;
    lows[i] = b[0]!;
    highs[i] = b[1]!;
  }
  const members: number[][] = [];
  for (let i = 0; i < N; i++) members.push([]);
  for (let p = 0; p < values.length; p++) {
    const v = values[p]!;
    for (let i = 0; i < N; i++) {
      if (v >= lows[i]! && v <= highs[i]!) members[i]!.push(p);
    }
  }
  return members;
}
