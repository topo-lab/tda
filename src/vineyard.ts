/**
 * Persistence vineyards: the classes of a filtered complex followed through
 * a homotopy of its values (internal module; the package root re-exports
 * the API).
 */
import { call, module } from './load.js';
import { kind, minPersistence as checkMinPersistence, numbers, options } from './check.js';
import type { Vec } from './check.js';
import { complexArgs } from './persistence.js';
import type { ComplexLike, Scale } from './types.js';

/** Options of {@link vineyard}. */
export interface VineyardOptions {
  /**
   * Leave out the vines whose `death − birth` is at most `minPersistence` at
   * every knot; essential vines are always kept. A finite number `>= 0`.
   * Default 0: only the vines that never leave the diagonal are left out.
   */
  minPersistence?: number;
}

/**
 * The vines of a homotopy, as typed arrays. Vine `v` is one class followed
 * through time: its knots are the entries `offsets[v] .. offsets[v + 1]` of
 * `times`, `births`, `deaths`, `birthSimplices` and `deathSimplices`, in
 * time order: its state at time 0, at every switch of the pairing that
 * involves it, and at every frame. Between two consecutive knots its birth
 * and death are linear in time, so the knots are the whole vine.
 *
 * The vines come by dimension, and within a dimension in the order of
 * `persistence(complex)` at time 0 (the classes with a death by their death
 * simplex, then the essential classes by their birth simplex).
 */
export interface Vineyard {
  /** The homology dimension of each vine (constant along it). */
  dims: Uint8Array;
  /** Length `count + 1`; vine `v` owns the knots `offsets[v] .. offsets[v + 1]`. */
  offsets: Uint32Array;
  /** The time of each knot: frame `m` is at time `m`. */
  times: Float64Array;
  /** The birth at each knot. */
  births: Float64Array;
  /** The death at each knot, `Infinity` for an essential class. */
  deaths: Float64Array;
  /** The simplex (an index into the input complex) that creates the class from each knot to the next. */
  birthSimplices: Uint32Array;
  /** The simplex that destroys it from each knot to the next, `-1` for an essential class. */
  deathSimplices: Int32Array;
  /** The number of transpositions of adjacent simplices the homotopy made. */
  transpositions: number;
  /** How many of them switched the pairing (each adds a knot to two vines). */
  switches: number;
  /** The quantity the values measure (the complex's `scale`, `'value'` when it has none). */
  scale: Scale;
  /** Always 2: vineyards are computed over Z/2. */
  coeff: 2;
}

/**
 * The persistence vineyard of a filtered simplicial complex whose values
 * change: `complex.filtrations` are the values at time 0, and `frames[m]`
 * (one value per simplex, in the complex's order) those at time `m + 1`.
 * Between two frames every value moves on a straight line, and the result
 * follows every class of the persistence diagram through that homotopy.
 *
 * The algorithm is that of Cohen-Steiner, Edelsbrunner and Morozov ("Vines
 * and vineyards by updating persistence in linear time", SoCG 2006): the
 * matrix decomposition behind `persistence` is computed once, at time 0,
 * and repaired in time linear in the number of simplices each time two
 * simplices adjacent in the filtration order exchange their places, instead
 * of being recomputed. Over Z/2.
 *
 * The complex must be closed, and monotone at time 0 and at every frame (no
 * face valued above a coface); every value must be finite. Anything else is
 * a `RangeError` naming the simplex. Simplices of equal value keep their
 * order, which at time 0 is the documented order of {@link Complex}: at a
 * frame the vines' points with `death > birth` are the pairs of
 * `persistence` of the complex with that frame's values, and at any time in
 * between those of the interpolated values.
 */
export function vineyard(complex: ComplexLike, frames: ArrayLike<Vec>, opts?: VineyardOptions): Vineyard {
  module();
  const o = options<VineyardOptions>(opts, 'opts');
  const c = complexArgs(complex, 'complex');
  const minPersistence = checkMinPersistence(o.minPersistence);
  if (frames === null || typeof frames !== 'object' || typeof (frames as ArrayLike<Vec>).length !== 'number' || ArrayBuffer.isView(frames)) {
    throw new TypeError(`frames must be an array of value arrays (Float64Array or arrays of numbers), got ${kind(frames)}`);
  }
  const n = c.filtrations.length;
  const count = frames.length + 1;
  const all = new Float64Array(n * count);
  all.set(c.filtrations);
  for (let m = 0; m < frames.length; m++) {
    const frame = numbers(frames[m], `frames[${m}]`);
    if (frame.length !== n) {
      throw new RangeError(`frames[${m}] must have one value per simplex (${n}), got ${frame.length}`);
    }
    all.set(frame, n * (m + 1));
  }
  return call((m) => {
    const raw = m.vineyardFlat(c.vertices, c.offsets, all, count, minPersistence);
    return {
      dims: raw.dims,
      offsets: raw.offsets,
      times: raw.times,
      births: raw.births,
      deaths: raw.deaths,
      birthSimplices: raw.birthSimplices,
      deathSimplices: raw.deathSimplices,
      transpositions: raw.transpositions,
      switches: raw.switches,
      scale: c.scale,
      coeff: 2
    };
  });
}
