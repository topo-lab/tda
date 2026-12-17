/**
 * Persistence vineyards: the classes of a filtered complex followed through
 * a homotopy of its values (internal module; the package root re-exports
 * the API).
 */
import { call, module } from './load.js';
import { coeff as checkCoeff, f64, int, kind, minPersistence as checkMinPersistence, nonNegative, options, points } from './check.js';
import type { Keys, PointCloud, Vec } from './check.js';
import { gridArgs } from './complex.js';
import { complexArgs } from './persistence.js';
import type { Complex, ComplexLike, Grid, Scale } from './types.js';

/** Which representative cycles a vineyard function returns. */
export interface VineyardRepresentativesOptions {
  /**
   * Times at which to extract representative cycles, each a finite number in
   * `[0, number of frames − 1]`. Representatives are returned in this order.
   * Every transposition with crossing time `<= t` is applied before the
   * snapshot at `t` is taken (in particular, at `t = 0` on a multi-frame
   * input, tied cells whose order reverses in frame 1 transpose before the
   * `t = 0` snapshot, whereas a 1-frame input has no transpositions).
   */
  times: Vec;
  /**
   * Homology dimensions to return representatives for. Default: all
   * dimensions present in the vineyard; `[]` returns none.
   */
  dims?: number[];
}

const VINEYARD_REPRESENTATIVES_KEYS: Keys<VineyardRepresentativesOptions> = { times: true, dims: true };

/**
 * Representative cycles of a vineyard at requested times, as typed arrays.
 * Representative `r` stands for vine `vines[r]` at time `times[r]` (with
 * homology dimension `dims[r]`, birth `births[r]` and death `deaths[r]` at
 * that time); its cycle is the linear combination of
 * `cells[offsets[r] .. offsets[r + 1]]` with coefficients
 * `coefficients[offsets[r] .. offsets[r + 1]]` in `(−coeff/2, coeff/2]`
 * (all 1 over `Z/2`).
 *
 * Ordered by requested time, then by vine index.
 */
export interface VineyardRepresentatives {
  /** Requested time of each representative. */
  times: Float64Array;
  /** Vine index (`0 .. dims.length − 1` of the enclosing vineyard) of each representative. */
  vines: Uint32Array;
  /** Homology dimension of each representative. */
  dims: Uint8Array;
  /** Birth of the vine at `times[r]`. */
  births: Float64Array;
  /** Death of the vine at `times[r]`, `Infinity` for an essential class. */
  deaths: Float64Array;
  /** Length `count + 1`: representative `r` owns `offsets[r] .. offsets[r + 1]` of `cells` and `coefficients`. */
  offsets: Uint32Array;
  /**
   * Cell indices of each cycle: simplex indices into the input complex for
   * {@link vineyard}, bitmap positions for {@link cubicalVineyard}, simplex
   * indices into the returned `complex` for {@link ripsVineyard}.
   */
  cells: Uint32Array;
  /** Coefficient of each cell in `(−coeff/2, coeff/2]`; all 1 over `Z/2`. */
  coefficients: Int32Array;
}

const EMPTY_F64 = new Float64Array(0);
const EMPTY_U32 = new Uint32Array(0);

/** Checks a vineyard `representatives` option against `[0, maxTime]` and `0 .. maxDim`. */
function repRequest(
  v: unknown,
  fn: string,
  maxTime: number,
  maxDim: number
): { withReps: boolean; times: Float64Array; filterDims: boolean; dims: Uint32Array } {
  if (v === undefined) return { withReps: false, times: EMPTY_F64, filterDims: false, dims: EMPTY_U32 };
  const o = options<VineyardRepresentativesOptions>(v, fn, VINEYARD_REPRESENTATIVES_KEYS, 'representatives', 'representatives.');
  const times = f64(o.times, 'representatives.times');
  for (let i = 0; i < times.length; i++) {
    const t = times[i]!;
    if (!Number.isFinite(t) || t < 0 || t > maxTime) {
      throw new RangeError(`representatives.times[${i}] must be between 0 and ${maxTime}, got ${t}`);
    }
  }
  if (o.dims === undefined) return { withReps: true, times, filterDims: false, dims: EMPTY_U32 };
  if (!Array.isArray(o.dims)) throw new TypeError(`representatives.dims must be an array of integers, got ${kind(o.dims)}`);
  const dims = new Uint32Array(o.dims.length);
  for (let i = 0; i < o.dims.length; i++) dims[i] = int(o.dims[i], `representatives.dims[${i}]`, 0, maxDim);
  return { withReps: true, times, filterDims: true, dims };
}

/** Options of {@link vineyard} and {@link cubicalVineyard}. */
export interface VineyardOptions {
  /** The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2. */
  coeff?: number;
  /**
   * Leave out the vines whose `death − birth` is at most `minPersistence` at
   * every breakpoint; essential vines are always kept. A finite number `>= 0`.
   * Default 0: only the vines that never leave the diagonal are left out.
   */
  minPersistence?: number;
  /**
   * Also return one representative cycle per kept vine persisting at each
   * requested time (`death > birth` at that time, or essential) in the
   * requested dimensions. Every transposition at crossing time `<= t` is
   * applied before the snapshot at `t` is taken.
   */
  representatives?: VineyardRepresentativesOptions;
}

const VINEYARD_KEYS: Keys<VineyardOptions> = { coeff: true, minPersistence: true, representatives: true };

/**
 * The vines of a homotopy, as typed arrays. Vine `v` is one class followed
 * through time: its breakpoints are the entries `offsets[v] .. offsets[v + 1]` of
 * `times`, `births`, `deaths`, `birthSimplices` and `deathSimplices`, in
 * time order: its state at time 0, at every switch of the pairing that
 * involves it, and at every frame. Between two consecutive breakpoints its birth
 * and death are linear in time, so the breakpoints are the whole vine. The times
 * of a vine's breakpoints are non-decreasing, not strictly increasing: two breakpoints
 * share a time when a switch happens at time 0 or at a frame (where values
 * are tied), and when two crossings are equal within rounding.
 *
 * The vines come by dimension, and within a dimension in the order of
 * `persistence(complex)` at time 0 (the classes with a death by their death
 * simplex, then the essential classes by their birth simplex).
 */
export interface Vineyard {
  /** The homology dimension of each vine (constant along it). */
  dims: Uint8Array;
  /** Length `count + 1`; vine `v` owns the breakpoints `offsets[v] .. offsets[v + 1]`. */
  offsets: Uint32Array;
  /** The time of each breakpoint: frame `m` is at time `m`. Non-decreasing along a vine; two breakpoints may share a time. */
  times: Float64Array;
  /** The birth at each breakpoint. */
  births: Float64Array;
  /** The death at each breakpoint, `Infinity` for an essential class. */
  deaths: Float64Array;
  /** The simplex (an index into the input complex) that creates the class from each breakpoint to the next. */
  birthSimplices: Uint32Array;
  /** The simplex that destroys it from each breakpoint to the next, `-1` for an essential class. */
  deathSimplices: Int32Array;
  /** The number of transpositions of adjacent simplices the homotopy made. */
  transpositions: number;
  /** How many of them switched the pairing (each adds a breakpoint to two vines). */
  switches: number;
  /** The quantity the values measure (the complex's `scale`, `'value'` when it has none). */
  scale: Scale;
  /** The prime `p` of the coefficient field `Z/p`. */
  coeff: number;
  /** Present only when `representatives` was requested. */
  representatives?: VineyardRepresentatives;
}

/**
 * The persistence vineyard of a filtered simplicial complex whose values
 * change: `complex.filtrations` are the values at time 0, and `frames[m]`
 * (one value per simplex, in the complex's order) those at time `m + 1`.
 * Between two frames every value moves on a straight line, and the result
 * follows every class of the persistence diagram through that homotopy over
 * `Z/coeff`.
 *
 * The algorithm is the linear-time transposition update ([9](https://topolab.ai/tda/docs/references/#cohen-steiner-edelsbrunner-and-morozov-2006)): the
 * matrix decomposition behind `persistence` is computed once, at time 0,
 * and repaired in time linear in the number of simplices each time two
 * simplices adjacent in the filtration order exchange their places, instead
 * of being recomputed.
 *
 * The complex must be closed, and monotone at time 0 and at every frame (no
 * face valued above a coface); every value must be finite. Anything else is
 * a `RangeError` naming the simplex. Simplices of equal value keep their
 * order, which at time 0 is the documented order of {@link Complex}: at a
 * frame the vines' points with `death > birth` are the pairs of
 * `persistence` of the complex with that frame's values (over the same
 * `coeff`), and at any time in between those of the interpolated values.
 *
 * Memory bounds a vineyard before its size limits do: the decomposition
 * keeps U, every column addition of the reduction at time 0 (on tied or
 * evenly spread values many times the number of simplices), and
 * transpositions fill it in further. A vineyard that does not fit throws
 * `TOO_LARGE` (phase `'boundary matrix'`). The same holds for
 * {@link cubicalVineyard} and {@link ripsVineyard}.
 */
export function vineyard(complex: ComplexLike, frames: ArrayLike<Vec>, opts?: VineyardOptions): Vineyard {
  module();
  const o = options<VineyardOptions>(opts, 'vineyard', VINEYARD_KEYS);
  const c = complexArgs(complex, 'complex');
  const coeff = checkCoeff(o.coeff);
  const minPersistence = checkMinPersistence(o.minPersistence);
  if (!isList(frames)) {
    throw new TypeError(`frames must be an array of value arrays (Float64Array or arrays of numbers), got ${kind(frames)}`);
  }
  const n = c.filtrations.length;
  const count = frames.length + 1;
  const rep = repRequest(o.representatives, 'vineyard', count - 1, 255);
  const all = new Float64Array(n * count);
  all.set(c.filtrations);
  for (let m = 0; m < frames.length; m++) {
    const frame = f64(frames[m], `frames[${m}]`);
    if (frame.length !== n) {
      throw new RangeError(`frames[${m}] must have one value per simplex (${n}), got ${frame.length}`);
    }
    all.set(frame, n * (m + 1));
  }
  return call('vineyard', (m) =>
    vinesOf(m.vineyardFlat(c.vertices, c.offsets, all, count, minPersistence, coeff, rep.times, rep.withReps, rep.dims, rep.filterDims), c.scale, coeff)
  );
}

/** What the module's vineyard functions return. */
// eslint-disable-next-line @typescript-eslint/no-explicit-any
type Raw = any;

/** The vines of a module result. */
function vinesOf(raw: Raw, scale: Scale, coeff: number): Vineyard {
  const out: Vineyard = {
    dims: raw.dims,
    offsets: raw.offsets,
    times: raw.times,
    births: raw.births,
    deaths: raw.deaths,
    birthSimplices: raw.birthSimplices,
    deathSimplices: raw.deathSimplices,
    transpositions: raw.transpositions,
    switches: raw.switches,
    scale,
    coeff
  };
  if (raw.representatives !== undefined) out.representatives = raw.representatives;
  return out;
}

/** An array or array-like object (not a typed array) whose length is a non-negative integer. */
function isList(v: unknown): v is ArrayLike<unknown> {
  if (v === null || typeof v !== 'object' || ArrayBuffer.isView(v)) return false;
  const length = (v as ArrayLike<unknown>).length;
  return Number.isSafeInteger(length) && length >= 0;
}

/** An array of inputs (not a typed array), at least one; returns its length. */
function frameList(v: unknown, name: string, plural: string, one: string): number {
  if (!isList(v)) {
    throw new TypeError(`${name} must be an array of ${plural}, got ${kind(v)}`);
  }
  const count = v.length;
  if (count === 0) throw new RangeError(`${name} must hold at least one ${one}, got none`);
  return count;
}

// ---------------------------------------------------------------------------
// Images and volumes
// ---------------------------------------------------------------------------

/**
 * Persistence vineyard of a sequence of images or volumes
 * ({@link cubicalVineyard}), stored as typed arrays. Has the fields of
 * {@link Vineyard}, with cubical complex cells in place of simplices.
 */
export interface CubicalVineyard {
  /** Homology dimension of each vine (constant along the vine). */
  dims: Uint8Array;
  /**
   * Offsets into the breakpoint arrays, of length `count + 1`; vine `v` owns breakpoints
   * `offsets[v] .. offsets[v + 1]`.
   */
  offsets: Uint32Array;
  /** Time coordinate of each breakpoint; image `m` is at time `m`. Non-decreasing along a vine; two breakpoints may share a time (see {@link Vineyard}). */
  times: Float64Array;
  /** The `birth` coordinate at each breakpoint. */
  births: Float64Array;
  /**
   * The `death` coordinate at each breakpoint, or `Infinity` for an essential
   * class.
   */
  deaths: Float64Array;
  /**
   * Cell that creates the class from each breakpoint to the next, given as a
   * bitmap position (numbered as in {@link CubicalComplex}`.cells`:
   * `2 · shape[i] + 1` positions along axis `i`, row-major, so the pixel at
   * `(p0, p1, …)` is the cell at `(2 p0 + 1, 2 p1 + 1, …)`).
   */
  birthCells: Uint32Array;
  /**
   * Cell that destroys the class from each breakpoint to the next, given as a
   * bitmap position, or `-1` for an essential class.
   */
  deathCells: Int32Array;
  /** Number of adjacent-cell transpositions performed along the homotopy. */
  transpositions: number;
  /**
   * Number of transpositions that switched the persistence pairing (each
   * switch adds a breakpoint to two vines).
   */
  switches: number;
  /** Common shape of the input images, slowest axis first. */
  shape: number[];
  /** Filtration scale; always `'value'` (the images' own values). */
  scale: 'value';
  /** The prime `p` of the coefficient field `Z/p`. */
  coeff: number;
  /** Present only when `representatives` was requested. */
  representatives?: VineyardRepresentatives;
}

/**
 * Compute the persistence vineyard of a sequence of images or volumes of the
 * same shape, following the classes of the sublevel-set persistence diagram
 * (T-construction, as in {@link cubicalPersistence}) across frames over
 * `Z/coeff`.
 *
 * Each image assigns values to the cells of one shared cubical complex, the
 * T-construction complex of the grid: each top-dimensional cell (pixel or
 * voxel) takes its own value, and each lower-dimensional cell takes the
 * minimum value among the top-dimensional cells containing it. Between
 * consecutive images, each cell's value moves linearly, and the vines follow
 * that homotopy using the transposition updates of {@link vineyard}. At
 * image `m`, the vine points with `death > birth` are the pairs of
 * `cubicalPersistence(images[m], { coeff })`. Cell values are interpolated
 * between images rather than pixel values: a lower-dimensional cell takes the
 * linear interpolation of its two cell values, which can lie below the
 * T-construction value of the interpolated image.
 *
 * Every image must be a {@link Grid} with the same shape as `images[0]` and
 * finite values.
 */
export function cubicalVineyard(images: ArrayLike<Grid>, opts?: VineyardOptions): CubicalVineyard {
  module();
  const o = options<VineyardOptions>(opts, 'cubicalVineyard', VINEYARD_KEYS);
  const coeff = checkCoeff(o.coeff);
  const minPersistence = checkMinPersistence(o.minPersistence);
  const count = frameList(images, 'images', 'images { values: Float64Array, shape: number[] }', 'image');
  const rep = repRequest(o.representatives, 'cubicalVineyard', count - 1, 255);
  const extents = gridArgs(images[0], 'images[0]');
  const size = images[0]!.values.length;
  const shape = [...images[0]!.shape];
  const all = new Float64Array(size * count);
  for (let m = 0; m < count; m++) {
    const image = images[m];
    if (m > 0) {
      gridArgs(image, `images[${m}]`);
      const other = image!.shape;
      if (other.length !== shape.length || other.some((x, i) => x !== shape[i])) {
        throw new RangeError(`images[${m}].shape must be the shape of images[0] ([${shape.join(', ')}]), got [${other.join(', ')}]`);
      }
    }
    all.set(image!.values, size * m);
  }
  return call('cubicalVineyard', (m) => {
    const raw = m.cubicalVineyardFlat(extents, all, count, minPersistence, coeff, rep.times, rep.withReps, rep.dims, rep.filterDims);
    const { birthSimplices, deathSimplices, ...rest } = vinesOf(raw, 'value', coeff);
    return { ...rest, birthCells: birthSimplices, deathCells: deathSimplices, shape, scale: 'value' as const };
  });
}

// ---------------------------------------------------------------------------
// Moving point clouds
// ---------------------------------------------------------------------------

/** Options for {@link ripsVineyard}. */
export interface RipsVineyardOptions {
  /** Maximum homology dimension, an integer from 0 to 9. Default 1. */
  maxDim?: number;
  /**
   * Keep an edge if its minimum length over all frames is at most the limit. Different edges may qualify in different frames. Evaluate retained simplices at their full frame values.
   * Default `Infinity`: include every simplex up
   * to dimension `maxDim + 1`, so every vine is exact.
   */
  maxEdgeLength?: number;
  /** The prime `p` of the coefficient field `Z/p`, from 2 to `2^31 − 1`. Default 2. */
  coeff?: number;
  /**
   * Minimum persistence threshold, a finite number `>= 0`. Omit vines whose
   * `death − birth` is at most `minPersistence` at every breakpoint; essential
   * vines are always kept. Default 0: omit only vines that never leave the
   * diagonal.
   */
  minPersistence?: number;
  /**
   * Also return one representative cycle per kept vine persisting at each
   * requested time (`death > birth` at that time, or essential) in the
   * requested dimensions (up to `maxDim`). Every transposition at crossing
   * time `<= t` is applied before the snapshot at `t` is taken.
   */
  representatives?: VineyardRepresentativesOptions;
}

const RIPS_VINEYARD_KEYS: Keys<RipsVineyardOptions> = {
  maxDim: true,
  maxEdgeLength: true,
  coeff: true,
  minPersistence: true,
  representatives: true
};

/** Result of {@link ripsVineyard}: the vineyard and its shared complex. */
export interface RipsVineyard extends Vineyard {
  /**
   * Shared complex across all clouds, carrying its values from `clouds[0]`
   * in the documented order of a {@link Complex}. Indexed by `birthSimplices`
   * and `deathSimplices`; its vertices are point indices.
   */
  complex: Complex;
}

/**
 * Compute the persistence vineyard of a moving point cloud, following the
 * classes of the Vietoris–Rips persistence diagram across frames over
 * `Z/coeff`. `clouds[m]` holds the same points in the same order at time `m`.
 *
 * One shared complex serves all clouds: every simplex up to dimension
 * `maxDim + 1` whose edges each have length at most `maxEdgeLength` in at
 * least one cloud (all such simplices by default). Cloud `m` assigns each
 * simplex the length of its longest edge there, as {@link ripsComplex} does,
 * and between consecutive clouds each simplex's value moves linearly; the
 * vines follow that homotopy using the transposition updates of
 * {@link vineyard}. Simplex values are interpolated rather than point
 * coordinates: between two clouds, a simplex takes the linear interpolation
 * of its two lengths, not its length in the interpolated cloud.
 *
 * At cloud `m`, the vine points with `death > birth` are the pairs of
 * `ripsPersistence(clouds[m], { maxDim, coeff })`. With a finite
 * `maxEdgeLength`, every vine is exact while `death` is below
 * `maxEdgeLength`: at each cloud and at every time between consecutive
 * clouds, the complex contains every simplex of value at most
 * `maxEdgeLength` at its exact value. A death at or above `maxEdgeLength`
 * indicates only that the class persists until at least `maxEdgeLength`.
 *
 * Every cloud must have the same number of points and `d` as `clouds[0]`,
 * with finite coordinates.
 */
export function ripsVineyard(clouds: ArrayLike<PointCloud>, opts?: RipsVineyardOptions): RipsVineyard {
  module();
  const o = options<RipsVineyardOptions>(opts, 'ripsVineyard', RIPS_VINEYARD_KEYS);
  const maxDim = o.maxDim === undefined ? 1 : int(o.maxDim, 'maxDim', 0, 9);
  const maxEdgeLength = o.maxEdgeLength === undefined ? Infinity : nonNegative(o.maxEdgeLength, 'maxEdgeLength');
  const coeff = checkCoeff(o.coeff);
  const minPersistence = checkMinPersistence(o.minPersistence);
  const count = frameList(clouds, 'clouds', 'point clouds { coords: Float64Array, d: number }', 'point cloud');
  const rep = repRequest(o.representatives, 'ripsVineyard', count - 1, maxDim);
  const n = points(clouds[0], 'clouds[0]', { squaredDistances: true });
  const d = clouds[0]!.d;
  const size = clouds[0]!.coords.length;
  const all = new Float64Array(size * count);
  for (let m = 0; m < count; m++) {
    const c = clouds[m];
    if (m > 0) {
      const k = points(c, `clouds[${m}]`, { squaredDistances: true });
      if (c!.d !== d || k !== n) {
        throw new RangeError(`clouds[${m}] must have the ${n} points of ${d} coordinates of clouds[0], got ${k} points of ${c!.d}`);
      }
    }
    all.set(c!.coords, size * m);
  }
  return call('ripsVineyard', (m) => {
    const raw = m.ripsVineyardFlat(all, d, count, maxEdgeLength, maxDim, minPersistence, coeff, rep.times, rep.withReps, rep.dims, rep.filterDims);
    return {
      ...vinesOf(raw, 'edgeLength', coeff),
      complex: { vertices: raw.vertices, offsets: raw.complexOffsets, filtrations: raw.filtrations, scale: 'edgeLength' as const }
    };
  });
}
