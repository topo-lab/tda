/**
 * Persistence vineyards: the classes of a filtered complex followed through
 * a homotopy of its values (internal module; the package root re-exports
 * the API).
 */
import { call, module } from './load.js';
import { f64, int, kind, minPersistence as checkMinPersistence, nonNegative, options, points } from './check.js';
import type { Keys, PointCloud, Vec } from './check.js';
import { gridArgs } from './complex.js';
import { complexArgs } from './persistence.js';
import type { Complex, ComplexLike, Grid, Scale } from './types.js';

/** Options of {@link vineyard}. */
export interface VineyardOptions {
  /**
   * Leave out the vines whose `death − birth` is at most `minPersistence` at
   * every knot; essential vines are always kept. A finite number `>= 0`.
   * Default 0: only the vines that never leave the diagonal are left out.
   */
  minPersistence?: number;
}

const VINEYARD_KEYS: Keys<VineyardOptions> = { minPersistence: true };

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
  const o = options<VineyardOptions>(opts, 'vineyard', VINEYARD_KEYS);
  const c = complexArgs(complex, 'complex');
  const minPersistence = checkMinPersistence(o.minPersistence);
  if (!isList(frames)) {
    throw new TypeError(`frames must be an array of value arrays (Float64Array or arrays of numbers), got ${kind(frames)}`);
  }
  const n = c.filtrations.length;
  const count = frames.length + 1;
  const all = new Float64Array(n * count);
  all.set(c.filtrations);
  for (let m = 0; m < frames.length; m++) {
    const frame = f64(frames[m], `frames[${m}]`);
    if (frame.length !== n) {
      throw new RangeError(`frames[${m}] must have one value per simplex (${n}), got ${frame.length}`);
    }
    all.set(frame, n * (m + 1));
  }
  return call('vineyard', (m) => vinesOf(m.vineyardFlat(c.vertices, c.offsets, all, count, minPersistence), c.scale));
}

/** What the module's vineyard functions return. */
// eslint-disable-next-line @typescript-eslint/no-explicit-any
type Raw = any;

/** The vines of a module result. */
function vinesOf(raw: Raw, scale: Scale): Vineyard {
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
    scale,
    coeff: 2
  };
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
 * The vines of a sequence of images or volumes ({@link cubicalVineyard}),
 * as typed arrays: the fields of {@link Vineyard}, with cells of the cubical
 * complex in place of simplices.
 */
export interface CubicalVineyard {
  /** The homology dimension of each vine (constant along it). */
  dims: Uint8Array;
  /** Length `count + 1`; vine `v` owns the knots `offsets[v] .. offsets[v + 1]`. */
  offsets: Uint32Array;
  /** The time of each knot: image `m` is at time `m`. */
  times: Float64Array;
  /** The birth at each knot. */
  births: Float64Array;
  /** The death at each knot, `Infinity` for an essential class. */
  deaths: Float64Array;
  /**
   * The cell that creates the class from each knot to the next, as its
   * position in the bitmap (the numbering of {@link CubicalComplex}`.cells`:
   * `2 · shape[i] + 1` positions along axis `i`, row-major; the pixel at
   * `(p0, p1, …)` is the cell at `(2 p0 + 1, 2 p1 + 1, …)`).
   */
  birthCells: Uint32Array;
  /** The cell that destroys it from each knot to the next, a bitmap position, `-1` for an essential class. */
  deathCells: Int32Array;
  /** The number of transpositions of adjacent cells the homotopy made. */
  transpositions: number;
  /** How many of them switched the pairing (each adds a knot to two vines). */
  switches: number;
  /** The images' shape, slowest axis first. */
  shape: number[];
  /** Always `'value'`: the images' own values. */
  scale: 'value';
  /** Always 2: vineyards are computed over Z/2. */
  coeff: 2;
}

/**
 * The persistence vineyard of a sequence of images or volumes of one shape:
 * the classes of the sublevel-set persistence diagram (T-construction, as
 * {@link cubicalPersistence}) followed from one image to the next.
 *
 * Every image values the cells of one cubical complex, the T-construction
 * complex of the grid: a top-dimensional cell (pixel, voxel) by its value,
 * every other cell by the smallest value of the top cells containing it.
 * Between two images every cell's value moves on a straight line, and the
 * vines follow that homotopy by the transposition updates of
 * {@link vineyard}. At image `m` the vines' points with `death > birth` are
 * the pairs of `cubicalPersistence(images[m])`. Between two images the
 * values interpolated are those of the cells, not of the pixels: a lower
 * cell is at the interpolation of its two values, which can lie below the
 * T-construction of the interpolated image.
 *
 * Every image must be a {@link Grid} of the shape of `images[0]` with
 * finite values. Over Z/2.
 */
export function cubicalVineyard(images: ArrayLike<Grid>, opts?: VineyardOptions): CubicalVineyard {
  module();
  const o = options<VineyardOptions>(opts, 'cubicalVineyard', VINEYARD_KEYS);
  const minPersistence = checkMinPersistence(o.minPersistence);
  const count = frameList(images, 'images', 'images { values: Float64Array, shape: number[] }', 'image');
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
    const raw = m.cubicalVineyardFlat(extents, all, count, minPersistence);
    const { birthSimplices, deathSimplices, ...rest } = vinesOf(raw, 'value');
    return { ...rest, birthCells: birthSimplices, deathCells: deathSimplices, shape, scale: 'value' as const, coeff: 2 as const };
  });
}

// ---------------------------------------------------------------------------
// Moving point clouds
// ---------------------------------------------------------------------------

/** Options of {@link ripsVineyard}. */
export interface RipsVineyardOptions {
  /** The highest homology dimension, an integer from 0 to 9. Default 1. */
  maxDim?: number;
  /**
   * Keep the simplices each of whose edges is at most `maxEdgeLength` long
   * in some cloud (the cloud may differ from edge to edge), non-negative.
   * Default `Infinity`: every simplex of
   * up to `maxDim + 1` dimensions, and every vine exact.
   */
  maxEdgeLength?: number;
  /**
   * Leave out the vines whose `death − birth` is at most `minPersistence` at
   * every knot; essential vines are always kept. A finite number `>= 0`.
   * Default 0: only the vines that never leave the diagonal are left out.
   */
  minPersistence?: number;
}

const RIPS_VINEYARD_KEYS: Keys<RipsVineyardOptions> = { maxDim: true, maxEdgeLength: true, minPersistence: true };

/** The result of {@link ripsVineyard}: the vines and the complex they live on. */
export interface RipsVineyard extends Vineyard {
  /**
   * The complex every cloud values, at its values in `clouds[0]`, in the
   * documented order of a {@link Complex}: `birthSimplices` and
   * `deathSimplices` index its simplices, whose vertices are point indices.
   */
  complex: Complex;
}

/**
 * The persistence vineyard of a moving point cloud: the classes of the
 * Vietoris–Rips diagram followed from one cloud to the next. `clouds[m]`
 * holds the same points, in the same order, at time `m`.
 *
 * One complex serves every cloud: the simplices of up to `maxDim + 1`
 * dimensions whose edges are each at most `maxEdgeLength` long in at least
 * one cloud (all of them by default). Cloud `m` values each simplex by its
 * longest edge there, as {@link ripsComplex} does, and between two clouds
 * every simplex's value moves on a straight line; the vines follow that
 * homotopy by the transposition updates of {@link vineyard}. The values are
 * interpolated, not the points: between two clouds a simplex is at the
 * interpolation of its two lengths, not at its length in the interpolated
 * cloud.
 *
 * At cloud `m` the vines' points with `death > birth` are the pairs of
 * `ripsPersistence(clouds[m], { maxDim })`. With a finite `maxEdgeLength`,
 * every vine is exact while its death is below `maxEdgeLength`: the complex
 * holds every simplex of value up to `maxEdgeLength`, at each cloud and at
 * every time between two clouds, at its own value. A death at or above
 * `maxEdgeLength` says only that the class persists until `maxEdgeLength`
 * at least.
 *
 * Every cloud must have the number of points and the `d` of `clouds[0]`,
 * with finite coordinates. Over Z/2.
 */
export function ripsVineyard(clouds: ArrayLike<PointCloud>, opts?: RipsVineyardOptions): RipsVineyard {
  module();
  const o = options<RipsVineyardOptions>(opts, 'ripsVineyard', RIPS_VINEYARD_KEYS);
  const maxDim = o.maxDim === undefined ? 1 : int(o.maxDim, 'maxDim', 0, 9);
  const maxEdgeLength = o.maxEdgeLength === undefined ? Infinity : nonNegative(o.maxEdgeLength, 'maxEdgeLength');
  const minPersistence = checkMinPersistence(o.minPersistence);
  const count = frameList(clouds, 'clouds', 'point clouds { coords: Float64Array, d: number }', 'point cloud');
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
    const raw = m.ripsVineyardFlat(all, d, count, maxEdgeLength, maxDim, minPersistence);
    return {
      ...vinesOf(raw, 'edgeLength'),
      complex: { vertices: raw.vertices, offsets: raw.complexOffsets, filtrations: raw.filtrations, scale: 'edgeLength' as const }
    };
  });
}
