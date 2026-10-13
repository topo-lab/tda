/**
 * What is read off a persistence diagram: Betti numbers and curves,
 * landscapes, images, and the distances between two diagrams (internal
 * module; the package root re-exports the API).
 */
import { call, module } from './load.js';
import { f64, finite, int, kind, noNaN, num, numbers, options } from './check.js';
import type { Vec } from './check.js';
import type { Diagram } from './types.js';

/**
 * The `[birth, death, …]` arrays of a diagram, after their checks: an even
 * length and `birth <= death` without NaN in each pair (a class born at
 * `Infinity`, which `persistence` gives a vertex valued `Infinity`, is a
 * pair).
 */
function perDimension(diagram: Diagram, name: string): Float64Array[] {
  if (diagram === null || typeof diagram !== 'object' || !Array.isArray(diagram.pairs)) {
    throw new TypeError(`${name} must be a diagram { pairs: Float64Array[], … }, got ${kind(diagram)}`);
  }
  return diagram.pairs.map((p, k) => {
    const a = numbers(p, `${name}.pairs[${k}]`);
    evenLength(a, `${name}.pairs[${k}]`);
    for (let i = 0; i < a.length; i += 2) {
      if (!(a[i]! <= a[i + 1]!)) {
        throw new RangeError(`${name}.pairs[${k}][${i}], [${i + 1}] = (${a[i]}, ${a[i + 1]}) is not a persistence pair (need birth <= death, no NaN)`);
      }
    }
    return a;
  });
}

function evenLength(a: Float64Array, name: string): void {
  if (a.length % 2 !== 0) throw new RangeError(`${name} must hold [birth, death] pairs (an even length), got length ${a.length}`);
}

/**
 * The pairs a landscape or an image reads: an even length, every birth
 * finite, every death at least the birth or `Infinity` (no NaN).
 */
function pairCheck(a: Float64Array, name: string): void {
  evenLength(a, name);
  for (let i = 0; i < a.length; i += 2) {
    const b = a[i]!;
    const d = a[i + 1]!;
    if (!Number.isFinite(b) || !(d >= b)) {
      throw new RangeError(`${name}[${i}], ${name}[${i + 1}] = (${b}, ${d}) is not a pair this function reads (need a finite birth and death >= birth or Infinity)`);
    }
  }
}

/** The most values a landscape or an image returns: 2^27 doubles, 1 GiB. */
const MAX_VALUES = 2 ** 27;

/** The number of entries of the sorted `xs` that are `<= t`. */
function upTo(xs: Float64Array, t: number): number {
  let lo = 0;
  let hi = xs.length;
  while (lo < hi) {
    const mid = (lo + hi) >>> 1;
    if (xs[mid]! <= t) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

/**
 * Each dimension's births and finite deaths, sorted. An essential class
 * (death `Infinity`) has no death to count, so it is alive at every
 * `t >= birth`, `Infinity` included.
 */
function sortedEnds(pairs: Float64Array[]): { births: Float64Array; deaths: Float64Array }[] {
  return pairs.map((p) => {
    const births = new Float64Array(p.length / 2);
    const deaths: number[] = [];
    for (let i = 0; i < births.length; i++) {
      births[i] = p[2 * i]!;
      if (p[2 * i + 1] !== Infinity) deaths.push(p[2 * i + 1]!);
    }
    return { births: births.sort(), deaths: Float64Array.from(deaths).sort() };
  });
}

/**
 * The Betti numbers at `t`, read off the diagram: entry `k` is the number of
 * pairs of `H_k` with `birth <= t < death`, an essential class (death
 * `Infinity`) counted at every `t >= birth`, `t = Infinity` included: the
 * rank of `H_k` of the complex of the simplices valued `<= t`. One entry per
 * dimension of the diagram. Pure TypeScript: no need to {@link load} the
 * module.
 */
export function bettiNumbers(diagram: Diagram, t: number): Uint32Array {
  const pairs = perDimension(diagram, 'diagram');
  num(t, 't');
  if (Number.isNaN(t)) throw new RangeError('t must not be NaN');
  return Uint32Array.from(sortedEnds(pairs), ({ births, deaths }) => upTo(births, t) - upTo(deaths, t));
}

/**
 * The Betti curves on `grid` (any order, no NaN): `curves[k][i]` is
 * `bettiNumbers(diagram, grid[i])[k]`. One curve per dimension of the
 * diagram, by binary search in the sorted births and deaths. Pure
 * TypeScript: no need to {@link load} the module.
 */
export function bettiCurve(diagram: Diagram, grid: Vec): Uint32Array[] {
  const pairs = perDimension(diagram, 'diagram');
  const g = numbers(grid, 'grid');
  noNaN(g, 'grid');
  return sortedEnds(pairs).map(({ births, deaths }) => Uint32Array.from(g, (t) => upTo(births, t) - upTo(deaths, t)));
}

/** Options of {@link persistenceLandscape}. */
export interface PersistenceLandscapeOptions {
  /** The points at which to evaluate, finite, any order. Required. */
  grid: Vec;
  /** How many landscape functions, λ₁ … λ_layers, a positive integer (`layers · grid.length` at most 2^27). Default 1. */
  layers?: number;
}

/**
 * The persistence landscape of one dimension's pairs `[birth, death, …]`:
 * `λ_k(t)` is the k-th largest of `max(0, min(t − birth, death − t))` over
 * the finite pairs, counted with multiplicity (0 when fewer than k pairs hold
 * `t` strictly inside). Essential pairs carry no tent. Returns `layers`
 * arrays, `landscape[k − 1][i] = λ_k(grid[i])`. Each value is one tent
 * evaluated as `min(t − birth, death − t)` (src/geom/landscape.hpp), so the
 * result does not depend on how the work is ordered.
 */
export function persistenceLandscape(pairs: Vec, opts: PersistenceLandscapeOptions): Float64Array[] {
  module();
  const o = options<PersistenceLandscapeOptions>(opts, 'opts');
  const a = numbers(pairs, 'pairs');
  pairCheck(a, 'pairs');
  if (o.grid === undefined) throw new TypeError('grid must be a Float64Array or an array of numbers, got undefined');
  const grid = numbers(o.grid, 'grid');
  for (let i = 0; i < grid.length; i++) finite(grid[i], `grid[${i}]`);
  const layers = o.layers === undefined ? 1 : int(o.layers, 'layers', 1);
  if (layers * grid.length > MAX_VALUES) {
    throw new RangeError(`layers · grid.length must be at most ${MAX_VALUES} values, got ${layers} · ${grid.length}`);
  }
  const tents: number[] = [];
  for (let i = 0; i < a.length; i += 2) {
    if (a[i]! < a[i + 1]! && a[i + 1] !== Infinity) tents.push(a[i]!, a[i + 1]!);
  }
  const bd = Float64Array.from(tents);
  return call((m) => {
    const out: Float64Array[] = [];
    for (let level = 1; level <= layers; level++) out.push(m.persistenceLandscapeFlat(bd, level, grid));
    return out;
  });
}

/** The region of the (birth, persistence) plane a persistence image covers. */
export interface ImageBounds {
  birthMin: number;
  birthMax: number;
  persMin: number;
  persMax: number;
}

/** Options of {@link persistenceImage}. */
export interface PersistenceImageOptions {
  /** Pixels: `n` for `n × n`, or `[rows, columns]`, NumPy's order (rows along persistence, columns along birth); at most 2^27 pixels. Required. */
  resolution: number | [number, number];
  /** The region covered, or `'auto'` (default): the finite pairs' births and persistences padded by 10 %, persistence from 0. */
  bounds?: 'auto' | ImageBounds;
  /** The standard deviation of the Gaussian at each pair, positive and finite. Default 0.1. */
  sigma?: number;
  /** A pair weighs `persistence^weightPower`, finite. Default 1. */
  weightPower?: number;
}

/** A persistence image: the pixel values row-major, `shape: [rows, columns]`, and the region covered. */
export interface PersistenceImage {
  /** Row-major: row `r` at persistence `persMin + (r + ½)·(persMax − persMin)/rows` (row 0 the lowest), column `c` at birth `birthMin + (c + ½)·(birthMax − birthMin)/columns`. */
  values: Float64Array;
  /** `[rows, columns]`. */
  shape: [number, number];
  bounds: ImageBounds;
}

/**
 * The persistence image of one dimension's pairs (Adams et al., JMLR 18,
 * 2017): each finite pair with `death > birth` adds `persistence^weightPower`
 * times a Gaussian of standard deviation `sigma` centred at
 * `(birth, persistence)`, evaluated at the pixel centres. The result is a
 * {@link Grid}-shaped image (it can be fed to {@link cubicalPersistence}).
 */
export function persistenceImage(pairs: Vec, opts: PersistenceImageOptions): PersistenceImage {
  module();
  const o = options<PersistenceImageOptions>(opts, 'opts');
  const a = numbers(pairs, 'pairs');
  pairCheck(a, 'pairs');
  let rows: number;
  let columns: number;
  if (typeof o.resolution === 'number') {
    rows = columns = int(o.resolution, 'resolution', 1);
  } else if (Array.isArray(o.resolution) && o.resolution.length === 2) {
    rows = int(o.resolution[0], 'resolution[0]', 1);
    columns = int(o.resolution[1], 'resolution[1]', 1);
  } else {
    throw new TypeError(`resolution must be a positive integer or [rows, columns], got ${kind(o.resolution)}`);
  }
  if (rows * columns > MAX_VALUES) throw new RangeError(`resolution must give at most ${MAX_VALUES} pixels, got ${rows} × ${columns}`);
  let bounds: ImageBounds;
  if (o.bounds === undefined || o.bounds === 'auto') {
    let birthMin = Infinity;
    let birthMax = -Infinity;
    let persMax = -Infinity;
    for (let i = 0; i < a.length; i += 2) {
      if (a[i + 1] === Infinity) continue;
      const birth = a[i]!;
      const pers = a[i + 1]! - birth;
      birthMin = Math.min(birthMin, birth);
      birthMax = Math.max(birthMax, birth);
      persMax = Math.max(persMax, pers);
    }
    if (birthMin === Infinity) {
      throw new RangeError("bounds 'auto' needs a finite pair; give the bounds for a diagram without one");
    }
    const birthRange = birthMax - birthMin;
    if (birthRange < 1e-10) {
      const centre = (birthMin + birthMax) / 2;
      birthMin = centre - 0.5;
      birthMax = centre + 0.5;
    } else {
      birthMin -= birthRange * 0.1;
      birthMax += birthRange * 0.1;
    }
    persMax = persMax < 1e-10 ? 1 : persMax * 1.1;
    bounds = { birthMin, birthMax, persMin: 0, persMax };
  } else if (typeof o.bounds === 'object' && o.bounds !== null) {
    bounds = {
      birthMin: finite(o.bounds.birthMin, 'bounds.birthMin'),
      birthMax: finite(o.bounds.birthMax, 'bounds.birthMax'),
      persMin: finite(o.bounds.persMin, 'bounds.persMin'),
      persMax: finite(o.bounds.persMax, 'bounds.persMax')
    };
    if (!(bounds.birthMax > bounds.birthMin) || !(bounds.persMax > bounds.persMin)) {
      throw new RangeError('bounds must have birthMax > birthMin and persMax > persMin');
    }
  } else {
    throw new TypeError(`bounds must be 'auto' or { birthMin, birthMax, persMin, persMax }, got ${kind(o.bounds)}`);
  }
  const sigma = o.sigma === undefined ? 0.1 : finite(o.sigma, 'sigma');
  if (!(sigma > 0)) throw new RangeError(`sigma must be positive, got ${sigma}`);
  const weightPower = o.weightPower === undefined ? 1 : finite(o.weightPower, 'weightPower');
  return call((m) => ({
    values: m.persistenceImageFlat(a, rows, columns, bounds.birthMin, bounds.birthMax, bounds.persMin, bounds.persMax, sigma, weightPower),
    shape: [rows, columns] as [number, number],
    bounds
  }));
}

// ---------------------------------------------------------------------------
// Distances: the code, signatures and messages of @topolab/ot-wasm's
// ---------------------------------------------------------------------------

/** Options of {@link diagramWasserstein}. */
export interface DiagramWassersteinOptions {
  /** The Wasserstein order q, finite and ≥ 1. Required: GUDHI defaults to 1, Dionysus and giotto-tda to 2. */
  order: number;
  /** The ground metric `L_p` between points, ≥ 1 or `Infinity`. Default `Infinity` (GUDHI's). */
  internalP?: number;
}

/** Result of the diagram distances. */
export interface DiagramMatching {
  /** The distance; `Infinity` when the essential parts cannot be matched. */
  distance: number;
  /** Matched pairs as `[i0, j0, i1, j1, …]` (indices of points of `D` and `E`), `-1` for the diagonal. Empty when `distance` is `Infinity`. */
  matching: Int32Array;
}

const unpackMatching = (out: Float64Array): DiagramMatching => ({ distance: out[0]!, matching: Int32Array.from(out.subarray(1)) });

/**
 * Dense finite-point costs are limited to 16,777,216 entries (128 MiB);
 * larger requests throw `RangeError` before allocation.
 *
 * The exact Wasserstein distance of order `order` between two persistence
 * diagrams of one homology dimension, each a flat `[birth, death, …]`
 * array. Essential points (`death = Infinity`) are matched among their own
 * kind by their finite coordinate; differing counts give `Infinity` (as
 * GUDHI and Hera).
 */
export function diagramWasserstein(D: Vec, E: Vec, opts: DiagramWassersteinOptions): DiagramMatching {
  module();
  const o = options<DiagramWassersteinOptions>(opts, 'opts');
  const order = num(o.order, 'order');
  const internalP = o.internalP === undefined ? Infinity : num(o.internalP, 'internalP');
  const d = f64(D, 'D');
  const e = f64(E, 'E');
  return call((m) => unpackMatching(m.diagramWassersteinFlat(d, e, order, internalP)));
}

/** The exact bottleneck distance (L∞ ground metric) between two persistence diagrams of one homology dimension, with an optimal matching. */
export function diagramBottleneck(D: Vec, E: Vec): DiagramMatching {
  module();
  const d = f64(D, 'D');
  const e = f64(E, 'E');
  return call((m) => unpackMatching(m.diagramBottleneckFlat(d, e)));
}
