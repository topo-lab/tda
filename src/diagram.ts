/**
 * What is read off a persistence diagram: Betti numbers and curves,
 * landscapes, images, and the distances between two diagrams (internal
 * module; the package root re-exports the API).
 */
import { call, module } from './load.js';
import { f64, finite, int, kind, noNaN, num, options } from './check.js';
import type { Keys, Vec } from './check.js';
import type { Diagram } from './types.js';

/**
 * The `[birth, death, …]` arrays of a diagram, after their checks: an even
 * length and `birth <= death` without NaN in each pair (a class created at
 * `Infinity`, which `persistence` gives a vertex valued `Infinity`, is a
 * pair).
 */
function perDimension(diagram: Diagram, name: string): Float64Array[] {
  if (diagram === null || typeof diagram !== 'object' || !Array.isArray(diagram.pairs)) {
    throw new TypeError(`${name} must be a diagram { pairs: Float64Array[], … }, got ${kind(diagram)}`);
  }
  return diagram.pairs.map((p, k) => {
    const a = f64(p, `${name}.pairs[${k}]`);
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

/** A diagram packed as the module takes it: `[m, n_0 … n_(m−1)]`, then the m dimensions' `[birth, death, …]` back to back. */
function packed(pairs: Float64Array[]): Float64Array {
  const m = pairs.length;
  let total = 1 + m;
  for (const p of pairs) total += p.length;
  const out = new Float64Array(total);
  out[0] = m;
  let at = 1 + m;
  pairs.forEach((p, k) => {
    out[1 + k] = p.length;
    out.set(p, at);
    at += p.length;
  });
  return out;
}

/** `rows` arrays of `length` values each, out of the module's one array (a copy each, so each owns its buffer). */
function cut<T>(out: Float64Array, rows: number, length: number, as: (part: Float64Array) => T): T[] {
  return Array.from({ length: rows }, (_, k) => as(out.subarray(k * length, (k + 1) * length)));
}

/**
 * The Betti numbers at `t`, read off the diagram: entry `k` is the number of
 * pairs of Hₖ with `birth <= t < death`, an essential class (death
 * `Infinity`) counted at every `t >= birth`, `t = Infinity` included: the
 * rank of Hₖ of the complex of the simplices valued `<= t`. One entry per
 * dimension of the diagram. Computed by the Rust core, by binary search in each
 * dimension's sorted births and finite deaths.
 */
export function bettiNumbers(diagram: Diagram, t: number): Uint32Array {
  module();
  const pairs = perDimension(diagram, 'diagram');
  num(t, 't');
  if (Number.isNaN(t)) throw new RangeError('t must not be NaN');
  const out: Float64Array = call('bettiNumbers', (m) => m.bettiNumbersFlat(packed(pairs), t));
  return Uint32Array.from(out);
}

/**
 * The Betti curves on `grid` (any order, no NaN): `curves[k][i]` is
 * `bettiNumbers(diagram, grid[i])[k]`. One curve per dimension of the
 * diagram, by binary search in the sorted births and deaths (the Rust core,
 * as {@link bettiNumbers}).
 */
export function bettiCurve(diagram: Diagram, grid: Vec): Uint32Array[] {
  module();
  const pairs = perDimension(diagram, 'diagram');
  const g = f64(grid, 'grid');
  noNaN(g, 'grid');
  const out: Float64Array = call('bettiCurve', (m) => m.bettiCurveFlat(packed(pairs), g));
  return cut(out, pairs.length, g.length, (c) => Uint32Array.from(c));
}

/** Options of {@link persistenceLandscape}. */
export interface PersistenceLandscapeOptions {
  /** The points at which to evaluate, finite, any order. Required. */
  grid: Vec;
  /** How many landscape functions, λ₁ … λ_layers, a positive integer (`layers · grid.length` at most 2^27). Default 1. */
  layers?: number;
}

const LANDSCAPE_KEYS: Keys<PersistenceLandscapeOptions> = { grid: true, layers: true };

/**
 * The persistence landscape of one dimension's pairs `[birth, death, …]`:
 * `λ_k(t)` is the k-th largest of `max(0, min(t − birth, death − t))` over
 * the finite pairs, counted with multiplicity (0 when fewer than k pairs hold
 * `t` strictly inside). Essential pairs carry no tent. Returns `layers`
 * arrays, `landscape[k − 1][i] = λ_k(grid[i])`. Each value is one tent
 * evaluated as `min(t − birth, death − t)` (by the Rust core), so the result does not
 * depend on how the work is ordered.
 */
export function persistenceLandscape(pairs: Vec, opts: PersistenceLandscapeOptions): Float64Array[] {
  module();
  const o = options<PersistenceLandscapeOptions>(opts, 'persistenceLandscape', LANDSCAPE_KEYS);
  const a = f64(pairs, 'pairs');
  pairCheck(a, 'pairs');
  if (o.grid === undefined) throw new TypeError('grid must be a Float64Array or an array of numbers, got undefined');
  const grid = f64(o.grid, 'grid');
  for (let i = 0; i < grid.length; i++) finite(grid[i], `grid[${i}]`);
  const layers = o.layers === undefined ? 1 : int(o.layers, 'layers', 1);
  if (layers * grid.length > MAX_VALUES) {
    throw new RangeError(`layers · grid.length must be at most ${MAX_VALUES} values, got ${layers} · ${grid.length}`);
  }
  const out: Float64Array = call('persistenceLandscape', (m) => m.persistenceLandscapeFlat(a, 1, layers, grid));
  return layers === 1 ? [out] : cut(out, layers, grid.length, (l) => l.slice());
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

const IMAGE_KEYS: Keys<PersistenceImageOptions> = { resolution: true, bounds: true, sigma: true, weightPower: true };
const BOUNDS_KEYS: Keys<ImageBounds> = { birthMin: true, birthMax: true, persMin: true, persMax: true };

/** A persistence image: the pixel values row-major, `shape: [rows, columns]`, and the region covered. */
export interface PersistenceImage {
  /** Row-major: row `r` at persistence `persMin + (r + ½)·(persMax − persMin)/rows` (row 0 the lowest), column `c` at birth `birthMin + (c + ½)·(birthMax − birthMin)/columns`. */
  values: Float64Array;
  /** `[rows, columns]`. */
  shape: [number, number];
  bounds: ImageBounds;
}

/**
 * The persistence image of one dimension's pairs ([reference](https://topolab.ai/tda/docs/references/#adams-et-al-2017)): each finite pair with `death > birth` adds `persistence^weightPower`
 * times the Gaussian `exp(−((x − birth)² + (y − persistence)²) / (2 sigma²))`,
 * evaluated at the pixel centres (by the Rust core; each pixel's terms are
 * added in the order of the pairs). The Gaussian is not normalised: ([reference](https://topolab.ai/tda/docs/references/#adams-et-al-2017)) and GUDHI's `PersistenceImage` divide it by `2π sigma²`, so their
 * values are these times `1 / (2π sigma²)`. The result is a
 * {@link Grid}-shaped image (it can be fed to {@link cubicalPersistence}).
 */
export function persistenceImage(pairs: Vec, opts: PersistenceImageOptions): PersistenceImage {
  module();
  const o = options<PersistenceImageOptions>(opts, 'persistenceImage', IMAGE_KEYS);
  const a = f64(pairs, 'pairs');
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
  const auto = o.bounds === undefined || o.bounds === 'auto';
  let given: ImageBounds = { birthMin: 0, birthMax: 0, persMin: 0, persMax: 0 };
  if (auto) {
    let finitePair = false;
    for (let i = 1; i < a.length && !finitePair; i += 2) finitePair = a[i] !== Infinity;
    if (!finitePair) throw new RangeError("bounds 'auto' needs a finite pair; give the bounds for a diagram without one");
  } else if (typeof o.bounds === 'object' && o.bounds !== null) {
    options<ImageBounds>(o.bounds, 'persistenceImage', BOUNDS_KEYS, 'bounds', 'bounds.');
    given = {
      birthMin: finite(o.bounds.birthMin, 'bounds.birthMin'),
      birthMax: finite(o.bounds.birthMax, 'bounds.birthMax'),
      persMin: finite(o.bounds.persMin, 'bounds.persMin'),
      persMax: finite(o.bounds.persMax, 'bounds.persMax')
    };
    if (!(given.birthMax > given.birthMin) || !(given.persMax > given.persMin)) {
      throw new RangeError('bounds must have birthMax > birthMin and persMax > persMin');
    }
  } else {
    throw new TypeError(`bounds must be 'auto' or { birthMin, birthMax, persMin, persMax }, got ${kind(o.bounds)}`);
  }
  const sigma = o.sigma === undefined ? 0.1 : finite(o.sigma, 'sigma');
  if (!(sigma > 0)) throw new RangeError(`sigma must be positive, got ${sigma}`);
  const weightPower = o.weightPower === undefined ? 1 : finite(o.weightPower, 'weightPower');
  // The module returns the bounds it used, then the pixels.
  const out: Float64Array = call('persistenceImage', (m) => m.persistenceImageFlat(a, rows, columns, auto, given.birthMin, given.birthMax, given.persMin, given.persMax, sigma, weightPower));
  return {
    values: out.slice(4),
    shape: [rows, columns],
    bounds: { birthMin: out[0]!, birthMax: out[1]!, persMin: out[2]!, persMax: out[3]! }
  };
}

// ---------------------------------------------------------------------------
// Distances: the same code, signatures and messages as @topolab/ot's
// ---------------------------------------------------------------------------

/** Options of {@link diagramWasserstein}. */
export interface DiagramWassersteinOptions {
  /** The Wasserstein order q, finite and ≥ 1. Required: GUDHI defaults to 1, Dionysus and giotto-tda to 2. */
  order: number;
  /** The ground metric `L_p` between points, ≥ 1 or `Infinity`. Default `Infinity` (GUDHI's). */
  internalP?: number;
}

const WASSERSTEIN_KEYS: Keys<DiagramWassersteinOptions> = { order: true, internalP: true };

/** Result of the diagram distances. */
export interface DiagramMatching {
  /** The distance; `Infinity` when the essential parts cannot be matched. */
  distance: number;
  /** Matched pairs as `[i0, j0, i1, j1, …]` (indices of points of `D` and `E`), `-1` for the diagonal. Empty when `distance` is `Infinity`. */
  matching: Int32Array;
}

const unpackMatching = (out: Float64Array): DiagramMatching => ({ distance: out[0]!, matching: Int32Array.from(out.subarray(1)) });

/**
 * The exact Wasserstein distance of order `order` between two persistence
 * diagrams of one homology dimension, each a flat `[birth, death, …]`
 * array. Essential points (`death = Infinity`, `birth = -Infinity`, or
 * both) are matched among their own kind by their finite coordinate;
 * differing counts of a kind give `Infinity` (as GUDHI and Hera).
 *
 * Distances between points and to the diagonal are computed without
 * overflow or underflow wherever they are representable. The distance is
 * returned only when the powers it is summed from are: a distance to the
 * power `order` that overflows, or a sum of powers below 2⁻⁹⁴⁰ while the
 * diagrams differ, throws a `RangeError` that says so. As
 * `W_q(kD, kE) = k · W_q(D, E)`, scaling the diagrams (down for an
 * overflow, up for an underflow) or a lower `order` brings the powers into
 * range. Dense finite-point costs are limited to 16,777,216 entries
 * (128 MiB, about 4,096 finite points per side); a larger request throws,
 * before allocation, a `RangeError` whose message starts with
 * `input too large:` and gives the count and the limit (use fewer points,
 * or {@link diagramBottleneck}, which builds no matrix).
 */
export function diagramWasserstein(D: Vec, E: Vec, opts: DiagramWassersteinOptions): DiagramMatching {
  module();
  const o = options<DiagramWassersteinOptions>(opts, 'diagramWasserstein', WASSERSTEIN_KEYS);
  const order = num(o.order, 'order');
  const internalP = o.internalP === undefined ? Infinity : num(o.internalP, 'internalP');
  const d = f64(D, 'D');
  const e = f64(E, 'E');
  return call('diagramWasserstein', (m) => unpackMatching(m.diagramWassersteinFlat(d, e, order, internalP)));
}

/**
 * The exact bottleneck distance (L∞ ground metric) between two persistence
 * diagrams of one homology dimension, with an optimal matching. Essential
 * points are matched as by {@link diagramWasserstein}, and differing counts
 * give `Infinity`. Distances between finite points and to the diagonal
 * never overflow; a finite distance that a double cannot hold (matched
 * essential points about `1e308` apart) throws a `RangeError`, as
 * {@link diagramWasserstein} does.
 */
export function diagramBottleneck(D: Vec, E: Vec): DiagramMatching {
  module();
  const d = f64(D, 'D');
  const e = f64(E, 'E');
  return call('diagramBottleneck', (m) => unpackMatching(m.diagramBottleneckFlat(d, e)));
}
