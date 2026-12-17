/**
 * The filtered complexes, the shapes some of them are built from, and the
 * persistence of each builder's own complex in one call (internal module;
 * the package root re-exports the API).
 */
import { call, module } from './load.js';
import {
  allFinite,
  boolOption,
  f64,
  noNaN,
  finite,
  int,
  intOption,
  isTyped,
  kind,
  nonNegative,
  num,
  options,
  oneOf,
  points as checkPoints,
  positive,
  sized,
  u32
} from './check.js';
import type { Keys, PointCloud } from './check.js';
import { diagramOf } from './diagram_of.js';
import type {
  Complex,
  CubicalComplex,
  DistanceMatrix,
  Grid,
  BuilderPersistence,
  BuilderPersistenceOptions,
  Scale
} from './types.js';
import { coeff as checkCoeff, relativeProjectionTolerance as checkRelativeProjectionTolerance, minPersistence as checkMinPersistence } from './check.js';

// eslint-disable-next-line @typescript-eslint/no-explicit-any
type Raw = any;

/** A builder's typed arrays as a {@link Complex} on `scale`. */
function complexOf(raw: Raw, scale: Scale): Complex {
  return { vertices: raw.vertices, offsets: raw.offsets, filtrations: raw.filtrations, scale };
}

/** Options shared by the `…Persistence` functions: `coeff`, `complex` and `minPersistence`. */
interface Fused {
  coeff: number;
  complex: boolean;
  minPersistence: number;
}

/** The option keys of {@link BuilderPersistenceOptions}. */
const FUSED_KEYS: Keys<BuilderPersistenceOptions> = { coeff: true, complex: true, minPersistence: true };

function fused(o: Partial<BuilderPersistenceOptions>): Fused {
  return {
    coeff: checkCoeff(o.coeff),
    complex: boolOption(o.complex, 'complex', false),
    minPersistence: checkMinPersistence(o.minPersistence)
  };
}

/**
 * The result of a pipeline call (`{ pairs, simplices?, empty?, … }`) as a
 * diagram with homology up to `top` (without the pairs `minPersistence`
 * leaves out), and the complex (built by `shape`) when asked for.
 */
function persistenceOf<C extends Complex>(
  caller: string,
  raw: Raw,
  scale: Scale,
  f: Fused,
  top: number,
  withComplex: boolean,
  shape: (simplices: Raw) => C
): BuilderPersistence<C> {
  const diagram = diagramOf(raw.empty ? new Float64Array(0) : raw.pairs, top, scale, f.coeff, f.minPersistence, caller);
  if (!withComplex) return diagram;
  return { ...diagram, complex: shape(Object.assign({}, raw, raw.simplices ?? emptyComplex())) };
}

function emptyComplex(): Raw {
  return { vertices: new Int32Array(0), offsets: Uint32Array.of(0), filtrations: new Float64Array(0) };
}

/** A non-negative integer that caps the simplex dimension, with a default. */
function maxSimplexDim(v: unknown, fallback: number, max = 0x7fffffff): number {
  return intOption(v, 'maxSimplexDim', fallback, 0, max);
}

// ---------------------------------------------------------------------------
// Rips
// ---------------------------------------------------------------------------

/** The number of points of a distance matrix, after its checks. */
export function distanceMatrix(v: unknown, name: string): number {
  const { distances } = v as DistanceMatrix;
  if (!isTyped(distances, 'Float64Array')) {
    throw new TypeError(`${name}.distances must be a Float64Array, got ${kind(distances)}`);
  }
  const n = Math.round(Math.sqrt(distances.length));
  if (distances.length === 0 || n * n !== distances.length) {
    throw new RangeError(`${name}.distances must hold n × n entries for a positive integer n, got length ${distances.length}`);
  }
  noNaN(distances, `${name}.distances`);
  // The strict lower triangle is what the builders read; the other entries
  // are checked after it, so that no entry of the matrix is negative.
  const sign = (i: number, j: number) => {
    const x = distances[i * n + j]!;
    if (!(x >= 0)) {
      throw new RangeError(`${name}.distances[${i * n + j}] (row ${i}, column ${j}) must be non-negative or Infinity, got ${x}`);
    }
  };
  for (let i = 1; i < n; i++) for (let j = 0; j < i; j++) sign(i, j);
  for (let i = 0; i < n; i++) for (let j = i; j < n; j++) sign(i, j);
  return n;
}

/**
 * Whether the input of a Rips function is a distance matrix, after the type
 * check of either form. A key whose value is `undefined` counts as absent.
 */
export function isMatrix(v: unknown, name: string): boolean {
  const object = v !== null && typeof v === 'object';
  const coords = object && (v as { coords?: unknown }).coords !== undefined;
  const distances = object && (v as { distances?: unknown }).distances !== undefined;
  if (coords && distances) {
    throw new TypeError(`${name} must be a point cloud { coords, d } or a distance matrix { distances }, not both`);
  }
  if (distances) return true;
  if (!coords) {
    throw new TypeError(
      `${name} must be a point cloud { coords: Float64Array, d: number } or a distance matrix { distances: Float64Array }, got ${kind(v)}`
    );
  }
  return false;
}

/** Options of {@link ripsComplex}. */
export interface RipsComplexOptions {
  /** Largest edge kept, positive (`Infinity` keeps every pair). Required. */
  maxEdgeLength: number;
  /** Largest simplex dimension, a non-negative integer. Default 3. */
  maxSimplexDim?: number;
}

const RIPS_COMPLEX_KEYS: Keys<RipsComplexOptions> = { maxEdgeLength: true, maxSimplexDim: true };

/**
 * The Vietoris–Rips complex of a point cloud or of a distance matrix: every
 * point a vertex at 0, every pair at distance `<= maxEdgeLength` an edge at
 * that distance, every clique of up to `maxSimplexDim + 1` points a simplex
 * at its longest edge. Built by the Rust core (clique enumeration over a
 * sorted neighbour graph); distances in double precision in GUDHI's order,
 * so the values are GUDHI's `Rips_complex`'s, bit for bit. A distance matrix
 * is read in its strict lower triangle, as GUDHI reads it; none of its
 * entries may be NaN or negative (`Infinity` is an absent edge). A point
 * cloud with two points whose squared distance overflows double precision
 * is refused (a `RangeError`: rescale it), and so is an input with both `coords` and
 * `distances`. Complexes above 2^25 simplices are refused (a `RangeError`
 * whose message starts with `input too large:`). Values on the
 * `'edgeLength'` scale.
 */
export function ripsComplex(points: PointCloud | DistanceMatrix, opts: RipsComplexOptions): Complex {
  module();
  const o = options<RipsComplexOptions>(opts, 'ripsComplex', RIPS_COMPLEX_KEYS);
  const matrix = isMatrix(points, 'points');
  const n = matrix ? distanceMatrix(points, 'points') : checkPoints(points, 'points', { squaredDistances: true });
  const maxEdgeLength = positive(o.maxEdgeLength, 'maxEdgeLength');
  const cap = maxSimplexDim(o.maxSimplexDim, 3);
  return call('ripsComplex', (m) => {
    if (matrix) {
      return complexOf(m.ripsComplexFromMatrixFlat((points as DistanceMatrix).distances, n, maxEdgeLength, cap), 'edgeLength');
    }
    const { coords, d } = points as PointCloud;
    return complexOf(m.ripsComplexFlat(coords, d, maxEdgeLength, cap), 'edgeLength');
  });
}

// ---------------------------------------------------------------------------
// Čech and Delaunay–Čech
// ---------------------------------------------------------------------------

/** Options of {@link cechComplex}. */
export interface CechComplexOptions {
  /** Largest radius of a smallest enclosing ball, positive (`Infinity` allowed). Required. */
  maxRadius: number;
  /** Largest simplex dimension, a non-negative integer. Default 3. */
  maxSimplexDim?: number;
}

const CECH_COMPLEX_KEYS: Keys<CechComplexOptions> = { maxRadius: true, maxSimplexDim: true };

/**
 * The Čech complex of a point cloud (at least 2 points): every vertex set
 * whose smallest enclosing ball has radius `<= maxRadius`, up to
 * `maxSimplexDim`, valued by that radius (exact geometry; scale
 * `'radius'`). It grows combinatorially; {@link cechPersistence} computes
 * its diagram below `maxSimplexDim` on the Delaunay–Čech complex for
 * points in dimensions 1 to 3. The output is a filtration {@link persistence} accepts:
 * where the input's ties are not exact in double precision, rounding can put
 * a face a few ulps above a coface, and the builder raises such a coface to
 * its faces' values (a face is never lowered).
 *
 * Complexes above 2^25 simplices are refused while they are built (a
 * `RangeError` whose message starts with `input too large:`). The builder
 * keeps the smallest enclosing ball of every simplex below `maxSimplexDim`
 * for its cofaces, so memory can run out first (`TOO_LARGE`).
 *
 * If a nonzero radius rounds to zero or a radius overflows, a `RangeError` is
 * raised. Rescale the points and the cutoff by the same factor.
 */
export function cechComplex(points: PointCloud, opts: CechComplexOptions): Complex {
  module();
  const o = options<CechComplexOptions>(opts, 'cechComplex', CECH_COMPLEX_KEYS);
  checkPoints(points, 'points', { min: 2 });
  const maxRadius = positive(o.maxRadius, 'maxRadius');
  const cap = maxSimplexDim(o.maxSimplexDim, 3);
  const { coords, d } = points;
  return call('cechComplex', (m) => complexOf(m.cechComplexFlat(coords, d, maxRadius, cap), 'radius'));
}

/** Options of {@link cechPersistence}. */
export interface CechPersistenceOptions extends CechComplexOptions, BuilderPersistenceOptions {}

const CECH_PERSISTENCE_KEYS: Keys<CechPersistenceOptions> = { ...CECH_COMPLEX_KEYS, ...FUSED_KEYS };

/**
 * The persistence of the Čech complex of a point cloud ({@link cechComplex}),
 * built and reduced in one call. In dimensions 1 to 3 it uses the
 * Delaunay–Čech complex. Its diagram agrees with the full Čech diagram
 * in homology dimensions below `maxSimplexDim` ([4](https://topolab.ai/tda/docs/references/#bauer-and-edelsbrunner-2017)).
 * Above dimension 3 it uses the full Čech complex (see {@link cechComplex}).
 * Set `complex: true` to return the complex used in the computation.
 * For Hₖ, set `maxSimplexDim` to at least k + 1. Missing simplices can
 * leave cycles unfilled in the highest dimension retained.
 */
export function cechPersistence(points: PointCloud, opts: CechPersistenceOptions): BuilderPersistence {
  module();
  const o = options<CechPersistenceOptions>(opts, 'cechPersistence', CECH_PERSISTENCE_KEYS);
  checkPoints(points, 'points', { min: 2 });
  const maxRadius = positive(o.maxRadius, 'maxRadius');
  const cap = maxSimplexDim(o.maxSimplexDim, 3);
  const f = fused(o);
  const { coords, d } = points;
  return call('cechPersistence', (m) =>
    persistenceOf('cechPersistence', m.cechPipeline(coords, d, maxRadius, cap, f.coeff, f.complex), 'radius', f, cap, f.complex,
      (raw) => complexOf(raw, 'radius'))
  );
}

/**
 * What `relativeProjectionTolerance` did to a cloud: it was projected onto its
 * least-squares line (`rank` 1) or plane (`rank` 2), and no point moved
 * farther than `maxDistance` (input units, computed in double).
 */
export interface ProjectionInfo {
  /** The dimension of the line (1) or plane (2) the points were projected onto. */
  rank: 1 | 2;
  /** The largest distance a point moved. */
  maxDistance: number;
}

/** The complex of {@link alphaComplex} or {@link delaunayCechComplex}. */
export interface ComplexWithOptionalProjection extends Complex {
  /** Present only when `relativeProjectionTolerance` projects the input: the complex is then that of the projected points. */
  projectionInfo?: ProjectionInfo;
}

/** The result of {@link alphaPersistence}. */
export interface AlphaPersistence extends BuilderPersistence<ComplexWithOptionalProjection> {
  /** Present only when `relativeProjectionTolerance` projects the input. */
  projectionInfo?: ProjectionInfo;
}

/** The engine's `projectionInfoRank` / `projectionInfoMaxDistance`, or nothing. */
function projectionInfoOf(raw: Raw): { projectionInfo?: ProjectionInfo } {
  return raw.projectionInfoRank === undefined ? {} : { projectionInfo: { rank: raw.projectionInfoRank, maxDistance: raw.projectionInfoMaxDistance } };
}

/** The engine's "off" for `relativeProjectionTolerance` (NaN). */
function tolerance(v: number | undefined): number {
  return v === undefined ? NaN : v;
}

/** Options of {@link delaunayCechComplex}. */
export interface DelaunayCechComplexOptions {
  /** Largest enclosing-ball radius kept, positive (`Infinity` keeps the whole triangulation). Required. */
  maxRadius: number;
  /** Largest simplex dimension, a non-negative integer. Default 3 (the triangulation has none above the point dimension). */
  maxSimplexDim?: number;
  /**
   * Opt-in flattening, a finite number `>= 0`; default off. A cloud in 2 or
   * 3 dimensions of full exact affine rank whose least-squares line (tried
   * first) or plane moves no point farther than `relativeProjectionTolerance` times its
   * extent (the largest distance from the centroid) is projected onto it,
   * and the result is the exact Delaunay–Čech complex of the projected
   * points, with `projectionInfo`. Exactly flat input is never changed.
   */
  relativeProjectionTolerance?: number;
}

const DELAUNAY_CECH_KEYS: Keys<DelaunayCechComplexOptions> = { maxRadius: true, maxSimplexDim: true, relativeProjectionTolerance: true };

/**
 * The Delaunay–Čech complex of points in dimension 1, 2 or 3: every face of
 * the Delaunay triangulation, valued by the radius of the smallest ball
 * enclosing its vertices (for a simplex of both complexes the value
 * {@link cechComplex} gives it, bit for bit; scale `'radius'`). Its diagram
 * agrees with the full Čech diagram below `maxSimplexDim`. Repeated points keep
 * their first copy. Cospherical points are triangulated by exact predicates
 * with a symbolic perturbation of fixed priority, so the complex is a pure
 * function of the input.
 *
 * If a nonzero radius rounds to zero or a radius overflows, a `RangeError` is
 * raised. Rescale the points and the cutoff by the same factor.
 */
export function delaunayCechComplex(points: PointCloud, opts: DelaunayCechComplexOptions): ComplexWithOptionalProjection {
  module();
  const o = options<DelaunayCechComplexOptions>(opts, 'delaunayCechComplex', DELAUNAY_CECH_KEYS);
  checkPoints(points, 'points', { dims: [1, 2, 3] });
  const maxRadius = positive(o.maxRadius, 'maxRadius');
  const cap = maxSimplexDim(o.maxSimplexDim, 3);
  const flat = tolerance(checkRelativeProjectionTolerance(o.relativeProjectionTolerance));
  const { coords, d } = points;
  return call('delaunayCechComplex', (m) => {
    const raw = m.delaunayCechComplexFlat(coords, d, maxRadius, cap, flat);
    return { ...complexOf(raw, 'radius'), ...projectionInfoOf(raw) };
  });
}

// ---------------------------------------------------------------------------
// Alpha
// ---------------------------------------------------------------------------

/** Options of {@link alphaComplex}. */
export interface AlphaComplexOptions {
  /**
   * The weight of each point, a squared radius (finite, non-negative): the
   * regular triangulation's weight, not a coordinate. Default: all 0, the
   * unweighted alpha complex.
   */
  weights?: Float64Array | number[];
  /** Drop the simplices valued above this squared radius, positive (`Infinity` keeps all). Default `Infinity`. */
  maxSquaredRadius?: number;
  /**
   * Opt-in flattening, a finite number `>= 0`; default off. A cloud of full
   * exact affine rank whose least-squares line (tried first) or plane moves
   * no point farther than `relativeProjectionTolerance` times its extent (the largest
   * distance from the centroid) is projected onto it, and the result is the
   * exact (weighted) alpha complex of the projected points, weights
   * unchanged, with `projectionInfo`. Exactly flat input is never changed.
   */
  relativeProjectionTolerance?: number;
}

const ALPHA_COMPLEX_KEYS: Keys<AlphaComplexOptions> = { weights: true, maxSquaredRadius: true, relativeProjectionTolerance: true };

/** `[x, y, z, weight] * n` for the engine, after the checks of the alpha functions. */
function alphaArgs(points: PointCloud, o: Partial<AlphaComplexOptions>): { coords: Float64Array; cutoff: number; flat: number } {
  const n = checkPoints(points, 'points', { dims: [3] });
  const weights = o.weights === undefined ? null : f64(o.weights, 'weights');
  if (weights !== null) {
    sized(weights.length, n, 'weights', 'one weight per point');
    for (let i = 0; i < n; i++) {
      const w = weights[i]!;
      if (!(w >= 0) || !Number.isFinite(w)) throw new RangeError(`weights[${i}] must be finite and non-negative, got ${w}`);
    }
  }
  // Non-positive is the engine's "no cutoff": an omitted or infinite one.
  const max = o.maxSquaredRadius === undefined ? Infinity : positive(o.maxSquaredRadius, 'maxSquaredRadius');
  const flat = tolerance(checkRelativeProjectionTolerance(o.relativeProjectionTolerance));
  const coords = new Float64Array(4 * n);
  for (let i = 0; i < n; i++) {
    coords[4 * i] = points.coords[3 * i]!;
    coords[4 * i + 1] = points.coords[3 * i + 1]!;
    coords[4 * i + 2] = points.coords[3 * i + 2]!;
    coords[4 * i + 3] = weights === null ? 0 : weights[i]!;
  }
  return { coords, cutoff: Number.isFinite(max) ? max : 0, flat };
}

/**
 * The (weighted) alpha complex of points in three dimensions, over their
 * exact regular triangulation: values are squared radii (scale `'squaredRadius'`),
 * and a vertex enters at minus its weight only when the site lies in its own power cell. Of the points at one position the heaviest
 * is the vertex (the smallest index on a tie); the others are hidden, as are
 * points whose power cell is empty. Without a cutoff, near-degenerate input can
 * end with astronomically large values for the last tetrahedra, genuine
 * values but rarely wanted; the filtration is monotone, so a cutoff leaves a
 * closed complex.
 *
 * If a nonzero squared radius rounds to zero or a squared radius overflows, a
 * `RangeError` is raised. Rescale the points by a factor and the weights and
 * cutoff by its square.
 */
export function alphaComplex(points: PointCloud, opts?: AlphaComplexOptions): ComplexWithOptionalProjection {
  module();
  const { coords, cutoff, flat } = alphaArgs(points, options<AlphaComplexOptions>(opts, 'alphaComplex', ALPHA_COMPLEX_KEYS));
  return call('alphaComplex', (m) => {
    const raw = m.weightedAlphaComplexFlat(coords, cutoff, flat);
    return { ...complexOf(raw, 'squaredRadius'), ...projectionInfoOf(raw) };
  });
}

/** Options of {@link alphaPersistence}. */
export interface AlphaPersistenceOptions extends AlphaComplexOptions, BuilderPersistenceOptions {}

const ALPHA_PERSISTENCE_KEYS: Keys<AlphaPersistenceOptions> = { ...ALPHA_COMPLEX_KEYS, ...FUSED_KEYS };

/**
 * Builds and reduces the alpha complex in one call to compute persistent
 * homology up to dimension 3, with the same squared-radius range check as
 * {@link alphaComplex}.
 */
export function alphaPersistence(points: PointCloud, opts?: AlphaPersistenceOptions): AlphaPersistence {
  module();
  const o = options<AlphaPersistenceOptions>(opts, 'alphaPersistence', ALPHA_PERSISTENCE_KEYS);
  const { coords, cutoff, flat } = alphaArgs(points, o);
  const f = fused(o);
  return call('alphaPersistence', (m) => {
    const raw = m.weightedAlphaPipeline(coords, cutoff, f.coeff, f.complex, flat, f.minPersistence);
    const projectionInfo = projectionInfoOf(raw);
    const result: AlphaPersistence = { pairs: raw.groupedPairs, scale: 'squaredRadius', coeff: f.coeff, ...projectionInfo };
    if (f.complex) result.complex = { ...complexOf(raw.simplices, 'squaredRadius'), ...projectionInfo };
    return result;
  });
}

/** Options of the chromatic alpha construction. */
export interface ChromaticAlphaComplexOptions {
  /** One unsigned integer colour label per input point. */
  colors: ArrayLike<number>;
  /** Inclusive squared-radius cutoff. Defaults to infinity. */
  maxSquaredRadius?: number;
  /** Largest output simplex dimension. Defaults to the full complex. */
  maxSimplexDim?: number;
}

/** Options for the initial-colour subcomplexes of {@link chromaticAlphaComplex}. */
export interface ChromaticAlphaLayersOptions extends ChromaticAlphaComplexOptions {
  /** Number of layers, including layers with no new points. Each colour is the first layer containing its point, starting at zero. */
  layers: number;
}

/** The shared chromatic alpha complex and its initial-colour subcomplexes. */
export interface ChromaticAlphaLayers {
  /** The complex on all colours. */
  complex: Complex;
  /** Row j contains the global simplex indices on colours 0 through j in filtration order. */
  rows: Uint32Array[];
}

/** Options of {@link coupledAlphaComplex}. Colour 0 selects subset X and 1 selects its complement. */
export interface CoupledAlphaComplexOptions extends ChromaticAlphaComplexOptions {
  /** Use X and its complement in input order (default), or list X first and then the entire input cloud. */
  encoding?: 'subset-x-and-complement' | 'subset-x-and-all-points';
}

const CHROMATIC_KEYS: Keys<ChromaticAlphaComplexOptions> = { colors: true, maxSquaredRadius: true, maxSimplexDim: true };
const LAYER_KEYS: Keys<ChromaticAlphaLayersOptions> = { ...CHROMATIC_KEYS, layers: true };
const COUPLED_KEYS: Keys<CoupledAlphaComplexOptions> = { ...CHROMATIC_KEYS, encoding: true };

function buildChromatic(
  points: PointCloud,
  o: Partial<CoupledAlphaComplexOptions>,
  coupled: boolean,
  layers?: number
): { complex: Complex; colors: Float64Array } {
  const name = coupled ? 'coupledAlphaComplex' : 'chromaticAlphaComplex';
  const encoding = !coupled || o.encoding === undefined ? 'subset-x-and-complement' : oneOf(o.encoding, 'encoding', ['subset-x-and-complement', 'subset-x-and-all-points']);
  const n = checkPoints(points, 'points', { dims: [2, 3] });
  const labels = o.colors;
  if (labels === null || typeof labels !== 'object' || typeof labels.length !== 'number') {
    throw new TypeError(`colors must be an array of ${coupled ? '0s and 1s' : 'unsigned integers'}, got ${kind(labels)}`);
  }
  sized(labels.length, n, 'colors', 'one colour per point');
  const c = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    const x = labels[i];
    if (typeof x !== 'number') throw new TypeError(`colors[${i}] must be a number, got ${kind(x)}`);
    if (coupled && x !== 0 && x !== 1) throw new RangeError(`colors[${i}] must be 0 or 1, got ${x}`);
    c[i] = u32(x, `colors[${i}]`, 0);
    if (layers !== undefined && c[i]! >= layers) throw new RangeError('layer index outside layer count');
  }
  const cutoff = o.maxSquaredRadius === undefined ? Infinity : nonNegative(o.maxSquaredRadius, 'maxSquaredRadius');
  const limit = coupled ? points.d + 1 : 5;
  const cap = maxSimplexDim(o.maxSimplexDim, limit, limit);
  const complex = call(name, (m) => complexOf(
    m.chromaticAlphaComplexFlat(points.coords, points.d, c, cutoff, cap, encoding === 'subset-x-and-all-points'),
    'squaredRadius'
  ));
  return { complex, colors: c };
}

/**
 * The chromatic Delaunay mosaic in 2D or 3D, filtered by squared empty-stack radius
 * [10](https://topolab.ai/tda/docs/references/#cultrera-di-montesano-et-al).
 * Omit `maxSimplexDim` for the full complex. With `layers: n`, each colour gives the first
 * layer containing its point. The result includes the complex and n rows of
 * simplex indices. Row j uses colours 0 through j. Inclusions preserve indices.
 *
 * Throws `RangeError` unless there is one unsigned integer colour per point,
 * with at most four nonempty colours in 2D or three in 3D. When supplied,
 * `layers` must be a positive integer and every label must be less than `layers`.
 * Non-numeric labels raise `TypeError`.
 */
export function chromaticAlphaComplex(points: PointCloud, opts: ChromaticAlphaLayersOptions): ChromaticAlphaLayers;
export function chromaticAlphaComplex(points: PointCloud, opts: ChromaticAlphaComplexOptions): Complex;
export function chromaticAlphaComplex(points: PointCloud, opts: ChromaticAlphaComplexOptions): Complex | ChromaticAlphaLayers {
  module();
  const o = options<ChromaticAlphaLayersOptions>(opts, 'chromaticAlphaComplex', LAYER_KEYS);
  const { layers } = o;
  const count = layers === undefined ? undefined : u32(layers, 'layers', 1);
  const { complex, colors } = buildChromatic(points, o, false, count);
  if (count === undefined) return complex;
  const rows: number[][] = Array.from({ length: count }, () => []);
  for (let i = 0; i < complex.filtrations.length; i++) {
    let first = 0;
    for (let j = complex.offsets[i]!; j < complex.offsets[i + 1]!; j++) first = Math.max(first, colors[complex.vertices[j]!]!);
    for (let layer = first; layer < count; layer++) rows[layer]!.push(i);
  }
  return { complex, rows: rows.map((ids) => Uint32Array.from(ids)) };
}

/**
 * Construct coupled alpha in 2D or 3D for subset X and its complement or for X
 * and the entire cloud [37](https://topolab.ai/tda/docs/references/#reani-and-bobrowski-2021).
 * The default is the full complex. Supply one label per point, 0 for X and
 * 1 for its complement. A wrong label count or a value outside {0, 1}
 * raises `RangeError`. Non-numeric labels raise `TypeError`.
 */
export function coupledAlphaComplex(points: PointCloud, opts: CoupledAlphaComplexOptions): Complex {
  module();
  return buildChromatic(points, options(opts, 'coupledAlphaComplex', COUPLED_KEYS), true).complex;
}

/** Return global simplex indices of the chromatic subcomplex induced by the selected colours, in filtration order.
 * Throws `RangeError` if any vertex lacks a colour. */
export function chromaticSubcomplexIndices(complex: Complex, colors: ArrayLike<number>, subset: ArrayLike<number>): Uint32Array {
  const selected = new Set(Array.from(subset, (x) => u32(x, 'subset colour', 0)));
  const indices: number[] = [];
  for (let i = 0; i < complex.filtrations.length; i++) {
    let include = true;
    for (let j = complex.offsets[i]!; j < complex.offsets[i + 1]!; j++) {
      const v = complex.vertices[j]!;
      if (v < 0 || v >= colors.length) throw new RangeError('missing vertex colour');
      if (!selected.has(u32(colors[v], 'vertex colour', 0))) include = false;
    }
    if (include) indices.push(i);
  }
  return Uint32Array.from(indices);
}

// ---------------------------------------------------------------------------
// Witness
// ---------------------------------------------------------------------------

/** Options of {@link witnessComplex}. */
export interface WitnessComplexOptions {
  /** The number of landmarks, chosen by farthest-point sampling, a positive integer. Required. */
  numLandmarks: number;
  /** The maximum α² (a squared length), non-negative. Required. */
  maxAlphaSquare: number;
  /** Largest simplex dimension, a non-negative integer. Default 3. */
  maxSimplexDim?: number;
}

const WITNESS_KEYS: Keys<WitnessComplexOptions> = { numLandmarks: true, maxAlphaSquare: true, maxSimplexDim: true };

/**
 * The Euclidean (relaxed weak) witness complex of a point cloud ([11](https://topolab.ai/tda/docs/references/#de-silva-and-carlsson-2004)), relaxed as in ([6](https://topolab.ai/tda/docs/references/#boissonnat-guibas-and-oudot-2009)), on
 * squared distances: a set of landmarks is a simplex at the smallest
 * `a <= maxAlphaSquare` at which it and its faces are a-witnessed, a
 * witness w a-witnessing it when its squared distance to the farthest of
 * them is at most `a` more than its squared distance to the nearest other
 * landmark (scale `'alphaSquare'`). Landmarks are chosen by
 * deterministic farthest-point sampling; vertex ids index the landmarks in
 * selection order, not the input points. The strong witness complex is not
 * implemented. A cloud with two points whose squared distance overflows
 * double precision is refused (a `RangeError`: rescale it).
 */
export function witnessComplex(points: PointCloud, opts: WitnessComplexOptions): Complex {
  module();
  const o = options<WitnessComplexOptions>(opts, 'witnessComplex', WITNESS_KEYS);
  checkPoints(points, 'points', { squaredDistances: true });
  const numLandmarks = int(o.numLandmarks, 'numLandmarks', 1);
  const relaxation = nonNegative(o.maxAlphaSquare, 'maxAlphaSquare');
  const cap = maxSimplexDim(o.maxSimplexDim, 3);
  const { coords, d } = points;
  return call('witnessComplex', (m) => complexOf(m.euclideanWitnessComplexFlat(coords, d, numLandmarks, relaxation, cap), 'alphaSquare'));
}

// ---------------------------------------------------------------------------
// Order-k Delaunay mosaic
// ---------------------------------------------------------------------------

/**
 * Numerical diagnostics of the order-k Delaunay mosaic builder. `incompleteRhomboidIntervals`
 * must be 0; anything else means the rhomboid face poset came out
 * incomplete, which cannot happen for input in general position.
 */
export interface OrderKDelaunayMosaicDiagnostics {
  /** Cells of the order-k mosaic before octahedra are split into tetrahedra. */
  mosaicCells: number;
  /** Non-simplicial (generation-2) cells that had to be split. */
  octahedra: number;
  /** 4-rhomboids discovered by the level sweep (or by the exact enumeration, see `usedExactFallback`). */
  topRhomboids: number;
  /**
   * Mosaic cells (vertices included) whose squared radius came out as
   * `Infinity` from overflow or dependent support, counted over all radii,
   * including cells removed by a cutoff. Finite radii are never clipped.
   */
  cellsWithNonfiniteSquaredRadius: number;
  /** Orientation tests that needed exact arithmetic to decide their sign. */
  exactSignFallbacks: number;
  /** Rhomboids missing a radius plus cells missing a vertex. Zero in general position. */
  incompleteRhomboidIntervals: number;
  /**
   * True when the level sweep could not be certified and the top rhomboids
   * were found by the exact O(n^5) enumeration instead (a cloud on one
   * sphere to within ~1e-10, say): the exact result, only slower. Exactly
   * cospherical input is refused instead, and above 128 points the call
   * throws rather than run the exact path.
   */
  usedExactFallback: boolean;
  /** Four times the squared bounding-box diagonal, or +∞ for a zero diagonal. Returned radii may exceed this reference. */
  squaredRadiusReference: number;
}

/**
 * The order-k Delaunay mosaic: the complex, the k-subset of the input each
 * vertex stands for, and the diagnostics. Vertex ids index `mosaicVertices`,
 * not the input points.
 */
export interface OrderKDelaunayMosaic extends Complex {
  /** `mosaicVertices[i]`: the sorted k-subset of input indices vertex `i` stands for. */
  mosaicVertices: number[][];
  diagnostics: OrderKDelaunayMosaicDiagnostics;
}

/** Options of {@link orderKDelaunayMosaic}. */
export interface OrderKDelaunayMosaicOptions {
  /** The cover multiplicity, a positive integer (at least `k + 3` points are needed). Required. */
  k: number;
  /** Drop the simplices valued above this squared radius, positive (`Infinity` keeps all). Default `Infinity`. */
  maxSquaredRadius?: number;
  /** Largest simplex dimension, a non-negative integer. Default 3 (the mosaic's own dimension). */
  maxSimplexDim?: number;
}

const KFOLD_COMPLEX_KEYS: Keys<OrderKDelaunayMosaicOptions> = { k: true, maxSquaredRadius: true, maxSimplexDim: true };

function kFoldArgs(points: PointCloud, o: Partial<OrderKDelaunayMosaicOptions>): { k: number; cutoff: number; cap: number } {
  const n = checkPoints(points, 'points', { dims: [3] });
  const k = int(o.k, 'k', 1);
  if (n < k + 3) throw new RangeError(`points must hold at least k + 3 points (k = ${k}), got ${n}`);
  const max = o.maxSquaredRadius === undefined ? Infinity : positive(o.maxSquaredRadius, 'maxSquaredRadius');
  return { k, cutoff: Number.isFinite(max) ? max : 0, cap: maxSimplexDim(o.maxSimplexDim, 3) };
}

function kFoldOf(raw: Raw): OrderKDelaunayMosaic {
  const flat: Int32Array = raw.mosaicVertices;
  const width: number = raw.mosaicWidth;
  const count: number = raw.mosaicCount;
  const offsets: Uint32Array | undefined = raw.mosaicOffsets;
  const mosaicVertices: number[][] = [];
  for (let i = 0; i < count; i++) {
    const a = offsets ? offsets[i]! : i * width;
    const b = offsets ? offsets[i + 1]! : a + width;
    mosaicVertices.push(Array.from(flat.subarray(a, b)));
  }
  return {
    ...complexOf(raw, 'squaredRadius'),
    mosaicVertices,
    diagnostics: {
      mosaicCells: raw.numMosaicCells,
      octahedra: raw.numOctahedra,
      topRhomboids: raw.numTopRhomboids,
      cellsWithNonfiniteSquaredRadius: raw.numCellsWithNonfiniteSquaredRadius,
      exactSignFallbacks: raw.numExactSignFallbacks,
      incompleteRhomboidIntervals: raw.numIncompleteRhomboidIntervals,
      usedExactFallback: raw.usedExactFallback,
      squaredRadiusReference: raw.squaredRadiusReference
    }
  };
}

/**
 * The order-k Delaunay mosaic of unweighted points in three dimensions,
 * filtered by the squared radius function (scale
 * `'squaredRadius'`), homotopy equivalent at each radius to the k-fold cover ([16](https://topolab.ai/tda/docs/references/#edelsbrunner-and-osang-2018)). `k = 1` is the
 * alpha complex. The input must be genuinely three-dimensional and must not
 * repeat a point; exactly cospherical input that makes two order-k sites
 * coincide (an integer grid from `k = 2`) is refused: perturb it. The mosaic
 * is a pure function of the input.
 */
export function orderKDelaunayMosaic(points: PointCloud, opts: OrderKDelaunayMosaicOptions): OrderKDelaunayMosaic {
  module();
  const { k, cutoff, cap } = kFoldArgs(points, options<OrderKDelaunayMosaicOptions>(opts, 'orderKDelaunayMosaic', KFOLD_COMPLEX_KEYS));
  return call('orderKDelaunayMosaic', (m) => kFoldOf(m.orderKDelaunayMosaicFlat(points.coords, k, cutoff, cap)));
}

/** Options of {@link orderKDelaunayMosaicPersistence}. */
export interface OrderKDelaunayMosaicPersistenceOptions extends OrderKDelaunayMosaicOptions, BuilderPersistenceOptions {}

const KFOLD_PERSISTENCE_KEYS: Keys<OrderKDelaunayMosaicPersistenceOptions> = { ...KFOLD_COMPLEX_KEYS, ...FUSED_KEYS };

/** The persistence of {@link orderKDelaunayMosaic}, built and reduced in one call: homology up to `maxSimplexDim`. */
export function orderKDelaunayMosaicPersistence(points: PointCloud, opts: OrderKDelaunayMosaicPersistenceOptions): BuilderPersistence<OrderKDelaunayMosaic> {
  module();
  const o = options<OrderKDelaunayMosaicPersistenceOptions>(opts, 'orderKDelaunayMosaicPersistence', KFOLD_PERSISTENCE_KEYS);
  const { k, cutoff, cap } = kFoldArgs(points, o);
  const f = fused(o);
  return call('orderKDelaunayMosaicPersistence', (m) =>
    persistenceOf('orderKDelaunayMosaicPersistence', m.orderKDelaunayMosaicPipeline(points.coords, k, cutoff, cap, f.coeff, f.complex), 'squaredRadius', f, cap,
      f.complex, kFoldOf)
  );
}

// ---------------------------------------------------------------------------
// Ellipsoids
// ---------------------------------------------------------------------------

/**
 * The semi-axes of the ellipsoids: a tangent-to-normal ratio `q >= 1`
 * ([7](https://topolab.ai/tda/docs/references/#canova-et-al), §2.1), where the `d − 1` tangent semi-axes have length 1 and the normal one `1/q`, or `'pca'`, the semi-axes from the normalized local
 * singular values with a 1e-4 floor (the paper's Appendix 8.1).
 */
export type EllipsoidAxes = number | 'pca';

/** Options of {@link ellipsoids}, shared by the ellipsoid complexes. */
export interface EllipsoidOptions {
  /** Use the k nearest points including the centre, capped at the sample size. Choose a fixed tangent-to-normal axis ratio q ≥ 1 or estimate relative axis lengths by PCA. Rust calls neighbors neighborhood_size and uses axes_mode with axes_ratio for a fixed ratio. */
  neighbors: number;
  /** The semi-axes: a ratio `>= 1` or `'pca'`. Required. */
  axes: EllipsoidAxes;
}

const ELLIPSOID_KEYS: Keys<EllipsoidOptions> = { neighbors: true, axes: true };

/** The engine's axes ratio (`0` selects `'pca'`), after the checks of the ellipsoid functions. */
function ellipsoidArgs(points: PointCloud, o: Partial<EllipsoidOptions>): { neighbors: number; ratio: number } {
  checkPoints(points, 'points', { dims: [2, 3], min: 2, squaredDistances: true });
  const neighbors = int(o.neighbors, 'neighbors', 2);
  if (o.axes === 'pca') return { neighbors, ratio: 0 };
  if (typeof o.axes !== 'number') throw new TypeError(`axes must be a number or 'pca', got ${kind(o.axes)}`);
  if (!Number.isFinite(o.axes) || o.axes < 1) throw new RangeError(`axes must be a finite ratio >= 1 or 'pca', got ${o.axes}`);
  return { neighbors, ratio: o.axes };
}

/**
 * The ellipsoid fitted at one point, for drawing. At value `f` of
 * {@link ripsTypeEllipsoidComplex} the ellipsoid has semi-axes
 * `(f / 2) · semiAxes` along the rows of `frame`; at value `r` of
 * {@link ellipsoidalCechComplex}, `r · semiAxes`.
 */
export interface EllipsoidGeometry {
  /** The centre: the input point itself, not the neighbourhood mean. */
  center: number[];
  /** Orthonormal local frame, one row per principal axis, in descending order of local variance; `frame[0]` is the dominant (tangent) direction. */
  frame: number[][];
  /** The semi-axes at unit scale: descending, `semiAxes[0] === 1`. */
  semiAxes: number[];
}

/**
 * The ellipsoids the two ellipsoid complexes fit at every point (the same
 * fitting, so a drawing matches the complex), for renderers that draw them.
 */
export function ellipsoids(points: PointCloud, opts: EllipsoidOptions): EllipsoidGeometry[] {
  module();
  const { neighbors, ratio } = ellipsoidArgs(points, options<EllipsoidOptions>(opts, 'ellipsoids', ELLIPSOID_KEYS));
  const { coords, d } = points;
  const flat: Float64Array = call('ellipsoids', (m) => m.computeEllipsoidGeometry(coords, d, neighbors, ratio));
  const stride = 2 * d + d * d;
  const out: EllipsoidGeometry[] = [];
  for (let i = 0; i < flat.length / stride; i++) {
    let at = i * stride;
    const center: number[] = [];
    for (let c = 0; c < d; c++) center.push(flat[at++]!);
    const frame: number[][] = [];
    for (let a = 0; a < d; a++) {
      const row: number[] = [];
      for (let c = 0; c < d; c++) row.push(flat[at++]!);
      frame.push(row);
    }
    const semiAxes: number[] = [];
    for (let c = 0; c < d; c++) semiAxes.push(flat[at++]!);
    out.push({ center, frame, semiAxes });
  }
  return out;
}

/** Options of {@link ripsTypeEllipsoidComplex}. */
export interface RipsTypeEllipsoidComplexOptions extends EllipsoidOptions {
  /** Drop the simplices valued above this value of 2r (inclusive cutoff), positive (`Infinity` keeps all). Default `Infinity`. */
  maxFiltration?: number;
  /** Largest simplex dimension, a non-negative integer. Default 2. */
  maxSimplexDim?: number;
}

const ELLIPSOID_RIPS_COMPLEX_KEYS: Keys<RipsTypeEllipsoidComplexOptions> = { ...ELLIPSOID_KEYS, maxFiltration: true, maxSimplexDim: true };

/**
 * The Rips-type ellipsoid complex of points in two or three dimensions
 * ([7](https://topolab.ai/tda/docs/references/#canova-et-al)): each point
 * gets an ellipsoid from a local PCA frame, an edge appears when two
 * ellipsoids first touch, and higher simplices come from flag expansion. A
 * flag complex, as the paper builds it (Definition 2.2), not a nerve. Values
 * are twice the birth radius, on the 2r scale (`'twiceRadius'`), so
 * `axes: 1` (balls) reproduces {@link ripsComplex}.
 *
 * Complexes above 2^25 simplices are refused with a `RangeError` whose
 * message starts with `input too large:`. Without `maxFiltration`, or with
 * one at which the centroid of the points lies in every ellipsoid (every
 * pair is then an edge), the count of every set of at most
 * `maxSimplexDim + 1` points is checked before any pair is solved.
 * Otherwise, when the vertices and edges alone exceed the limit, the pairs
 * stop at the first edge past it; when only the higher cliques do, they
 * are refused while they are enumerated.
 *
 * If a nonzero edge length rounds to zero or an edge length overflows, a
 * `RangeError` is raised. Rescale the points and the cutoff by the same
 * factor.
 */
export function ripsTypeEllipsoidComplex(points: PointCloud, opts: RipsTypeEllipsoidComplexOptions): Complex {
  module();
  const o = options<RipsTypeEllipsoidComplexOptions>(opts, 'ripsTypeEllipsoidComplex', ELLIPSOID_RIPS_COMPLEX_KEYS);
  const { neighbors, ratio } = ellipsoidArgs(points, o);
  const cutoff = o.maxFiltration === undefined ? 0 : positive(o.maxFiltration, 'maxFiltration');
  const cap = maxSimplexDim(o.maxSimplexDim, 2);
  const { coords, d } = points;
  return call('ripsTypeEllipsoidComplex', (m) => complexOf(m.ripsTypeEllipsoidComplexFlat(coords, d, neighbors, ratio, cap, cutoff), 'twiceRadius'));
}

/** Options of {@link ripsTypeEllipsoidPersistence}. */
export interface RipsTypeEllipsoidPersistenceOptions extends RipsTypeEllipsoidComplexOptions, BuilderPersistenceOptions {}

const ELLIPSOID_RIPS_PERSISTENCE_KEYS: Keys<RipsTypeEllipsoidPersistenceOptions> = { ...ELLIPSOID_RIPS_COMPLEX_KEYS, ...FUSED_KEYS };

/** The persistence of {@link ripsTypeEllipsoidComplex}, built and reduced in one call: homology up to `maxSimplexDim`. */
export function ripsTypeEllipsoidPersistence(points: PointCloud, opts: RipsTypeEllipsoidPersistenceOptions): BuilderPersistence {
  module();
  const o = options<RipsTypeEllipsoidPersistenceOptions>(opts, 'ripsTypeEllipsoidPersistence', ELLIPSOID_RIPS_PERSISTENCE_KEYS);
  const { neighbors, ratio } = ellipsoidArgs(points, o);
  const cutoff = o.maxFiltration === undefined ? 0 : positive(o.maxFiltration, 'maxFiltration');
  const cap = maxSimplexDim(o.maxSimplexDim, 2);
  const f = fused(o);
  const { coords, d } = points;
  return call('ripsTypeEllipsoidPersistence', (m) =>
    persistenceOf('ripsTypeEllipsoidPersistence', m.ripsTypeEllipsoidPipeline(coords, d, neighbors, ratio, cap, cutoff, f.coeff, f.complex), 'twiceRadius',
      f, cap, f.complex, (raw) => complexOf(raw, 'twiceRadius'))
  );
}

/** Options of {@link ellipsoidalCechComplex}. */
export interface EllipsoidalCechComplexOptions extends EllipsoidOptions {
  /** Drop the simplices valued above this radius, positive (`Infinity` keeps all). Default `Infinity`; without one every triple reaches the solver, so pass one. */
  maxRadius?: number;
  /** Largest simplex dimension, a non-negative integer. Default 2. */
  maxSimplexDim?: number;
}

const ELLIPSOID_CECH_COMPLEX_KEYS: Keys<EllipsoidalCechComplexOptions> = { ...ELLIPSOID_KEYS, maxRadius: true, maxSimplexDim: true };

/**
 * The ellipsoidal Čech complex, a nerve ([22](https://topolab.ai/tda/docs/references/#giunti-hill-and-ye)): the ellipsoids of {@link ripsTypeEllipsoidComplex}, but a simplex enters
 * only when the ellipsoids of all its vertices share a point, at the
 * smallest radius at which they do (scale `'radius'`). The ellipsoids are
 * convex, so the cover is good and the nerve lemma applies: its persistence
 * is the persistence of the growing union of ellipsoids. It is a subcomplex
 * of {@link ripsTypeEllipsoidComplex} on the same input, each shared simplex
 * entering no earlier here (at half the value, on the radius scale), and
 * `axes: 1` reproduces {@link cechComplex}, simplex for simplex, with
 * values equal to within a few ulps (measured to 1.8e-16 in 2D and 3.0e-16
 * in 3D).
 *
 * Complexes above 2^25 simplices are refused while they are built (a
 * `RangeError` whose message starts with `input too large:`). Without
 * `maxRadius`, or with one at which the centroid of the points lies in
 * every ellipsoid, the complex is every set of at most `maxSimplexDim + 1`
 * points, and that count is checked before anything is solved.
 *
 * If a nonzero radius rounds to zero or a radius overflows, a `RangeError` is
 * raised. Rescale the points and the cutoff by the same factor.
 */
export function ellipsoidalCechComplex(points: PointCloud, opts: EllipsoidalCechComplexOptions): Complex {
  module();
  const o = options<EllipsoidalCechComplexOptions>(opts, 'ellipsoidalCechComplex', ELLIPSOID_CECH_COMPLEX_KEYS);
  const { neighbors, ratio } = ellipsoidArgs(points, o);
  const cutoff = o.maxRadius === undefined ? 0 : positive(o.maxRadius, 'maxRadius');
  const cap = maxSimplexDim(o.maxSimplexDim, 2);
  const { coords, d } = points;
  return call('ellipsoidalCechComplex', (m) => complexOf(m.ellipsoidalCechComplexFlat(coords, d, neighbors, ratio, cap, cutoff), 'radius'));
}

/** Options of {@link ellipsoidalCechPersistence}. */
export interface EllipsoidalCechPersistenceOptions extends EllipsoidalCechComplexOptions, BuilderPersistenceOptions {}

const ELLIPSOID_CECH_PERSISTENCE_KEYS: Keys<EllipsoidalCechPersistenceOptions> = { ...ELLIPSOID_CECH_COMPLEX_KEYS, ...FUSED_KEYS };

/** The persistence of {@link ellipsoidalCechComplex}, built and reduced in one call: homology up to `maxSimplexDim`. */
export function ellipsoidalCechPersistence(points: PointCloud, opts: EllipsoidalCechPersistenceOptions): BuilderPersistence {
  module();
  const o = options<EllipsoidalCechPersistenceOptions>(opts, 'ellipsoidalCechPersistence', ELLIPSOID_CECH_PERSISTENCE_KEYS);
  const { neighbors, ratio } = ellipsoidArgs(points, o);
  const cutoff = o.maxRadius === undefined ? 0 : positive(o.maxRadius, 'maxRadius');
  const cap = maxSimplexDim(o.maxSimplexDim, 2);
  const f = fused(o);
  const { coords, d } = points;
  return call('ellipsoidalCechPersistence', (m) =>
    persistenceOf('ellipsoidalCechPersistence', m.ellipsoidalCechPipeline(coords, d, neighbors, ratio, cap, cutoff, f.coeff, f.complex), 'radius', f,
      cap, f.complex, (raw) => complexOf(raw, 'radius'))
  );
}

// ---------------------------------------------------------------------------
// Wings
// ---------------------------------------------------------------------------

/** Options of {@link wings}, shared by the wing complex. */
export interface WingOptions {
  /** Ratio of the shared half-segment to ε, in [0, 1]. Required. */
  q: number;
  /** The wing angle θ in radians, in (0, π/2]. Required. */
  theta: number;
  /**
   * The unit normal at every point, `[x0, y0, x1, y1, …]`, or the number of
   * nearest neighbours (an integer `>= 2`) from which to estimate them by an
   * osculating-circle fit. Required.
   */
  normals: number | Float64Array | number[];
}

const WING_KEYS: Keys<WingOptions> = { q: true, theta: true, normals: true };

/** The engine's `normals` (`[k]` or the 2n normals), after the checks of the wing functions. */
function wingArgs(points: PointCloud, o: Partial<WingOptions>): { q: number; theta: number; normals: Float64Array } {
  const n = checkPoints(points, 'points', { dims: [2], min: 2 });
  const q = num(o.q, 'q');
  if (!(q >= 0 && q <= 1)) throw new RangeError(`q must lie in [0, 1], got ${q}`);
  const theta = num(o.theta, 'theta');
  if (!(theta > 0 && theta <= Math.PI / 2)) throw new RangeError(`theta must lie in (0, π/2], got ${theta}`);
  if (typeof o.normals === 'number') return { q, theta, normals: Float64Array.of(int(o.normals, 'normals', 2)) };
  if (o.normals === undefined) throw new TypeError('normals must be a neighbour count or the unit normals, got undefined');
  const normals = f64(o.normals, 'normals');
  sized(normals.length, 2 * n, 'normals', 'two coordinates per point');
  allFinite(normals, 'normals');
  return { q, theta, normals };
}

/**
 * How the unit normal α a wing was built from was obtained:
 * `'supplied'` (the caller's, normalised), `'osculating'` (an
 * osculating-circle fit on the k nearest neighbours ([39](https://topolab.ai/tda/docs/references/#weng-and-zhao-2026), Eq. 3.1)), `'tangent'` (the fit was singular or its radius exceeded 1e6 times
 * the local scale, so the 90° rotation of the PCA tangent pointing away from
 * the neighbourhood centroid), or `'isolated'` (no neighbours: `+e_x`, a
 * placeholder).
 */
export type WingNormalSource = 'supplied' | 'osculating' | 'tangent' | 'isolated';

const WING_NORMAL_SOURCES: WingNormalSource[] = ['supplied', 'osculating', 'tangent', 'isolated'];

/**
 * One wing of the wing complex, for drawing; the same normals the complex
 * uses, so a drawing matches the diagram. Estimated normals carry the
 * failure modes the source paper does not address (it works with exact
 * normals): at an inflection the wing can point the wrong way, noise can
 * reverse a wing, and k has to sit between the noise and the feature scale.
 */
export interface WingGeometry {
  /** The sample point, copied through. */
  point: number[];
  /** The unit normal α (Eq. 3.1) the wing was built from. */
  normal: number[];
  /** Where `normal` came from. */
  normalSource: WingNormalSource;
  /** Radius of the fitted osculating circle, `1/|κ|`; `Infinity` for supplied normals or a singular fit. */
  curvatureRadius: number;
  /** For fitted normals use the mean distance to the available k nearest other points plus 10⁻¹⁸. Use +∞ for supplied normals or an isolated point. See [39](https://topolab.ai/tda/docs/references/#weng-and-zhao-2026), Eq. 3.1 for normal input. */
  neighborhoodScale: number;
  /**
   * The wing polygon at unit scale: six offsets from `point`, in the order
   * A, B, C, D, C′, B′ (the concave hexagon of the paper's Eqs. 3.2–3.4). At
   * scale ε vertex `v` is `point[c] + ε · outline[v][c]`.
   */
  outline: number[][];
}

/** The wings {@link wingComplex} builds, for renderers that draw them. */
export function wings(points: PointCloud, opts: WingOptions): WingGeometry[] {
  module();
  const { q, theta, normals } = wingArgs(points, options<WingOptions>(opts, 'wings', WING_KEYS));
  const coords = points.coords;
  const flat: Float64Array = call('wings', (m) => m.computeWingGeometry(coords, q, theta, normals));
  const stride = 19;
  const out: WingGeometry[] = [];
  for (let i = 0; i < flat.length / stride; i++) {
    let at = i * stride;
    const point = [flat[at++]!, flat[at++]!];
    const normal = [flat[at++]!, flat[at++]!];
    const code = flat[at++]!;
    const normalSource = WING_NORMAL_SOURCES[code];
    if (normalSource === undefined) throw new Error(`unknown normal provenance code ${code}`);
    const curvatureRadius = flat[at++]!;
    const neighborhoodScale = flat[at++]!;
    const outline: number[][] = [];
    for (let v = 0; v < 6; v++) outline.push([flat[at++]!, flat[at++]!]);
    out.push({ point, normal, normalSource, curvatureRadius, neighborhoodScale, outline });
  }
  return out;
}

/** Options of {@link wingComplex}. */
export interface WingComplexOptions extends WingOptions {
  /** Drop the edges that enter above this ε, positive. Default `Infinity`. */
  maxEpsilon?: number;
  /** Largest simplex dimension, a non-negative integer. Default 3. */
  maxSimplexDim?: number;
}

const WING_COMPLEX_KEYS: Keys<WingComplexOptions> = { ...WING_KEYS, maxEpsilon: true, maxSimplexDim: true };

/**
 * The (q, θ)-wing complex at scale ε of a planar point cloud, a flag
 * complex (not a nerve) ([39](https://topolab.ai/tda/docs/references/#weng-and-zhao-2026)). Pair
 * births are analytic; the 1-skeleton is expanded to a flag complex by the
 * Rust core. The (q, θ)-wing at scale ε has a shared half-segment of length qε and wing edges of length ε at angle θ. Values on the wing scale ε (`'epsilon'`).
 */
export function wingComplex(points: PointCloud, opts: WingComplexOptions): Complex {
  module();
  const o = options<WingComplexOptions>(opts, 'wingComplex', WING_COMPLEX_KEYS);
  const { q, theta, normals } = wingArgs(points, o);
  const maxEpsilon = o.maxEpsilon === undefined ? Infinity : positive(o.maxEpsilon, 'maxEpsilon');
  const cap = maxSimplexDim(o.maxSimplexDim, 3);
  return call('wingComplex', (m) => complexOf(m.wingComplexFlat(points.coords, q, theta, normals, cap, maxEpsilon), 'epsilon'));
}

/** Options of {@link wingPersistence}. */
export interface WingPersistenceOptions extends WingComplexOptions, BuilderPersistenceOptions {}

const WING_PERSISTENCE_KEYS: Keys<WingPersistenceOptions> = { ...WING_COMPLEX_KEYS, ...FUSED_KEYS };

/** The persistence of {@link wingComplex}, built and reduced in one call: homology up to `maxSimplexDim`. */
export function wingPersistence(points: PointCloud, opts: WingPersistenceOptions): BuilderPersistence {
  module();
  const o = options<WingPersistenceOptions>(opts, 'wingPersistence', WING_PERSISTENCE_KEYS);
  const { q, theta, normals } = wingArgs(points, o);
  const maxEpsilon = o.maxEpsilon === undefined ? Infinity : positive(o.maxEpsilon, 'maxEpsilon');
  const cap = maxSimplexDim(o.maxSimplexDim, 3);
  const f = fused(o);
  return call('wingPersistence', (m) =>
    persistenceOf('wingPersistence', m.wingPipeline(points.coords, q, theta, normals, cap, maxEpsilon, f.coeff, f.complex), 'epsilon',
      f, cap, f.complex, (raw) => complexOf(raw, 'epsilon'))
  );
}

// ---------------------------------------------------------------------------
// Box filtration
// ---------------------------------------------------------------------------

/** Numerical diagnostics of the box filtration's expansion engine. `iterationCapHits` must be 0. */
export interface BoxFiltrationDiagnostics {
  /** Box expansion subproblems solved: `numBoxes · numSteps`. */
  expansions: number;
  /** Steepest-descent moves summed over all of them; a cost measure. */
  descentSteps: number;
  /** Must be 0: a subproblem that stalled numerically, whose box may be smaller than the paper's rule prescribes. */
  iterationCapHits: number;
}

/** A box: its lower and its upper corner. */
export interface BoxExtent {
  /** Lower corner, one coordinate per axis. */
  lower: number[];
  /** Upper corner, one coordinate per axis. */
  upper: number[];
}

/**
 * The box filtration: the complex (vertex `i` is the box grown from point
 * `i`; values exactly the grid `{0, stepSize, …, numSteps · stepSize}`),
 * the grid, the diagnostics and, on request, the grown boxes.
 */
export interface BoxFiltration extends Complex {
  /** m: the number of expansion steps taken. */
  numSteps: number;
  /** π: the step length and the grid spacing. */
  stepSize: number;
  /** The weight α used in the box objective. */
  weight: number;
  /** The last step at which an edge entered: the last interesting scale. */
  maxBirthStep: number;
  /** Edges of the 1-skeleton, before the dimension cap. */
  numEdges: number;
  /** With `boxes: true`, `boxes[step][i]`: box `i` at value `step · stepSize`. */
  boxes?: BoxExtent[][];
  diagnostics: BoxFiltrationDiagnostics;
}

/** Options of {@link boxFiltration}. */
export interface BoxFiltrationOptions {
  /** π > 0, finite: the step length and grid spacing. Required. */
  stepSize: number;
  /**
   * The weight α, in [0, 1]: 0 never grows (the discrete
   * complex); 1 grows every box to its whole neighbourhood (the ℓ∞ Rips
   * filtration on the grid). The paper's experiments use about 0.5. Required.
   */
  weight: number;
  /** Stop after this many steps, a positive integer. Default: the paper's m, the first step whose neighbourhood covers the whole cloud. */
  maxSteps?: number;
  /** Largest simplex dimension, a non-negative integer. Default 3. */
  maxSimplexDim?: number;
  /**
   * Also return every box at every step, `(numSteps + 1) · n` records.
   * Default `false`. The build holds those boxes either way, so the step
   * limit of {@link boxFiltration} applies with `false` too.
   */
  boxes?: boolean;
}

const BOX_KEYS: Keys<BoxFiltrationOptions> = { stepSize: true, weight: true, maxSteps: true, maxSimplexDim: true, boxes: true };

function boxArgs(points: PointCloud, o: Partial<BoxFiltrationOptions>) {
  checkPoints(points, 'points', { dims: [2, 3] });
  const stepSize = finite(o.stepSize, 'stepSize');
  if (!(stepSize > 0)) throw new RangeError(`stepSize must be positive, got ${stepSize}`);
  const weight = num(o.weight, 'weight');
  if (!(weight >= 0 && weight <= 1)) throw new RangeError(`weight must lie in [0, 1], got ${weight}`);
  // 0 is the engine's "the paper's m"
  const maxSteps = o.maxSteps === undefined ? 0 : int(o.maxSteps, 'maxSteps', 1);
  return { stepSize, weight, maxSteps, cap: maxSimplexDim(o.maxSimplexDim, 3), boxes: boolOption(o.boxes, 'boxes', false) };
}

function boxOf(d: number, withBoxes: boolean): (raw: Raw) => BoxFiltration {
  return (raw) => {
    let boxes: BoxExtent[][] | undefined;
    if (withBoxes) {
      const extents: Float64Array = raw.boxExtents;
      boxes = [];
      let at = 0;
      for (let step = 0; step <= raw.numSteps; step++) {
        const perStep: BoxExtent[] = [];
        for (let box = 0; box < raw.numBoxes; box++) {
          const lower = Array.from(extents.subarray(at, at + d));
          const upper = Array.from(extents.subarray(at + d, at + 2 * d));
          at += 2 * d;
          perStep.push({ lower, upper });
        }
        boxes.push(perStep);
      }
    }
    return {
      ...complexOf(raw, 'stepLength'),
      numSteps: raw.numSteps,
      stepSize: raw.stepSize,
      weight: raw.alpha,
      maxBirthStep: raw.maxBirthStep,
      numEdges: raw.numEdges,
      ...(boxes !== undefined ? { boxes } : {}),
      diagnostics: {
        expansions: raw.numExpansions,
        descentSteps: raw.numDescentSteps,
        iterationCapHits: raw.numIterationCapHits
      }
    };
  };
}

/**
 * Box filtration with the point cover, starting with one box per input point.
 * For points in two or three dimensions this is a nerve
 * ([2](https://topolab.ai/tda/docs/references/#alvarado-gupta-and-krishnamoorthy)): every point starts
 * as a degenerate box and grows, a step at a time, inside the ℓ∞ ball of
 * radius `j · stepSize` around itself (scale `'stepLength'`), following
 * the paper's rule: expansion is worth taking when it covers other points (each
 * worth `weight`) for less than it costs in added width (each unit worth
 * `1 − weight`). Simplices enter when their boxes first intersect; boxes
 * have the Helly property, so the flag complex of the intersection graph is
 * the nerve and the nerve theorem applies.
 *
 * Every value is a multiple of `stepSize`: compare diagrams only at equal
 * `stepSize`. Deterministic, bit for bit: the steps are integer and the
 * intersection tests exact. Duplicate, collinear and coincident points are
 * accepted.
 *
 * The build holds every box at every step, whether or not `boxes` returns
 * them: `(numSteps + 1) · n · 2d` box coordinates of 2^28 or more are
 * refused, with `boxes` `true` or `false`, by a `RangeError` whose message
 * starts with `input too large:` (a larger `stepSize` or a smaller
 * `maxSteps` takes fewer steps).
 */
export function boxFiltration(points: PointCloud, opts: BoxFiltrationOptions): BoxFiltration {
  module();
  const a = boxArgs(points, options<BoxFiltrationOptions>(opts, 'boxFiltration', BOX_KEYS));
  const { coords, d } = points;
  return call('boxFiltration', (m) => boxOf(d, a.boxes)(m.boxFiltrationFlat(coords, d, a.stepSize, a.weight, a.maxSteps, a.cap, a.boxes)));
}

/** Options of {@link boxFiltrationPersistence}. */
export interface BoxFiltrationPersistenceOptions extends BoxFiltrationOptions, BuilderPersistenceOptions {}

const BOX_PERSISTENCE_KEYS: Keys<BoxFiltrationPersistenceOptions> = { ...BOX_KEYS, ...FUSED_KEYS };

/**
 * The persistence of {@link boxFiltration}, built and reduced in one call:
 * homology up to `maxSimplexDim`. The step limit of {@link boxFiltration}
 * applies, with `boxes` `true` or `false`.
 */
export function boxFiltrationPersistence(points: PointCloud, opts: BoxFiltrationPersistenceOptions): BuilderPersistence<BoxFiltration> {
  module();
  const o = options<BoxFiltrationPersistenceOptions>(opts, 'boxFiltrationPersistence', BOX_PERSISTENCE_KEYS);
  const a = boxArgs(points, o);
  const f = fused(o);
  const { coords, d } = points;
  return call('boxFiltrationPersistence', (m) =>
    persistenceOf('boxFiltrationPersistence', m.boxFiltrationPipeline(coords, d, a.stepSize, a.weight, a.maxSteps, a.cap, a.boxes, f.coeff, f.complex),
      'stepLength', f, a.cap, f.complex, boxOf(d, a.boxes))
  );
}

// ---------------------------------------------------------------------------
// Cubical
// ---------------------------------------------------------------------------

/** The grid's extents, fastest axis first (the engine's order), after its checks. */
export function gridArgs(v: unknown, name: string): number[] {
  if (v === null || typeof v !== 'object') {
    throw new TypeError(`${name} must be { values: Float64Array, shape: number[] }, got ${kind(v)}`);
  }
  const { values, shape } = v as Grid;
  if (!isTyped(values, 'Float64Array')) throw new TypeError(`${name}.values must be a Float64Array, got ${kind(values)}`);
  if (!Array.isArray(shape)) throw new TypeError(`${name}.shape must be an array of positive integers, got ${kind(shape)}`);
  if (shape.length === 0 || shape.length > 16) {
    throw new RangeError(`${name}.shape must have from 1 to 16 axes, got ${shape.length}`);
  }
  let size = 1;
  for (let i = 0; i < shape.length; i++) {
    u32(shape[i], `${name}.shape[${i}]`, 1);
    size *= shape[i]!;
  }
  sized(values.length, size, `${name}.values`, 'one value per cell of the shape');
  allFinite(values, `${name}.values`);
  return [...shape].reverse();
}

/**
 * Every cell of the cubical complex of an image or a volume, T-construction
 * (each value on a top-dimensional cell, every lower cell at the smallest
 * value of the top cells containing it), by the Rust core: the cells, values
 * and order of GUDHI's `Bitmap_cubical_complex`.
 */
export function cubicalComplex(image: Grid): CubicalComplex {
  module();
  const extents = gridArgs(image, 'image');
  return call('cubicalComplex', (m) => {
    const raw = m.cubicalComplexFlat(extents, image.values);
    return { shape: [...image.shape], cells: raw.cells, dims: raw.dimensions, filtrations: raw.filtrations, scale: 'value' as const };
  });
}
