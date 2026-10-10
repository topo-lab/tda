/**
 * TypeScript type definitions for the tda-wasm persistent-cohomology WASM
 * module.
 *
 * Based on GUDHI modules:
 * - Persistent_cohomology (GUDHI Persistent Cohomology)
 * - Simplex_tree (GUDHI Simplex Tree)
 *
 * The weighted alpha, Čech, bottleneck, witness and 2D wing entry points
 * below are not GUDHI calls; they are the permissive `src/geom`
 * reimplementations. The wing complex is a flag complex (Rips-type), never
 * a nerve.
 */

import { Simplex, Point3D } from './types.js';

//=============================================================================
// PERSISTENCE PAIR TYPES
//=============================================================================

/** One bar of a persistence diagram. */
export interface PersistencePair {
  /** Homology dimension: 0 = connected components, 1 = loops, 2 = voids. */
  dimension: number;
  /** Filtration value at which the feature appears. */
  birth: number;
  /** Filtration value at which it disappears; `Infinity` for an essential feature. */
  death: number;
}

/** A diagram indexed three ways over the same pairs. */
export interface PersistenceDiagram {
  /** Every pair, in emission order. */
  pairs: PersistencePair[];
  /** The same pairs bucketed by homology dimension. */
  byDimension: Map<number, PersistencePair[]>;
  /** The subset with `death === Infinity`. */
  essential: PersistencePair[];
}

//=============================================================================
// RIPS REPRESENTATIVES
//=============================================================================

/**
 * Which representatives `computeRipsPersistenceWithRepresentatives` returns.
 *
 *  - `'cycles'` (homology): a chain of simplices with zero boundary, every
 *    simplex present at the bar's birth: the loop (H1) or closed surface (H2)
 *    on the cloud that the bar stands for, the thing to draw. One per finite
 *    pair; essential classes get none.
 *  - `'cocycles'` (cohomology): a function on simplices whose coboundary
 *    vanishes below the bar's death and which vanishes below its birth (what
 *    ripser.py's `do_cocycles` returns; what circular coordinates integrate).
 *    One per pair, essential classes included.
 */
export type RipsRepresentativeKind = 'cycles' | 'cocycles';

/** Options of `computeRipsPersistenceWithRepresentatives`. */
export interface RipsRepresentativesOptions {
  /** `'cycles'` (default) or `'cocycles'`. */
  kind?: RipsRepresentativeKind;
  /**
   * Homology dimensions to return representatives for; default every
   * dimension `0..maxDim`. Dimensions above `maxDim` are ignored; `[]` returns
   * the diagram alone.
   */
  dimensions?: number[];
}

/**
 * The representative of one pair as an object (what `materialize()` builds
 * from `RipsRepresentatives`): a cycle or a cocycle (see
 * `RipsRepresentativeKind`), as simplices and Z/modulus coefficients.
 *
 * Checked of every representative (test/rips_representatives.test.mjs,
 * against the input itself): a cycle has zero boundary, every simplex has
 * diameter <= `birth` and one exactly `birth`, it is not a cycle born before
 * `birth` plus a boundary before `death`, and it is a boundary at `death`
 * up to cycles born before `birth`; a cocycle has zero coboundary on every
 * simplex of diameter < `death` (inside the complex, for an essential
 * class), non-zero coboundary on some simplex of diameter `death`, and every
 * simplex has diameter in [`birth`, `death`]. For each bar the cocycle
 * evaluates non-zero on the cycle. Representatives are not unique; these
 * are not the shortest ones either.
 */
export interface RipsRepresentative {
  /** Index of the pair it stands for in the result's `pairs`. */
  pairIndex: number;
  /** Homology dimension: 0 = component, 1 = loop, 2 = void. */
  dimension: number;
  birth: number;
  death: number;
  /**
   * The simplices, each `dimension + 1` vertex indices into the input
   * (ascending), in filtration order. A simplex is oriented by its ascending
   * vertex order.
   */
  simplices: number[][];
  /**
   * Field coefficient of each simplex, aligned with `simplices`, in
   * (-modulus/2, modulus/2]. Always 1 when `modulus` is 2.
   */
  coefficients: number[];
  /** Unique sorted vertex indices touched by the simplices (Explorer highlight). */
  vertices: number[];
}

/**
 * What `computeRipsPersistenceWithRepresentatives*` return: the diagram and
 * the representatives as typed arrays. `materialize(result)` builds the
 * `RipsRepresentative[]`, `materialize(result.pairs)` the pairs.
 *
 * Representative `i` stands for pair `pairIndex[i]` (increasing in `i`; one
 * per pair of the requested dimensions, finite pairs only for cycles); its
 * simplices are `simplexOffsets[i] .. simplexOffsets[i + 1]`, with their
 * coefficients at the same positions of `coefficients` and their vertex ids,
 * `dimension + 1` per simplex, ascending within a simplex, in
 * `vertices[vertexOffsets[i] .. vertexOffsets[i + 1]]`.
 */
export interface RipsRepresentatives {
  /** The kind of representative returned. */
  kind: RipsRepresentativeKind;
  /** The pairs, `[dimension, birth, death] * m`: `computeRipsPersistence`'s diagram (the same multiset, every value bit). */
  pairs: Float64Array;
  /** Index of each representative's pair (a pair is `pairs[3 p .. 3 p + 2]`). */
  pairIndex: Uint32Array;
  /** Length count + 1: the simplices of representative i. */
  simplexOffsets: Uint32Array;
  /** Length count + 1: the vertex ids of representative i. */
  vertexOffsets: Uint32Array;
  /** Vertex ids (indices into the input), `dimension + 1` per simplex. */
  vertices: Int32Array;
  /** Field coefficient of each simplex, in (-modulus/2, modulus/2]; always 1 when `modulus` is 2. */
  coefficients: Int32Array;
}

//=============================================================================
// VOLUME-OPTIMAL CYCLES (experimental)
//=============================================================================

/**
 * What `computeVolumeOptimalCycle` (one result) and
 * `computeVolumeOptimalCyclesMergeTree` (every finite pair, sorted by birth,
 * then death) return, as typed arrays; `materialize()` builds the
 * `VolumeOptimalCycleResult[]`.
 *
 * Result `r` is the pair `(births[r], deaths[r])` in homology dimension
 * `dimension` (the ambient dimension n is `dimension + 1`). Its volume is
 * the n-simplices in rows `volumeOffsets[r] .. volumeOffsets[r + 1]` of
 * `volumeVertices` (n + 1 vertex ids a row), its boundary (the cycle) the
 * (n-1)-simplices in rows `boundaryOffsets[r] .. boundaryOffsets[r + 1]` of
 * `boundaryVertices` (n ids a row), and the cycle's distinct vertices
 * `cycleVertices[cycleVertexOffsets[r] .. cycleVertexOffsets[r + 1]]`
 * (sorted). `found[r]` is 0 when the merge tree has no answer for the pair;
 * its lists are then empty.
 */
export interface VolumeOptimalCycles {
  /** Homology dimension of every result: the ambient dimension minus one. */
  dimension: number;
  /** How the cycles were found; always `'merge_tree'` (the shipped path). */
  method: string;
  births: Float64Array;
  deaths: Float64Array;
  found: Uint8Array;
  /** Length count + 1, in rows (simplices). */
  volumeOffsets: Uint32Array;
  volumeVertices: Int32Array;
  /** Length count + 1, in rows (simplices). */
  boundaryOffsets: Uint32Array;
  boundaryVertices: Int32Array;
  /** Length count + 1. */
  cycleVertexOffsets: Uint32Array;
  cycleVertices: Int32Array;
}

/**
 * One volume-optimal cycle as an object (what `materialize()` builds from
 * `VolumeOptimalCycles`); experimental inverse-PH result (Obayashi 2018
 * merge-tree path).
 */
export interface VolumeOptimalCycleResult {
  dimension: number;
  birth: number;
  death: number;
  /** Unique sorted vertex indices of the volume-optimal cycle (Explorer highlight). */
  cycleVertices: number[];
  /** (n-1)-simplices in the Z2 boundary of the optimal volume. */
  cycleSimplices: number[][];
  /** n-simplices comprising the optimal volume. */
  volumeSimplices: number[][];
  found: boolean;
  /** Currently always "merge_tree" when found via the shipped path. */
  method: string;
}

//=============================================================================
// MODULE INTERFACE
//=============================================================================

/** What `ripsRepresentativesFlat` returns: the result without its kind. */
export type RawRipsRepresentatives = Omit<RipsRepresentatives, 'kind'>;

export interface GudhiPersistentCohomologyModule {
  // Emscripten exception-handling helpers (-s EXPORT_EXCEPTION_HANDLING_HELPERS=1).
  // Optional so a wrapper can still load an older dist/ that lacks them.
  // getExceptionMessage returns [type name, what()]; what() is null for a
  // thrown value that is not a std::exception.
  getExceptionMessage?(exception: unknown): [string, string | null];
  decrementExceptionRefcount?(exception: unknown): void;

  // Complexes as typed arrays: { vertices: Int32Array, offsets: Uint32Array,
  // filtrations: Float64Array } plus extras. Weighted alpha: src/geom over
  // Geogram. Rips (points or matrix): the Rust core's flag builder.
  weightedAlphaComplexFlat(coords: ArrayLike<number>, maxSquaredRadius: number): any;
  // The same complex as an embind vector of { vertices, filtration } (kept for the bundled demos).
  computeWeightedAlphaComplex3D(coords: any, maxSquaredRadius?: number): any;
  ripsComplexFlat(points: ArrayLike<number>, dimension: number, maxEdgeLength: number, maxSimplexDimension: number): any;
  ripsComplexFromMatrixFlat(distanceMatrix: ArrayLike<number>, numPoints: number, maxEdgeLength: number, maxSimplexDimension: number): any;
  // Rips persistence (Rust core): flat [dimension, birth, death] * m
  ripsPersistenceFlat(points: ArrayLike<number>, dimension: number, maxDim: number, threshold: number, modulus: number): Float64Array;
  ripsPersistenceFromDistanceMatrixFlat(distanceMatrix: ArrayLike<number>, numPoints: number, maxDim: number, threshold: number, modulus: number): Float64Array;
  // Rips persistence with representatives (Rust core): kind 0 = cycles,
  // 1 = cocycles; bit d of dimsMask asks for dimension d.
  ripsRepresentativesFlat(points: ArrayLike<number>, dimension: number, maxDim: number, threshold: number, modulus: number, kind: number, dimsMask: number): RawRipsRepresentatives;
  ripsRepresentativesFromDistanceMatrixFlat(distanceMatrix: ArrayLike<number>, numPoints: number, maxDim: number, threshold: number, modulus: number, kind: number, dimsMask: number): RawRipsRepresentatives;

  // Čech Complex (src/geom; minimal-enclosing-ball filtration, not GUDHI's
  // Cech_complex header): typed arrays
  cechComplexFlat(points: ArrayLike<number>, dimension: number, maxRadius: number, maxSimplexDimension: number): any;
  // Delaunay–Čech Complex (src/geom; the Delaunay faces with the same radii;
  // points in dimension 1 to 3): typed arrays
  delaunayCechComplexFlat(points: ArrayLike<number>, dimension: number, maxRadius: number, maxSimplexDimension: number): any;

  // Ellipsoid complexes (src/geom). The Rips-type one is a FLAG complex
  // (arXiv:2408.11450); the Čech one is a TRUE NERVE (arXiv:2606.01548). Both
  // emit 2 * radius, the Rips-comparable scale, so their values are directly
  // comparable with each other and with Rips edge lengths — but NOT with
  // computeCechComplex above, which emits the radius itself.
  ellipsoidRipsComplexFlat(points: any, dimension: number, neighborhoodSize: number, axesRatio: number, maxSimplexDimension: number, maxFiltration: number): any;
  ellipsoidCechComplexFlat(points: any, dimension: number, neighborhoodSize: number, axesRatio: number, maxSimplexDimension: number, maxFiltration: number): any;
  computeEllipsoidGeometry(points: any, dimension: number, neighborhoodSize: number, axesRatio: number): any;

  // Wing Complex (src/geom; 2D flag / Rips-type, written from Weng–Zhao
  // 2026). normalsOrK is either [k] or a flat 2n normal array.
  wingComplexFlat(points2d: any, q: number, theta: number, normalsOrK: any, maxSimplexDimension: number, maxEps: number): any;
  // Flat 19 doubles per point: point, unit normal, normal provenance,
  // osculating radius, kNN scale, six unit-scale hexagon offsets. Same normal
  // resolution as computeWingComplex, so the drawing matches the barcode.
  computeWingGeometry(points2d: any, q: number, theta: number, normalsOrK: any): any;

  // Box filtration (src/geom; 2D/3D nerve by the Helly property of boxes,
  // written from Alvarado–Gupta–Krishnamoorthy 2024)
  boxFiltrationFlat(points: any, dimension: number, stepSize: number, alpha: number, maxSteps: number, maxSimplexDimension: number, includeBoxExtents: boolean): any;

  // Euclidean Witness Complex (weak witness variant only; src/geom
  // transcription of GUDHI 3.11.0's Witness_complex enumeration, not a call
  // into GUDHI's CGAL-dependent Euclidean_witness_complex). Flat result:
  // { vertices: Int32Array, offsets: Uint32Array, filtrations: Float64Array }.
  euclideanWitnessComplexFlat(points: ArrayLike<number>, dimension: number, numLandmarks: number, maxAlphaSquare: number, maxSimplexDimension: number): any;

  // Planar coupled alpha complex of a two-colour cloud (src/geom/coupled_alpha_2d.hpp,
  // written from Reani and Bobrowski). Flat result, squared-radius values.
  coupledAlphaComplex2DFlat(points: ArrayLike<number>, colors: ArrayLike<number>, maxSquaredRadius: number, maxSimplexDimension: number): any;

  // Persistence of an explicit complex (Rust core validation and order,
  // src/geom/twist_persistence.hpp reduction): flat pairs; Betti numbers as
  // Uint32Array; Betti curves as one Uint32Array of (top + 1) * grid values.
  persistenceFlat(vertices: Int32Array, offsets: Uint32Array, filtrations: Float64Array, coeffField: number): Float64Array;
  bettiNumbersFlat(vertices: Int32Array, offsets: Uint32Array, filtrations: Float64Array, value: number, coeffField: number): Uint32Array;
  bettiCurveFlat(vertices: Int32Array, offsets: Uint32Array, filtrations: Float64Array, grid: ArrayLike<number>, coeffField: number): Uint32Array;
  // Volume-optimal cycles (experimental, merge-tree / Alexander duality):
  // flat simplices in, one object of typed arrays out (all results):
  // VolumeOptimalCycles without `method`, plus ambientDim and count.
  volumeOptimalCycleFlat(vertices: ArrayLike<number>, offsets: ArrayLike<number>, filtrations: ArrayLike<number>, ambientDim: number, birth: number, death: number): any;
  volumeOptimalCyclesFlat(vertices: ArrayLike<number>, offsets: ArrayLike<number>, filtrations: ArrayLike<number>, ambientDim: number): any;
  filterByLifetime(pairs: any, minLifetime: number): any;
  getPersistencePairsByDimension(pairs: any, dimension: number): any;
  getEssentialPairs(pairs: any): any;

  // Diagram distances (Rust core, exact): diagrams as flat [birth, death] * n
  bottleneckDistanceFlat(diagram1: Float64Array, diagram2: Float64Array): number;
  wassersteinDistanceFlat(diagram1: Float64Array, diagram2: Float64Array, q: number): number;
  /** Exact reduction simplex identities; empty death_simplex for essential bars. */
  getPersistentPairs(simplices: any, coeffField: number): any;
  computeWassersteinDistanceGreedy(pairs1: any, pairs2: any, q?: number): number;
  computeWassersteinDistanceForDimensionGreedy(pairs1: any, pairs2: any, dimension: number, q?: number): number;

  // Persistence Representations
  computePersistenceLandscape(pairs: any, level: number, evaluationPoints: any): any;
  /** The landscape kernel (src/geom/landscape.hpp): pairs [birth, death] * n, finite, birth < death. */
  persistenceLandscapeFlat(tentPairs: Float64Array, level: number, points: ArrayLike<number>): Float64Array;
  computePersistenceImage(
    pairs: any,
    resolutionX: number,
    resolutionY: number,
    birthMin: number,
    birthMax: number,
    persMin: number,
    persMax: number,
    sigma?: number,
    weightPower?: number
  ): any;

  // Zigzag persistence (the FastZigzag conversion, src/geom/zigzag_fast.hpp).
  // The *FromFlat forms take the flat records [op_type, cell_id, dimension,
  // filtration, boundary_size, boundary...] (a number array or a
  // Float64Array) and return one Float64Array: [dimension, birth_index,
  // death_index] * m (death_index -1: alive after the last operation), or
  // [dimension, birth, death] * m with death Infinity for the filtered form.
  computeZigzagPersistence(operations: any): any;
  computeFilteredZigzagPersistence(operations: any): any;
  computeZigzagPersistenceFromFlat(operationsData: ArrayLike<number>): Float64Array;
  computeFilteredZigzagPersistenceFromFlat(operationsData: ArrayLike<number>): Float64Array;
  createInsertOperation(cellId: number, boundary: any, dimension: number, filtration?: number): any;
  createRemoveOperation(cellId: number, filtration?: number): any;

  // Cubical complex cells (Rust core, GUDHI's bitmap order):
  // { cells: Uint32Array, dimensions: Uint8Array, filtrations: Float64Array }
  cubicalComplexFlat(dimensions: number[], filtrationValues: ArrayLike<number>): any;
  // Cubical persistence: 2D/3D by the Rust core, other dimensions by GUDHI
  cubicalPersistenceFlat(dimensions: number[], values: ArrayLike<number>, coeffField: number): Float64Array;
  cubicalVertexPersistenceFlat(values: ArrayLike<number>, width: number, height: number): Float64Array;

  // Vector types (Emscripten bindings)
  VectorDouble: any;
  VectorInt: any;
  VectorUnsigned: any;
  VectorSimplexData: any;
  VectorPersistencePair: any;
  VectorZigzagOperation: any;
  VectorZigzagBar: any;
  VectorFilteredZigzagBar: any;
}

// Note: ModuleOptions is imported from types.js to avoid duplication

//=============================================================================
// UTILITY FUNCTIONS
//=============================================================================

/**
 * Calculate lifetime (persistence) of a feature
 */
export function lifetime(pair: PersistencePair): number {
  return pair.death === Infinity ? Infinity : (pair.death - pair.birth);
}

/**
 * Check if a persistence pair represents an essential (infinite) feature
 */
export function isEssential(pair: PersistencePair): boolean {
  return pair.death === Infinity;
}

/**
 * Filter persistence pairs by minimum lifetime
 */
export function filterPairsByLifetime(
  pairs: PersistencePair[],
  minLifetime: number
): PersistencePair[] {
  return pairs.filter(p => lifetime(p) >= minLifetime);
}

/**
 * Group persistence pairs by dimension
 */
export function groupPairsByDimension(
  pairs: PersistencePair[]
): Map<number, PersistencePair[]> {
  const grouped = new Map<number, PersistencePair[]>();

  for (const pair of pairs) {
    if (!grouped.has(pair.dimension)) {
      grouped.set(pair.dimension, []);
    }
    grouped.get(pair.dimension)!.push(pair);
  }

  return grouped;
}

/**
 * Extract essential (infinite-lifetime) features
 */
export function getEssentialFeatures(pairs: PersistencePair[]): PersistencePair[] {
  return pairs.filter(isEssential);
}

/**
 * Create a persistence diagram from pairs
 */
export function createPersistenceDiagram(pairs: PersistencePair[]): PersistenceDiagram {
  return {
    pairs,
    byDimension: groupPairsByDimension(pairs),
    essential: getEssentialFeatures(pairs)
  };
}
