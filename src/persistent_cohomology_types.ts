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

/** Numerical accuracy for Hera's auction distance, using L-infinity ground cost. */
export interface WassersteinOptions {
  /** Relative distance error bound in (0, 1]. Default 0.01. Zero does not request exact arithmetic. */
  relativeError?: number;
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
// ANALYSIS RESULTS
//=============================================================================

/** What every persistence entry point returns. */
export interface PersistenceResult {
  /** Every pair, in emission order. */
  pairs: PersistencePair[];
  /** Highest homology dimension present in `pairs`. */
  dimension: number;
  /** Number of pairs per homology dimension, keyed by dimension. */
  pairsByDimension: Record<number, number>;
  /** How many pairs have infinite lifetime. */
  essentialCount: number;
}

/** Betti numbers at one filtration value. */
export interface BettiNumbers {
  /** The filtration value the numbers were taken at. */
  filtration: number;
  /** `[β₀, β₁, β₂, ...]`, indexed by homology dimension. */
  betti: number[];
}


//=============================================================================
// RIPSER REPRESENTATIVE CYCLES
//=============================================================================

/**
 * One finite persistence pair together with a representative CYCLE — the
 * loop (H1), surface (H2), ... that the bar stands for, in simplices.
 *
 * Not a cocycle. A representative cocycle is what Ripser's cohomology
 * reduction produces natively and nearly for free, but it is a function on
 * simplices rather than a chain on the cloud, so there is nothing to draw.
 * These come from a second, homology-side reduction; see docs/RIPSER.md.
 *
 * Guaranteed of every representative returned here:
 *  - it is a cycle (its boundary vanishes over Z/modulus);
 *  - every simplex in it has diameter <= `birth` (to single precision), and
 *    at least one has diameter exactly `birth`;
 *  - it is not a boundary before `death`.
 *
 * NOT guaranteed: that it is the shortest such cycle. See docs/RIPSER.md on
 * what "tight" does and does not mean.
 */
export interface RipserRepresentativeCycle {
  /** Homology dimension: 1 = loop, 2 = void. */
  dimension: number;
  birth: number;
  death: number;
  /**
   * The simplices of the cycle, each given as `dimension + 1` vertex indices
   * into the input cloud, ascending. For `dimension` 1 these are the edges of
   * the loop.
   */
  simplices: number[][];
  /**
   * Field coefficient of each simplex, aligned with `simplices`, normalized
   * to (-modulus/2, modulus/2]. Always 1 when `modulus` is 2.
   */
  coefficients: number[];
  /** Unique sorted vertex indices touched by the cycle (Explorer highlight). */
  vertices: number[];
}

export interface RipserRepresentativesResult extends PersistenceResult {
  /**
   * One entry per finite pair whose dimension was requested. Essential
   * (infinite) bars never get one — upstream does not compute them.
   */
  representatives: RipserRepresentativeCycle[];
}

//=============================================================================
// VOLUME-OPTIMAL CYCLES (experimental)
//=============================================================================

/** Experimental inverse-PH result (Obayashi 2018 merge-tree path). */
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

export interface GudhiPersistentCohomologyModule {
  // Emscripten exception-handling helpers (-s EXPORT_EXCEPTION_HANDLING_HELPERS=1).
  // Optional so a wrapper can still load an older dist/ that lacks them.
  // getExceptionMessage returns [type name, what()]; what() is null for a
  // thrown value that is not a std::exception.
  getExceptionMessage?(exception: unknown): [string, string | null];
  decrementExceptionRefcount?(exception: unknown): void;

  // Weighted Alpha Complex (src/geom over Geogram; GUDHI's Alpha_complex
  // filtration algorithm reimplemented, not GUDHI's header)
  computeWeightedAlphaComplex3D(coords: any, maxSquaredRadius?: number): any;

  // Rips Complex (GUDHI native, with explicit manual fallback APIs)
  computeRipsComplex(points: any, dimension: number, maxEdgeLength: number, maxSimplexDimension?: number): any;
  computeRipsComplexFromDistanceMatrix(distanceMatrix: any, numPoints: number, maxEdgeLength: number, maxSimplexDimension?: number): any;
  computeRipsComplexManual(points: any, dimension: number, maxEdgeLength: number, maxSimplexDimension?: number): any;
  computeRipsComplexFromDistanceMatrixManual(distanceMatrix: any, numPoints: number, maxEdgeLength: number, maxSimplexDimension?: number): any;
  computeRipsPersistenceRipser(points: any, dimension: number, maxDim: number, threshold?: number, modulus?: number): any;
  computeRipsPersistenceRipserFromDistanceMatrix(distanceMatrix: any, numPoints: number, maxDim: number, threshold?: number, modulus?: number): any;
  computeRipsPersistenceRipserWithRepresentatives(points: any, dimension: number, maxDim: number, threshold: number, modulus: number, representativeDims: any): any;
  computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix(distanceMatrix: any, numPoints: number, maxDim: number, threshold: number, modulus: number, representativeDims: any): any;

  // Čech Complex (src/geom; minimal-enclosing-ball filtration, not GUDHI's
  // Cech_complex header)
  computeCechComplex(points: any, dimension: number, maxRadius: number, maxSimplexDimension?: number): any;

  // Ellipsoid complexes (src/geom). The Rips-type one is a FLAG complex
  // (arXiv:2408.11450); the Čech one is a TRUE NERVE (arXiv:2606.01548). Both
  // emit 2 * radius, the Rips-comparable scale, so their values are directly
  // comparable with each other and with Rips edge lengths — but NOT with
  // computeCechComplex above, which emits the radius itself.
  computeEllipsoidRipsComplex(points: any, dimension: number, neighborhoodSize: number, axesRatio: number, maxSimplexDimension?: number, maxFiltration?: number): any;
  computeEllipsoidCechComplex(points: any, dimension: number, neighborhoodSize: number, axesRatio: number, maxSimplexDimension?: number, maxFiltration?: number): any;
  computeEllipsoidGeometry(points: any, dimension: number, neighborhoodSize: number, axesRatio: number): any;

  // Wing Complex (src/geom; 2D flag / Rips-type, first public implementation
  // of Weng–Zhao 2026). normalsOrK is either [k] or a flat 2n normal array.
  computeWingComplex(points2d: any, q: number, theta: number, normalsOrK: any, maxSimplexDimension?: number, maxEps?: number): any;
  // Flat 19 doubles per point: point, unit normal, normal provenance,
  // osculating radius, kNN scale, six unit-scale hexagon offsets. Same normal
  // resolution as computeWingComplex, so the drawing matches the barcode.
  computeWingGeometry(points2d: any, q: number, theta: number, normalsOrK: any): any;

  // Box filtration (src/geom; 2D/3D nerve by the Helly property of boxes,
  // first public implementation of Alvarado–Gupta–Krishnamoorthy 2024)
  computeBoxFiltration(points: any, dimension: number, stepSize: number, alpha: number, maxSteps: number, maxSimplexDimension: number, includeBoxExtents: boolean): any;

  // Euclidean Witness Complex (weak witness variant only; src/geom
  // transcription of GUDHI 3.11.0's Witness_complex enumeration, not a call
  // into GUDHI's CGAL-dependent Euclidean_witness_complex)
  computeEuclideanWitnessComplex(points: any, dimension: number, numLandmarks: number, maxAlphaSquare: number, maxSimplexDimension?: number): any;

  // Persistent Cohomology (from GUDHI Persistent_cohomology)
  computePersistence(simplices: any, coeffField?: number): any;
  // Volume-optimal cycles (experimental, merge-tree / Alexander duality)
  computeVolumeOptimalCycle(simplices: any, ambientDim: number, birth: number, death: number): any;
  computeVolumeOptimalCyclesMergeTree(simplices: any, ambientDim: number): any;
  filterByLifetime(pairs: any, minLifetime: number): any;
  getPersistencePairsByDimension(pairs: any, dimension: number): any;
  getEssentialPairs(pairs: any): any;
  computeBettiNumbers(simplices: any, filtrationValue: number, coeffField?: number): any;

  // Bottleneck Distance (src/geom, exact; GUDHI's Bottleneck.h depends on
  // CGAL's Kd_tree and is not compiled in)
  computeBottleneckDistance(pairs1: any, pairs2: any, epsilon?: number): number;
  computeBottleneckDistanceForDimension(pairs1: any, pairs2: any, dimension: number, epsilon?: number): number;

  // Wasserstein Distance (Hera optimal transport, with explicit greedy fallbacks)
  computeWassersteinDistance(pairs1: any, pairs2: any, q?: number): number;
  computeWassersteinDistanceForDimension(pairs1: any, pairs2: any, dimension: number, q?: number): number;
  computeWassersteinDistanceWithTolerance(pairs1: any, pairs2: any, q: number, relativeError: number): number;
  computeWassersteinDistanceForDimensionWithTolerance(pairs1: any, pairs2: any, dimension: number, q: number, relativeError: number): number;
  /** Exact reduction simplex identities; empty death_simplex for essential bars. */
  getPersistentPairs(simplices: any, coeffField: number): any;
  computeWassersteinDistanceGreedy(pairs1: any, pairs2: any, q?: number): number;
  computeWassersteinDistanceForDimensionGreedy(pairs1: any, pairs2: any, dimension: number, q?: number): number;

  // Persistence Representations
  computeBettiCurve(simplices: any, filtrationValues: any, coeffField?: number): any;
  computePersistenceLandscape(pairs: any, level: number, evaluationPoints: any): any;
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

  // Zigzag Persistence (from GUDHI zigzag_persistence)
  computeZigzagPersistence(operations: any): any;
  computeFilteredZigzagPersistence(operations: any): any;
  computeZigzagPersistenceFromFlat(operationsData: any): any;
  computeFilteredZigzagPersistenceFromFlat(operationsData: any): any;
  computeZigzagPersistenceFastFromFlat(operationsData: any): any;
  computeFilteredZigzagPersistenceFastFromFlat(operationsData: any): any;
  createInsertOperation(cellId: number, boundary: any, dimension: number, filtration?: number): any;
  createRemoveOperation(cellId: number, filtration?: number): any;

  // Cubical Complex (from GUDHI Bitmap_cubical_complex)
  computeCubicalComplex(dimensions: any, filtrationValues: any): any;
  computeCubicalComplex2D(imageData: any, width: number, height: number): any;
  computeCubicalComplex3D(volumeData: any, width: number, height: number, depth: number): any;
  computeCubicalPersistence(dimensions: any, filtrationValues: any, coeffField?: number): any;
  computeCubicalPersistence2D(imageData: any, width: number, height: number, coeffField?: number): any;
  computeCubicalPersistenceFromVertices2D(imageData: ArrayLike<number>, width: number, height: number): any;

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
