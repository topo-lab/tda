/**
 * TypeScript wrapper for the tda-wasm persistent-cohomology WASM module.
 *
 * Mix of GUDHI-native paths (cubical, persistent cohomology, zigzag, Rips),
 * permissive `src/geom` reimplementations over the vendored Geogram Delaunay
 * PSM (weighted alpha, Čech, exact bottleneck, Euclidean weak witness, 2D
 * wing complex — flag / Rips-type, never a nerve), Hera
 * optimal-transport Wasserstein, and manual C++ fallbacks/representations.
 * Not a complete GUDHI port.
 *
 * The Rips complex (`computeRipsComplex*`) is GUDHI's `Rips_complex`; Rips
 * persistence (`computeRipsPersistence*`) and cubical persistence of 2D and 3D
 * grids run the Rust core (rust/tda-core), linked into the same WASM module.
 * Representative cycles on Rips come from the vendored Ripser. Explicit
 * `*Greedy` methods retain the former Wasserstein approximation.
 */

// @ts-ignore - WASM module generated at build time
import createModule from '../dist/persistent_cohomology.mjs';
import {
  GudhiPersistentCohomologyModule,
  PersistencePair,
  PersistenceResult,
  BettiNumbers,
  createPersistenceDiagram,
  PersistenceDiagram,
  VolumeOptimalCycleResult,
  RipserRepresentativeCycle,
  RipserRepresentativesResult
} from './persistent_cohomology_types.js';
import {
  ComplexHandle,
  FlatSimplices,
  HandleModule,
  LazyComplexResult,
  lazyComplexResult,
  persistenceResultFromFlat
} from './flat_abi.js';
import {
  Point3D,
  Simplex,
  AlphaComplexResult,
  KFoldCoverResult,
  BoxExtent,
  BoxFiltrationResult,
  CubicalComplexResult,
  EllipsoidAxesMode,
  EllipsoidGeometry,
  WingGeometry,
  WingNormalSource,
  ValidationError,
  ModuleOptions,
  pointsToCoordinates,
  validateCubicalInput,
  ZigzagOperation,
  ZigzagBar,
  FilteredZigzagBar,
  ZigzagPersistenceResult,
  FilteredZigzagPersistenceResult,
  operationsToFlat,
  validateZigzagOperations
} from './types.js';

/**
 * Module exports (functions and embind constructors) required by this wrapper.
 * Validated after the WASM module loads in initialize().
 */
const REQUIRED_MODULE_EXPORTS = [
  // Complex construction
  'computeWeightedAlphaComplex3D',
  'computeKFoldCoverComplex',
  'computeRipsComplex',
  'computeRipsComplexFromDistanceMatrix',
  'ripsPersistenceFlat',
  'ripsPersistenceFromDistanceMatrixFlat',
  'computeRipsPersistenceRipserWithRepresentatives',
  'computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix',
  'computeCechComplex',
  'computeDelaunayCechComplex',
  'computeEllipsoidRipsComplex',
  'computeEllipsoidCechComplex',
  'computeEllipsoidGeometry',
  'computeWingComplex',
  'computeWingGeometry',
  'computeBoxFiltration',
  'computeEuclideanWitnessComplex',
  'computeCubicalComplex',
  'computeCubicalComplex2D',
  'computeCubicalComplex3D',
  // Persistence
  'computePersistence',
  'computeBettiNumbers',
  'cubicalPersistenceFlat',
  'cubicalVertexPersistenceFlat',
  'computeVolumeOptimalCycle',
  'computeVolumeOptimalCyclesMergeTree',
  // Distances
  'bottleneckDistanceFlat',
  'wassersteinDistanceFlat',
  'computeWassersteinDistanceGreedy',
  'computeWassersteinDistanceForDimensionGreedy',
  // Representations
  'computeBettiCurve',
  'computePersistenceLandscape',
  'computePersistenceImage',
  // Zigzag persistence
  'computeZigzagPersistenceFromFlat',
  'computeFilteredZigzagPersistenceFromFlat',
  'computeZigzagPersistenceFastFromFlat',
  'computeFilteredZigzagPersistenceFastFromFlat',
  // Embind constructors
  'VectorDouble',
  'VectorInt',
  'VectorUnsigned',
  'VectorSimplexData',
  'VectorPersistencePair',
  'SimplexData',
  'VolumeOptimalCycleResult',
  'VectorVolumeOptimalCycleResult'
];

/**
 * Wing normal provenance codes, in the order `computeWingGeometry` emits them
 * (they are `tdageom::WingNormalSource` in src/geom/wing_complex.hpp).
 */
const WING_NORMAL_SOURCES: WingNormalSource[] = [
  'supplied',
  'osculating',
  'tangent',
  'isolated'
];

/**
 * Largest prime GUDHI's Field_Zp accepts: (p - 1) * p must fit an int
 * (Field_Zp::init throws above 46337).
 */
const MAX_GUDHI_COEFF_FIELD = 46337;
/** Ripser stores coefficients in a byte (require_prime_modulus: prime in [2, 251]). */
const MAX_RIPSER_MODULUS = 251;

function isPrime(n: number): boolean {
  if (n < 2) return false;
  for (let d = 2; d * d <= n; d++) if (n % d === 0) return false;
  return true;
}

/**
 * A coefficient field Z/pZ needs p prime. Checked here, before the call
 * crosses into WASM, because embind converts a JS number to `int` by
 * truncation: 2.9 would silently mean 2, and NaN would mean 0. The engines
 * enforce primality themselves, but only with a throw the caller has to decode.
 */
function validateCoefficientField(value: number, name: string, max: number): void {
  if (!Number.isInteger(value) || value < 2 || value > max || !isPrime(value)) {
    throw Object.assign(
      new Error(`${name} must be a prime integer in [2, ${max}] (the characteristic of the coefficient field), got ${value}`),
      { name: 'ValidationError' }
    ) as ValidationError;
  }
}

/**
 * NaN or an infinity in a coordinate array never describes a point. Left
 * alone it does not fail: a NaN point compares false against everything, so a
 * Rips/Čech/witness build quietly leaves it isolated and the weighted alpha
 * build can return a one-vertex complex or all-NaN filtrations. Reject it at
 * the boundary, naming the offending index. (Anything that is not array-like
 * is left for the method's own shape validation to describe.)
 */
function requireFiniteNumbers(values: ArrayLike<number>, name: string): void {
  if (!values || typeof values.length !== 'number') return;
  for (let i = 0; i < values.length; i++) {
    const v = values[i];
    if (typeof v !== 'number' || !Number.isFinite(v)) {
      throw Object.assign(
        new Error(`${name}[${i}] must be a finite number, got ${String(v)}`),
        { name: 'ValidationError' }
      ) as ValidationError;
    }
  }
}

/**
 * Distance matrices may legitimately hold Infinity ("no edge"), so only NaN
 * (and non-numbers) are rejected: a NaN distance orders against nothing and
 * silently drops the edge.
 */
function requireNoNaN(values: ArrayLike<number>, name: string): void {
  if (!values || typeof values.length !== 'number') return;
  for (let i = 0; i < values.length; i++) {
    const v = values[i];
    if (typeof v !== 'number' || Number.isNaN(v)) {
      throw Object.assign(
        new Error(`${name}[${i}] must be a number and not NaN, got ${String(v)}`),
        { name: 'ValidationError' }
      ) as ValidationError;
    }
  }
}

/** Weighted-alpha input: every x, y, z and weight must be a finite number. */
function requireFinitePoints(points: Point3D[]): void {
  if (!Array.isArray(points)) return;
  for (let i = 0; i < points.length; i++) {
    const p = points[i] as Partial<Record<keyof Point3D, unknown>> | undefined;
    for (const field of ['x', 'y', 'z', 'weight'] as const) {
      const v = p?.[field];
      if (typeof v !== 'number' || !Number.isFinite(v)) {
        const hint =
          field === 'weight'
            ? ' (every point needs a weight; pass weight: 0 for an unweighted alpha complex)'
            : '';
        throw Object.assign(
          new Error(`points[${i}].${field} must be a finite number, got ${String(v)}${hint}`),
          { name: 'ValidationError' }
        ) as ValidationError;
      }
    }
  }
}

/** Smallest and largest vertex id of the simplex tree (`int`). */
const MIN_VERTEX_ID = -2147483648;
const MAX_VERTEX_ID = 2147483647;

/**
 * A simplex list as the simplex tree takes it: every vertex an integer that
 * fits an `int` and is not -1 (GUDHI's null vertex, which the tree refuses
 * with an exception that carries no message), and no NaN value (the tree's
 * sort has no order for it). embind would truncate a fractional id.
 */
function validateSimplices(simplices: Simplex[]): void {
  for (let i = 0; i < simplices.length; i++) {
    const simplex = simplices[i] as Partial<Simplex> | undefined;
    const vertices = simplex?.vertices;
    if (!Array.isArray(vertices)) {
      throw validationError(`simplices[${i}].vertices must be an array of vertex ids`);
    }
    for (let j = 0; j < vertices.length; j++) {
      const v = vertices[j];
      if (!Number.isInteger(v) || (v as number) < MIN_VERTEX_ID || (v as number) > MAX_VERTEX_ID || v === -1) {
        throw validationError(
          `simplices[${i}].vertices[${j}] must be an integer in [${MIN_VERTEX_ID}, ${MAX_VERTEX_ID}] ` +
          `other than -1 (the simplex tree's null vertex), got ${String(v)}`
        );
      }
    }
    const value = simplex?.filtration;
    if (typeof value !== 'number' || Number.isNaN(value)) {
      throw validationError(`simplices[${i}].filtration must be a number and not NaN, got ${String(value)}`);
    }
  }
}

function validationError(message: string): ValidationError {
  return Object.assign(new Error(message), { name: 'ValidationError' }) as ValidationError;
}

/** A plain number array or a Float64Array (the inputs the typed-array paths take). */
function isNumberArray(values: unknown): values is number[] | Float64Array {
  return Array.isArray(values) || values instanceof Float64Array;
}

/** Largest `maxDim` of the Rips engine (rust/tda-core, rips::MAX_DIM). */
const MAX_RIPS_DIMENSION = 9;

/** maxDim, threshold and modulus of the Rips persistence methods. */
function validateRipsDegree(maxDim: number, threshold: number, modulus: number): void {
  if (!Number.isInteger(maxDim) || maxDim < 0) {
    throw validationError('maxDim must be a non-negative integer');
  }
  if (maxDim > MAX_RIPS_DIMENSION) {
    throw validationError(
      `maxDim must be an integer in [0, ${MAX_RIPS_DIMENSION}] (the limit of the Rips engine), got ${maxDim}`
    );
  }
  if (!(threshold >= 0)) {
    throw validationError('threshold must be non-negative or Infinity');
  }
  validateCoefficientField(modulus, 'modulus', MAX_GUDHI_COEFF_FIELD);
}

function validateWassersteinExponent(q: number): void {
  if (!(q >= 1)) {
    throw new Error(`Wasserstein exponent q must be at least 1, got ${q}`);
  }
}

/**
 * The (birth, death) points of a diagram as one flat Float64Array, after
 * checking every pair (whatever its dimension): a persistence pair needs
 * birth <= death, no NaN, a birth below +Infinity and a death above
 * -Infinity. With `dimension`, only that dimension's points are returned.
 */
function diagramPoints(pairs: PersistencePair[], name: string, dimension?: number): Float64Array {
  if (!Array.isArray(pairs)) {
    throw validationError(`${name} must be an array of persistence pairs`);
  }
  let count = 0;
  for (let i = 0; i < pairs.length; i++) {
    const pair = pairs[i];
    const birth = pair?.birth;
    const death = pair?.death;
    if (
      typeof birth !== 'number' || typeof death !== 'number' ||
      !(birth <= death) || birth === Infinity || death === -Infinity
    ) {
      throw validationError(
        `${name}[${i}] is not a persistence pair: birth ${String(birth)}, death ${String(death)} ` +
        '(need birth <= death, no NaN, birth < Infinity and death > -Infinity)'
      );
    }
    if (dimension === undefined || pair!.dimension === dimension) count++;
  }
  const out = new Float64Array(2 * count);
  let at = 0;
  for (const pair of pairs) {
    if (dimension !== undefined && pair.dimension !== dimension) continue;
    out[at++] = pair.birth;
    out[at++] = pair.death;
  }
  return out;
}

function validateRepresentationPairs(pairs: PersistencePair[]): void {
  for (const [index, pair] of pairs.entries()) {
    if (!Number.isInteger(pair.dimension) || pair.dimension < 0 ||
        !Number.isFinite(pair.birth) ||
        !(Number.isFinite(pair.death) || pair.death === Infinity) ||
        pair.death < pair.birth) {
      throw new Error(`Persistence pair ${index} must have a non-negative integer dimension, finite birth, and death >= birth (or Infinity)`);
    }
  }
}

/**
 * Shape the `{ pairs, representatives }` object the Ripser representative
 * entry points return. It is a plain JS value (built with emscripten::val),
 * so there is nothing to `delete()`.
 */
function shapeRipserRepresentatives(raw: any): RipserRepresentativesResult {
  const pairs: PersistencePair[] = (raw.pairs as any[]).map((pair) => ({
    dimension: pair.dimension,
    birth: pair.birth,
    death: pair.death
  }));

  const pairsByDimension: Record<number, number> = {};
  let essentialCount = 0;
  for (const pair of pairs) {
    pairsByDimension[pair.dimension] = (pairsByDimension[pair.dimension] || 0) + 1;
    if (pair.death === Infinity) essentialCount++;
  }
  const dimension = pairs.reduce((max, pair) => (pair.dimension > max ? pair.dimension : max), 0);

  const representatives: RipserRepresentativeCycle[] = (raw.representatives as any[]).map((rep) => {
    const simplices: number[][] = (rep.simplices as any[]).map((s: any[]) => s.slice());
    const seen = new Set<number>();
    for (const simplex of simplices) {
      for (const vertex of simplex) seen.add(vertex);
    }
    return {
      dimension: rep.dimension,
      birth: rep.birth,
      death: rep.death,
      simplices,
      coefficients: (rep.coefficients as any[]).slice(),
      vertices: Array.from(seen).sort((a, b) => a - b)
    };
  });

  return { pairs, dimension, pairsByDimension, essentialCount, representatives };
}


function validateRepresentativeDims(dims: number[] | undefined, maxDim: number): number[] {
  if (dims === undefined) {
    return Array.from({ length: maxDim + 1 }, (_unused, index) => index);
  }
  if (!Array.isArray(dims)) {
    throw Object.assign(new Error('representativeDims must be an array of integers'), { name: 'ValidationError' }) as ValidationError;
  }
  for (const dim of dims) {
    if (!Number.isInteger(dim) || dim < 0) {
      throw Object.assign(new Error('representativeDims entries must be non-negative integers'), { name: 'ValidationError' }) as ValidationError;
    }
  }
  return dims;
}


function readIntVector(vec: any): number[] {
  const out: number[] = [];
  for (let i = 0; i < vec.size(); i++) out.push(vec.get(i));
  return out;
}

function readVectorVectorInt(vec: any): number[][] {
  const out: number[][] = [];
  for (let i = 0; i < vec.size(); i++) {
    const inner = vec.get(i);
    try {
      out.push(readIntVector(inner));
    } finally {
      if (inner && typeof inner.delete === 'function') inner.delete();
    }
  }
  return out;
}

/**
 * Convert an embind VolumeOptimalCycleResult to a plain JS object.
 * @param own When true (default), call delete() on the embind object.
 */
function takeVolumeOptimalCycleResult(result: any, own: boolean = true): VolumeOptimalCycleResult {
  let cycleVerticesVec: any = null;
  let cycleSimplicesVec: any = null;
  let volumeSimplicesVec: any = null;
  try {
    cycleVerticesVec = result.cycle_vertices;
    cycleSimplicesVec = result.cycle_simplices;
    volumeSimplicesVec = result.volume_simplices;
    return {
      dimension: result.dimension,
      birth: result.birth,
      death: result.death,
      cycleVertices: readIntVector(cycleVerticesVec),
      cycleSimplices: readVectorVectorInt(cycleSimplicesVec),
      volumeSimplices: readVectorVectorInt(volumeSimplicesVec),
      found: !!result.found,
      method: String(result.method ?? ''),
    };
  } finally {
    if (cycleVerticesVec && typeof cycleVerticesVec.delete === 'function') {
      cycleVerticesVec.delete();
    }
    if (cycleSimplicesVec && typeof cycleSimplicesVec.delete === 'function') {
      cycleSimplicesVec.delete();
    }
    if (volumeSimplicesVec && typeof volumeSimplicesVec.delete === 'function') {
      volumeSimplicesVec.delete();
    }
    if (own && result && typeof result.delete === 'function') {
      result.delete();
    }
  }
}

/**
 * Main class for GUDHI Persistent Cohomology operations using WebAssembly
 */
export class GudhiPersistentCohomology {
  private module: GudhiPersistentCohomologyModule | null = null;
  private initialized = false;

  /**
   * Turn whatever a WASM call threw into a message a person can act on.
   *
   * The module is built with `-fwasm-exceptions`, so a C++ `throw` reaches JS
   * as a `WebAssembly.Exception` with no `.message`; formatting it the obvious
   * way gave "...computation failed: undefined" for every C++ failure. The
   * build exports `getExceptionMessage`, which recovers the `what()` string,
   * and the exception is freed with `decrementExceptionRefcount` once read
   * (JS is the only catcher, so nothing else will).
   */
  private describeError(error: unknown): string {
    if (error instanceof Error) return error.message;
    const mod = this.module;
    // `lib` has no WebAssembly typings (ES2022 only), hence the global lookup.
    const WasmException = (globalThis as { WebAssembly?: { Exception?: unknown } })
      .WebAssembly?.Exception;
    const isCppException =
      typeof WasmException === 'function' &&
      error instanceof (WasmException as new (...args: never[]) => object);
    if (isCppException && mod?.getExceptionMessage) {
      try {
        const [type, what] = mod.getExceptionMessage(error);
        return what ? what : `C++ exception of type ${type} with no message`;
      } catch {
        // fall through to the generic text below
      } finally {
        try {
          mod.decrementExceptionRefcount?.(error);
        } catch {
          // already freed or not ours: nothing more to do
        }
      }
    }
    if (isCppException) {
      return (
        'a C++ exception was thrown but this build of the module cannot read its message ' +
        '(rebuild dist/ with EXPORT_EXCEPTION_HANDLING_HELPERS)'
      );
    }
    return String(error);
  }

  /**
   * Initialize the GUDHI Persistent Cohomology WebAssembly module
   */
  async initialize(options: ModuleOptions = {}): Promise<void> {
    if (this.initialized) {
      throw new Error('GudhiPersistentCohomology is already initialized');
    }

    try {
      // Node.js ES6 module polyfill for Emscripten
      if (typeof process !== 'undefined' && process.versions && process.versions.node) {
        // Running in Node.js - provide require polyfill and load WASM binary
        const { createRequire } = await import('node:module');
        const { fileURLToPath } = await import('node:url');
        const { dirname, join } = await import('node:path');
        const { readFile } = await import('node:fs/promises');

        if (typeof (globalThis as any).require === 'undefined') {
          const __filename = fileURLToPath(import.meta.url);
          const __dirname = dirname(__filename);
          (globalThis as any).require = createRequire(import.meta.url);
          (globalThis as any).__filename = __filename;
          (globalThis as any).__dirname = __dirname;
        }

        // Load WASM binary directly for Node.js ES6 modules
        if (!options.wasmBinary) {
          const __dirname = dirname(fileURLToPath(import.meta.url));
          const wasmPath = join(__dirname, 'persistent_cohomology.wasm');
          options.wasmBinary = await readFile(wasmPath);
        }
      }

      const module = await createModule(options) as GudhiPersistentCohomologyModule;

      // Validate that the loaded module exposes everything this wrapper calls
      const missing = REQUIRED_MODULE_EXPORTS.filter(
        name => typeof (module as any)[name] !== 'function'
      );
      if (missing.length > 0) {
        throw new Error(`Loaded WASM module is missing expected exports: ${missing.join(', ')}`);
      }

      this.module = module;
      this.initialized = true;
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Failed to initialize GUDHI Comprehensive module: ${message}`);
    }
  }

  /**
   * Check if the module is initialized
   */
  isInitialized(): boolean {
    return this.initialized && this.module !== null;
  }

  /**
   * Build an Emscripten VectorSimplexData from simplices.
   *
   * SimplexData and VectorInt are embind class bindings, so the JS-side
   * temporaries own WASM heap memory. push_back/property assignment copy the
   * underlying C++ values, so each temporary must be deleted after use.
   * The caller is responsible for deleting the returned vector.
   */
  private buildVectorSimplexData(simplices: Simplex[]): any {
    const vectorSimplices = new (this.module as any).VectorSimplexData();

    try {
      for (const simplex of simplices) {
        const simplexData = new (this.module as any).SimplexData();

        try {
          const vertices = new (this.module as any).VectorInt();

          try {
            for (const v of simplex.vertices) {
              vertices.push_back(v);
            }
            simplexData.vertices = vertices;
          } finally {
            vertices.delete();
          }

          simplexData.filtration = simplex.filtration;
          vectorSimplices.push_back(simplexData);
        } finally {
          simplexData.delete();
        }
      }

      return vectorSimplices;
    } catch (error) {
      vectorSimplices.delete();
      throw error;
    }
  }

  /**
   * Convert an Emscripten VectorSimplexData into plain JS Simplex objects.
   *
   * SimplexData is an embind class binding, so vector.get(i) returns an owned
   * handle to a C++ copy, and reading its `vertices` property copies the
   * underlying std::vector<int> into another owned handle. Both must be
   * deleted after use or the WASM heap leaks (two C++ objects per simplex
   * per call). Does NOT delete the vector itself; the caller owns it.
   */
  private convertVectorSimplexData(simplicesVector: any): Simplex[] {
    const simplices: Simplex[] = [];
    const size = simplicesVector.size();
    for (let i = 0; i < size; i++) {
      const simplexData = simplicesVector.get(i);
      try {
        const verticesVector = simplexData.vertices;
        try {
          const vertices: number[] = [];
          const numVertices = verticesVector.size();
          for (let j = 0; j < numVertices; j++) {
            vertices.push(verticesVector.get(j));
          }
          simplices.push({
            vertices,
            filtration: simplexData.filtration
          });
        } finally {
          verticesVector.delete();
        }
      } finally {
        simplexData.delete();
      }
    }
    return simplices;
  }

  /**
   * Compute weighted alpha complex from 3D points with weights.
   *
   * Filtration values are SQUARED radii. Without a cutoff, near-degenerate
   * input can emit a long tail of astronomically large values right up to the
   * final tetrahedra that close the complex — genuine filtration values, but
   * usually far past anything a caller wants to display or persist over.
   *
   * @param points Weighted 3D points.
   * @param maxSquaredRadius Drop simplices born after this squared radius.
   *        Omit for no bound; a supplied value must be positive. The alpha
   *        filtration is monotone, so dropping simplices above the bound
   *        never requires dropping a simplex below it — the result is still
   *        a valid filtered complex, just truncated.
   */
  computeWeightedAlphaComplex(
    points: Point3D[],
    maxSquaredRadius?: number
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    const { coords, threshold } = this.alphaArgs(points, maxSquaredRadius);

    let vectorCoords: any = null;
    let simplicesVector: any = null;

    try {
      vectorCoords = new (this.module as any).VectorDouble();
      for (const coord of coords) {
        vectorCoords.push_back(coord);
      }

      simplicesVector = this.module.computeWeightedAlphaComplex3D(
        vectorCoords,
        threshold
      ) as any;

      const simplices = this.convertVectorSimplexData(simplicesVector);

      // Analyze results
      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Alpha complex computation failed: ${message}`);
    } finally {
      if (vectorCoords) vectorCoords.delete();
      if (simplicesVector) simplicesVector.delete();
    }
  }

  /**
   * Compute the k-fold cover (multicover) complex of a 3D point cloud: the
   * order-k Delaunay mosaic filtered by the squared radius function.
   *
   * This is the EXACT nerve of the k-fold cover — the sublevel sets are
   * homotopy equivalent to `{x : |B(x, r) ∩ X| >= k}` at every radius, and the
   * equivalence commutes with the inclusions (Edelsbrunner and Osang, "The
   * Multi-cover Persistence of Euclidean Balls", SoCG 2018, "Almost Nerve"
   * lemma). Persistence of this filtration IS multicover persistence; no
   * approximation label applies. `k = 1` reproduces the alpha complex.
   *
   * Filtration values are SQUARED radii, matching the alpha complex.
   *
   * Vertex ids index into `mosaicVertices`, not into `points`: a mosaic vertex
   * stands for a k-subset of the input.
   *
   * Unweighted points only. The level-by-level construction is proven for
   * unweighted points (Edelsbrunner and Osang, arXiv:2011.03617, Theorem 5)
   * and the proof does not carry over to weights, so weighted input is
   * rejected rather than silently accepted.
   *
   * The input must be genuinely 3-dimensional and must not repeat a point;
   * coplanar, collinear and coincident clouds throw. Exactly cospherical input
   * throws too, when it makes two order-k sites coincide: an integer grid or an
   * unjittered close packing does that from `k = 2` on. Perturb such input — the
   * FCC/HCP experiment this builder reproduces jitters its lattices for exactly
   * this reason. Determinism does not depend on that jitter: the mosaic is a
   * pure function of the input (the insertion order handed to the weighted
   * Delaunay is ours, not Geogram's randomized one).
   *
   * @param points Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...]
   * @param k Cover multiplicity, k >= 1 (needs at least k + 3 points)
   * @param maxSquaredRadius Drop simplices born after this squared radius. Omit
   *        for no bound; a supplied value must be positive. Cost grows quickly
   *        with k, so bounding this is the usual way to keep a browser call
   *        cheap.
   * @param maxSimplexDimension Cap the emitted dimension (default 3, the
   *        mosaic's own dimension)
   */
  computeKFoldCoverComplex(
    points: number[],
    k: number,
    maxSquaredRadius?: number,
    maxSimplexDimension: number = 3
  ): KFoldCoverResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    const threshold = this.kFoldArgs(points, k, maxSquaredRadius);

    let vectorPoints: any = null;
    let result: any = null;
    let mosaicVector: any = null;
    let simplicesVector: any = null;

    try {
      vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points) {
        vectorPoints.push_back(coord);
      }

      result = (this.module as any).computeKFoldCoverComplex(
        vectorPoints,
        k,
        threshold,
        maxSimplexDimension
      );

      simplicesVector = result.simplices;
      const simplices = this.convertVectorSimplexData(simplicesVector);

      mosaicVector = result.mosaicVertices;
      const mosaicVertices: number[][] = [];
      const mosaicCount = mosaicVector.size();
      for (let i = 0; i < mosaicCount; i++) {
        const subset = mosaicVector.get(i);
        try {
          const ids: number[] = [];
          const n = subset.size();
          for (let j = 0; j < n; j++) ids.push(subset.get(j));
          mosaicVertices.push(ids);
        } finally {
          subset.delete();
        }
      }

      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};
      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        mosaicVertices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts,
        diagnostics: {
          mosaicCells: result.numMosaicCells,
          octahedra: result.numOctahedra,
          topRhomboids: result.numTopRhomboids,
          clampedCells: result.numClampedCells,
          exactSignFallbacks: result.numExactSignFallbacks,
          intervalAnomalies: result.numIntervalAnomalies,
          usedExactFallback: result.usedExactFallback,
          squaredRadiusBound: result.squaredRadiusBound
        }
      };
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`k-fold cover complex computation failed: ${message}`);
    } finally {
      if (simplicesVector) simplicesVector.delete();
      if (mosaicVector) mosaicVector.delete();
      if (result) result.delete();
      if (vectorPoints) vectorPoints.delete();
    }
  }

  /**
   * Compute Rips complex from point cloud.
   *
   * Constructed by GUDHI `Rips_complex` in the WASM module.
   *
   * @param points Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...]
   * @param dimension Spatial dimension (2 for 2D, 3 for 3D, etc.)
   * @param maxEdgeLength Maximum distance for edges
   * @param maxSimplexDimension Maximum simplex dimension (default: 3)
   */
  computeRipsComplex(
    points: number[],
    dimension: number,
    maxEdgeLength: number,
    maxSimplexDimension: number = 3
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    this.ripsArgs(points, dimension, maxEdgeLength, maxSimplexDimension);

    let vectorPoints: any = null;
    let simplicesVector: any = null;

    try {
      vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points) {
        vectorPoints.push_back(coord);
      }

      simplicesVector = this.module.computeRipsComplex(
        vectorPoints,
        dimension,
        maxEdgeLength,
        maxSimplexDimension
      );

      const simplices = this.convertVectorSimplexData(simplicesVector);

      // Analyze results
      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Rips complex computation failed: ${message}`);
    } finally {
      if (vectorPoints) vectorPoints.delete();
      if (simplicesVector) simplicesVector.delete();
    }
  }

  /**
   * Compute Rips complex from pre-computed distance matrix.
   * Constructed by GUDHI `Rips_complex` in the WASM module.
   * @param distanceMatrix Flattened distance matrix [d(0,0), d(0,1), ..., d(n-1,n-1)]
   * @param numPoints Number of points
   * @param maxEdgeLength Maximum distance for edges
   * @param maxSimplexDimension Maximum simplex dimension (default: 3)
   */
  computeRipsComplexFromDistanceMatrix(
    distanceMatrix: number[],
    numPoints: number,
    maxEdgeLength: number,
    maxSimplexDimension: number = 3
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    requireNoNaN(distanceMatrix, 'distanceMatrix');

    if (distanceMatrix.length !== numPoints * numPoints) {
      throw new Error(
        `Distance matrix size (${distanceMatrix.length}) must equal numPoints^2 (${numPoints * numPoints})`
      );
    }

    if (numPoints < 2) {
      throw new Error(`Need at least 2 points, got ${numPoints}`);
    }

    if (maxEdgeLength <= 0) {
      throw new Error(`Max edge length must be positive, got ${maxEdgeLength}`);
    }

    if (maxSimplexDimension < 0) {
      throw new Error(`Max simplex dimension must be non-negative, got ${maxSimplexDimension}`);
    }

    let vectorDistances: any = null;
    let simplicesVector: any = null;

    try {
      vectorDistances = new (this.module as any).VectorDouble();
      for (const dist of distanceMatrix) {
        vectorDistances.push_back(dist);
      }

      simplicesVector = this.module.computeRipsComplexFromDistanceMatrix(
        vectorDistances,
        numPoints,
        maxEdgeLength,
        maxSimplexDimension
      );

      const simplices = this.convertVectorSimplexData(simplicesVector);

      // Analyze results
      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Rips complex from distance matrix computation failed: ${message}`);
    } finally {
      if (vectorDistances) vectorDistances.delete();
      if (simplicesVector) simplicesVector.delete();
    }
  }

  /**
   * Compute Čech complex from point cloud. Uses the minimal enclosing ball
   * (MEB) radius for filtration (exact geometry).
   *
   * This is the full Čech complex: every vertex set whose enclosing ball is
   * within `maxRadius`, up to `maxSimplexDimension`, which grows
   * combinatorially. For its persistence on points in dimension 1 to 3 use
   * `computeCechPipeline` (or `computeDelaunayCechComplex`): the same diagram
   * from the Delaunay–Čech complex, a far smaller one.
   * @param points Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...]
   * @param dimension Spatial dimension (2 for 2D, 3 for 3D, etc.)
   * @param maxRadius Maximum MEB radius threshold
   * @param maxSimplexDimension Maximum simplex dimension (default: 3)
   */
  computeCechComplex(
    points: number[],
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number = 3
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    this.cechArgs(points, dimension, maxRadius);

    let vectorPoints: any = null;
    let simplicesVector: any = null;

    try {
      vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points) {
        vectorPoints.push_back(coord);
      }

      simplicesVector = this.module.computeCechComplex(
        vectorPoints,
        dimension,
        maxRadius,
        maxSimplexDimension
      );

      const simplices = this.convertVectorSimplexData(simplicesVector);

      // Analyze results
      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Čech complex computation failed: ${message}`);
    } finally {
      if (vectorPoints) vectorPoints.delete();
      if (simplicesVector) simplicesVector.delete();
    }
  }

  /**
   * Compute the Delaunay–Čech complex of points in dimension 1, 2 or 3: every
   * face of the Delaunay triangulation, valued by the radius of the smallest
   * ball enclosing its vertices — for a simplex of both complexes, the radius
   * `computeCechComplex` gives it, bit for bit. Its persistence diagram is
   * the Čech complex's (Bauer and Edelsbrunner, Trans. AMS 2017), from a far
   * smaller complex; `computeCechPipeline` and `buildCechComplexHandle` use
   * it.
   *
   * Repeated points keep their first copy (the others are not vertices; in
   * the Čech complex they only add classes of length zero). The values are a
   * filtration (no face above a coface), so `maxRadius` leaves a closed
   * complex. Cospherical points are triangulated by Geogram's exact
   * predicates with symbolic perturbation and a fixed insertion order, so the
   * complex is a pure function of the input. See WASM_HONESTY.md, row
   * "Delaunay–Čech", for what is guaranteed on degenerate input.
   * @param points Flat coordinates [x0, y0, (z0,) x1, ...]
   * @param dimension Spatial dimension: 1, 2 or 3
   * @param maxRadius Largest enclosing-ball radius kept (a radius, not squared; `Infinity` keeps the whole triangulation)
   * @param maxSimplexDimension Largest simplex dimension kept (default: 3; the triangulation has none above `dimension`)
   */
  computeDelaunayCechComplex(
    points: number[] | Float64Array,
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number = 3
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    this.delaunayCechArgs(points, dimension, maxRadius, maxSimplexDimension);

    let vectorPoints: any = null;
    let simplicesVector: any = null;

    try {
      vectorPoints = new (this.module as any).VectorDouble();
      for (let i = 0; i < points.length; i++) {
        vectorPoints.push_back(points[i]);
      }

      simplicesVector = this.module.computeDelaunayCechComplex(
        vectorPoints,
        dimension,
        maxRadius,
        maxSimplexDimension
      );

      const simplices = this.convertVectorSimplexData(simplicesVector);
      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};
      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Delaunay–Čech complex computation failed: ${message}`);
    } finally {
      if (vectorPoints) vectorPoints.delete();
      if (simplicesVector) simplicesVector.delete();
    }
  }

  /**
   * Compute the Rips-type ellipsoid complex from a point cloud
   * (arXiv:2408.11450, Canova-Kališnik-Moser-Rieck-Žegarac).
   *
   * Each point gets an anisotropic ellipsoid from a local PCA frame, an edge
   * appears when two ellipsoids first touch, and higher simplices come from flag
   * expansion. This is a **flag complex**, which is what the paper builds and
   * says it builds (Def. 2.2) — it is not a nerve, and no nerve lemma applies to
   * it. The paper's §2.1 considers the Čech-like nerve variant and rejects it as
   * too expensive; that is a separate construction, not this one.
   *
   * Filtration values are twice the birth radius — the Rips-comparable scale, in
   * the same units as a Rips edge length — so `axesMode = 1` (isotropic
   * ellipsoids, i.e. balls) reproduces the Rips filtration exactly. This matches
   * the reference implementation's own radius-to-Rips conversion.
   *
   * @param points Flat array of coordinates [x0, y0, x1, y1, ...] (with z in 3D)
   * @param dimension Ambient dimension; 2 or 3 only (higher is out of scope)
   * @param neighborhoodSize k, the local PCA neighbourhood. Counts the point
   *        itself and is clamped to the number of points.
   * @param axesMode Tangent-to-normal semi-axis ratio q >= 1, or `'pca'` to take
   *        the semi-axes from the normalized local singular values
   * @param maxSimplexDimension Maximum simplex dimension (default: 2)
   * @param maxFiltration Optional cutoff on the filtration value, in the same
   *        Rips-comparable units as the output. Omit for no cutoff.
   */
  computeEllipsoidRipsComplex(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode,
    maxSimplexDimension: number = 2,
    maxFiltration?: number
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    const axesRatio = this.ellipsoidComplexArgs(
      points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration
    );

    let vectorPoints: any = null;
    let simplicesVector: any = null;

    try {
      vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points) {
        vectorPoints.push_back(coord);
      }

      simplicesVector = (this.module as any).computeEllipsoidRipsComplex(
        vectorPoints,
        dimension,
        neighborhoodSize,
        axesRatio,
        maxSimplexDimension,
        maxFiltration ?? 0
      );

      const simplices = this.convertVectorSimplexData(simplicesVector);

      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Ellipsoid complex computation failed: ${message}`);
    } finally {
      if (vectorPoints) vectorPoints.delete();
      if (simplicesVector) simplicesVector.delete();
    }
  }

  /**
   * Compute the ellipsoidal Čech complex — a **true nerve** — from a point
   * cloud (arXiv:2606.01548, Giunti-Hill-Ye).
   *
   * Same ellipsoids as `computeEllipsoidRipsComplex`: same local-PCA fitting,
   * same pairwise solver for the 1-skeleton, same filtration scale. The
   * difference is the membership rule. Here a simplex enters only when the
   * ellipsoids of **all** its vertices share a common point, computed as the
   * minimal intersection radius of that family; there a simplex enters as soon
   * as its vertices' ellipsoids intersect *pairwise*.
   *
   * This one may be called a nerve, and the argument is short. At every radius
   * the ellipsoids are convex, so every subfamily intersection is convex and
   * hence empty or contractible; a cover whose finite intersections are all
   * contractible is a good cover, and the nerve lemma applies to it. This
   * complex is by definition that nerve, and growing the radius induces the
   * inclusions, so its persistence is the persistence of the growing union of
   * ellipsoids. None of that holds for the flag complex, where pairwise
   * intersection does not imply a common point.
   *
   * Consequences you can check: the output is always a subcomplex of
   * `computeEllipsoidRipsComplex` on the same input, never the other way round,
   * and each shared simplex is born no earlier here. At `axesMode = 1` the
   * ellipsoids are balls and the result reproduces `computeCechComplex`.
   *
   * Filtration values are twice the birth radius — the Rips-comparable scale —
   * exactly as `computeEllipsoidRipsComplex` emits them, and `maxFiltration` is
   * in those same units. **Note** that `computeCechComplex` emits the radius
   * itself, so comparing against it means halving these values.
   *
   * Cost: every pair of ellipsoids eventually touches, so without
   * `maxFiltration` the pairwise graph is complete and every triple is a
   * candidate that reaches the solver. Pass a cutoff.
   *
   * @param points Flat array of coordinates [x0, y0, x1, y1, ...] (with z in 3D)
   * @param dimension Ambient dimension; 2 or 3 only (higher is out of scope)
   * @param neighborhoodSize k, the local PCA neighbourhood. Counts the point
   *        itself and is clamped to the number of points.
   * @param axesMode Tangent-to-normal semi-axis ratio q >= 1, or `'pca'` to take
   *        the semi-axes from the normalized local singular values
   * @param maxSimplexDimension Maximum simplex dimension (default: 2)
   * @param maxFiltration Optional cutoff on the filtration value, in the same
   *        Rips-comparable units as the output. Omit for no cutoff.
   */
  computeEllipsoidCechComplex(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode,
    maxSimplexDimension: number = 2,
    maxFiltration?: number
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    const axesRatio = this.ellipsoidComplexArgs(
      points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration
    );

    let vectorPoints: any = null;
    let simplicesVector: any = null;

    try {
      vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points) {
        vectorPoints.push_back(coord);
      }

      simplicesVector = (this.module as any).computeEllipsoidCechComplex(
        vectorPoints,
        dimension,
        neighborhoodSize,
        axesRatio,
        maxSimplexDimension,
        maxFiltration ?? 0
      );

      const simplices = this.convertVectorSimplexData(simplicesVector);

      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(
        `Ellipsoidal Čech complex computation failed: ${message}`
      );
    } finally {
      if (vectorPoints) vectorPoints.delete();
      if (simplicesVector) simplicesVector.delete();
    }
  }

  /**
   * Fitted ellipsoid geometry per input point, for renderers that want to draw
   * the ellipsoids rather than the complex.
   *
   * Uses the same fitting the complex uses, so the two are always consistent.
   * At filtration value `f` the ellipsoid at index `i` has semi-axes
   * `(f / 2) * semiAxes[a]` along `frame[a]`.
   *
   * @param points Flat array of coordinates [x0, y0, x1, y1, ...]
   * @param dimension Ambient dimension; 2 or 3 only
   * @param neighborhoodSize k, the local PCA neighbourhood (counts the point)
   * @param axesMode Tangent-to-normal ratio q >= 1, or `'pca'`
   */
  computeEllipsoidGeometry(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode
  ): EllipsoidGeometry[] {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    requireFiniteNumbers(points, 'points');

    const axesRatio = this.validateEllipsoidInput(
      points,
      dimension,
      neighborhoodSize,
      axesMode
    );

    let vectorPoints: any = null;
    let flatVector: any = null;

    try {
      vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points) {
        vectorPoints.push_back(coord);
      }

      flatVector = (this.module as any).computeEllipsoidGeometry(
        vectorPoints,
        dimension,
        neighborhoodSize,
        axesRatio
      );

      const stride = 2 * dimension + dimension * dimension;
      const count = flatVector.size() / stride;
      const out: EllipsoidGeometry[] = [];
      for (let i = 0; i < count; i++) {
        let at = i * stride;
        const center: number[] = [];
        for (let d = 0; d < dimension; d++) center.push(flatVector.get(at++));
        const frame: number[][] = [];
        for (let a = 0; a < dimension; a++) {
          const row: number[] = [];
          for (let d = 0; d < dimension; d++) row.push(flatVector.get(at++));
          frame.push(row);
        }
        const semiAxes: number[] = [];
        for (let d = 0; d < dimension; d++) semiAxes.push(flatVector.get(at++));
        out.push({ center, frame, semiAxes });
      }
      return out;
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Ellipsoid geometry computation failed: ${message}`);
    } finally {
      if (vectorPoints) vectorPoints.delete();
      if (flatVector) flatVector.delete();
    }
  }

  /**
   * Shared argument checks for the ellipsoid entry points. Returns the numeric
   * axes ratio the WASM layer expects, where a non-positive value selects the
   * singular-value mode.
   */
  private validateEllipsoidInput(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode
  ): number {
    if (dimension !== 2 && dimension !== 3) {
      throw new Error(
        `Ellipsoid complex supports dimension 2 and 3 only, got ${dimension}`
      );
    }

    if (points.length % dimension !== 0) {
      throw new Error(
        `Points array length (${points.length}) must be multiple of dimension (${dimension})`
      );
    }

    const numPoints = points.length / dimension;
    if (numPoints < 2) {
      throw new Error(
        `Need at least 2 points for the ellipsoid complex, got ${numPoints}`
      );
    }

    if (!Number.isInteger(neighborhoodSize) || neighborhoodSize < 2) {
      throw new Error(
        `Neighborhood size must be an integer >= 2, got ${neighborhoodSize}`
      );
    }

    if (axesMode === 'pca') return 0;

    if (typeof axesMode !== 'number' || !Number.isFinite(axesMode) || axesMode < 1) {
      throw new Error(
        `Axes mode must be a finite ratio >= 1 or 'pca', got ${String(axesMode)}`
      );
    }
    return axesMode;
  }

  /**
   * Compute the 2D curvature-adaptive wing complex (flag / Rips-type, not a
   * nerve). First public implementation of Weng–Zhao, AIMS Mathematics
   * 11(1):785–809, 2026, doi:10.3934/math.2026034.
   *
   * Pair births are analytic (homothety 2×2 solves); the 1-skeleton is
   * inserted into GUDHI's Simplex_tree and expanded to a flag complex.
   *
   * @param points2d Flat [x0, y0, x1, y1, ...] cloud (2D only)
   * @param q Spine half-length / wing-length in [0, 1]
   * @param theta Wing angle in (0, π/2]
   * @param normalsOrK Either a neighbourhood size k >= 2 (estimated
   *        osculating-circle normals) or a flat 2n array of unit normals
   *        (exact-sampling / fixture mode)
   * @param maxSimplexDimension Maximum simplex dimension (default: 3)
   * @param maxEps Omit edges with birth > maxEps (default: Infinity)
   */
  computeWingComplex(
    points2d: number[],
    q: number,
    theta: number,
    normalsOrK: number[] | number,
    maxSimplexDimension: number = 3,
    maxEps: number = Number.POSITIVE_INFINITY
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    const normalsFlat = this.wingComplexArgs(
      points2d, q, theta, normalsOrK, maxSimplexDimension, maxEps
    );

    let vectorPoints: any = null;
    let vectorNormals: any = null;
    let simplicesVector: any = null;

    try {
      vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points2d) {
        vectorPoints.push_back(coord);
      }
      vectorNormals = new (this.module as any).VectorDouble();
      for (const v of normalsFlat) {
        vectorNormals.push_back(v);
      }

      simplicesVector = this.module.computeWingComplex(
        vectorPoints,
        q,
        theta,
        vectorNormals,
        maxSimplexDimension,
        maxEps
      );

      const simplices = this.convertVectorSimplexData(simplicesVector);
      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};
      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Wing complex computation failed: ${message}`);
    } finally {
      if (vectorPoints) vectorPoints.delete();
      if (vectorNormals) vectorNormals.delete();
      if (simplicesVector) simplicesVector.delete();
    }
  }

  /**
   * The wings `computeWingComplex` builds, for renderers that want to draw them
   * rather than the complex.
   *
   * Uses the same normal resolution the complex uses — supplied normals come
   * back normalised, a scalar `k` comes back estimated by the builder's own
   * osculating-circle fit — so the drawing and the barcode can never disagree.
   * Feeding `result.map((w) => w.normal).flat()` back in as `normalsOrK`
   * rebuilds the identical complex; a renderer that re-estimates normals itself
   * would draw a different wing than the one whose birth was recorded.
   *
   * Pass the same `points2d`, `q` and `theta` you passed the builder: the
   * returned `outline` already carries them, so `(record, eps)` is enough to
   * draw the wing at scale `eps` with no further estimation.
   *
   * Estimated normals carry the documented failure modes — inflection flips α,
   * noise can reverse a wing, and `k` must sit between the noise and feature
   * scales. `normalSource`, `curvatureRadius` and `neighborhoodScale` are there
   * to make that visible; see {@link WingGeometry}.
   *
   * @param points2d Flat [x0, y0, x1, y1, ...] cloud (2D only)
   * @param q Spine half-length / wing-length in [0, 1]
   * @param theta Wing angle in (0, π/2]
   * @param normalsOrK Either a neighbourhood size k >= 2 (estimated
   *        osculating-circle normals) or a flat 2n array of unit normals
   *        (exact-sampling / fixture mode)
   */
  computeWingGeometry(
    points2d: number[],
    q: number,
    theta: number,
    normalsOrK: number[] | number
  ): WingGeometry[] {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    const normalsFlat = this.validateWingInput(points2d, q, theta, normalsOrK);

    let vectorPoints: any = null;
    let vectorNormals: any = null;
    let flatVector: any = null;

    try {
      vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points2d) {
        vectorPoints.push_back(coord);
      }
      vectorNormals = new (this.module as any).VectorDouble();
      for (const v of normalsFlat) {
        vectorNormals.push_back(v);
      }

      flatVector = (this.module as any).computeWingGeometry(
        vectorPoints,
        q,
        theta,
        vectorNormals
      );

      const stride = 19;
      const count = flatVector.size() / stride;
      const out: WingGeometry[] = [];
      for (let i = 0; i < count; i++) {
        let at = i * stride;
        const point = [flatVector.get(at++), flatVector.get(at++)];
        const normal = [flatVector.get(at++), flatVector.get(at++)];
        const sourceCode = flatVector.get(at++);
        const normalSource = WING_NORMAL_SOURCES[sourceCode];
        if (normalSource === undefined) {
          throw new Error(`unknown normal provenance code ${sourceCode}`);
        }
        const curvatureRadius = flatVector.get(at++);
        const neighborhoodScale = flatVector.get(at++);
        const outline: number[][] = [];
        for (let v = 0; v < 6; v++) {
          outline.push([flatVector.get(at++), flatVector.get(at++)]);
        }
        out.push({
          point,
          normal,
          normalSource,
          curvatureRadius,
          neighborhoodScale,
          outline
        });
      }
      return out;
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Wing geometry computation failed: ${message}`);
    } finally {
      if (vectorPoints) vectorPoints.delete();
      if (vectorNormals) vectorNormals.delete();
      if (flatVector) flatVector.delete();
    }
  }

  /**
   * Shared argument checks for the wing entry points, so the complex and the
   * geometry accept and reject exactly the same input. Returns the flat
   * `normalsOrK` the WASM layer expects (length 1 for k, length 2n for supplied
   * normals).
   */
  private validateWingInput(
    points2d: number[],
    q: number,
    theta: number,
    normalsOrK: number[] | number
  ): number[] {
    if (!Array.isArray(points2d) || points2d.length % 2 !== 0) {
      throw new Error(
        `Wing complex is 2D only: points2d length must be even, got ${points2d?.length}`
      );
    }
    if (!points2d.every((c) => typeof c === 'number' && Number.isFinite(c))) {
      throw new Error('All points2d coordinates must be finite numbers');
    }
    const numPoints = points2d.length / 2;
    if (numPoints < 2) {
      throw new Error(`Need at least 2 points for wing complex, got ${numPoints}`);
    }
    if (!(q >= 0 && q <= 1)) {
      throw new Error(`q must lie in [0, 1], got ${q}`);
    }
    if (!(theta > 0 && theta <= Math.PI / 2)) {
      throw new Error(`theta must lie in (0, pi/2], got ${theta}`);
    }

    const normalsFlat: number[] = typeof normalsOrK === 'number'
      ? [normalsOrK]
      : normalsOrK;
    if (normalsFlat.length !== 1 && normalsFlat.length !== points2d.length) {
      throw new Error(
        'normalsOrK must be a scalar k >= 2 or a flat 2n array of unit normals'
      );
    }
    return normalsFlat;
  }

  /**
   * Compute the box filtration of a 2D or 3D point cloud: a genuine NERVE.
   *
   * First public implementation of Alvarado, Gupta and Krishnamoorthy,
   * "Any Dimension Polynomial Time Algorithm for Multiparameter Persistent
   * Homology" / the box filtration, arXiv:2404.05859. The reference repository
   * the paper links is deleted, so this is written from the definitions.
   *
   * Every point starts as a degenerate box and grows, one step at a time,
   * inside the l∞ ball of radius `j * stepSize` around itself, following the
   * paper's growth rule: growth is worth taking when it covers other points
   * (each worth `alpha`) for less than it costs in added width (each unit
   * worth `1 - alpha`, normalised by the neighbourhood). Simplices are born
   * when their boxes first intersect.
   *
   * WHY THIS ONE IS A NERVE, not a Rips-type stand-in like the wing and
   * ellipsoid complexes: axis-aligned boxes have the Helly property axiswise,
   * so a subfamily that intersects pairwise already shares a point. The flag
   * complex of the box-intersection graph therefore IS the nerve of the boxes,
   * and the nerve theorem applies in full — sublevel sets are homotopy
   * equivalent to the union of the boxes, and the equivalence commutes with
   * the inclusions.
   *
   * QUANTIZATION — read this before interpreting a diagram. Boxes grow in
   * whole steps, so every birth and death is an exact multiple of `stepSize`:
   * bar endpoints are grid values, not measurements. `stepSize` is the
   * resolution you chose, so a bar of length `stepSize` is one step long and
   * means "appeared and vanished between two consecutive grid values", not
   * "noise". Halving `stepSize` doubles the resolution and the cost. Compare
   * diagrams only at equal `stepSize`; a bottleneck distance between diagrams
   * on different grids mostly measures the grids.
   *
   * Deterministic: same points, same `stepSize` and `alpha` give a
   * bit-identical result on every run and platform. The step logic is integer
   * and the intersection tests are exact interval comparisons in doubles, with
   * no epsilon and no tie-breaking by input order.
   *
   * Duplicate points are ACCEPTED and connect at filtration 0, unlike
   * `computeKFoldCoverComplex`, which rejects them — a duplicate breaks the
   * order-k mosaic, whereas here it is simply two boxes that always coincide.
   * Collinear and coincident clouds are fine for the same reason.
   *
   * @param points Flat array of coordinates, `dimension` per point
   * @param dimension 2 or 3
   * @param stepSize π > 0: the growth increment AND the filtration grid
   * @param alpha Growth aggressiveness in [0, 1]. 0 never grows, leaving the
   *        discrete complex; 1 grows every box to its whole neighbourhood,
   *        which makes this the l∞ Rips filtration sampled on the grid. The
   *        paper's experiments use values around 0.5.
   * @param maxSteps Stop after this many steps. Omit to run to the paper's m,
   *        the first step whose neighbourhood covers the whole cloud — past
   *        which every box contains every point and nothing changes.
   * @param maxSimplexDimension Cap the emitted simplex dimension (default 3)
   * @param includeBoxes Also return every box at every step, for rendering the
   *        growth. Costs `(numSteps + 1) * numPoints` box records, so it is
   *        off by default.
   */
  computeBoxFiltration(
    points: number[],
    dimension: number,
    stepSize: number,
    alpha: number,
    maxSteps?: number,
    maxSimplexDimension: number = 3,
    includeBoxes: boolean = false
  ): BoxFiltrationResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    this.boxArgs(points, dimension, stepSize, alpha, maxSteps, maxSimplexDimension);

    let vectorPoints: any = null;
    let result: any = null;
    let simplicesVector: any = null;
    let extentsVector: any = null;

    try {
      vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points) {
        vectorPoints.push_back(coord);
      }

      // Non-positive maxSteps is the C++ side's "use the paper's m" sentinel,
      // the same convention computeKFoldCoverComplex uses for its cutoff. A
      // caller's non-positive value was rejected above, so 0 means "omitted".
      result = (this.module as any).computeBoxFiltration(
        vectorPoints,
        dimension,
        stepSize,
        alpha,
        maxSteps !== undefined ? maxSteps : 0,
        maxSimplexDimension,
        includeBoxes
      );

      simplicesVector = result.simplices;
      const simplices = this.convertVectorSimplexData(simplicesVector);

      const numBoxes: number = result.numBoxes;
      const numSteps: number = result.numSteps;
      let boxes: BoxExtent[][] | undefined;
      if (includeBoxes) {
        extentsVector = result.boxExtents;
        boxes = [];
        let at = 0;
        for (let step = 0; step <= numSteps; step++) {
          const perStep: BoxExtent[] = [];
          for (let box = 0; box < numBoxes; box++) {
            const lower: number[] = [];
            const upper: number[] = [];
            for (let d = 0; d < dimension; d++) lower.push(extentsVector.get(at++));
            for (let d = 0; d < dimension; d++) upper.push(extentsVector.get(at++));
            perStep.push({ lower, upper });
          }
          boxes.push(perStep);
        }
      }

      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};
      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts,
        numSteps,
        stepSize: result.stepSize,
        alpha: result.alpha,
        maxBirthStep: result.maxBirthStep,
        numEdges: result.numEdges,
        ...(boxes !== undefined ? { boxes } : {}),
        diagnostics: {
          expansions: result.numExpansions,
          descentSteps: result.numDescentSteps,
          iterationCapHits: result.numIterationCapHits
        }
      };
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Box filtration computation failed: ${message}`);
    } finally {
      if (simplicesVector) simplicesVector.delete();
      if (extentsVector) extentsVector.delete();
      if (result) result.delete();
      if (vectorPoints) vectorPoints.delete();
    }
  }

  /**
   * Compute the Euclidean (weak) witness complex from a point cloud.
   * Landmarks are chosen from the points by deterministic farthest-point
   * sampling (not random); the same input always produces the same landmark
   * set and complex.
   *
   * Only the *weak* witness variant is implemented, matching GUDHI's
   * `Euclidean_witness_complex` semantics. The strong witness complex is not
   * wired up.
   *
   * Note: vertex ids in the returned simplices index into the internally
   * chosen landmark subset, in landmark-selection order -- not into the
   * original `points` array. When `numLandmarks === numPoints` every
   * point becomes a landmark, but the id-to-point mapping is still the
   * farthest-point selection order, not the input order.
   *
   * @param points Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...]
   * @param dimension Spatial dimension (2 for 2D, 3 for 3D, etc.)
   * @param numLandmarks Number of landmarks to sample via farthest-point sampling
   * @param maxAlphaSquare Maximum squared relaxation parameter (GUDHI's alpha^2)
   * @param maxSimplexDimension Maximum simplex dimension (default: 3)
   */
  computeEuclideanWitnessComplex(
    points: number[],
    dimension: number,
    numLandmarks: number,
    maxAlphaSquare: number,
    maxSimplexDimension: number = 3
  ): AlphaComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    requireFiniteNumbers(points, 'points');

    // Check dimension first (matches C++ validation order)
    if (dimension <= 0) {
      throw new Error(`Dimension must be positive, got ${dimension}`);
    }

    if (points.length % dimension !== 0) {
      throw new Error(`Points array length (${points.length}) must be multiple of dimension (${dimension})`);
    }

    const numPoints = points.length / dimension;
    if (numPoints < 1) {
      throw new Error(`Need at least 1 point for Euclidean witness complex, got ${numPoints}`);
    }

    if (numLandmarks < 1) {
      throw new Error(`numLandmarks must be at least 1, got ${numLandmarks}`);
    }

    if (maxAlphaSquare < 0) {
      throw new Error(`maxAlphaSquare must be non-negative, got ${maxAlphaSquare}`);
    }

    if (maxSimplexDimension < 0) {
      throw new Error(`maxSimplexDimension must be non-negative, got ${maxSimplexDimension}`);
    }

    let vectorPoints: any = null;
    let simplicesVector: any = null;

    try {
      vectorPoints = new (this.module as any).VectorDouble();
      for (const coord of points) {
        vectorPoints.push_back(coord);
      }

      simplicesVector = this.module.computeEuclideanWitnessComplex(
        vectorPoints,
        dimension,
        numLandmarks,
        maxAlphaSquare,
        maxSimplexDimension
      );

      const simplices = this.convertVectorSimplexData(simplicesVector);

      // Analyze results
      const vertexSet = new Set<number>();
      const dimensionCounts: Record<number, number> = {};

      simplices.forEach((simplex: Simplex) => {
        simplex.vertices.forEach((v: number) => vertexSet.add(v));
        const dim = simplex.vertices.length - 1;
        dimensionCounts[dim] = (dimensionCounts[dim] || 0) + 1;
      });

      return {
        simplices,
        vertices: vertexSet.size,
        dimension: Math.max(...Object.keys(dimensionCounts).map(Number), -1),
        dimensionCounts
      };

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Euclidean witness complex computation failed: ${message}`);
    } finally {
      if (vectorPoints) vectorPoints.delete();
      if (simplicesVector) simplicesVector.delete();
    }
  }

  /**
   * Persistent homology of a filtered simplicial complex given as a simplex
   * list.
   *
   * The list is read as GUDHI's `insert_simplex_and_subfaces` reads it: the
   * faces of every listed simplex are implied, a face enters at the smallest
   * value among the listed simplices that contain it (so a face listed above
   * a coface is lowered to it), vertex order within a simplex does not
   * matter, repeated vertices merge and empty simplices are ignored. The
   * simplices are then ordered as GUDHI orders them (value, then reverse
   * lexicographic order) and reduced by the twist reducer
   * (src/geom/twist_persistence.hpp) over Z/coeffField: the pairs GUDHI's
   * `Persistent_cohomology` returns for that complex, in its order (per
   * dimension: finite pairs by death simplex, then the essential classes),
   * zero-length pairs dropped. Vertex ids are integers that fit an `int`,
   * other than -1; values are numbers (Infinity allowed), not NaN.
   *
   * @param coeffField Prime coefficient field in [2, 46337] (default 2)
   */
  computePersistence(simplices: Simplex[], coeffField: number = 2): PersistenceResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    validateCoefficientField(coeffField, 'coeffField', MAX_GUDHI_COEFF_FIELD);

    if (simplices.length === 0) {
      throw new Error('Cannot compute persistence from empty complex');
    }
    validateSimplices(simplices);

    let vectorSimplices: any = null;
    let pairsVector: any = null;

    try {
      // Convert simplices to WASM format
      vectorSimplices = this.buildVectorSimplexData(simplices);

      // Compute persistence
      pairsVector = this.module.computePersistence(vectorSimplices, coeffField);

      // Convert to JavaScript array
      const pairs: PersistencePair[] = [];
      for (let i = 0; i < pairsVector.size(); i++) {
        const pair = pairsVector.get(i);
        pairs.push({
          dimension: pair.dimension,
          birth: pair.birth,
          death: pair.death
        });
      }

      // Analyze results
      const pairsByDimension: Record<number, number> = {};
      let essentialCount = 0;

      pairs.forEach(pair => {
        pairsByDimension[pair.dimension] = (pairsByDimension[pair.dimension] || 0) + 1;
        if (pair.death === Infinity) {
          essentialCount++;
        }
      });

      // reduce, not Math.max(...spread): spreading overflows the call stack
      // once diagrams reach ~100k+ pairs
      const dimension = pairs.reduce((max, p) => (p.dimension > max ? p.dimension : max), 0);

      return {
        pairs,
        dimension,
        pairsByDimension,
        essentialCount
      };

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Persistence computation failed: ${message}`);
    } finally {
      if (vectorSimplices) vectorSimplices.delete();
      if (pairsVector) pairsVector.delete();
    }
  }

  /**
   * Compute Betti numbers at a specific filtration value
   */
  computeBettiNumbers(simplices: Simplex[], filtrationValue: number, coeffField: number = 2): BettiNumbers {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    validateCoefficientField(coeffField, 'coeffField', MAX_GUDHI_COEFF_FIELD);
    requireNoNaN([filtrationValue], 'filtrationValue');
    validateSimplices(simplices);

    let vectorSimplices: any = null;
    let bettiVector: any = null;

    try {
      vectorSimplices = this.buildVectorSimplexData(simplices);

      bettiVector = this.module.computeBettiNumbers(vectorSimplices, filtrationValue, coeffField);

      const betti: number[] = [];
      for (let i = 0; i < bettiVector.size(); i++) {
        betti.push(bettiVector.get(i));
      }

      return {
        filtration: filtrationValue,
        betti
      };

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Betti numbers computation failed: ${message}`);
    } finally {
      if (vectorSimplices) vectorSimplices.delete();
      if (bettiVector) bettiVector.delete();
    }
  }

  /**
   * Bottleneck distance between two persistence diagrams: the smallest `r`
   * such that the points can be matched with every matched pair within `r`
   * in the L-infinity norm and every unmatched point within `r` of the
   * diagonal. Exact (one of the candidate values, found by augmenting paths
   * over a k-d tree), computed by the Rust core.
   *
   * Every pair of both diagrams takes part, whatever its dimension; use
   * `computeBottleneckDistanceForDimension` for one dimension. Essential pairs
   * (death `Infinity`) are matched only with each other, by sorted birth; if
   * their numbers differ the distance is `Infinity`. Pairs with death below
   * birth, NaN, a birth of `Infinity` or a death of `-Infinity` are refused.
   */
  computeBottleneckDistance(pairs1: PersistencePair[], pairs2: PersistencePair[]): number {
    const module = this.flatModule();
    const a = diagramPoints(pairs1, 'pairs1');
    const b = diagramPoints(pairs2, 'pairs2');
    return this.callFlat('Bottleneck distance computation failed', () => module.bottleneckDistanceFlat(a, b));
  }

  /**
   * Bottleneck distance between the pairs of one homology dimension of each
   * diagram (pairs of other dimensions are checked, then ignored). See
   * `computeBottleneckDistance`.
   */
  computeBottleneckDistanceForDimension(
    pairs1: PersistencePair[],
    pairs2: PersistencePair[],
    dimension: number
  ): number {
    const module = this.flatModule();
    const a = diagramPoints(pairs1, 'pairs1', dimension);
    const b = diagramPoints(pairs2, 'pairs2', dimension);
    return this.callFlat('Bottleneck distance computation failed', () => module.bottleneckDistanceFlat(a, b));
  }

  /**
   * q-Wasserstein distance between two persistence diagrams, exact: `W_q` is
   * the q-th root of the smallest total cost of a matching, where a matched
   * pair costs its L-infinity distance to the power q and an unmatched point
   * its L-infinity distance to the diagonal to the power q. Solved as a
   * transport problem with the diagonal as one extra node on each side, by
   * the network simplex of the Rust core; `q = Infinity` is the bottleneck
   * distance.
   *
   * Every pair of both diagrams takes part, whatever its dimension; use
   * `computeWassersteinDistanceForDimension` for one dimension. Essential
   * pairs are matched only with each other, in sorted order of birth (optimal
   * for q >= 1); if their numbers differ the distance is `Infinity`. The dense
   * transport problem has (n + 1)(m + 1) arcs for n and m finite points; above
   * 2^24 arcs (about n = m = 4095, 533 MiB) the call is refused with an
   * error, and the bottleneck distance or the greedy approximation remain.
   *
   * @param q Wasserstein exponent, at least 1 (default 2); `Infinity` for the bottleneck distance
   */
  computeWassersteinDistance(pairs1: PersistencePair[], pairs2: PersistencePair[], q: number = 2): number {
    const module = this.flatModule();
    validateWassersteinExponent(q);
    const a = diagramPoints(pairs1, 'pairs1');
    const b = diagramPoints(pairs2, 'pairs2');
    return this.callFlat('Wasserstein distance computation failed', () => module.wassersteinDistanceFlat(a, b, q));
  }

  /**
   * q-Wasserstein distance between the pairs of one homology dimension of
   * each diagram (pairs of other dimensions are checked, then ignored). See
   * `computeWassersteinDistance`.
   */
  computeWassersteinDistanceForDimension(
    pairs1: PersistencePair[],
    pairs2: PersistencePair[],
    dimension: number,
    q: number = 2
  ): number {
    const module = this.flatModule();
    validateWassersteinExponent(q);
    const a = diagramPoints(pairs1, 'pairs1', dimension);
    const b = diagramPoints(pairs2, 'pairs2', dimension);
    return this.callFlat('Wasserstein distance computation failed', () => module.wassersteinDistanceFlat(a, b, q));
  }

  /**
   * Compute the retained greedy q-Wasserstein approximation.
   * This is not optimal transport. For q = Infinity it delegates to exact
   * bottleneck distance.
   */
  computeWassersteinDistanceGreedy(
    pairs1: PersistencePair[],
    pairs2: PersistencePair[],
    q: number = 2
  ): number {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    validateWassersteinExponent(q);
    diagramPoints(pairs1, 'pairs1');
    diagramPoints(pairs2, 'pairs2');

    let vectorPairs1: any = null;
    let vectorPairs2: any = null;

    try {
      vectorPairs1 = new (this.module as any).VectorPersistencePair();
      vectorPairs2 = new (this.module as any).VectorPersistencePair();

      for (const pair of pairs1) {
        vectorPairs1.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      for (const pair of pairs2) {
        vectorPairs2.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      return this.module.computeWassersteinDistanceGreedy(vectorPairs1, vectorPairs2, q);
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Greedy Wasserstein distance computation failed: ${message}`);
    } finally {
      if (vectorPairs1) vectorPairs1.delete();
      if (vectorPairs2) vectorPairs2.delete();
    }
  }

  /**
   * Compute the retained greedy q-Wasserstein approximation after filtering
   * both diagrams to one homology dimension. This is not optimal transport.
   */
  computeWassersteinDistanceForDimensionGreedy(
    pairs1: PersistencePair[],
    pairs2: PersistencePair[],
    dimension: number,
    q: number = 2
  ): number {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    validateWassersteinExponent(q);
    diagramPoints(pairs1, 'pairs1');
    diagramPoints(pairs2, 'pairs2');

    let vectorPairs1: any = null;
    let vectorPairs2: any = null;

    try {
      vectorPairs1 = new (this.module as any).VectorPersistencePair();
      vectorPairs2 = new (this.module as any).VectorPersistencePair();

      for (const pair of pairs1) {
        vectorPairs1.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      for (const pair of pairs2) {
        vectorPairs2.push_back({ dimension: pair.dimension, birth: pair.birth, death: pair.death });
      }

      return this.module.computeWassersteinDistanceForDimensionGreedy(
        vectorPairs1,
        vectorPairs2,
        dimension,
        q
      );
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Greedy Wasserstein distance computation failed: ${message}`);
    } finally {
      if (vectorPairs1) vectorPairs1.delete();
      if (vectorPairs2) vectorPairs2.delete();
    }
  }

  /**
   * Vietoris–Rips persistence of a point cloud: the pairs of H_0 to H_maxDim,
   * computed by the Rust core inside this module, without building a simplex
   * tree.
   *
   * Simplices of diameter `<= threshold` are kept (GUDHI's `max_edge_length`).
   * Omit `threshold` (or pass `Infinity`) for the whole filtration: it is cut
   * at the enclosing radius, past which every Rips complex is a cone, so no
   * pair is lost. Distances are computed in double precision in GUDHI's order,
   * so the diagram is GUDHI's (`computeRipsComplex(points, dimension,
   * threshold, maxDim + 1)` + `computePersistence`) on dimensions 0 to
   * `maxDim`, value for value; the classes GUDHI's truncated complex reports
   * in dimension `maxDim + 1` (cycles that cannot die for want of higher
   * simplices) are not reported. Pairs are grouped by dimension, in the
   * engine's order within a dimension; essential classes have death
   * `Infinity`.
   *
   * @param points Row-major coordinates, `dimension` per point (a plain array
   *   or a Float64Array, which is read without a copy on the JS side).
   * @param dimension Coordinates per point.
   * @param maxDim Largest homology dimension, an integer in [0, 9].
   * @param threshold Diameter cutoff, `>= 0`, or `Infinity` (default).
   * @param modulus Prime coefficient field, in [2, 46337] (default 2).
   */
  computeRipsPersistence(
    points: number[] | Float64Array,
    dimension: number,
    maxDim: number,
    threshold: number = Number.POSITIVE_INFINITY,
    modulus: number = 2
  ): PersistenceResult & { readonly flatPairs: Float64Array } {
    const module = this.flatModule();
    requireFiniteNumbers(points, 'points');
    if (!isNumberArray(points) || points.length === 0) {
      throw validationError('points must be a non-empty number array');
    }
    if (!Number.isInteger(dimension) || dimension <= 0) {
      throw validationError('dimension must be a positive integer');
    }
    if (points.length % dimension !== 0) {
      throw validationError('points length must be a multiple of dimension');
    }
    validateRipsDegree(maxDim, threshold, modulus);
    return this.callFlat('Rips persistence failed', () =>
      persistenceResultFromFlat(module.ripsPersistenceFlat(points, dimension, maxDim, threshold, modulus))
    );
  }

  /**
   * Vietoris–Rips persistence of a dense row-major `numPoints x numPoints`
   * distance matrix, by the Rust core. Only the strict lower triangle is read
   * (as GUDHI's `Rips_complex` reads it); `Infinity` entries are absent
   * edges; distances must be non-negative. See `computeRipsPersistence` for
   * `maxDim`, `threshold`, `modulus` and the result.
   */
  computeRipsPersistenceFromDistanceMatrix(
    distanceMatrix: number[] | Float64Array,
    numPoints: number,
    maxDim: number,
    threshold: number = Number.POSITIVE_INFINITY,
    modulus: number = 2
  ): PersistenceResult & { readonly flatPairs: Float64Array } {
    const module = this.flatModule();
    requireNoNaN(distanceMatrix, 'distanceMatrix');
    if (!isNumberArray(distanceMatrix) || distanceMatrix.length === 0) {
      throw validationError('distanceMatrix must be a non-empty number array');
    }
    if (!Number.isInteger(numPoints) || numPoints < 1) {
      throw validationError('numPoints must be a positive integer');
    }
    if (distanceMatrix.length !== numPoints * numPoints) {
      throw validationError('distanceMatrix length must equal numPoints^2');
    }
    validateRipsDegree(maxDim, threshold, modulus);
    return this.callFlat('Rips persistence from distance matrix failed', () =>
      persistenceResultFromFlat(
        module.ripsPersistenceFromDistanceMatrixFlat(distanceMatrix, numPoints, maxDim, threshold, modulus)
      )
    );
  }

  /**
   * Vietoris-Rips persistence via Ripser, WITH a representative cycle for
   * every finite pair in `representativeDims`.
   *
   * A representative cycle is a loop (H1) / closed surface (H2) on the cloud
   * itself: the returned `simplices` are vertex indices, every simplex is
   * present at the bar's birth, and at least one has diameter exactly the
   * birth. That is the drawable object. It is NOT a representative cocycle —
   * the cocycle is what Ripser's cohomology reduction already has and is
   * nearly free, but it is a function on simplices with nothing to draw.
   * Cycles need a second, homology-side reduction, which is what this call
   * pays for; see docs/RIPSER.md for the measured overhead.
   *
   * Computed by the vendored Ripser (double filtration values), so the
   * returned `pairs` are `computeRipsPersistence`'s diagram, value for value
   * (the order within a dimension may differ). `threshold` as there;
   * `modulus` is a prime in [2, 251]. Essential (infinite) bars get no
   * representative.
   *
   * @param representativeDims Homology dimensions to produce cycles for.
   *   Defaults to every dimension 0..maxDim. Dimensions outside that range
   *   are ignored. Each requested dimension costs a second reduction, so ask
   *   only for the ones you will draw.
   */
  computeRipsPersistenceRipserWithRepresentatives(
    points: number[],
    dimension: number,
    maxDim: number,
    threshold: number = Number.POSITIVE_INFINITY,
    modulus: number = 2,
    representativeDims?: number[]
  ): RipserRepresentativesResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    requireFiniteNumbers(points, 'points');

    if (!Array.isArray(points) || points.length === 0) {
      throw Object.assign(new Error('points must be a non-empty number array'), { name: 'ValidationError' }) as ValidationError;
    }
    if (!Number.isInteger(dimension) || dimension <= 0) {
      throw Object.assign(new Error('dimension must be a positive integer'), { name: 'ValidationError' }) as ValidationError;
    }
    if (points.length % dimension !== 0) {
      throw Object.assign(new Error('points length must be a multiple of dimension'), { name: 'ValidationError' }) as ValidationError;
    }
    if (!Number.isInteger(maxDim) || maxDim < 0) {
      throw Object.assign(new Error('maxDim must be a non-negative integer'), { name: 'ValidationError' }) as ValidationError;
    }
    if (!(threshold >= 0)) {
      throw Object.assign(new Error('threshold must be non-negative or Infinity'), { name: 'ValidationError' }) as ValidationError;
    }
    validateCoefficientField(modulus, 'modulus', MAX_RIPSER_MODULUS);
    const dims = validateRepresentativeDims(representativeDims, maxDim);

    const pointsVector = new (this.module as any).VectorDouble();
    const dimsVector = new (this.module as any).VectorInt();
    try {
      for (const value of points) {
        pointsVector.push_back(value);
      }
      for (const value of dims) {
        dimsVector.push_back(value);
      }
      const raw = this.module.computeRipsPersistenceRipserWithRepresentatives(
        pointsVector,
        dimension,
        maxDim,
        threshold,
        modulus,
        dimsVector
      );
      return shapeRipserRepresentatives(raw);
    } catch (error: any) {
      throw new Error(`Ripser representative cycles failed: ${this.describeError(error)}`);
    } finally {
      pointsVector.delete();
      dimsVector.delete();
    }
  }

  /**
   * Ripser representative cycles from a dense row-major distance matrix.
   * See `computeRipsPersistenceRipserWithRepresentatives`.
   */
  computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix(
    distanceMatrix: number[],
    numPoints: number,
    maxDim: number,
    threshold: number = Number.POSITIVE_INFINITY,
    modulus: number = 2,
    representativeDims?: number[]
  ): RipserRepresentativesResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    requireNoNaN(distanceMatrix, 'distanceMatrix');

    if (!Array.isArray(distanceMatrix) || distanceMatrix.length === 0) {
      throw Object.assign(new Error('distanceMatrix must be a non-empty number array'), { name: 'ValidationError' }) as ValidationError;
    }
    if (!Number.isInteger(numPoints) || numPoints < 2) {
      throw Object.assign(new Error('numPoints must be an integer >= 2'), { name: 'ValidationError' }) as ValidationError;
    }
    if (distanceMatrix.length !== numPoints * numPoints) {
      throw Object.assign(new Error('distanceMatrix length must equal numPoints^2'), { name: 'ValidationError' }) as ValidationError;
    }
    if (!Number.isInteger(maxDim) || maxDim < 0) {
      throw Object.assign(new Error('maxDim must be a non-negative integer'), { name: 'ValidationError' }) as ValidationError;
    }
    if (!(threshold >= 0)) {
      throw Object.assign(new Error('threshold must be non-negative or Infinity'), { name: 'ValidationError' }) as ValidationError;
    }
    validateCoefficientField(modulus, 'modulus', MAX_RIPSER_MODULUS);
    const dims = validateRepresentativeDims(representativeDims, maxDim);

    const matrixVector = new (this.module as any).VectorDouble();
    const dimsVector = new (this.module as any).VectorInt();
    try {
      for (const value of distanceMatrix) {
        matrixVector.push_back(value);
      }
      for (const value of dims) {
        dimsVector.push_back(value);
      }
      const raw = this.module.computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix(
        matrixVector,
        numPoints,
        maxDim,
        threshold,
        modulus,
        dimsVector
      );
      return shapeRipserRepresentatives(raw);
    } catch (error: any) {
      throw new Error(
        `Ripser representative cycles from distance matrix failed: ${this.describeError(error)}`
      );
    } finally {
      matrixVector.delete();
      dimsVector.delete();
    }
  }


  /**
   * Compute Betti curve - Betti numbers as a function of filtration value
   *
   * @param simplices - Simplicial complex simplices
   * @param filtrationValues - Array of filtration values at which to compute Betti numbers
   * @param coeffField - Coefficient field (default: 2)
   * @returns Array of Betti number vectors, one per filtration value
   */
  computeBettiCurve(
    simplices: Simplex[],
    filtrationValues: number[],
    coeffField: number = 2
  ): number[][] {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    validateCoefficientField(coeffField, 'coeffField', MAX_GUDHI_COEFF_FIELD);
    requireNoNaN(filtrationValues, 'filtrationValues');

    if (simplices.length === 0) {
      throw new Error('Cannot compute Betti curve from empty simplicial complex');
    }

    if (filtrationValues.length === 0) {
      throw new Error('Must provide at least one filtration value');
    }
    validateSimplices(simplices);

    let vectorSimplices: any = null;
    let vectorFiltrationValues: any = null;

    try {
      // Convert simplices to WASM vector
      vectorSimplices = this.buildVectorSimplexData(simplices);

      // Convert filtration values to WASM vector
      vectorFiltrationValues = new (this.module as any).VectorDouble();
      for (const fv of filtrationValues) {
        vectorFiltrationValues.push_back(fv);
      }

      // Compute Betti curve (now returns JavaScript array directly)
      const result: number[][] = this.module.computeBettiCurve(
        vectorSimplices,
        vectorFiltrationValues,
        coeffField
      );

      return result;

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Betti curve computation failed: ${message}`);
    } finally {
      if (vectorSimplices) vectorSimplices.delete();
      if (vectorFiltrationValues) vectorFiltrationValues.delete();
    }
  }

  /**
   * Compute persistence landscape function values
   *
   * Persistence landscapes are functional representations of persistence diagrams.
   * The k-th landscape function is formed by taking the k-th largest value among
   * all "tent functions" at each point.
   *
   * @param pairs - Persistence pairs
   * @param level - Landscape level (1 = first/largest landscape, 2 = second, etc.)
   * @param evaluationPoints - Points at which to evaluate the landscape function
   * @returns Array of landscape function values at evaluation points
   */
  computePersistenceLandscape(
    pairs: PersistencePair[],
    level: number,
    evaluationPoints: number[]
  ): number[] {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    if (!Number.isSafeInteger(level) || level < 1 || level > 2147483647) {
      throw new Error(`Landscape level must be at least 1 (levels are 1-indexed; 1 is the first/largest landscape), got ${level}`);
    }
    requireFiniteNumbers(evaluationPoints, 'evaluationPoints');
    validateRepresentationPairs(pairs);

    if (evaluationPoints.length === 0) {
      throw new Error('Must provide at least one evaluation point');
    }

    let vectorPairs: any = null;
    let vectorEvalPoints: any = null;
    let resultVector: any = null;

    try {
      // Convert pairs to WASM vector
      vectorPairs = new (this.module as any).VectorPersistencePair();
      for (const pair of pairs) {
        vectorPairs.push_back({
          dimension: pair.dimension,
          birth: pair.birth,
          death: pair.death
        });
      }

      // Convert evaluation points to WASM vector
      vectorEvalPoints = new (this.module as any).VectorDouble();
      for (const x of evaluationPoints) {
        vectorEvalPoints.push_back(x);
      }

      // Compute landscape
      resultVector = this.module.computePersistenceLandscape(
        vectorPairs,
        level,
        vectorEvalPoints
      );

      // Convert result back to JavaScript
      const result: number[] = [];
      for (let i = 0; i < resultVector.size(); i++) {
        result.push(resultVector.get(i));
      }

      return result;

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Persistence landscape computation failed: ${message}`);
    } finally {
      if (vectorPairs) vectorPairs.delete();
      if (vectorEvalPoints) vectorEvalPoints.delete();
      if (resultVector) resultVector.delete();
    }
  }

  /**
   * Compute persistence image representation
   *
   * Converts a persistence diagram into a 2D image using Gaussian kernels.
   * This is useful for machine learning pipelines and visualization.
   *
   * The algorithm:
   * 1. Transforms (birth, death) → (birth, persistence) coordinates
   * 2. Creates a grid in (birth, persistence) space
   * 3. For each persistence pair, computes its weighted Gaussian contribution to each pixel
   * 4. Returns flattened image array (can be reshaped to 2D)
   *
   * @param pairs - Persistence pairs
   * @param resolution - Image resolution as [width, height] or single number for square
   * @param bounds - Grid bounds as {birthMin, birthMax, persMin, persMax} or 'auto'
   * @param sigma - Gaussian kernel bandwidth (default: 0.1)
   * @param weightPower - Weighting function exponent: w(p) = p^weightPower (default: 1.0)
   * @returns Object with {image: number[], width: number, height: number, bounds}
   */
  computePersistenceImage(
    pairs: PersistencePair[],
    resolution: number | [number, number],
    bounds: 'auto' | { birthMin: number; birthMax: number; persMin: number; persMax: number },
    sigma: number = 0.1,
    weightPower: number = 1.0
  ): { image: number[]; width: number; height: number; bounds: { birthMin: number; birthMax: number; persMin: number; persMax: number } } {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    if (pairs.length === 0) {
      throw new Error('Cannot compute persistence image from empty persistence pairs');
    }
    validateRepresentationPairs(pairs);

    // Parse resolution
    let resolutionX: number;
    let resolutionY: number;
    if (typeof resolution === 'number') {
      resolutionX = resolution;
      resolutionY = resolution;
    } else {
      [resolutionX, resolutionY] = resolution;
    }

    if (!Number.isSafeInteger(resolutionX) || !Number.isSafeInteger(resolutionY) ||
        resolutionX <= 0 || resolutionY <= 0 || resolutionX * resolutionY > 2147483647) {
      throw new Error('Resolution must be positive integers with at most 2147483647 pixels');
    }

    // Calculate bounds if 'auto'
    let birthMin: number;
    let birthMax: number;
    let persMin: number;
    let persMax: number;

    if (bounds === 'auto') {
      if (!pairs.some(pair => Number.isFinite(pair.death))) {
        throw new Error('Automatic image bounds require a finite persistence pair; supply explicit bounds for essential-only diagrams');
      }
      // Calculate bounds from data
      birthMin = Infinity;
      birthMax = -Infinity;
      persMin = 0; // Persistence is always non-negative
      persMax = -Infinity;

      for (const pair of pairs) {
        if (!isFinite(pair.death)) continue;

        const birth = pair.birth;
        const pers = pair.death - pair.birth;

        if (birth < birthMin) birthMin = birth;
        if (birth > birthMax) birthMax = birth;
        if (pers > persMax) persMax = pers;
      }

      // Add padding (10%)
      let birthRange = birthMax - birthMin;
      let persRange = persMax - persMin;

      // If range is too small, use a minimum range
      if (birthRange < 1e-10) {
        birthRange = 1.0; // minimum range
        const center = (birthMin + birthMax) / 2;
        birthMin = center - birthRange / 2;
        birthMax = center + birthRange / 2;
      } else {
        const birthPadding = birthRange * 0.1;
        birthMin -= birthPadding;
        birthMax += birthPadding;
      }

      if (persRange < 1e-10) {
        persMax = 1.0; // minimum max persistence
      } else {
        const persPadding = persRange * 0.1;
        persMax += persPadding;
      }
    } else {
      birthMin = bounds.birthMin;
      birthMax = bounds.birthMax;
      persMin = bounds.persMin;
      persMax = bounds.persMax;
    }

    if (![birthMin, birthMax, persMin, persMax].every(Number.isFinite) ||
        birthMax <= birthMin || persMax <= persMin) {
      throw new Error('Image bounds must be finite with birthMax > birthMin and persMax > persMin');
    }
    if (!Number.isFinite(sigma) || sigma <= 0) {
      throw new Error('Sigma must be positive and finite');
    }
    if (!Number.isFinite(weightPower)) {
      throw new Error('weightPower must be finite');
    }

    let vectorPairs: any = null;

    try {
      // Convert pairs to WASM vector
      vectorPairs = new (this.module as any).VectorPersistencePair();
      for (const pair of pairs) {
        vectorPairs.push_back({
          dimension: pair.dimension,
          birth: pair.birth,
          death: pair.death
        });
      }

      // Compute persistence image
      const imageFlat: number[] = this.module.computePersistenceImage(
        vectorPairs,
        resolutionX,
        resolutionY,
        birthMin,
        birthMax,
        persMin,
        persMax,
        sigma,
        weightPower
      );

      return {
        image: imageFlat,
        width: resolutionX,
        height: resolutionY,
        bounds: { birthMin, birthMax, persMin, persMax }
      };

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Persistence image computation failed: ${message}`);
    } finally {
      if (vectorPairs) vectorPairs.delete();
    }
  }

  // ===========================================================================
  // ZIGZAG PERSISTENCE
  // ===========================================================================

  /**
   * Compute zigzag persistence from a sequence of insert/remove operations
   *
   * Zigzag persistence extends standard persistent homology by allowing both
   * insertions AND removals of simplices. This enables tracking topological
   * features in time-varying data where the complex can both grow and shrink.
   *
   * @param operations - Array of ZigzagOperation objects describing the sequence
   * @returns ZigzagPersistenceResult with bars indexed by operation number
   *
   * @example
   * ```typescript
   * import { createInsertOp, createRemoveOp } from 'tda-wasm';
   *
   * const ops = [
   *   createInsertOp(0, [], 0),           // Insert vertex 0
   *   createInsertOp(1, [], 0),           // Insert vertex 1
   *   createInsertOp(2, [0, 1], 1),       // Insert edge (0,1)
   *   createRemoveOp(2),                  // Remove edge
   * ];
   *
   * const result = gudhi.computeZigzagPersistence(ops);
   * console.log(result.bars);  // [{dimension: 0, birth_index: 0, death_index: 2}, ...]
   * ```
   */
  computeZigzagPersistence(operations: ZigzagOperation[]): ZigzagPersistenceResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    validateZigzagOperations(operations);

    let vectorOps: any = null;

    try {
      // Convert operations to flat array format
      const flatOps = operationsToFlat(operations);

      // Create WASM vector
      vectorOps = new (this.module as any).VectorDouble();
      for (const val of flatOps) {
        vectorOps.push_back(val);
      }

      // Call WASM function
      const barsArray = this.module.computeZigzagPersistenceFromFlat(vectorOps);

      // Convert result to typed array
      const bars: ZigzagBar[] = [];
      for (let i = 0; i < barsArray.length; i++) {
        const bar = barsArray[i];
        bars.push({
          dimension: bar.dimension,
          birth_index: bar.birth,
          death_index: bar.death
        });
      }

      return {
        bars,
        numOperations: operations.length
      };

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Zigzag persistence computation failed: ${message}`);
    } finally {
      if (vectorOps) vectorOps.delete();
    }
  }

  /**
   * Compute filtered zigzag persistence from a sequence of operations
   *
   * Similar to computeZigzagPersistence but uses filtration values instead of
   * operation indices. Filtration values must be monotonous (always increasing
   * or always decreasing).
   *
   * @param operations - Array of ZigzagOperation objects with filtration values
   * @returns FilteredZigzagPersistenceResult with bars indexed by filtration value
   *
   * @example
   * ```typescript
   * import { createInsertOp, createRemoveOp } from 'tda-wasm';
   *
   * const ops = [
   *   createInsertOp(0, [], 0, 0.1),       // Insert vertex at t=0.1
   *   createInsertOp(1, [], 0, 0.2),       // Insert vertex at t=0.2
   *   createInsertOp(2, [0, 1], 1, 0.5),   // Insert edge at t=0.5
   *   createRemoveOp(2, 1.0),              // Remove edge at t=1.0
   * ];
   *
   * const result = gudhi.computeFilteredZigzagPersistence(ops);
   * console.log(result.bars);  // [{dimension: 0, birth_value: 0.1, death_value: 0.5}, ...]
   * ```
   */
  computeFilteredZigzagPersistence(operations: ZigzagOperation[]): FilteredZigzagPersistenceResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    validateZigzagOperations(operations);

    let vectorOps: any = null;

    try {
      // Convert operations to flat array format
      const flatOps = operationsToFlat(operations);

      // Create WASM vector
      vectorOps = new (this.module as any).VectorDouble();
      for (const val of flatOps) {
        vectorOps.push_back(val);
      }

      // Call WASM function
      const barsArray = this.module.computeFilteredZigzagPersistenceFromFlat(vectorOps);

      // Convert result to typed array
      const bars: FilteredZigzagBar[] = [];
      for (let i = 0; i < barsArray.length; i++) {
        const bar = barsArray[i];
        bars.push({
          dimension: bar.dimension,
          birth_value: bar.birth,
          death_value: bar.death
        });
      }

      return {
        bars,
        numOperations: operations.length
      };

    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Filtered zigzag persistence computation failed: ${message}`);
    } finally {
      if (vectorOps) vectorOps.delete();
    }
  }

  /**
   * Marshal zigzag operations and call one of the four flat zigzag bridges.
   * Shared by the shipped GUDHI path and the fast conversion path so the two
   * cannot drift apart in validation, marshalling or cleanup.
   */
  private callZigzagBridge(operations: ZigzagOperation[], entryPoint: string): any {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    validateZigzagOperations(operations);

    let vectorOps: any = null;
    try {
      const flatOps = operationsToFlat(operations);
      vectorOps = new (this.module as any).VectorDouble();
      for (const val of flatOps) {
        vectorOps.push_back(val);
      }
      return (this.module as any)[entryPoint](vectorOps);
    } finally {
      if (vectorOps) vectorOps.delete();
    }
  }

  /**
   * Compute zigzag persistence through the FastZigzag conversion.
   *
   * Same input contract and same output shape as
   * {@link computeZigzagPersistence}: bars are indexed by operation number and
   * `death_index < 0` marks an essential bar. A different algorithm produces
   * them. The zigzag is converted to a single ordinary filtration -- the cone
   * over a non-repetitive copy of it, in the sense of Dey and Hou, "Fast
   * Computation of Zigzag Persistence", ESA 2022 (arXiv:2204.11080) -- which
   * is then reduced over Z/2 and read back. See `src/geom/zigzag_fast.hpp` for
   * the conversion and the read-back rule, and `docs/ZIGZAG_BACKEND.md` for
   * the measurements.
   *
   * Z/2 only, like the shipped path. Representative cycles are not available
   * on this path.
   *
   * @param operations - Array of ZigzagOperation objects describing the sequence
   * @returns ZigzagPersistenceResult with bars indexed by operation number
   *
   * @example
   * ```typescript
   * const result = gudhi.computeZigzagPersistenceFast(ops);
   * console.log(result.bars);  // [{dimension: 0, birth_index: 0, death_index: 2}, ...]
   * ```
   */
  computeZigzagPersistenceFast(operations: ZigzagOperation[]): ZigzagPersistenceResult {
    try {
      const barsArray = this.callZigzagBridge(operations, 'computeZigzagPersistenceFastFromFlat');
      const bars: ZigzagBar[] = [];
      for (let i = 0; i < barsArray.length; i++) {
        const bar = barsArray[i];
        bars.push({
          dimension: bar.dimension,
          birth_index: bar.birth,
          death_index: bar.death
        });
      }
      return { bars, numOperations: operations.length };
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Zigzag persistence computation failed: ${message}`);
    }
  }

  /**
   * Filtered form of {@link computeZigzagPersistenceFast}.
   *
   * Same input contract and same output shape as
   * {@link computeFilteredZigzagPersistence}: endpoints are the filtration
   * values the caller supplied, copied through without arithmetic,
   * `Infinity` for an essential bar, and zero-length bars dropped.
   *
   * @param operations - Array of ZigzagOperation objects with filtration values
   * @returns FilteredZigzagPersistenceResult with bars indexed by filtration value
   */
  computeFilteredZigzagPersistenceFast(
    operations: ZigzagOperation[]
  ): FilteredZigzagPersistenceResult {
    try {
      const barsArray = this.callZigzagBridge(
        operations,
        'computeFilteredZigzagPersistenceFastFromFlat'
      );
      const bars: FilteredZigzagBar[] = [];
      for (let i = 0; i < barsArray.length; i++) {
        const bar = barsArray[i];
        bars.push({
          dimension: bar.dimension,
          birth_value: bar.birth,
          death_value: bar.death
        });
      }
      return { bars, numOperations: operations.length };
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Filtered zigzag persistence computation failed: ${message}`);
    }
  }

  // ===========================================================================
  // CUBICAL COMPLEX
  // ===========================================================================

  /**
   * Compute cubical complex from a multi-dimensional grid.
   *
   * `dimensions[0]` is the FASTEST-VARYING axis of `data`, so a row-major
   * image (x fastest) is `[width, height]` and a row-major volume is
   * `[width, height, depth]`. This is GUDHI's bitmap convention: see
   * gudhi/Bitmap_cubical_complex_base.h:564-576 (`set_up_containers` leaves
   * `multipliers[0] == 1`).
   *
   * @param dimensions - Grid extents, fastest-varying axis first (e.g.
   *                     [width, height] for a row-major 2D image)
   * @param data - Flat array of filtration values in row-major order
   * @returns CubicalComplexResult with cells and filtration values
   *
   * @example
   * ```typescript
   * // 3x3 grid
   * const result = gudhi.computeCubicalComplex([3, 3], [
   *   0, 1, 2,
   *   3, 4, 5,
   *   6, 7, 8
   * ]);
   * ```
   */
  computeCubicalComplex(dimensions: number[], data: number[]): CubicalComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    validateCubicalInput(dimensions, data);

    const vectorDims = new (this.module as any).VectorUnsigned();
    const vectorData = new (this.module as any).VectorDouble();

    try {
      for (const d of dimensions) {
        vectorDims.push_back(d);
      }
      for (const v of data) {
        vectorData.push_back(v);
      }

      const result = this.module.computeCubicalComplex(vectorDims, vectorData);

      const simplices = this.convertVectorSimplexData(result);

      result.delete();

      return {
        simplices,
        dimensions: [...dimensions],
        totalCells: simplices.length
      };
    } finally {
      vectorDims.delete();
      vectorData.delete();
    }
  }

  /**
   * Compute cubical complex from 2D image/grid data.
   * Convenience method for images, heatmaps, etc.
   *
   * @param imageData - Flat array of pixel/filtration values (row-major)
   * @param width - Image width (columns)
   * @param height - Image height (rows)
   * @returns CubicalComplexResult
   *
   * @example
   * ```typescript
   * // 4x4 grayscale image
   * const pixels = [0, 50, 100, 150, ...]; // 16 values
   * const result = gudhi.computeCubicalComplex2D(pixels, 4, 4);
   * ```
   */
  computeCubicalComplex2D(imageData: number[], width: number, height: number): CubicalComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    validateCubicalInput([width, height], imageData);

    const vectorData = new (this.module as any).VectorDouble();

    try {
      for (const v of imageData) {
        vectorData.push_back(v);
      }

      const result = this.module.computeCubicalComplex2D(vectorData, width, height);

      const simplices = this.convertVectorSimplexData(result);

      result.delete();

      return {
        simplices,
        // Bitmap axis order: fastest-varying first (see computeCubicalComplex).
        dimensions: [width, height],
        totalCells: simplices.length
      };
    } finally {
      vectorData.delete();
    }
  }

  /**
   * Compute cubical complex from 3D volume data.
   * Convenience method for medical imaging, voxel grids, etc.
   *
   * @param volumeData - Flat array of voxel values (row-major)
   * @param width - Volume width
   * @param height - Volume height
   * @param depth - Volume depth
   * @returns CubicalComplexResult
   */
  computeCubicalComplex3D(
    volumeData: number[],
    width: number,
    height: number,
    depth: number
  ): CubicalComplexResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    validateCubicalInput([width, height, depth], volumeData);

    const vectorData = new (this.module as any).VectorDouble();

    try {
      for (const v of volumeData) {
        vectorData.push_back(v);
      }

      const result = this.module.computeCubicalComplex3D(vectorData, width, height, depth);

      const simplices = this.convertVectorSimplexData(result);

      result.delete();

      return {
        simplices,
        // Bitmap axis order: fastest-varying first (see computeCubicalComplex).
        dimensions: [width, height, depth],
        totalCells: simplices.length
      };
    } finally {
      vectorData.delete();
    }
  }

  /**
   * Persistent homology of a grid, T-construction: each value sits on a
   * top-dimensional cell (pixel, voxel) and every lower cell enters at the
   * smallest value among its cofaces (GUDHI's `top_dimensional_cells`).
   *
   * `dimensions[0]` is the fastest-varying axis of `data`: [width, height] for
   * a row-major image, [width, height, depth] for a row-major volume. 2D and 3D
   * grids run the Rust core (union-find with Alexander duality; H1 of volumes
   * by a cohomology reduction over Z/coeffField); other dimensions run GUDHI's
   * bitmap complex. The diagram is GUDHI's in every case; within a dimension
   * the pairs are in the engine's order. In 2D the field does not change the
   * diagram.
   *
   * @param dimensions - Grid extents, fastest-varying axis first
   * @param data - Filtration values (row-major), a plain array or a Float64Array
   * @param coeffField - Prime coefficient field in [2, 46337] (default 2)
   *
   * @example
   * ```typescript
   * const result = gudhi.computeCubicalPersistence([5, 5], imagePixels);
   * console.log(result.pairs); // [{dimension: 0, birth: 0, death: Infinity}, ...]
   * ```
   */
  computeCubicalPersistence(
    dimensions: number[],
    data: number[] | Float64Array,
    coeffField: number = 2
  ): PersistenceResult & { readonly flatPairs: Float64Array } {
    const module = this.flatModule();
    validateCoefficientField(coeffField, 'coeffField', MAX_GUDHI_COEFF_FIELD);
    validateCubicalInput(dimensions, data);
    return this.callFlat('Cubical persistence failed', () =>
      persistenceResultFromFlat(module.cubicalPersistenceFlat(dimensions, data, coeffField))
    );
  }

  /**
   * Persistent homology of a 2D image, T-construction: `computeCubicalPersistence([width, height], imageData)`.
   *
   * `imageData` is row-major (x fastest). Each of the `width * height` values
   * is the filtration value of a pixel; lower cells enter at the minimum over
   * their cofaces. A 2D diagram does not depend on the coefficient field, so
   * there is none to choose. For values attached to grid vertices instead,
   * use `computeCubicalPersistenceFromVertices2D`.
   *
   * @param imageData - Pixel values (row-major), a plain array or a Float64Array
   * @param width - Image width (columns; the fastest-varying axis)
   * @param height - Image height (rows)
   */
  computeCubicalPersistence2D(
    imageData: number[] | Float64Array,
    width: number,
    height: number
  ): PersistenceResult & { readonly flatPairs: Float64Array } {
    const module = this.flatModule();
    validateCubicalInput([width, height], imageData);
    return this.callFlat('Cubical persistence failed', () =>
      persistenceResultFromFlat(module.cubicalPersistenceFlat([width, height], imageData, 2))
    );
  }

  /**
   * Persistent homology of a 2D vertex lower star (V-construction): each
   * value sits on a grid vertex and every cell enters at the largest value
   * among its vertices. Computed by the Rust core (union-find on the primal
   * grid for H0, on the planar dual for H1). Zero-length intervals are
   * omitted; the diagram does not depend on the coefficient field.
   *
   * @param vertexData Row-major vertex values, with `width * height` entries
   * @param width Number of grid vertices per row
   * @param height Number of grid vertices per column
   */
  computeCubicalPersistenceFromVertices2D(
    vertexData: number[] | Float64Array,
    width: number,
    height: number
  ): PersistenceResult & { readonly flatPairs: Float64Array } {
    const module = this.flatModule();
    validateCubicalInput([width, height], vertexData);
    return this.callFlat('Cubical persistence failed', () =>
      persistenceResultFromFlat(module.cubicalVertexPersistenceFlat(vertexData, width, height))
    );
  }


  /**
   * Experimental: volume-optimal cycle for one finite (ambientDim − 1)
   * persistence pair via the merge-tree / Alexander-duality path
   * (Obayashi 2018 §5, arXiv:1712.05103). Clean-room MIT implementation —
   * no HomCloud code.
   *
   * Meaningful for triangulations of convex domains in R^n (e.g. alpha
   * complexes). Does not implement the general-q L1 LP or stable volumes.
   * Infinite-death pairs have no volume-optimal cycle and throw.
   *
   * @param simplices Filtered simplices (vertices + filtration)
   * @param ambientDim Ambient dimension n (homology dimension is n − 1)
   * @param birth Target birth filtration value
   * @param death Target death filtration value (must be finite)
   */
  computeVolumeOptimalCycle(
    simplices: Simplex[],
    ambientDim: number,
    birth: number,
    death: number
  ): VolumeOptimalCycleResult {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    if (simplices.length === 0) {
      throw new Error('Cannot compute volume-optimal cycle from empty complex');
    }
    if (!Number.isInteger(ambientDim) || ambientDim < 1 || ambientDim > 2147483647) {
      throw new Error(`ambientDim must be a positive integer, got ${ambientDim}`);
    }
    if (!Number.isFinite(birth) || !Number.isFinite(death)) {
      throw new Error(
        'Volume-optimal cycles require finite birth and death (infinite-death pairs have no volume)'
      );
    }

    let vectorSimplices: any = null;
    let result: any = null;
    try {
      vectorSimplices = this.buildVectorSimplexData(simplices);
      result = this.module.computeVolumeOptimalCycle(
        vectorSimplices,
        ambientDim | 0,
        birth,
        death
      );
      return takeVolumeOptimalCycleResult(result);
    } catch (error) {
      if (result && typeof result.delete === 'function') {
        try { result.delete(); } catch (_) { /* ignore */ }
      }
      const message = this.describeError(error);
      throw new Error(`Volume-optimal cycle computation failed: ${message}`);
    } finally {
      if (vectorSimplices) vectorSimplices.delete();
    }
  }

  /**
   * Experimental: all finite (ambientDim − 1) volume-optimal cycles from the
   * merge-tree (Obayashi 2018 Algorithm 3). See computeVolumeOptimalCycle.
   */
  computeVolumeOptimalCyclesMergeTree(
    simplices: Simplex[],
    ambientDim: number
  ): VolumeOptimalCycleResult[] {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    if (!Number.isInteger(ambientDim) || ambientDim < 1 || ambientDim > 2147483647) {
      throw new Error(`ambientDim must be a positive integer, got ${ambientDim}`);
    }
    if (simplices.length === 0) {
      return [];
    }

    let vectorSimplices: any = null;
    let resultsVector: any = null;
    try {
      vectorSimplices = this.buildVectorSimplexData(simplices);
      resultsVector = this.module.computeVolumeOptimalCyclesMergeTree(
        vectorSimplices,
        ambientDim | 0
      );
      const out: VolumeOptimalCycleResult[] = [];
      for (let i = 0; i < resultsVector.size(); i++) {
        out.push(takeVolumeOptimalCycleResult(resultsVector.get(i), /*own=*/false));
      }
      return out;
    } catch (error) {
      const message = this.describeError(error);
      throw new Error(`Volume-optimal cycles (merge-tree) failed: ${message}`);
    } finally {
      if (vectorSimplices) vectorSimplices.delete();
      if (resultsVector) resultsVector.delete();
    }
  }

  // ── Argument checks shared by the legacy and flat entry points ──────────
  // Moved verbatim out of the legacy methods so both ABIs reject exactly the
  // same input with exactly the same messages, in the same order.

  private alphaArgs(
    points: Point3D[],
    maxSquaredRadius: number | undefined
  ): { coords: number[]; threshold: number } {
    if (maxSquaredRadius !== undefined && !(maxSquaredRadius > 0)) {
      throw new Error(
        `Max squared radius must be positive, got ${maxSquaredRadius}`
      );
    }

    requireFinitePoints(points);
    const coords = pointsToCoordinates(points);
    // A non-positive threshold is the C++ side's "no bound" sentinel, so an
    // omitted (or infinite) cutoff goes through as 0 — the same convention
    // computeKFoldCoverComplex and computeEllipsoidRipsComplex use. A
    // non-positive cutoff from the caller was rejected above, so 0 here can
    // only mean "omitted".
    const threshold =
      maxSquaredRadius !== undefined && Number.isFinite(maxSquaredRadius)
        ? maxSquaredRadius
        : 0;
    return { coords, threshold };
  }

  private kFoldArgs(
    points: ArrayLike<number>,
    k: number,
    maxSquaredRadius: number | undefined
  ): number {
    requireFiniteNumbers(points, 'points');

    if (!Number.isInteger(k) || k < 1) {
      throw new Error(`k must be a positive integer, got ${k}`);
    }
    if (points.length % 3 !== 0) {
      throw new Error(
        `Points array length (${points.length}) must be a multiple of 3 ` +
        `(x, y, z per point). The k-fold cover complex takes unweighted ` +
        `points; weighted multicover slices are not implemented.`
      );
    }
    const numPoints = points.length / 3;
    if (numPoints < k + 3) {
      throw new Error(
        `Need at least k + 3 points to build the order-k mosaic in 3D ` +
        `(k=${k}, n=${numPoints})`
      );
    }
    if (maxSquaredRadius !== undefined && !(maxSquaredRadius > 0)) {
      throw new Error(
        `Max squared radius must be positive, got ${maxSquaredRadius}`
      );
    }
    // A non-positive threshold is the C++ side's "no bound" sentinel, so an
    // omitted (or infinite) cutoff goes through as 0 — the same convention
    // computeEllipsoidRipsComplex uses. A non-positive cutoff from the caller
    // was rejected above, so 0 here can only mean "omitted".
    return maxSquaredRadius !== undefined && Number.isFinite(maxSquaredRadius)
      ? maxSquaredRadius
      : 0;
  }

  private ripsArgs(
    points: ArrayLike<number>,
    dimension: number,
    maxEdgeLength: number,
    maxSimplexDimension: number
  ): void {
    requireFiniteNumbers(points, 'points');

    if (dimension <= 0) {
      throw new Error(`Dimension must be positive, got ${dimension}`);
    }

    if (points.length % dimension !== 0) {
      throw new Error(`Points array length (${points.length}) must be multiple of dimension (${dimension})`);
    }

    if (maxEdgeLength <= 0) {
      throw new Error(`Max edge length must be positive, got ${maxEdgeLength}`);
    }

    if (maxSimplexDimension < 0) {
      throw new Error(`Max simplex dimension must be non-negative, got ${maxSimplexDimension}`);
    }
  }

  private cechArgs(points: ArrayLike<number>, dimension: number, maxRadius: number): void {
    requireFiniteNumbers(points, 'points');

    // Check dimension first (matches C++ validation order)
    if (dimension <= 0) {
      throw new Error(`Dimension must be positive, got ${dimension}`);
    }

    if (points.length % dimension !== 0) {
      throw new Error(`Points array length (${points.length}) must be multiple of dimension (${dimension})`);
    }

    const numPoints = points.length / dimension;
    if (numPoints < 2) {
      throw new Error(`Need at least 2 points for Čech complex, got ${numPoints}`);
    }

    if (!(maxRadius > 0)) {
      throw new Error(`Max radius must be positive, got ${maxRadius}`);
    }
  }

  private delaunayCechArgs(
    points: ArrayLike<number>,
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number
  ): void {
    requireFiniteNumbers(points, 'points');
    if (dimension <= 0) {
      throw new Error(`Dimension must be positive, got ${dimension}`);
    }
    if (!Number.isInteger(dimension) || dimension > 3) {
      throw new Error(
        `Delaunay–Čech complex needs points in dimension 1, 2 or 3, got ${dimension} ` +
        '(computeCechComplex takes any dimension)'
      );
    }
    if (points.length % dimension !== 0) {
      throw new Error(`Points array length (${points.length}) must be multiple of dimension (${dimension})`);
    }
    if (points.length === 0) {
      throw new Error('Need at least 1 point for Delaunay–Čech complex, got 0');
    }
    if (!(maxRadius > 0)) {
      throw new Error(`Max radius must be positive, got ${maxRadius}`);
    }
    if (!Number.isInteger(maxSimplexDimension) || maxSimplexDimension < 0) {
      throw new Error(`maxSimplexDimension must be a non-negative integer, got ${maxSimplexDimension}`);
    }
  }

  private ellipsoidComplexArgs(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode,
    maxSimplexDimension: number,
    maxFiltration: number | undefined
  ): number {
    requireFiniteNumbers(points, 'points');

    const axesRatio = this.validateEllipsoidInput(
      points,
      dimension,
      neighborhoodSize,
      axesMode
    );

    if (maxSimplexDimension < 0) {
      throw new Error(
        `Max simplex dimension must be non-negative, got ${maxSimplexDimension}`
      );
    }

    if (maxFiltration !== undefined && !(maxFiltration > 0)) {
      throw new Error(`Max filtration must be positive, got ${maxFiltration}`);
    }
    return axesRatio;
  }

  private wingComplexArgs(
    points2d: number[],
    q: number,
    theta: number,
    normalsOrK: number[] | number,
    maxSimplexDimension: number,
    maxEps: number
  ): number[] {
    const normalsFlat = this.validateWingInput(points2d, q, theta, normalsOrK);
    if (maxSimplexDimension < 0) {
      throw new Error(`maxSimplexDimension must be non-negative, got ${maxSimplexDimension}`);
    }
    if (!(maxEps > 0) && maxEps !== Number.POSITIVE_INFINITY) {
      throw new Error(`maxEps must be positive, got ${maxEps}`);
    }
    return normalsFlat;
  }

  private boxArgs(
    points: number[],
    dimension: number,
    stepSize: number,
    alpha: number,
    maxSteps: number | undefined,
    maxSimplexDimension: number
  ): void {
    if (dimension !== 2 && dimension !== 3) {
      throw new Error(
        `Box filtration supports dimension 2 and 3 only, got ${dimension}`
      );
    }
    if (!Array.isArray(points) || points.length % dimension !== 0) {
      throw new Error(
        `Points array length (${points?.length}) must be a multiple of ` +
        `dimension (${dimension})`
      );
    }
    if (!points.every((c) => typeof c === 'number' && Number.isFinite(c))) {
      throw new Error('All box filtration coordinates must be finite numbers');
    }
    if (!(stepSize > 0) || !Number.isFinite(stepSize)) {
      throw new Error(`Step size must be a positive finite number, got ${stepSize}`);
    }
    if (!(alpha >= 0 && alpha <= 1)) {
      throw new Error(`alpha must lie in [0, 1], got ${alpha}`);
    }
    if (maxSteps !== undefined && (!Number.isInteger(maxSteps) || maxSteps < 1)) {
      throw new Error(`maxSteps must be a positive integer, got ${maxSteps}`);
    }
    if (!Number.isInteger(maxSimplexDimension) || maxSimplexDimension < 0) {
      throw new Error(
        `maxSimplexDimension must be a non-negative integer, got ${maxSimplexDimension}`
      );
    }
  }

  // ── Flat typed-array ABI ─────────────────────────────────────────────────
  //
  // Three shapes per builder, all on the same C++ build*Tree as the legacy
  // method (same validation, same simplex order):
  //   compute*Flat     one call; simplices come back as typed arrays, wrapped
  //                    in the lazy object API (`.simplices` materializes on
  //                    first read; `.flat` holds the arrays).
  //   compute*Pipeline build + persistence in ONE wasm call on the builder's
  //                    own tree. The complex leaves wasm only with
  //                    { withSimplices: true }.
  //   build*Handle     the tree stays in wasm; persistence()/simplices() on
  //                    demand; dispose() frees it.

  private flatModule(): any {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    return this.module as any;
  }

  /** Run a flat call, mapping C++ errors to the legacy message prefixes. */
  private callFlat<T>(prefix: string, run: () => T): T {
    try {
      return run();
    } catch (error) {
      const message = this.describeError(error);
      if (message.startsWith(PERSISTENCE_STAGE_TAG)) {
        throw new Error(
          `Persistence computation failed: ${message.slice(PERSISTENCE_STAGE_TAG.length)}`
        );
      }
      throw new Error(`${prefix}: ${message}`);
    }
  }

  private runFlat<E extends object>(
    entry: FlatEntry,
    args: unknown[],
    shape: (raw: any) => E
  ): LazyComplexResult<E> {
    const module = this.flatModule();
    return this.callFlat(entry.prefix, () => {
      const raw = module[entry.flat](...args);
      return lazyComplexResult(flatOf(raw), shape(raw));
    });
  }

  private runPipeline<E extends object>(
    entry: FlatEntry,
    args: unknown[],
    shape: (raw: any) => E,
    coeffField: number,
    options: PipelineOptions
  ): PipelineFlatResult<E> {
    const module = this.flatModule();
    if (!isValidCoefficientField(coeffField, MAX_GUDHI_COEFF_FIELD)) {
      // Two-call order: the builder's own errors (C++ ones included) come
      // first, then the field check computePersistence would have made.
      this.runFlat(entry, args, shape);
      validateCoefficientField(coeffField, 'coeffField', MAX_GUDHI_COEFF_FIELD);
    }
    const withSimplices = options.withSimplices ?? false;
    const built = this.callFlat(entry.prefix, () => {
      const raw = module[entry.pipeline](...args, coeffField, withSimplices);
      const extras = shape(raw);
      const complex = withSimplices ? lazyComplexResult(flatOf(raw.simplices), extras) : null;
      return { raw, extras, complex };
    });
    // Unprefixed, exactly like the legacy computePersistence's own check.
    if (built.raw.empty) throw new Error('Cannot compute persistence from empty complex');
    const persistence = this.callFlat('Persistence computation failed', () =>
      persistenceResultFromFlat(built.raw.pairs)
    );
    return { complex: built.complex, extras: built.extras, persistence };
  }

  private runHandle<E extends object>(
    entry: FlatEntry,
    args: unknown[],
    shape: (raw: any) => E
  ): ComplexHandle<E> {
    const module = this.flatModule();
    return this.callFlat(entry.prefix, () => {
      const raw = module[entry.handle](...args);
      return new ComplexHandle<E>(
        module as HandleModule,
        { id: raw.id, numSimplices: raw.numSimplices, ...shape(raw) },
        {
          describe: (error) => this.describeError(error),
          validateCoeffField: (coeffField) =>
            validateCoefficientField(coeffField, 'coeffField', MAX_GUDHI_COEFF_FIELD)
        }
      );
    });
  }

  /** Same complex as `computeRipsComplex`, returned as typed arrays (`.flat`); `.simplices` is built on first read. */
  computeRipsComplexFlat(
    points: number[] | Float64Array,
    dimension: number,
    maxEdgeLength: number,
    maxSimplexDimension: number = 3
  ): LazyComplexResult {
    this.flatModule();
    this.ripsArgs(points, dimension, maxEdgeLength, maxSimplexDimension);
    return this.runFlat(FLAT_ENTRIES.rips, [points, dimension, maxEdgeLength, maxSimplexDimension], noExtras);
  }

  /** `computeRipsComplex` + `computePersistence` in one wasm call, on the builder's own simplex tree. The complex is copied out only with `{ withSimplices: true }`. */
  computeRipsPipeline(
    points: number[] | Float64Array,
    dimension: number,
    maxEdgeLength: number,
    maxSimplexDimension: number = 3,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineFlatResult {
    this.flatModule();
    this.ripsArgs(points, dimension, maxEdgeLength, maxSimplexDimension);
    return this.runPipeline(
      FLAT_ENTRIES.rips, [points, dimension, maxEdgeLength, maxSimplexDimension], noExtras,
      coeffField, options
    );
  }

  /** Build the `computeRipsComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done: the tree lives in the wasm heap, which the JS collector does not see. */
  buildRipsComplexHandle(
    points: number[] | Float64Array,
    dimension: number,
    maxEdgeLength: number,
    maxSimplexDimension: number = 3
  ): ComplexHandle {
    this.flatModule();
    this.ripsArgs(points, dimension, maxEdgeLength, maxSimplexDimension);
    return this.runHandle(FLAT_ENTRIES.rips, [points, dimension, maxEdgeLength, maxSimplexDimension], noExtras);
  }

  /** Same complex as `computeWeightedAlphaComplex`, returned as typed arrays (`.flat`); `.simplices` is built on first read. */
  computeWeightedAlphaComplexFlat(points: Point3D[], maxSquaredRadius?: number): LazyComplexResult {
    this.flatModule();
    const { coords, threshold } = this.alphaArgs(points, maxSquaredRadius);
    return this.runFlat(FLAT_ENTRIES.alpha, [coords, threshold], noExtras);
  }

  /** `computeWeightedAlphaComplex` + `computePersistence` in one wasm call, on the builder's own simplex tree. The complex is copied out only with `{ withSimplices: true }`. */
  computeWeightedAlphaPipeline(
    points: Point3D[],
    maxSquaredRadius?: number,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineFlatResult {
    this.flatModule();
    const { coords, threshold } = this.alphaArgs(points, maxSquaredRadius);
    return this.runPipeline(FLAT_ENTRIES.alpha, [coords, threshold], noExtras, coeffField, options);
  }

  /** Build the `computeWeightedAlphaComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done. */
  buildWeightedAlphaComplexHandle(points: Point3D[], maxSquaredRadius?: number): ComplexHandle {
    this.flatModule();
    const { coords, threshold } = this.alphaArgs(points, maxSquaredRadius);
    return this.runHandle(FLAT_ENTRIES.alpha, [coords, threshold], noExtras);
  }

  /** Same complex as `computeKFoldCoverComplex`, returned as typed arrays (`.flat`), with the same `mosaicVertices` and `diagnostics`; `.simplices` is built on first read. */
  computeKFoldCoverComplexFlat(
    points: number[] | Float64Array,
    k: number,
    maxSquaredRadius?: number,
    maxSimplexDimension: number = 3
  ): LazyComplexResult<KFoldExtras> {
    this.flatModule();
    const threshold = this.kFoldArgs(points, k, maxSquaredRadius);
    return this.runFlat(FLAT_ENTRIES.kfold, [points, k, threshold, maxSimplexDimension], kFoldExtras);
  }

  /** `computeKFoldCoverComplex` + `computePersistence` in one wasm call. `extras` carries `mosaicVertices` and `diagnostics` either way. */
  computeKFoldCoverPipeline(
    points: number[] | Float64Array,
    k: number,
    maxSquaredRadius?: number,
    maxSimplexDimension: number = 3,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineFlatResult<KFoldExtras> {
    this.flatModule();
    const threshold = this.kFoldArgs(points, k, maxSquaredRadius);
    return this.runPipeline(
      FLAT_ENTRIES.kfold, [points, k, threshold, maxSimplexDimension], kFoldExtras, coeffField, options
    );
  }

  /** Build the `computeKFoldCoverComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done. */
  buildKFoldCoverComplexHandle(
    points: number[] | Float64Array,
    k: number,
    maxSquaredRadius?: number,
    maxSimplexDimension: number = 3
  ): ComplexHandle<KFoldExtras> {
    this.flatModule();
    const threshold = this.kFoldArgs(points, k, maxSquaredRadius);
    return this.runHandle(FLAT_ENTRIES.kfold, [points, k, threshold, maxSimplexDimension], kFoldExtras);
  }

  /** Same complex as `computeCechComplex` (the full Čech complex), returned as typed arrays (`.flat`); `.simplices` is built on first read. */
  computeCechComplexFlat(
    points: number[] | Float64Array,
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number = 3
  ): LazyComplexResult {
    this.flatModule();
    this.cechArgs(points, dimension, maxRadius);
    return this.runFlat(FLAT_ENTRIES.cech, [points, dimension, maxRadius, maxSimplexDimension], noExtras);
  }

  /**
   * Persistence of the Čech complex in one wasm call. For points in dimension
   * 1 to 3 it is computed on the Delaunay–Čech complex, whose diagram is the
   * Čech diagram (`computeDelaunayCechPipeline`; `{ withSimplices: true }`
   * returns that complex); above dimension 3 on the full Čech complex
   * (`computeCechComplex` + `computePersistence`).
   *
   * In every dimension below `maxSimplexDimension` the pairs are those of
   * `computeCechComplex` + `computePersistence` as a multiset, value bits
   * included. In dimension `maxSimplexDimension` itself a truncated full Čech
   * complex has classes that only the truncation creates (cycles the missing
   * simplices would fill); the Delaunay–Čech complex has none once
   * `maxSimplexDimension` is at least the point dimension, where the Čech
   * diagram is empty. Since 2026-10-05; it was the persistence of the full
   * Čech complex before. See WASM_HONESTY.md, row "Delaunay–Čech".
   */
  computeCechPipeline(
    points: number[] | Float64Array,
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number = 3,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineFlatResult {
    this.flatModule();
    this.cechArgs(points, dimension, maxRadius);
    return this.runPipeline(
      FLAT_ENTRIES.cech, [points, dimension, maxRadius, maxSimplexDimension], noExtras, coeffField, options
    );
  }

  /** Build the complex `computeCechPipeline` computes on and keep it inside wasm: the Delaunay–Čech complex for points in dimension 1 to 3, the full Čech complex above. Call `dispose()` (or `using`) when done. */
  buildCechComplexHandle(
    points: number[] | Float64Array,
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number = 3
  ): ComplexHandle {
    this.flatModule();
    this.cechArgs(points, dimension, maxRadius);
    return this.runHandle(FLAT_ENTRIES.cech, [points, dimension, maxRadius, maxSimplexDimension], noExtras);
  }

  /** Same complex as `computeDelaunayCechComplex`, returned as typed arrays (`.flat`); `.simplices` is built on first read. */
  computeDelaunayCechComplexFlat(
    points: number[] | Float64Array,
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number = 3
  ): LazyComplexResult {
    this.flatModule();
    this.delaunayCechArgs(points, dimension, maxRadius, maxSimplexDimension);
    return this.runFlat(FLAT_ENTRIES.delaunayCech, [points, dimension, maxRadius, maxSimplexDimension], noExtras);
  }

  /** `computeDelaunayCechComplex` + `computePersistence` in one wasm call: the Čech diagram of points in dimension 1 to 3. The complex is copied out only with `{ withSimplices: true }`. */
  computeDelaunayCechPipeline(
    points: number[] | Float64Array,
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number = 3,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineFlatResult {
    this.flatModule();
    this.delaunayCechArgs(points, dimension, maxRadius, maxSimplexDimension);
    return this.runPipeline(
      FLAT_ENTRIES.delaunayCech, [points, dimension, maxRadius, maxSimplexDimension], noExtras,
      coeffField, options
    );
  }

  /** Build the `computeDelaunayCechComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done. */
  buildDelaunayCechComplexHandle(
    points: number[] | Float64Array,
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number = 3
  ): ComplexHandle {
    this.flatModule();
    this.delaunayCechArgs(points, dimension, maxRadius, maxSimplexDimension);
    return this.runHandle(FLAT_ENTRIES.delaunayCech, [points, dimension, maxRadius, maxSimplexDimension], noExtras);
  }

  /** Same complex as `computeEllipsoidRipsComplex`, returned as typed arrays (`.flat`); `.simplices` is built on first read. */
  computeEllipsoidRipsComplexFlat(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode,
    maxSimplexDimension: number = 2,
    maxFiltration?: number
  ): LazyComplexResult {
    this.flatModule();
    const axesRatio = this.ellipsoidComplexArgs(
      points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration
    );
    return this.runFlat(FLAT_ENTRIES.ellipsoidRips, [
      points, dimension, neighborhoodSize, axesRatio, maxSimplexDimension, maxFiltration ?? 0
    ], noExtras);
  }

  /** `computeEllipsoidRipsComplex` + `computePersistence` in one wasm call. The complex is copied out only with `{ withSimplices: true }`. */
  computeEllipsoidRipsPipeline(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode,
    maxSimplexDimension: number = 2,
    maxFiltration?: number,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineFlatResult {
    this.flatModule();
    const axesRatio = this.ellipsoidComplexArgs(
      points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration
    );
    return this.runPipeline(FLAT_ENTRIES.ellipsoidRips, [
      points, dimension, neighborhoodSize, axesRatio, maxSimplexDimension, maxFiltration ?? 0
    ], noExtras, coeffField, options);
  }

  /** Build the `computeEllipsoidRipsComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done. */
  buildEllipsoidRipsComplexHandle(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode,
    maxSimplexDimension: number = 2,
    maxFiltration?: number
  ): ComplexHandle {
    this.flatModule();
    const axesRatio = this.ellipsoidComplexArgs(
      points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration
    );
    return this.runHandle(FLAT_ENTRIES.ellipsoidRips, [
      points, dimension, neighborhoodSize, axesRatio, maxSimplexDimension, maxFiltration ?? 0
    ], noExtras);
  }

  /** Same complex as `computeEllipsoidCechComplex`, returned as typed arrays (`.flat`); `.simplices` is built on first read. */
  computeEllipsoidCechComplexFlat(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode,
    maxSimplexDimension: number = 2,
    maxFiltration?: number
  ): LazyComplexResult {
    this.flatModule();
    const axesRatio = this.ellipsoidComplexArgs(
      points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration
    );
    return this.runFlat(FLAT_ENTRIES.ellipsoidCech, [
      points, dimension, neighborhoodSize, axesRatio, maxSimplexDimension, maxFiltration ?? 0
    ], noExtras);
  }

  /** `computeEllipsoidCechComplex` + `computePersistence` in one wasm call. The complex is copied out only with `{ withSimplices: true }`. */
  computeEllipsoidCechPipeline(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode,
    maxSimplexDimension: number = 2,
    maxFiltration?: number,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineFlatResult {
    this.flatModule();
    const axesRatio = this.ellipsoidComplexArgs(
      points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration
    );
    return this.runPipeline(FLAT_ENTRIES.ellipsoidCech, [
      points, dimension, neighborhoodSize, axesRatio, maxSimplexDimension, maxFiltration ?? 0
    ], noExtras, coeffField, options);
  }

  /** Build the `computeEllipsoidCechComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done. */
  buildEllipsoidCechComplexHandle(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode,
    maxSimplexDimension: number = 2,
    maxFiltration?: number
  ): ComplexHandle {
    this.flatModule();
    const axesRatio = this.ellipsoidComplexArgs(
      points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration
    );
    return this.runHandle(FLAT_ENTRIES.ellipsoidCech, [
      points, dimension, neighborhoodSize, axesRatio, maxSimplexDimension, maxFiltration ?? 0
    ], noExtras);
  }

  /** Same complex as `computeWingComplex`, returned as typed arrays (`.flat`); `.simplices` is built on first read. */
  computeWingComplexFlat(
    points2d: number[],
    q: number,
    theta: number,
    normalsOrK: number[] | number,
    maxSimplexDimension: number = 3,
    maxEps: number = Number.POSITIVE_INFINITY
  ): LazyComplexResult {
    this.flatModule();
    const normalsFlat = this.wingComplexArgs(points2d, q, theta, normalsOrK, maxSimplexDimension, maxEps);
    return this.runFlat(FLAT_ENTRIES.wing, [points2d, q, theta, normalsFlat, maxSimplexDimension, maxEps], noExtras);
  }

  /** `computeWingComplex` + `computePersistence` in one wasm call. The complex is copied out only with `{ withSimplices: true }`. */
  computeWingPipeline(
    points2d: number[],
    q: number,
    theta: number,
    normalsOrK: number[] | number,
    maxSimplexDimension: number = 3,
    maxEps: number = Number.POSITIVE_INFINITY,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineFlatResult {
    this.flatModule();
    const normalsFlat = this.wingComplexArgs(points2d, q, theta, normalsOrK, maxSimplexDimension, maxEps);
    return this.runPipeline(
      FLAT_ENTRIES.wing, [points2d, q, theta, normalsFlat, maxSimplexDimension, maxEps], noExtras,
      coeffField, options
    );
  }

  /** Build the `computeWingComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done. */
  buildWingComplexHandle(
    points2d: number[],
    q: number,
    theta: number,
    normalsOrK: number[] | number,
    maxSimplexDimension: number = 3,
    maxEps: number = Number.POSITIVE_INFINITY
  ): ComplexHandle {
    this.flatModule();
    const normalsFlat = this.wingComplexArgs(points2d, q, theta, normalsOrK, maxSimplexDimension, maxEps);
    return this.runHandle(FLAT_ENTRIES.wing, [points2d, q, theta, normalsFlat, maxSimplexDimension, maxEps], noExtras);
  }

  /** Same complex as `computeBoxFiltration`, returned as typed arrays (`.flat`), with the same step, diagnostics and (opt-in) boxes; `.simplices` is built on first read. */
  computeBoxFiltrationFlat(
    points: number[],
    dimension: number,
    stepSize: number,
    alpha: number,
    maxSteps?: number,
    maxSimplexDimension: number = 3,
    includeBoxes: boolean = false
  ): LazyComplexResult<BoxExtras> {
    this.flatModule();
    this.boxArgs(points, dimension, stepSize, alpha, maxSteps, maxSimplexDimension);
    return this.runFlat(FLAT_ENTRIES.box, [
      points, dimension, stepSize, alpha, maxSteps !== undefined ? maxSteps : 0,
      maxSimplexDimension, includeBoxes
    ], boxExtras(dimension, includeBoxes));
  }

  /** `computeBoxFiltration` + `computePersistence` in one wasm call. `extras` carries the step, diagnostics and (opt-in) boxes either way. */
  computeBoxFiltrationPipeline(
    points: number[],
    dimension: number,
    stepSize: number,
    alpha: number,
    maxSteps?: number,
    maxSimplexDimension: number = 3,
    includeBoxes: boolean = false,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineFlatResult<BoxExtras> {
    this.flatModule();
    this.boxArgs(points, dimension, stepSize, alpha, maxSteps, maxSimplexDimension);
    return this.runPipeline(FLAT_ENTRIES.box, [
      points, dimension, stepSize, alpha, maxSteps !== undefined ? maxSteps : 0,
      maxSimplexDimension, includeBoxes
    ], boxExtras(dimension, includeBoxes), coeffField, options);
  }

  /** Build the `computeBoxFiltration` complex and keep it inside wasm. Call `dispose()` (or `using`) when done. */
  buildBoxFiltrationHandle(
    points: number[],
    dimension: number,
    stepSize: number,
    alpha: number,
    maxSteps?: number,
    maxSimplexDimension: number = 3,
    includeBoxes: boolean = false
  ): ComplexHandle<BoxExtras> {
    this.flatModule();
    this.boxArgs(points, dimension, stepSize, alpha, maxSteps, maxSimplexDimension);
    return this.runHandle(FLAT_ENTRIES.box, [
      points, dimension, stepSize, alpha, maxSteps !== undefined ? maxSteps : 0,
      maxSimplexDimension, includeBoxes
    ], boxExtras(dimension, includeBoxes));
  }

  /**
   * Persistence of a complex held as flat arrays (a `.flat` from any flat
   * result, or arrays you built). Same tree construction and same pairs as
   * computePersistence on the equivalent Simplex[].
   */
  computePersistenceFlat(
    complex: FlatSimplices | { readonly flat: FlatSimplices },
    coeffField: number = 2
  ): PersistenceResult & { readonly flatPairs: Float64Array } {
    const module = this.flatModule();
    validateCoefficientField(coeffField, 'coeffField', MAX_GUDHI_COEFF_FIELD);
    const flat: FlatSimplices = 'flat' in complex ? complex.flat : complex;
    if (flat.filtrations.length === 0) {
      throw new Error('Cannot compute persistence from empty complex');
    }
    for (let j = 0; j < flat.vertices.length; j++) {
      if (flat.vertices[j] === -1) {
        throw validationError(`complex.vertices[${j}] must not be -1 (the simplex tree's null vertex)`);
      }
    }
    for (let i = 0; i < flat.filtrations.length; i++) {
      if (Number.isNaN(flat.filtrations[i])) {
        throw validationError(`complex.filtrations[${i}] must be a number and not NaN, got NaN`);
      }
    }
    return this.callFlat('Persistence computation failed', () =>
      persistenceResultFromFlat(
        module.persistenceFlat(flat.vertices, flat.offsets, flat.filtrations, coeffField)
      )
    );
  }

  /** Number of complex handles currently holding a simplex tree in this module's wasm heap. For leak checks: it should return to 0 once every handle is disposed. */
  complexHandleCount(): number {
    return this.flatModule().complexHandleCount();
  }

  /**
   * Clean up resources
   */
  dispose(): void {
    this.module = null;
    this.initialized = false;
  }
}

// ── Flat ABI plumbing ──────────────────────────────────────────────────────

/** Must match flatabi::kPersistenceStage in persistent_cohomology.cpp. */
const PERSISTENCE_STAGE_TAG = '[persistence] ';

interface FlatEntry {
  flat: string;
  pipeline: string;
  handle: string;
  /** The legacy method's error prefix. */
  prefix: string;
}

const FLAT_ENTRIES = {
  rips: { flat: 'ripsComplexFlat', pipeline: 'ripsPipeline', handle: 'ripsHandle', prefix: 'Rips complex computation failed' },
  alpha: { flat: 'weightedAlphaComplexFlat', pipeline: 'weightedAlphaPipeline', handle: 'weightedAlphaHandle', prefix: 'Alpha complex computation failed' },
  kfold: { flat: 'kFoldCoverComplexFlat', pipeline: 'kFoldCoverPipeline', handle: 'kFoldCoverHandle', prefix: 'k-fold cover complex computation failed' },
  cech: { flat: 'cechComplexFlat', pipeline: 'cechPipeline', handle: 'cechHandle', prefix: 'Čech complex computation failed' },
  delaunayCech: { flat: 'delaunayCechComplexFlat', pipeline: 'delaunayCechPipeline', handle: 'delaunayCechHandle', prefix: 'Delaunay–Čech complex computation failed' },
  ellipsoidRips: { flat: 'ellipsoidRipsComplexFlat', pipeline: 'ellipsoidRipsPipeline', handle: 'ellipsoidRipsHandle', prefix: 'Ellipsoid complex computation failed' },
  ellipsoidCech: { flat: 'ellipsoidCechComplexFlat', pipeline: 'ellipsoidCechPipeline', handle: 'ellipsoidCechHandle', prefix: 'Ellipsoidal Čech complex computation failed' },
  wing: { flat: 'wingComplexFlat', pipeline: 'wingPipeline', handle: 'wingHandle', prefix: 'Wing complex computation failed' },
  box: { flat: 'boxFiltrationFlat', pipeline: 'boxFiltrationPipeline', handle: 'boxFiltrationHandle', prefix: 'Box filtration computation failed' }
} satisfies Record<string, FlatEntry>;

/** Options of the fused build + persistence calls. */
export interface PipelineOptions {
  /** Also copy the complex out (as typed arrays + lazy objects). Default false. */
  withSimplices?: boolean;
}

/** Result of a fused build + persistence call. */
export interface PipelineFlatResult<E extends object = object> {
  /** Present only with { withSimplices: true }. */
  complex: LazyComplexResult<E> | null;
  /** Builder extras (mosaic, boxes, diagnostics), always present. */
  extras: E;
  persistence: PersistenceResult & { readonly flatPairs: Float64Array };
}

/** k-fold extras, in the legacy KFoldCoverResult shape. */
export interface KFoldExtras {
  mosaicVertices: number[][];
  diagnostics: KFoldCoverResult['diagnostics'];
}

/** Box extras, in the legacy BoxFiltrationResult shape. */
export interface BoxExtras {
  numSteps: number;
  stepSize: number;
  alpha: number;
  maxBirthStep: number;
  numEdges: number;
  boxes?: BoxExtent[][];
  diagnostics: BoxFiltrationResult['diagnostics'];
}

function flatOf(raw: any): FlatSimplices {
  return { vertices: raw.vertices, offsets: raw.offsets, filtrations: raw.filtrations };
}

function noExtras(): object {
  return {};
}

function kFoldExtras(raw: any): KFoldExtras {
  const flat: Int32Array = raw.mosaicVertices;
  const width: number = raw.mosaicWidth;
  const count: number = raw.mosaicCount;
  const offsets: Uint32Array | undefined = raw.mosaicOffsets;
  const mosaicVertices: number[][] = [];
  for (let i = 0; i < count; i++) {
    const a = offsets ? offsets[i]! : i * width;
    const b = offsets ? offsets[i + 1]! : a + width;
    const ids: number[] = [];
    for (let j = a; j < b; j++) ids.push(flat[j]!);
    mosaicVertices.push(ids);
  }
  return {
    mosaicVertices,
    diagnostics: {
      mosaicCells: raw.numMosaicCells,
      octahedra: raw.numOctahedra,
      topRhomboids: raw.numTopRhomboids,
      clampedCells: raw.numClampedCells,
      exactSignFallbacks: raw.numExactSignFallbacks,
      intervalAnomalies: raw.numIntervalAnomalies,
      usedExactFallback: raw.usedExactFallback,
      squaredRadiusBound: raw.squaredRadiusBound
    }
  };
}

function boxExtras(dimension: number, includeBoxes: boolean): (raw: any) => BoxExtras {
  return (raw: any) => {
    const numBoxes: number = raw.numBoxes;
    const numSteps: number = raw.numSteps;
    let boxes: BoxExtent[][] | undefined;
    if (includeBoxes) {
      const extents: Float64Array = raw.boxExtents;
      boxes = [];
      let at = 0;
      for (let step = 0; step <= numSteps; step++) {
        const perStep: BoxExtent[] = [];
        for (let box = 0; box < numBoxes; box++) {
          const lower: number[] = [];
          const upper: number[] = [];
          for (let d = 0; d < dimension; d++) lower.push(extents[at++]!);
          for (let d = 0; d < dimension; d++) upper.push(extents[at++]!);
          perStep.push({ lower, upper });
        }
        boxes.push(perStep);
      }
    }
    return {
      numSteps,
      stepSize: raw.stepSize,
      alpha: raw.alpha,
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

function isValidCoefficientField(value: number, max: number): boolean {
  return Number.isInteger(value) && value >= 2 && value <= max && isPrime(value);
}

// Default instance
let defaultInstance: GudhiPersistentCohomology | null = null;

/**
 * Get or create the default instance
 */
export async function getDefaultInstance(options: ModuleOptions = {}): Promise<GudhiPersistentCohomology> {
  if (!defaultInstance) {
    defaultInstance = new GudhiPersistentCohomology();
    await defaultInstance.initialize(options);
  }
  return defaultInstance;
}

// Export types
export * from './persistent_cohomology_types.js';
export * from './types.js';
export * from './flat_abi.js';
