/**
 * TypeScript wrapper for the tda-wasm persistent-cohomology WASM module.
 *
 * Typed arrays are the primary form: every builder returns its complex as
 * flat arrays (`FlatSimplices`, or `CubicalCells`), every persistence method
 * returns its pairs as a `Float64Array` [dimension, birth, death] * m, the
 * volume-optimal cycles and the Rips representatives come back as typed
 * arrays too (`VolumeOptimalCycles`, `RipsRepresentatives`), and the
 * functions that take a complex take it flat. `materialize()` builds the
 * object forms on request (see src/flat_abi.ts, which also documents the
 * simplex order).
 *
 * Engines, all in this package (no GUDHI, Boost, Eigen or CGAL library in
 * the module; the farthest-point sampling is an edited port of GUDHI's, see
 * THIRD_PARTY_LICENSES.md): the Rust core (rust/tda-core, linked into the same WASM module)
 * builds flag complexes (Rips, and the Rips-type ellipsoid, wing and box
 * complexes from their edges) by clique enumeration, validates and orders
 * explicit complexes (the k-fold, Čech, ellipsoidal Čech and witness
 * complexes, and the caller's), builds cubical cells, and computes Rips and
 * 2D/3D cubical persistence, the representative cycles and cocycles of Rips
 * bars (`computeRipsPersistenceWithRepresentatives*`) and the exact diagram
 * distances; every other complex (cubical grids of any dimension included) is
 * reduced by src/geom/twist_persistence.hpp; zigzag persistence is the
 * FastZigzag conversion (src/geom/zigzag_fast.hpp); the `src/geom` module
 * over the vendored Geogram Delaunay PSM builds weighted alpha, Čech,
 * Delaunay–Čech, Euclidean weak witness, k-fold, ellipsoid, wing and box
 * geometry. Explicit `*Greedy` methods retain the former Wasserstein
 * approximation.
 */

// @ts-ignore - WASM module generated at build time
import createModule from '../dist/persistent_cohomology.mjs';
import {
  GudhiPersistentCohomologyModule,
  PersistencePair,
  createPersistenceDiagram,
  PersistenceDiagram,
  RawRipsRepresentatives,
  RipsRepresentativeKind,
  RipsRepresentatives,
  RipsRepresentativesOptions,
  VolumeOptimalCycles
} from './persistent_cohomology_types.js';
import {
  ComplexHandle,
  ComplexLike,
  ComplexResult,
  CubicalCells,
  FlatSimplices,
  HandleModule,
  materialize
} from './flat_abi.js';
import {
  Point3D,
  Simplex,
  KFoldCoverResult,
  BoxExtent,
  BoxFiltrationResult,
  EllipsoidAxesMode,
  EllipsoidGeometry,
  WingGeometry,
  WingNormalSource,
  ValidationError,
  ModuleOptions,
  validateCubicalInput,
  ZigzagOperation,
  ZigzagBar,
  FilteredZigzagBar,
  ZigzagPersistenceResult,
  FilteredZigzagPersistenceResult,
  validateZigzagOperations
} from './types.js';

/**
 * Module exports (functions and embind constructors) required by this wrapper.
 * Validated after the WASM module loads in initialize().
 */
const REQUIRED_MODULE_EXPORTS = [
  // Complex construction (flat results, fused build + persistence, handles)
  'ripsComplexFlat',
  'ripsComplexFromMatrixFlat',
  'ripsPipeline',
  'ripsHandle',
  'weightedAlphaComplexFlat',
  'weightedAlphaPipeline',
  'weightedAlphaHandle',
  'kFoldCoverComplexFlat',
  'kFoldCoverPipeline',
  'kFoldCoverHandle',
  'ellipsoidRipsComplexFlat',
  'ellipsoidRipsPipeline',
  'ellipsoidRipsHandle',
  'wingComplexFlat',
  'wingPipeline',
  'wingHandle',
  'cechComplexFlat',
  'cechPipeline',
  'cechHandle',
  'delaunayCechComplexFlat',
  'delaunayCechPipeline',
  'delaunayCechHandle',
  'ellipsoidCechComplexFlat',
  'ellipsoidCechPipeline',
  'ellipsoidCechHandle',
  'boxFiltrationFlat',
  'boxFiltrationPipeline',
  'boxFiltrationHandle',
  'cubicalComplexFlat',
  'complexHandleSimplices',
  'complexHandlePersistence',
  'complexHandleFree',
  'complexHandleCount',
  'ripsPersistenceFlat',
  'ripsPersistenceFromDistanceMatrixFlat',
  'ripsRepresentativesFlat',
  'ripsRepresentativesFromDistanceMatrixFlat',
  'computeEllipsoidGeometry',
  'computeWingGeometry',
  'euclideanWitnessComplexFlat',
  'coupledAlphaComplex2DFlat',
  // Persistence
  'persistenceFlat',
  'bettiNumbersFlat',
  'bettiCurveFlat',
  'cubicalPersistenceFlat',
  'cubicalVertexPersistenceFlat',
  'volumeOptimalCycleFlat',
  'volumeOptimalCyclesFlat',
  // Distances
  'bottleneckDistanceFlat',
  'wassersteinDistanceFlat',
  'computeWassersteinDistanceGreedy',
  'computeWassersteinDistanceForDimensionGreedy',
  // Representations
  'computePersistenceLandscape',
  'persistenceLandscapeFlat',
  'computePersistenceImage',
  // Zigzag persistence
  'computeZigzagPersistenceFromFlat',
  'computeFilteredZigzagPersistenceFromFlat',
  // Embind constructors
  'VectorDouble',
  'VectorInt',
  'VectorUnsigned',
  'VectorSimplexData',
  'VectorPersistencePair',
  'SimplexData'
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
 * Largest coefficient field: the reducers keep (p - 1) * p inside a 32-bit
 * int, and 46337 is the largest prime with that property (GUDHI's limit too).
 */
const MAX_COEFF_FIELD = 46337;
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

function validationError(message: string): ValidationError {
  return Object.assign(new Error(message), { name: 'ValidationError' }) as ValidationError;
}

/** maxEdgeLength (> 0, or Infinity; not NaN) and maxSimplexDimension (a non-negative integer) of the Rips builders. */
function validateRipsCutoffs(maxEdgeLength: number, maxSimplexDimension: number): void {
  if (!(maxEdgeLength > 0)) {
    throw new Error(`Max edge length must be positive, got ${maxEdgeLength}`);
  }
  if (!Number.isInteger(maxSimplexDimension) || maxSimplexDimension < 0) {
    throw new Error(`Max simplex dimension must be a non-negative integer, got ${maxSimplexDimension}`);
  }
}

const INT32_MIN = -2147483648;
const INT32_MAX = 2147483647;

/**
 * A complex argument as the typed arrays wasm reads. Typed arrays of the
 * right kind pass through (no copy); plain arrays (or other typed arrays) are
 * checked (integer vertex ids that fit 32 bits, non-negative integer
 * offsets) and converted. Everything else about the complex (CSR shape,
 * closure, monotonicity, NaN) is checked by the engine.
 */
function flatInput(complex: ComplexLike, name: string): FlatSimplices {
  const c = complex as Partial<ComplexLike> | null | undefined;
  const isArrayLike = (x: unknown): x is ArrayLike<number> =>
    Array.isArray(x) || ArrayBuffer.isView(x);
  if (!c || !isArrayLike(c.vertices) || !isArrayLike(c.offsets) || !isArrayLike(c.filtrations)) {
    throw validationError(
      `${name} must be { vertices, offsets, filtrations } (Int32Array, Uint32Array, Float64Array, or number arrays); ` +
      'use flatten() for a { vertices, filtration }[] list'
    );
  }
  let vertices: Int32Array;
  if (c.vertices instanceof Int32Array) {
    vertices = c.vertices;
  } else {
    const raw = c.vertices;
    for (let j = 0; j < raw.length; j++) {
      const v = raw[j];
      if (!Number.isInteger(v) || v! < INT32_MIN || v! > INT32_MAX) {
        throw validationError(`${name}.vertices[${j}] must be an integer in [${INT32_MIN}, ${INT32_MAX}], got ${String(v)}`);
      }
    }
    vertices = Int32Array.from(raw);
  }
  let offsets: Uint32Array;
  if (c.offsets instanceof Uint32Array) {
    offsets = c.offsets;
  } else {
    const raw = c.offsets;
    for (let j = 0; j < raw.length; j++) {
      const v = raw[j];
      if (!Number.isInteger(v) || v! < 0 || v! > 4294967295) {
        throw validationError(`${name}.offsets[${j}] must be a non-negative integer, got ${String(v)}`);
      }
    }
    offsets = Uint32Array.from(raw);
  }
  let filtrations: Float64Array;
  if (c.filtrations instanceof Float64Array) {
    filtrations = c.filtrations;
  } else {
    const raw = c.filtrations;
    for (let j = 0; j < raw.length; j++) {
      if (typeof raw[j] !== 'number') {
        throw validationError(`${name}.filtrations[${j}] must be a number, got ${String(raw[j])}`);
      }
    }
    filtrations = Float64Array.from(raw);
  }
  return { vertices, offsets, filtrations };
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
  validateCoefficientField(modulus, 'modulus', MAX_COEFF_FIELD);
}

function validateWassersteinExponent(q: number): void {
  if (!(q >= 1)) {
    throw new Error(`Wasserstein exponent q must be at least 1, got ${q}`);
  }
}

/** A diagram as either form the methods take: flat pairs or `PersistencePair[]`. */
export type Diagram = Float64Array | PersistencePair[];

/**
 * A diagram as `PersistencePair[]` (flat pairs are materialized; an array is
 * passed through). Refuses anything else, and flat pairs whose length is not
 * a multiple of 3.
 */
function pairList(pairs: Diagram, name: string): PersistencePair[] {
  return requireDiagramShape(pairs, name) ? materialize(pairs as Float64Array) : (pairs as PersistencePair[]);
}

/**
 * The shape check of `pairList` without materializing: true for flat pairs
 * (a Float64Array whose length is a multiple of 3), false for an array of
 * pairs; anything else is refused with pairList's messages.
 */
function requireDiagramShape(pairs: Diagram, name: string): boolean {
  if (pairs instanceof Float64Array) {
    if (pairs.length % 3 !== 0) {
      throw validationError(
        `${name} must be a Float64Array of [dimension, birth, death] triples (length a multiple of 3), got length ${pairs.length}`
      );
    }
    return true;
  }
  if (!Array.isArray(pairs)) {
    throw validationError(`${name} must be a Float64Array of [dimension, birth, death] triples or an array of persistence pairs`);
  }
  return false;
}

/**
 * The (birth, death) points of a diagram as one flat Float64Array, after
 * checking every pair (whatever its dimension): a persistence pair needs
 * birth <= death, no NaN, a birth below +Infinity and a death above
 * -Infinity. With `dimension`, only that dimension's points are returned.
 */
function diagramPoints(diagram: Diagram, name: string, dimension?: number): Float64Array {
  const pairs = pairList(diagram, name);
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

/**
 * The pairs of a diagram that can carry a tent, [birth, death] * n: finite
 * death and birth < death (essential and zero-length pairs carry none),
 * after the checks of validateRepresentationPairs on every pair, in the same
 * order and with the same message, in one pass. Flat pairs are read in place
 * (never materialized).
 */
function tentPairs(diagram: Diagram, flat: boolean): { bd: Float64Array; n: number } {
  if (flat) {
    const t = diagram as Float64Array;
    const m = t.length / 3;
    const bd = new Float64Array(2 * m);
    let n = 0;
    for (let index = 0; index < m; index++) {
      const dimension = t[3 * index]!;
      const birth = t[3 * index + 1]!;
      const death = t[3 * index + 2]!;
      if (!Number.isInteger(dimension) || dimension < 0 || !Number.isFinite(birth) ||
          !(Number.isFinite(death) || death === Infinity) || death < birth) {
        throw new Error(`Persistence pair ${index} must have a non-negative integer dimension, finite birth, and death >= birth (or Infinity)`);
      }
      if (birth < death && death !== Infinity) {
        bd[2 * n] = birth;
        bd[2 * n + 1] = death;
        n++;
      }
    }
    return { bd, n };
  }
  // validateRepresentationPairs, pair by pair, with the extraction in the same pass
  // (a hole in the array fails on `.dimension` as it did there)
  const pairs = diagram as PersistencePair[];
  const bd = new Float64Array(2 * pairs.length);
  let n = 0;
  for (let index = 0; index < pairs.length; index++) {
    const pair = pairs[index]!;
    if (!Number.isInteger(pair.dimension) || pair.dimension < 0 ||
        !Number.isFinite(pair.birth) ||
        !(Number.isFinite(pair.death) || pair.death === Infinity) ||
        pair.death < pair.birth) {
      throw new Error(`Persistence pair ${index} must have a non-negative integer dimension, finite birth, and death >= birth (or Infinity)`);
    }
    const birth = pair.birth;
    const death = pair.death;
    if (birth < death && death !== Infinity) {
      bd[2 * n] = birth;
      bd[2 * n + 1] = death;
      n++;
    }
  }
  return { bd, n };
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
 * The representative kind and the dimension bit mask for the engine, from
 * the options of `computeRipsPersistenceWithRepresentatives*`.
 */
function representativeRequest(
  options: RipsRepresentativesOptions | undefined,
  maxDim: number
): { kind: RipsRepresentativeKind; mask: number } {
  if (options === undefined || options === null) options = {};
  if (typeof options !== 'object' || Array.isArray(options)) {
    throw validationError('options must be an object { kind?, dimensions? }');
  }
  const kind = options.kind ?? 'cycles';
  if (kind !== 'cycles' && kind !== 'cocycles') {
    throw validationError(`kind must be 'cycles' or 'cocycles', got ${String(kind)}`);
  }
  const dims = options.dimensions ?? Array.from({ length: maxDim + 1 }, (_unused, index) => index);
  if (!Array.isArray(dims)) {
    throw validationError('dimensions must be an array of integers');
  }
  let mask = 0;
  for (const dim of dims) {
    if (!Number.isInteger(dim) || dim < 0) {
      throw validationError('dimensions entries must be non-negative integers');
    }
    // Dimensions above maxDim have no pairs: ignored, as documented.
    if (dim <= maxDim) mask |= 1 << dim;
  }
  return { kind, mask };
}

/** The engine's representatives with their kind: the result of `computeRipsPersistenceWithRepresentatives*`. */
function representativesOf(raw: RawRipsRepresentatives, kind: RipsRepresentativeKind): RipsRepresentatives {
  return {
    kind,
    pairs: raw.pairs,
    pairIndex: raw.pairIndex,
    simplexOffsets: raw.simplexOffsets,
    vertexOffsets: raw.vertexOffsets,
    vertices: raw.vertices,
    coefficients: raw.coefficients
  };
}

/** The typed-array batch of volumeOptimalCycle(s)Flat as the result type. */
function cyclesOf(raw: any): VolumeOptimalCycles {
  return {
    dimension: raw.dimension,
    method: 'merge_tree',
    births: raw.births,
    deaths: raw.deaths,
    found: raw.found,
    volumeOffsets: raw.volumeOffsets,
    volumeVertices: raw.volumeVertices,
    boundaryOffsets: raw.boundaryOffsets,
    boundaryVertices: raw.boundaryVertices,
    cycleVertexOffsets: raw.cycleVertexOffsets,
    cycleVertices: raw.cycleVertices
  };
}

/**
 * The tda-wasm engine: every builder and persistence method of the package,
 * on one WebAssembly module. (The class keeps its historical name.)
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
   * Load and initialize the WebAssembly module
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
      throw new Error(`Failed to initialize the tda-wasm module: ${message}`);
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
   * The weighted alpha complex of 3D points with weights, as typed arrays.
   *
   * Filtration values are SQUARED radii. Without a cutoff, near-degenerate
   * input can emit a long tail of astronomically large values right up to the
   * final tetrahedra that close the complex — genuine filtration values, but
   * usually far past anything a caller wants to display or persist over.
   * Simplices are in the simplex-tree order (value, then reverse
   * lexicographic), a filtration order; see src/flat_abi.ts.
   *
   * @param points Weighted 3D points, as `Point3D[]` or as a Float64Array
   *        `[x, y, z, weight] * n` (read without a per-point copy).
   * @param maxSquaredRadius Drop simplices born after this squared radius.
   *        Omit for no bound; a supplied value must be positive. The alpha
   *        filtration is monotone, so dropping simplices above the bound
   *        never requires dropping a simplex below it — the result is still
   *        a valid filtered complex, just truncated.
   */
  computeWeightedAlphaComplex(
    points: Point3D[] | Float64Array,
    maxSquaredRadius?: number
  ): ComplexResult {
    this.flatModule();
    const { coords, threshold } = this.alphaArgs(points, maxSquaredRadius);
    return this.runFlat(FLAT_ENTRIES.alpha, [coords, threshold], noExtras);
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
   * stands for a k-subset of the input. Returned as typed arrays, with
   * `mosaicVertices` and `diagnostics` beside them; simplices in the
   * documented order (value, dimension, colex; see src/flat_abi.ts).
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
    points: number[] | Float64Array,
    k: number,
    maxSquaredRadius?: number,
    maxSimplexDimension: number = 3
  ): KFoldCoverResult {
    this.flatModule();
    const threshold = this.kFoldArgs(points, k, maxSquaredRadius);
    return this.runFlat(FLAT_ENTRIES.kfold, [points, k, threshold, maxSimplexDimension], kFoldExtras);
  }

  /**
   * The coupled alpha complex of a planar two-colour point cloud, as typed
   * arrays: the nerve of the sets `B(p, r) ∩ Vor(p, points of p's colour)`
   * (closed balls cut by each colour's own Voronoi cells; Reani and Bobrowski,
   * "A Coupled Alpha Complex", Definition 3.1). A simplex is born at the
   * smallest squared radius at which its vertices' sets meet. Colour 0 marks
   * the survivors and colour 1 the deleted points: the simplices whose
   * vertices all have colour 0 form the ordinary alpha complex of the
   * survivors, with that complex's values up to rounding (restricting the
   * alpha complex of the whole cloud does not give it), and the whole
   * complex has, at every radius, the homotopy
   * type of the union of all the balls. The inclusion of the first into the
   * second models the inclusion of the survivors' offset into the whole
   * cloud's, so the two rows of a commutative ladder come from one call. See
   * docs/COUPLED_ALPHA_2D.md.
   *
   * Filtration values are SQUARED radii, as in `computeWeightedAlphaComplex`
   * (the Čech builders report radii). Vertex ids are input indices, coincident
   * points included; simplices in the documented order (value, dimension,
   * colex; see src/flat_abi.ts). No flag completion and no perturbation.
   *
   * Bounded by design: at most 24 points and simplices up to dimension 3
   * (12,950 candidate subsets at most), each birth found by enumerating every
   * candidate minimizer of a planar convex problem in long double. Dimension
   * 3 holds the whole nerve for generic input; exact duplicates or
   * cocircular ties can add higher faces, which are not emitted. Dimension 2
   * suffices for H0, H1 and their inclusion maps. Cell membership uses a
   * relative tolerance of 1e-12 after the input is translated and scaled to
   * unit size, so decisions closer than that to a tie are not exact.
   *
   * @param points Flat planar coordinates [x0, y0, x1, y1, ...], unweighted (a plain array or a Float64Array).
   * @param colors One colour per point, each exactly 0 (survivor) or 1 (deleted).
   * @param maxSquaredRadius Inclusive cutoff on the squared radius. Omit (or
   *        pass Infinity) for no bound; 0 is a real cutoff, keeping the
   *        vertices and the simplices of coincident points.
   * @param maxSimplexDimension Largest simplex dimension, an integer 0 to 3 (default 3).
   */
  computeCoupledAlphaComplex2D(
    points: number[] | Float64Array,
    colors: ArrayLike<number>,
    maxSquaredRadius?: number,
    maxSimplexDimension: number = 3
  ): ComplexResult {
    const module = this.flatModule();
    requireFiniteNumbers(points, 'points');
    if (!points || points.length % 2 !== 0) {
      throw validationError(
        `points length (${points?.length}) must be even (x, y per point; the coupled alpha complex is planar)`
      );
    }
    const numPoints = points.length / 2;
    if (!colors || colors.length !== numPoints) {
      throw validationError(`colors needs one entry per point (${numPoints}), got ${colors?.length}`);
    }
    for (let i = 0; i < colors.length; i++) {
      if (colors[i] !== 0 && colors[i] !== 1) {
        throw validationError(`colors[${i}] must be 0 or 1, got ${String(colors[i])}`);
      }
    }
    if (numPoints > 24) {
      throw validationError(`The coupled alpha complex takes at most 24 points, got ${numPoints}`);
    }
    const cutoff = maxSquaredRadius === undefined ? Infinity : maxSquaredRadius;
    if (typeof cutoff !== 'number' || !(cutoff >= 0)) {
      throw validationError(`maxSquaredRadius must be a non-negative number, got ${String(maxSquaredRadius)}`);
    }
    if (!Number.isInteger(maxSimplexDimension) || maxSimplexDimension < 0 || maxSimplexDimension > 3) {
      throw validationError(`maxSimplexDimension must be an integer from 0 to 3, got ${maxSimplexDimension}`);
    }
    return this.callFlat('Coupled alpha complex computation failed', () =>
      flatOf(module.coupledAlphaComplex2DFlat(points, colors, cutoff, maxSimplexDimension))
    );
  }

  /**
   * The Vietoris–Rips complex of a point cloud, as typed arrays: every point
   * a vertex at 0, every pair at distance `<= maxEdgeLength` an edge at that
   * distance, every clique of up to `maxSimplexDimension + 1` points a
   * simplex at its longest edge. Built by the Rust core (clique enumeration
   * over a sorted neighbour graph, no simplex tree): GUDHI's `Rips_complex`
   * simplices, value for value (distances in GUDHI's order, every bit), in
   * the documented order (value, dimension, colex; see src/flat_abi.ts).
   * Complexes above 2^25 simplices are refused ("input too large").
   *
   * @param points Row-major coordinates, `dimension` per point (a plain array
   *   or a Float64Array).
   * @param dimension Coordinates per point, a positive integer.
   * @param maxEdgeLength Largest edge kept, `> 0` (`Infinity` keeps every pair).
   * @param maxSimplexDimension Largest simplex dimension, a non-negative integer (default 3).
   */
  computeRipsComplex(
    points: number[] | Float64Array,
    dimension: number,
    maxEdgeLength: number,
    maxSimplexDimension: number = 3
  ): ComplexResult {
    this.flatModule();
    this.ripsArgs(points, dimension, maxEdgeLength, maxSimplexDimension);
    return this.runFlat(FLAT_ENTRIES.rips, [points, dimension, maxEdgeLength, maxSimplexDimension], noExtras);
  }

  /**
   * The Vietoris–Rips complex of a dense row-major `numPoints x numPoints`
   * distance matrix, as typed arrays, by the Rust core. Only the strict lower
   * triangle is read (`distanceMatrix[i * numPoints + j]`, `i > j`), as
   * GUDHI's `Rips_complex` reads it; an entry `<= maxEdgeLength` is an edge
   * at that value (an `Infinity` entry too, under an `Infinity` threshold, as
   * in GUDHI). Entries must not be NaN or negative. Same order and limits as
   * `computeRipsComplex`.
   *
   * @param distanceMatrix Row-major distances (a plain array or a Float64Array).
   * @param numPoints Number of points, a positive integer.
   * @param maxEdgeLength Largest edge kept, `> 0` (`Infinity` keeps every pair).
   * @param maxSimplexDimension Largest simplex dimension, a non-negative integer (default 3).
   */
  computeRipsComplexFromDistanceMatrix(
    distanceMatrix: number[] | Float64Array,
    numPoints: number,
    maxEdgeLength: number,
    maxSimplexDimension: number = 3
  ): ComplexResult {
    const module = this.flatModule();
    requireNoNaN(distanceMatrix, 'distanceMatrix');
    if (!Number.isInteger(numPoints) || numPoints < 1) {
      throw new Error(`Need at least 1 point, got ${numPoints}`);
    }
    if (distanceMatrix.length !== numPoints * numPoints) {
      throw new Error(
        `Distance matrix size (${distanceMatrix.length}) must equal numPoints^2 (${numPoints * numPoints})`
      );
    }
    validateRipsCutoffs(maxEdgeLength, maxSimplexDimension);
    return this.callFlat('Rips complex from distance matrix computation failed', () =>
      flatOf(module.ripsComplexFromMatrixFlat(distanceMatrix, numPoints, maxEdgeLength, maxSimplexDimension))
    );
  }

  /**
   * The Čech complex of a point cloud, as typed arrays: every vertex set
   * whose minimal enclosing ball (MEB) has radius `<= maxRadius`, up to
   * `maxSimplexDimension`, valued by that radius (exact geometry; a radius,
   * not squared), in the documented order (value, dimension, colex).
   *
   * This is the full Čech complex, which grows combinatorially. For its
   * persistence on points in dimension 1 to 3 use `computeCechPipeline` (or
   * `computeDelaunayCechComplex`): the same diagram from the Delaunay–Čech
   * complex, a far smaller one. Where the input's ties are not exact in
   * double precision a face can come out one ulp above a coface, which
   * `computePersistence` refuses (WASM_HONESTY.md, row "Čech: filtration
   * monotonicity").
   * @param points Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...] (a plain array or a Float64Array)
   * @param dimension Spatial dimension (2 for 2D, 3 for 3D, etc.)
   * @param maxRadius Maximum MEB radius threshold
   * @param maxSimplexDimension Maximum simplex dimension (default: 3)
   */
  computeCechComplex(
    points: number[] | Float64Array,
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number = 3
  ): ComplexResult {
    this.flatModule();
    this.cechArgs(points, dimension, maxRadius);
    return this.runFlat(FLAT_ENTRIES.cech, [points, dimension, maxRadius, maxSimplexDimension], noExtras);
  }

  /**
   * The Delaunay–Čech complex of points in dimension 1, 2 or 3, as typed
   * arrays (the simplex-tree order: value, then reverse lexicographic): every face of the Delaunay
   * triangulation, valued by the radius of the smallest ball enclosing its
   * vertices — for a simplex of both complexes, the radius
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
  ): ComplexResult {
    this.flatModule();
    this.delaunayCechArgs(points, dimension, maxRadius, maxSimplexDimension);
    return this.runFlat(FLAT_ENTRIES.delaunayCech, [points, dimension, maxRadius, maxSimplexDimension], noExtras);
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
   * @returns The complex as typed arrays, in the documented order (value, dimension, colex).
   */
  computeEllipsoidRipsComplex(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode,
    maxSimplexDimension: number = 2,
    maxFiltration?: number
  ): ComplexResult {
    this.flatModule();
    const axesRatio = this.ellipsoidComplexArgs(
      points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration
    );
    return this.runFlat(FLAT_ENTRIES.ellipsoidRips, [
      points, dimension, neighborhoodSize, axesRatio, maxSimplexDimension, maxFiltration ?? 0
    ], noExtras);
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
   * @returns The complex as typed arrays, in the documented order (value, dimension, colex).
   */
  computeEllipsoidCechComplex(
    points: number[],
    dimension: number,
    neighborhoodSize: number,
    axesMode: EllipsoidAxesMode,
    maxSimplexDimension: number = 2,
    maxFiltration?: number
  ): ComplexResult {
    this.flatModule();
    const axesRatio = this.ellipsoidComplexArgs(
      points, dimension, neighborhoodSize, axesMode, maxSimplexDimension, maxFiltration
    );
    return this.runFlat(FLAT_ENTRIES.ellipsoidCech, [
      points, dimension, neighborhoodSize, axesRatio, maxSimplexDimension, maxFiltration ?? 0
    ], noExtras);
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
   * nerve), written from Weng–Zhao, AIMS Mathematics 11(1):785–809, 2026,
   * doi:10.3934/math.2026034 (no reference implementation is available).
   *
   * Pair births are analytic (homothety 2×2 solves); the 1-skeleton is
   * expanded to a flag complex by the Rust core's clique enumeration.
   *
   * @param points2d Flat [x0, y0, x1, y1, ...] cloud (2D only)
   * @param q Spine half-length / wing-length in [0, 1]
   * @param theta Wing angle in (0, π/2]
   * @param normalsOrK Either a neighbourhood size k >= 2 (estimated
   *        osculating-circle normals) or a flat 2n array of unit normals
   *        (exact-sampling / fixture mode)
   * @param maxSimplexDimension Maximum simplex dimension (default: 3)
   * @param maxEps Omit edges with birth > maxEps (default: Infinity)
   * @returns The complex as typed arrays, in the documented order (value, dimension, colex).
   */
  computeWingComplex(
    points2d: number[],
    q: number,
    theta: number,
    normalsOrK: number[] | number,
    maxSimplexDimension: number = 3,
    maxEps: number = Number.POSITIVE_INFINITY
  ): ComplexResult {
    this.flatModule();
    const normalsFlat = this.wingComplexArgs(points2d, q, theta, normalsOrK, maxSimplexDimension, maxEps);
    return this.runFlat(FLAT_ENTRIES.wing, [points2d, q, theta, normalsFlat, maxSimplexDimension, maxEps], noExtras);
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
   * Written from the definitions of Alvarado, Gupta and Krishnamoorthy,
   * "Any Dimension Polynomial Time Algorithm for Multiparameter Persistent
   * Homology" / the box filtration, arXiv:2404.05859. The reference repository
   * the paper links returned 404 when checked on 2026-09-01.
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
   * @returns The complex as typed arrays (the documented order), with
   *        `numSteps`, `stepSize`, `alpha`, `maxBirthStep`, `numEdges`,
   *        `diagnostics` and (opt-in) `boxes` beside them.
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
    this.flatModule();
    this.boxArgs(points, dimension, stepSize, alpha, maxSteps, maxSimplexDimension);
    // Non-positive maxSteps is the C++ side's "use the paper's m" sentinel,
    // the same convention computeKFoldCoverComplex uses for its cutoff. A
    // caller's non-positive value was rejected above, so 0 means "omitted".
    return this.runFlat(FLAT_ENTRIES.box, [
      points, dimension, stepSize, alpha, maxSteps !== undefined ? maxSteps : 0,
      maxSimplexDimension, includeBoxes
    ], boxExtras(dimension, includeBoxes));
  }

  /**
   * Compute the Euclidean (weak) witness complex from a point cloud.
   * Landmarks are chosen from the points by deterministic farthest-point
   * sampling (not random); the same input always produces the same landmark
   * set and complex.
   *
   * The relaxed weak witness complex (de Silva and Carlsson 2004, relaxed as
   * by Boissonnat, Guibas and Oudot 2009, on squared distances): a set of
   * landmarks is a simplex at the smallest `a <= maxAlphaSquare` at which it
   * and its faces are a-witnessed, a witness w a-witnessing it when its
   * squared distance to the farthest of them is at most a more than its
   * squared distance to the nearest other landmark (src/geom/witness_complex.hpp
   * has the enumeration). The strong witness complex is not implemented.
   *
   * The complex comes back as typed arrays `{ vertices, offsets,
   * filtrations }` in the documented order (value, dimension, colex;
   * `materialize()` gives the `Simplex[]`).
   *
   * Note: vertex ids in the returned simplices index into the internally
   * chosen landmark subset, in landmark-selection order -- not into the
   * original `points` array. When `numLandmarks === numPoints` every
   * point becomes a landmark, but the id-to-point mapping is still the
   * farthest-point selection order, not the input order.
   *
   * @param points Flat array of coordinates [x0, y0, z0, x1, y1, z1, ...], a plain array or a Float64Array
   * @param dimension Spatial dimension (2 for 2D, 3 for 3D, etc.)
   * @param numLandmarks Number of landmarks to sample via farthest-point sampling
   * @param maxAlphaSquare Maximum squared relaxation (a squared length, the a above)
   * @param maxSimplexDimension Maximum simplex dimension (default: 3)
   */
  computeEuclideanWitnessComplex(
    points: number[] | Float64Array,
    dimension: number,
    numLandmarks: number,
    maxAlphaSquare: number,
    maxSimplexDimension: number = 3
  ): ComplexResult {
    const module = this.flatModule();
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

    // One call; the points go in as one bulk copy and the complex comes back
    // as three typed arrays, so no embind handle is allocated.
    return this.callFlat('Euclidean witness complex computation failed', () =>
      flatOf(
        module.euclideanWitnessComplexFlat(
          points,
          dimension,
          numLandmarks,
          maxAlphaSquare,
          maxSimplexDimension
        )
      )
    );
  }

  /**
   * Persistent homology of a filtered simplicial complex given as typed
   * arrays (`FlatSimplices`: what every builder returns, or `flatten()` of a
   * `Simplex[]`).
   *
   * The complex must be closed (every face of every simplex listed, its
   * vertices included) and monotone (no face valued above a coface); no
   * simplex may be listed twice or list a vertex twice, and no value may be
   * NaN (`Infinity`, `-Infinity` and `-0` are fine). Anything else is refused
   * with a message naming the simplex. (Earlier versions read the list as
   * GUDHI's `insert_simplex_and_subfaces` does, adding missing faces and
   * lowering a face to its smallest coface without a word.) Vertex ids are
   * any 32-bit integers; vertex order within a simplex and simplex order do
   * not matter.
   *
   * The Rust core puts the simplices in the documented order (value,
   * dimension, colex; see src/flat_abi.ts) and the reducer of
   * src/geom/twist_persistence.hpp computes the pairs over Z/coeffField (in
   * every dimension, the top one included), zero-length pairs dropped; the
   * same diagram as GUDHI's `Persistent_cohomology` with
   * `persistence_dim_max` (checked against it as a test oracle). Pairs are
   * grouped by dimension; within a dimension the finite pairs come by death
   * simplex, then the essential classes (death `Infinity`) by birth simplex,
   * dimension 0 included (its pairs by the elder rule). The order depends on
   * the complex only, not on how it was listed.
   *
   * @param complex The complex, `{ vertices, offsets, filtrations }`.
   * @param coeffField Prime coefficient field in [2, 46337] (default 2)
   * @returns Pairs as a Float64Array `[dimension, birth, death] * m`.
   */
  computePersistence(complex: ComplexLike, coeffField: number = 2): Float64Array {
    const module = this.flatModule();
    validateCoefficientField(coeffField, 'coeffField', MAX_COEFF_FIELD);
    const flat = flatInput(complex, 'complex');
    if (flat.filtrations.length === 0) {
      throw new Error('Cannot compute persistence from empty complex');
    }
    return this.callFlat('Persistence computation failed', () =>
      module.persistenceFlat(flat.vertices, flat.offsets, flat.filtrations, coeffField)
    );
  }

  /**
   * Betti numbers of the subcomplex of the simplices valued `<= filtrationValue`:
   * entry d is the number of d-dimensional classes alive there (born at or
   * before the value, dying after it). One persistence computation, of that
   * subcomplex (a prefix of the documented order). The complex is validated
   * as by `computePersistence`.
   *
   * @returns A Uint32Array of length (top dimension of the subcomplex) + 1;
   *   empty when no simplex is valued `<= filtrationValue` (or the complex is empty).
   */
  computeBettiNumbers(complex: ComplexLike, filtrationValue: number, coeffField: number = 2): Uint32Array {
    const module = this.flatModule();
    validateCoefficientField(coeffField, 'coeffField', MAX_COEFF_FIELD);
    requireNoNaN([filtrationValue], 'filtrationValue');
    const flat = flatInput(complex, 'complex');
    if (flat.filtrations.length === 0) return new Uint32Array(0);
    return this.callFlat('Betti numbers computation failed', () =>
      module.bettiNumbersFlat(flat.vertices, flat.offsets, flat.filtrations, filtrationValue, coeffField)
    );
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
  computeBottleneckDistance(pairs1: Diagram, pairs2: Diagram): number {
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
    pairs1: Diagram,
    pairs2: Diagram,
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
  computeWassersteinDistance(pairs1: Diagram, pairs2: Diagram, q: number = 2): number {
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
    pairs1: Diagram,
    pairs2: Diagram,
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
    diagram1: Diagram,
    diagram2: Diagram,
    q: number = 2
  ): number {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    validateWassersteinExponent(q);
    diagramPoints(diagram1, 'pairs1');
    diagramPoints(diagram2, 'pairs2');
    const pairs1 = pairList(diagram1, 'pairs1');
    const pairs2 = pairList(diagram2, 'pairs2');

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
    diagram1: Diagram,
    diagram2: Diagram,
    dimension: number,
    q: number = 2
  ): number {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }

    validateWassersteinExponent(q);
    diagramPoints(diagram1, 'pairs1');
    diagramPoints(diagram2, 'pairs2');
    const pairs1 = pairList(diagram1, 'pairs1');
    const pairs2 = pairList(diagram2, 'pairs2');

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
   * `Infinity`. Returned as a Float64Array `[dimension, birth, death] * m`.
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
  ): Float64Array {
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
      module.ripsPersistenceFlat(points, dimension, maxDim, threshold, modulus)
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
  ): Float64Array {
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
      module.ripsPersistenceFromDistanceMatrixFlat(distanceMatrix, numPoints, maxDim, threshold, modulus)
    );
  }

  /**
   * Vietoris–Rips persistence with a representative for every pair of the
   * requested dimensions, computed by the Rust core inside this module.
   *
   * The pairs are `computeRipsPersistence`'s on the same input (the same
   * multiset of values, bit for bit; the order within a dimension may
   * differ). With `{ kind: 'cycles' }` (the default) each finite pair gets a
   * representative CYCLE: simplices of the cloud with zero boundary, all
   * present at the birth (for H1 the edges of a loop, for H2 the triangles
   * of a closed surface), from a homology-side reduction over the pairs'
   * death simplices. With `{ kind: 'cocycles' }` every pair, essential ones
   * included, gets a representative COCYCLE: the reduction column of the
   * cohomology pass, a function on simplices that vanishes below the birth
   * and whose coboundary vanishes below the death (what ripser.py's
   * `do_cocycles` returns). H0: the 0-cycle on the two ends of the death
   * edge; the indicator of the component that edge merges into the other
   * (the smaller one), or of a whole component for the essential classes.
   * See `RipsRepresentative` for what is checked of them.
   *
   * Representatives are computed on the uncollapsed filtration, so inputs on
   * which `computeRipsPersistence` relies on its edge collapse (dimension 2
   * and up, long-lived classes in dense filtrations) take longer here. A
   * working column is bounded at 256 MiB: past it, cocycles are refused
   * (`input too large`) and cycles are computed on the collapsed filtration
   * instead (still cycles of the Rips complex, of the same bars).
   *
   * @param points Row-major coordinates, `dimension` per point (a plain array
   *   or a Float64Array).
   * @param dimension Coordinates per point.
   * @param maxDim Largest homology dimension, an integer in [0, 9].
   * @param threshold Diameter cutoff, `>= 0`, or `Infinity` (default: the
   *   enclosing radius, no pair lost).
   * @param modulus Prime coefficient field, in [2, 46337] (default 2).
   * @param options `{ kind: 'cycles' | 'cocycles', dimensions?: number[] }`;
   *   `dimensions` defaults to `0..maxDim` and `[]` returns the diagram alone.
   * @returns `RipsRepresentatives`: the pairs as a Float64Array
   *   `[dimension, birth, death] * m` and the representatives as typed
   *   arrays (`materialize(result)` gives the `RipsRepresentative[]`,
   *   `materialize(result.pairs)` the pairs).
   */
  computeRipsPersistenceWithRepresentatives(
    points: number[] | Float64Array,
    dimension: number,
    maxDim: number,
    threshold: number = Number.POSITIVE_INFINITY,
    modulus: number = 2,
    options: RipsRepresentativesOptions = {}
  ): RipsRepresentatives {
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
    const { kind, mask } = representativeRequest(options, maxDim);
    return this.callFlat('Rips persistence with representatives failed', () =>
      representativesOf(
        module.ripsRepresentativesFlat(points, dimension, maxDim, threshold, modulus, kind === 'cocycles' ? 1 : 0, mask),
        kind
      )
    );
  }

  /**
   * `computeRipsPersistenceWithRepresentatives` for a dense row-major
   * `numPoints x numPoints` distance matrix: only the strict lower triangle
   * is read, `Infinity` entries are absent edges, distances must be
   * non-negative (as `computeRipsPersistenceFromDistanceMatrix`).
   */
  computeRipsPersistenceWithRepresentativesFromDistanceMatrix(
    distanceMatrix: number[] | Float64Array,
    numPoints: number,
    maxDim: number,
    threshold: number = Number.POSITIVE_INFINITY,
    modulus: number = 2,
    options: RipsRepresentativesOptions = {}
  ): RipsRepresentatives {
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
    const { kind, mask } = representativeRequest(options, maxDim);
    return this.callFlat('Rips persistence with representatives from distance matrix failed', () =>
      representativesOf(
        module.ripsRepresentativesFromDistanceMatrixFlat(
          distanceMatrix, numPoints, maxDim, threshold, modulus, kind === 'cocycles' ? 1 : 0, mask
        ),
        kind
      )
    );
  }


  /**
   * Betti curves: for every dimension d from 0 to the top dimension of the
   * complex, the Betti number at each grid value t (the number of d-classes
   * born at or before t and dying after it). One persistence computation of
   * the whole complex, then each curve is read off the sorted births and
   * deaths by binary search: O((pairs + grid) log pairs). The complex is
   * validated as by `computePersistence`; the grid may be in any order.
   *
   * @param complex The complex, `{ vertices, offsets, filtrations }`.
   * @param filtrationValues The grid (a plain array or a Float64Array; no NaN).
   * @param coeffField Prime coefficient field in [2, 46337] (default 2)
   * @returns One Uint32Array per dimension, `curves[d][i]` the Betti number
   *   of dimension d at `filtrationValues[i]` (views on one buffer).
   */
  computeBettiCurve(
    complex: ComplexLike,
    filtrationValues: number[] | Float64Array,
    coeffField: number = 2
  ): Uint32Array[] {
    const module = this.flatModule();
    validateCoefficientField(coeffField, 'coeffField', MAX_COEFF_FIELD);
    requireNoNaN(filtrationValues, 'filtrationValues');
    const flat = flatInput(complex, 'complex');
    if (flat.filtrations.length === 0) {
      throw new Error('Cannot compute Betti curve from empty simplicial complex');
    }
    if (filtrationValues.length === 0) {
      throw new Error('Must provide at least one filtration value');
    }
    const curves: Uint32Array = this.callFlat('Betti curve computation failed', () =>
      module.bettiCurveFlat(flat.vertices, flat.offsets, flat.filtrations, filtrationValues, coeffField)
    );
    const g = filtrationValues.length;
    const out: Uint32Array[] = [];
    for (let at = 0; at < curves.length; at += g) out.push(curves.subarray(at, at + g));
    return out;
  }

  /**
   * Compute persistence landscape function values
   *
   * Persistence landscapes are functional representations of persistence diagrams.
   * The k-th landscape function is formed by taking the k-th largest value among
   * all "tent functions" at each point: `lambda_k(t)` is the k-th largest of
   * `max(0, min(t - birth, death - t))` over the finite pairs, counted with
   * multiplicity (0 when fewer than k pairs hold t strictly inside their
   * interval). Essential pairs and the dimension play no part.
   *
   * The pairs cross into the module once, as one Float64Array of the pairs
   * that carry a tent (src/geom/landscape.hpp): the evaluation points are
   * sorted once (when they are not in ascending order already), each pair's
   * tent is laid on the run of points inside its interval, found by binary
   * search, and every point keeps its k largest tents (levels up to 16;
   * higher levels select the k-th largest during one sweep of the points).
   * Every value is one tent evaluated as `min(t - birth, death - t)`, so the
   * result does not depend on how the work is ordered.
   *
   * @param diagram - Persistence pairs: a Float64Array [dimension, birth, death] * m or PersistencePair[]
   * @param level - Landscape level (1 = first/largest landscape, 2 = second, etc.)
   * @param evaluationPoints - Points at which to evaluate the landscape function (finite, any order; not modified)
   * @returns Array of landscape function values at evaluation points, in their order
   */
  computePersistenceLandscape(
    diagram: Diagram,
    level: number,
    evaluationPoints: number[]
  ): number[] {
    const module = this.flatModule();
    const flat = requireDiagramShape(diagram, 'pairs');

    if (!Number.isSafeInteger(level) || level < 1 || level > 2147483647) {
      throw new Error(`Landscape level must be at least 1 (levels are 1-indexed; 1 is the first/largest landscape), got ${level}`);
    }
    requireFiniteNumbers(evaluationPoints, 'evaluationPoints');
    const { bd, n } = tentPairs(diagram, flat);

    if (evaluationPoints.length === 0) {
      throw new Error('Must provide at least one evaluation point');
    }
    // The points were read with for...of before: an array-like that is not
    // iterable is still refused, with the message that loop gave.
    if (typeof (evaluationPoints as unknown as Iterable<number>)[Symbol.iterator] !== 'function') {
      throw new Error('Persistence landscape computation failed: evaluationPoints is not iterable');
    }
    const values: Float64Array = this.callFlat('Persistence landscape computation failed', () =>
      module.persistenceLandscapeFlat(bd.subarray(0, 2 * n), level, evaluationPoints)
    );
    return Array.from(values);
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
   * @param diagram - Persistence pairs: a Float64Array [dimension, birth, death] * m or PersistencePair[]
   * @param resolution - Image resolution as [width, height] or single number for square
   * @param bounds - Grid bounds as {birthMin, birthMax, persMin, persMax} or 'auto'
   * @param sigma - Gaussian kernel bandwidth (default: 0.1)
   * @param weightPower - Weighting function exponent: w(p) = p^weightPower (default: 1.0)
   * @returns Object with {image: number[], width: number, height: number, bounds}
   */
  computePersistenceImage(
    diagram: Diagram,
    resolution: number | [number, number],
    bounds: 'auto' | { birthMin: number; birthMax: number; persMin: number; persMax: number },
    sigma: number = 0.1,
    weightPower: number = 1.0
  ): { image: number[]; width: number; height: number; bounds: { birthMin: number; birthMax: number; persMin: number; persMax: number } } {
    if (!this.isInitialized() || !this.module) {
      throw new Error('Module not initialized. Call initialize() first.');
    }
    const pairs = pairList(diagram, 'pairs');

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
   * Zigzag persistence of a sequence of insertions and removals of cells.
   *
   * Zigzag persistence extends standard persistent homology by allowing both
   * insertions AND removals of simplices. This enables tracking topological
   * features in time-varying data where the complex can both grow and shrink.
   *
   * Computed by the FastZigzag conversion of Dey and Hou, "Fast Computation of
   * Zigzag Persistence", ESA 2022 (arXiv:2204.11080): the zigzag becomes one
   * ordinary filtration of the cone over a non-repetitive copy of it, which is
   * reduced over Z/2 (persistent cohomology with clearing,
   * src/geom/twist_persistence.hpp) and read back as zigzag intervals; see
   * `src/geom/zigzag_fast.hpp` and `docs/ZIGZAG_BACKEND.md`. Bars are indexed
   * by operation number: the class exists after operation `birth_index` and
   * no longer after operation `death_index`; `death_index` is -1 for a class
   * alive after the last operation. Z/2 only. Representative cycles are not
   * available. The bars are in no particular order.
   *
   * The operations must describe a zigzag of cell complexes, or the call is
   * refused with a message naming the operation: every face of an inserted
   * cell is in the complex at that moment and has one dimension less; a
   * vertex has no face, an edge two; a cell is not inserted while it is in
   * the complex, nor removed while it is not or while a coface of it is.
   * (Before 2026-10-05 such input was read some way rather than refused.)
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
    const module = this.flatModule();
    validateZigzagOperations(operations);
    const flat = zigzagRecords(operations);
    const raw: Float64Array = this.callFlat('Zigzag persistence computation failed', () =>
      module.computeZigzagPersistenceFromFlat(flat)
    );
    const bars: ZigzagBar[] = [];
    for (let i = 0; i < raw.length; i += 3) {
      bars.push({ dimension: raw[i]!, birth_index: raw[i + 1]!, death_index: raw[i + 2]! });
    }
    return { bars, numOperations: operations.length };
  }

  /**
   * Filtered zigzag persistence: the bars of {@link computeZigzagPersistence}
   * with each endpoint replaced by the filtration value the caller gave the
   * operation (copied through, never arithmetic on it), `Infinity` for a bar
   * alive after the last operation. The filtration values must be monotone
   * (all non-decreasing or all non-increasing; on non-increasing values the
   * endpoints are swapped so that birth <= death) and not NaN, or the call is
   * refused. A bar between two operations of one value has length zero and is
   * dropped.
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
    const module = this.flatModule();
    validateZigzagOperations(operations);
    const flat = zigzagRecords(operations);
    const raw: Float64Array = this.callFlat('Filtered zigzag persistence computation failed', () =>
      module.computeFilteredZigzagPersistenceFromFlat(flat)
    );
    const bars: FilteredZigzagBar[] = [];
    for (let i = 0; i < raw.length; i += 3) {
      bars.push({ dimension: raw[i]!, birth_value: raw[i + 1]!, death_value: raw[i + 2]! });
    }
    return { bars, numOperations: operations.length };
  }

  // ===========================================================================
  // CUBICAL COMPLEX
  // ===========================================================================

  /**
   * Every cell of the cubical complex of a grid, T-construction (each value
   * on a top-dimensional cell; every lower cell at the smallest value of the
   * top cells containing it, smallest in the IEEE total order, so -0 where
   * those carry both -0 and +0), as typed arrays, by the Rust core, in bitmap
   * order (value with -0 equal to +0, then dimension, then bitmap position):
   * the cells, values and order of GUDHI's `Bitmap_cubical_complex`, which
   * uses the same numbering, except that GUDHI could leave +0 on such a cell.
   *
   * `dimensions[0]` is the FASTEST-VARYING axis of `data`, so a row-major
   * image (x fastest) is `[width, height]` and a row-major volume is
   * `[width, height, depth]`. This is GUDHI's bitmap convention: see
   * gudhi/Bitmap_cubical_complex_base.h:564-576 (`set_up_containers` leaves
   * `multipliers[0] == 1`). Cell ids are positions in GUDHI's bitmap (see
   * `CubicalCells`).
   *
   * @param dimensions - Grid extents, fastest-varying axis first (e.g.
   *                     [width, height] for a row-major 2D image)
   * @param data - Filtration values in row-major order (a plain array or a Float64Array)
   * @returns `{ shape, cells, dimensions, filtrations }`
   *
   * @example
   * ```typescript
   * // 3x3 grid: 49 cells
   * const { cells, dimensions, filtrations } = gudhi.computeCubicalComplex([3, 3], [
   *   0, 1, 2,
   *   3, 4, 5,
   *   6, 7, 8
   * ]);
   * ```
   */
  computeCubicalComplex(dimensions: number[], data: number[] | Float64Array): CubicalCells {
    const module = this.flatModule();
    validateCubicalInput(dimensions, data);
    const raw = this.callFlat('Cubical complex computation failed', () => module.cubicalComplexFlat(dimensions, data));
    return { shape: [...dimensions], cells: raw.cells, dimensions: raw.dimensions, filtrations: raw.filtrations };
  }

  /**
   * The cubical complex of a 2D image: `computeCubicalComplex([width, height], imageData)`.
   *
   * @param imageData - Pixel values (row-major, x fastest), a plain array or a Float64Array
   * @param width - Image width (columns)
   * @param height - Image height (rows)
   */
  computeCubicalComplex2D(imageData: number[] | Float64Array, width: number, height: number): CubicalCells {
    const module = this.flatModule();
    validateCubicalInput([width, height], imageData);
    const raw = this.callFlat('Cubical complex computation failed', () => module.cubicalComplexFlat([width, height], imageData));
    // Bitmap axis order: fastest-varying first (see computeCubicalComplex).
    return { shape: [width, height], cells: raw.cells, dimensions: raw.dimensions, filtrations: raw.filtrations };
  }

  /**
   * The cubical complex of a 3D volume: `computeCubicalComplex([width, height, depth], volumeData)`.
   *
   * @param volumeData - Voxel values (row-major, x fastest), a plain array or a Float64Array
   * @param width - Volume width
   * @param height - Volume height
   * @param depth - Volume depth
   */
  computeCubicalComplex3D(
    volumeData: number[] | Float64Array,
    width: number,
    height: number,
    depth: number
  ): CubicalCells {
    const module = this.flatModule();
    validateCubicalInput([width, height, depth], volumeData);
    const raw = this.callFlat('Cubical complex computation failed', () =>
      module.cubicalComplexFlat([width, height, depth], volumeData)
    );
    return { shape: [width, height, depth], cells: raw.cells, dimensions: raw.dimensions, filtrations: raw.filtrations };
  }

  /**
   * Persistent homology of a grid, T-construction: each value sits on a
   * top-dimensional cell (pixel, voxel) and every lower cell enters at the
   * smallest value among its cofaces (what GUDHI calls `top_dimensional_cells`).
   *
   * `dimensions[0]` is the fastest-varying axis of `data`: [width, height] for
   * a row-major image, [width, height, depth] for a row-major volume. 2D and 3D
   * grids run the Rust core (union-find with Alexander duality; H1 of volumes
   * by a cohomology reduction over Z/coeffField); any other number of axes
   * (at most 16) runs the reducer of src/geom/twist_persistence.hpp over the
   * Rust core's cells (the cubical boundary with its signs, over
   * Z/coeffField). The diagram is GUDHI's bitmap complex's in every case (its
   * test oracle), up to the sign of a zero on input holding both -0 and +0;
   * within a dimension the pairs are in the engine's order. In 2D the field
   * does not change the diagram.
   *
   * @param dimensions - Grid extents, fastest-varying axis first
   * @param data - Filtration values (row-major), a plain array or a Float64Array
   * @param coeffField - Prime coefficient field in [2, 46337] (default 2)
   *
   * @returns Pairs as a Float64Array `[dimension, birth, death] * m`.
   *
   * @example
   * ```typescript
   * const pairs = gudhi.computeCubicalPersistence([5, 5], imagePixels);
   * console.log(materialize(pairs)); // [{dimension: 0, birth: 0, death: Infinity}, ...]
   * ```
   */
  computeCubicalPersistence(
    dimensions: number[],
    data: number[] | Float64Array,
    coeffField: number = 2
  ): Float64Array {
    const module = this.flatModule();
    validateCoefficientField(coeffField, 'coeffField', MAX_COEFF_FIELD);
    validateCubicalInput(dimensions, data);
    return this.callFlat('Cubical persistence failed', () =>
      module.cubicalPersistenceFlat(dimensions, data, coeffField)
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
  ): Float64Array {
    const module = this.flatModule();
    validateCubicalInput([width, height], imageData);
    return this.callFlat('Cubical persistence failed', () =>
      module.cubicalPersistenceFlat([width, height], imageData, 2)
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
  ): Float64Array {
    const module = this.flatModule();
    validateCubicalInput([width, height], vertexData);
    return this.callFlat('Cubical persistence failed', () =>
      module.cubicalVertexPersistenceFlat(vertexData, width, height)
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
   * The complex is typed arrays, as the builders return them (e.g.
   * `computeWeightedAlphaComplex(points)` as it comes), or the same three
   * arrays as number arrays; `flatten()` turns a `Simplex[]` into one. The
   * engine orders and checks it itself (face-closed, values non-decreasing
   * from face to coface, the first listing of a repeated vertex set kept).
   * Only the matching pair's volume is built.
   *
   * @param complex The complex, `{ vertices, offsets, filtrations }`
   * @param ambientDim Ambient dimension n (homology dimension is n − 1)
   * @param birth Target birth filtration value
   * @param death Target death filtration value (must be finite)
   * @returns One result as `VolumeOptimalCycles` typed arrays: the pair's
   *   cycle, or the target echoed with `found[0] === 0`
   *   (`materialize(result)[0]` is the `VolumeOptimalCycleResult`).
   */
  computeVolumeOptimalCycle(
    complex: ComplexLike,
    ambientDim: number,
    birth: number,
    death: number
  ): VolumeOptimalCycles {
    const module = this.flatModule();
    const flat = flatInput(complex, 'complex');
    if (flat.filtrations.length === 0) {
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
    return this.callFlat('Volume-optimal cycle computation failed', () =>
      cyclesOf(module.volumeOptimalCycleFlat(flat.vertices, flat.offsets, flat.filtrations, ambientDim, birth, death))
    );
  }

  /**
   * Experimental: all finite (ambientDim − 1) volume-optimal cycles from the
   * merge-tree (Obayashi 2018 Algorithm 3), sorted by (birth, death), as
   * `VolumeOptimalCycles` typed arrays (`materialize()` gives the
   * `VolumeOptimalCycleResult[]`). Takes the complex as
   * computeVolumeOptimalCycle does; an empty complex has no cycle.
   */
  computeVolumeOptimalCyclesMergeTree(
    complex: ComplexLike,
    ambientDim: number
  ): VolumeOptimalCycles {
    const module = this.flatModule();
    if (!Number.isInteger(ambientDim) || ambientDim < 1 || ambientDim > 2147483647) {
      throw new Error(`ambientDim must be a positive integer, got ${ambientDim}`);
    }
    const flat = flatInput(complex, 'complex');
    if (flat.filtrations.length === 0) {
      return {
        dimension: ambientDim - 1,
        method: 'merge_tree',
        births: new Float64Array(0),
        deaths: new Float64Array(0),
        found: new Uint8Array(0),
        volumeOffsets: Uint32Array.of(0),
        volumeVertices: new Int32Array(0),
        boundaryOffsets: Uint32Array.of(0),
        boundaryVertices: new Int32Array(0),
        cycleVertexOffsets: Uint32Array.of(0),
        cycleVertices: new Int32Array(0)
      };
    }
    return this.callFlat('Volume-optimal cycles (merge-tree) failed', () =>
      cyclesOf(module.volumeOptimalCyclesFlat(flat.vertices, flat.offsets, flat.filtrations, ambientDim))
    );
  }

  // ── Argument checks shared by the legacy and flat entry points ──────────
  // Moved verbatim out of the legacy methods so both ABIs reject exactly the
  // same input with exactly the same messages, in the same order.

  private alphaArgs(
    points: Point3D[] | Float64Array,
    maxSquaredRadius: number | undefined
  ): { coords: Float64Array; threshold: number } {
    if (maxSquaredRadius !== undefined && !(maxSquaredRadius > 0)) {
      throw new Error(
        `Max squared radius must be positive, got ${maxSquaredRadius}`
      );
    }

    let coords: Float64Array;
    if (points instanceof Float64Array) {
      if (points.length % 4 !== 0) {
        throw validationError(
          `points length (${points.length}) must be a multiple of 4 (x, y, z, weight per point)`
        );
      }
      requireFiniteNumbers(points, 'points');
      coords = points;
    } else {
      requireFinitePoints(points);
      coords = new Float64Array(4 * points.length);
      for (let i = 0; i < points.length; i++) {
        const p = points[i]!;
        coords[4 * i] = p.x;
        coords[4 * i + 1] = p.y;
        coords[4 * i + 2] = p.z;
        coords[4 * i + 3] = p.weight;
      }
    }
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

    if (!Number.isInteger(dimension) || dimension <= 0) {
      throw new Error(`Dimension must be a positive integer, got ${dimension}`);
    }

    if (points.length % dimension !== 0) {
      throw new Error(`Points array length (${points.length}) must be multiple of dimension (${dimension})`);
    }

    if (points.length === 0) {
      throw new Error('Need at least 1 point for the Rips complex, got 0');
    }

    validateRipsCutoffs(maxEdgeLength, maxSimplexDimension);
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

  // ── Typed-array plumbing ─────────────────────────────────────────────────
  //
  // Three shapes per builder, all on the same C++ (or Rust) builder:
  //   compute*         one call; the complex comes back as typed arrays, with
  //                    the builder's extras beside them.
  //   compute*Pipeline build + persistence in ONE wasm call on the builder's
  //                    own complex. The complex leaves wasm only with
  //                    { withSimplices: true }.
  //   build*Handle     the complex stays in wasm; persistence()/simplices() on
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
  ): ComplexResult<E> {
    const module = this.flatModule();
    return this.callFlat(entry.prefix, () => {
      const raw = module[entry.flat](...args);
      return Object.assign(flatOf(raw), shape(raw));
    });
  }

  private runPipeline<E extends object>(
    entry: FlatEntry,
    args: unknown[],
    shape: (raw: any) => E,
    coeffField: number,
    options: PipelineOptions
  ): PipelineResult<E> {
    const module = this.flatModule();
    if (!isValidCoefficientField(coeffField, MAX_COEFF_FIELD)) {
      // Two-call order: the builder's own errors (C++ ones included) come
      // first, then the field check computePersistence would have made.
      this.runFlat(entry, args, shape);
      validateCoefficientField(coeffField, 'coeffField', MAX_COEFF_FIELD);
    }
    const withSimplices = options.withSimplices ?? false;
    const built = this.callFlat(entry.prefix, () => {
      const raw = module[entry.pipeline](...args, coeffField, withSimplices);
      const extras = shape(raw);
      const complex = withSimplices ? Object.assign(flatOf(raw.simplices), extras) : null;
      return { raw, extras, complex };
    });
    // Unprefixed, exactly like computePersistence's own check.
    if (built.raw.empty) throw new Error('Cannot compute persistence from empty complex');
    return { pairs: built.raw.pairs as Float64Array, complex: built.complex, extras: built.extras };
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
            validateCoefficientField(coeffField, 'coeffField', MAX_COEFF_FIELD)
        }
      );
    });
  }

  /**
   * `computeRipsComplex` + `computePersistence` in one wasm call, on the
   * builder's own complex: the same pairs, in the same order, without the
   * complex crossing the boundary (it is copied out only with
   * `{ withSimplices: true }`).
   */
  computeRipsPipeline(
    points: number[] | Float64Array,
    dimension: number,
    maxEdgeLength: number,
    maxSimplexDimension: number = 3,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineResult {
    this.flatModule();
    this.ripsArgs(points, dimension, maxEdgeLength, maxSimplexDimension);
    return this.runPipeline(
      FLAT_ENTRIES.rips, [points, dimension, maxEdgeLength, maxSimplexDimension], noExtras,
      coeffField, options
    );
  }

  /** Build the `computeRipsComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done: the complex lives in the wasm heap, which the JS collector does not see. The documented order and the facets are computed on the first `persistence()` or `simplices()`. */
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

  /** `computeWeightedAlphaComplex` + persistence in one wasm call, on the builder's own complex (the reducer runs in the builder's order, so the pairs are those of `computePersistence` on its output, possibly in another order). The complex is copied out only with `{ withSimplices: true }`. */
  computeWeightedAlphaPipeline(
    points: Point3D[] | Float64Array,
    maxSquaredRadius?: number,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineResult {
    this.flatModule();
    const { coords, threshold } = this.alphaArgs(points, maxSquaredRadius);
    return this.runPipeline(FLAT_ENTRIES.alpha, [coords, threshold], noExtras, coeffField, options);
  }

  /** Build the `computeWeightedAlphaComplex` complex and keep it inside wasm. Call `dispose()` (or `using`) when done. */
  buildWeightedAlphaComplexHandle(points: Point3D[] | Float64Array, maxSquaredRadius?: number): ComplexHandle {
    this.flatModule();
    const { coords, threshold } = this.alphaArgs(points, maxSquaredRadius);
    return this.runHandle(FLAT_ENTRIES.alpha, [coords, threshold], noExtras);
  }

  /** `computeKFoldCoverComplex` + `computePersistence` in one wasm call. `extras` carries `mosaicVertices` and `diagnostics` either way. */
  computeKFoldCoverPipeline(
    points: number[] | Float64Array,
    k: number,
    maxSquaredRadius?: number,
    maxSimplexDimension: number = 3,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineResult<KFoldExtras> {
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

  /**
   * Persistence of the Čech complex in one wasm call. For points in dimension
   * 1 to 3 it is computed on the Delaunay–Čech complex, whose diagram is the
   * Čech diagram (`computeDelaunayCechPipeline`; `{ withSimplices: true }`
   * returns that complex); above dimension 3 on the full Čech complex
   * (`computeCechComplex`), each face lowered to its smallest coface first,
   * so the one-ulp facet/coface inversions that builder can emit (which
   * `computePersistence` refuses) are reduced as GUDHI's
   * `insert_simplex_and_subfaces` reads them (see WASM_HONESTY.md).
   *
   * In every dimension below `maxSimplexDimension` the pairs are those of
   * the full Čech complex's persistence as a multiset, value bits included.
   * In dimension `maxSimplexDimension` itself a truncated full Čech complex
   * has classes that only the truncation creates (cycles the missing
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
  ): PipelineResult {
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

  /** `computeDelaunayCechComplex` + `computePersistence` in one wasm call: the Čech diagram of points in dimension 1 to 3. The complex is copied out only with `{ withSimplices: true }`. */
  computeDelaunayCechPipeline(
    points: number[] | Float64Array,
    dimension: number,
    maxRadius: number,
    maxSimplexDimension: number = 3,
    coeffField: number = 2,
    options: PipelineOptions = {}
  ): PipelineResult {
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
  ): PipelineResult {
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
  ): PipelineResult {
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
  ): PipelineResult {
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
  ): PipelineResult<BoxExtras> {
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
  /** Also copy the complex out (as typed arrays). Default false. */
  withSimplices?: boolean;
}

/** Result of a fused build + persistence call. */
export interface PipelineResult<E extends object = object> {
  /** Persistence pairs, `[dimension, birth, death] * m`. */
  pairs: Float64Array;
  /** The complex with the builder's extras; present only with { withSimplices: true }. */
  complex: ComplexResult<E> | null;
  /** Builder extras (mosaic, boxes, diagnostics), always present. */
  extras: E;
}

/** k-fold extras: the k-subset of the input each mosaic vertex stands for, and the diagnostics. */
export interface KFoldExtras {
  mosaicVertices: number[][];
  diagnostics: KFoldCoverResult['diagnostics'];
}

/** Box extras: the grid, the diagnostics and (opt-in) the grown boxes. */
export interface BoxExtras {
  numSteps: number;
  stepSize: number;
  alpha: number;
  maxBirthStep: number;
  numEdges: number;
  boxes?: BoxExtent[][];
  diagnostics: BoxFiltrationResult['diagnostics'];
}

/**
 * Zigzag operations as the flat records the engine reads, one Float64Array:
 * [op_type, cell_id, dimension, filtration, boundary_size, boundary...] per
 * operation (`operationsToFlat`, without the intermediate number[]).
 */
function zigzagRecords(operations: ZigzagOperation[]): Float64Array {
  let length = 0;
  for (const op of operations) length += 5 + op.boundary.length;
  const out = new Float64Array(length);
  let at = 0;
  for (const op of operations) {
    out[at++] = op.op_type;
    out[at++] = op.cell_id;
    out[at++] = op.dimension;
    out[at++] = op.filtration;
    out[at++] = op.boundary.length;
    for (const id of op.boundary) out[at++] = id;
  }
  return out;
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
