/**
 * Rust persistence core: Vietoris–Rips and cubical persistence written in
 * Rust (`rust/tda-core`), compiled to WebAssembly with wasm-bindgen.
 *
 * Separate from the Emscripten module behind `GudhiPersistentCohomology`:
 * call {@link initRustCore} once, then call the functions synchronously.
 * Inputs are `Float64Array`s (plain arrays are accepted and copied); every
 * function returns a `Float64Array` of pairs flattened as
 * `[dim, birth, death, dim, birth, death, ...]`, off-diagonal only, with
 * `death = Infinity` for essential classes. {@link flatPairsToPersistenceResult}
 * converts that to the `PersistenceResult` shape the class methods return.
 *
 * Diagrams are bit-identical to the engine's GUDHI paths:
 * {@link rustRipsPersistence} to `computeRipsComplexPersistence` (dimensions
 * `0..maxDim`, with `maxSimplexDimension = maxDim + 1`),
 * {@link rustCubicalPersistence2D} to `computeCubicalPersistence2D`, and
 * {@link rustCubicalPersistence3D} to `computeCubicalPersistence` at the same
 * coefficient field.
 */

import type { PersistencePair, PersistenceResult } from './persistent_cohomology_types.js';

/**
 * What {@link initRustCore} accepts: the `.wasm` bytes (`ArrayBuffer` or a
 * typed array), a URL or URL string to fetch, a `Response`, or a compiled
 * `WebAssembly.Module` (the last two typed as `object`, since this package
 * compiles without the DOM library).
 */
export type RustCoreInput = ArrayBuffer | ArrayBufferView | URL | string | object;

/** Typed array or plain array of numbers. */
export type NumericArray = Float64Array | ArrayLike<number>;

interface WasmExports {
  ripsFromPoints(points: Float64Array, dim: number, maxDim: number, threshold: number, modulus: number, collapse: number): Float64Array;
  ripsFromDistanceMatrix(matrix: Float64Array, n: number, maxDim: number, threshold: number, modulus: number, collapse: number): Float64Array;
  cubical2D(values: Float64Array, width: number, height: number, construction: number): Float64Array;
  cubical3D(values: Float64Array, width: number, height: number, depth: number, modulus: number): Float64Array;
  coreVersion(): string;
}

type Glue = WasmExports & { default: (arg?: unknown) => Promise<unknown> };

let core: WasmExports | null = null;
let loading: Promise<void> | null = null;

/**
 * Loads the WebAssembly module. Idempotent; concurrent calls share one load.
 *
 * The wasm-bindgen loader is imported here, on first use, so importing
 * `tda-wasm` neither loads it nor needs `dist/rs/` unless the Rust core is
 * used. In Node the `.wasm` file is read from `dist/rs/` next to this module;
 * in a browser it is fetched relative to the loader unless `input` says
 * otherwise.
 */
export function initRustCore(input?: RustCoreInput): Promise<void> {
  if (core) return Promise.resolve();
  if (!loading) {
    loading = (async () => {
      // @ts-ignore - generated at build time by scripts/build_rust.sh
      const glue = (await import('../dist/rs/tda_core_wasm.js')) as Glue;
      let source: unknown = input;
      if (source === undefined && isNode()) {
        // A variable specifier keeps bundlers from resolving a Node built-in.
        const fsModule = 'node:fs/promises';
        const { readFile } = await import(/* @vite-ignore */ fsModule);
        source = await readFile(new URL('../dist/rs/tda_core_wasm_bg.wasm', import.meta.url));
      }
      await glue.default(source === undefined ? undefined : { module_or_path: source });
      core = glue;
    })();
    loading.catch(() => {
      loading = null;
    });
  }
  return loading;
}

/** True once {@link initRustCore} has resolved. */
export function isRustCoreReady(): boolean {
  return core !== null;
}

/** Version of the Rust core crate. */
export function rustCoreVersion(): string {
  return requireCore().coreVersion();
}

/** Options for {@link rustRipsPersistence}. */
export interface RustRipsOptions {
  /**
   * Diameter cutoff: simplices with diameter `<= threshold` are kept, as in
   * GUDHI's `max_edge_length`. Default `Infinity`, which uses the enclosing
   * radius (past it every Rips complex is a cone, so no pair is lost).
   */
  threshold?: number;
  /** Largest homology dimension. Default 1. */
  maxDim?: number;
  /** Prime coefficient modulus in [2, 251]. Default 2. */
  modulus?: number;
  /**
   * Edge collapse before dimensions >= 1. `'auto'` (default) collapses for
   * `maxDim >= 2`, and for `maxDim = 1` only when the plain reduction
   * blows up; `'never'` and `'always'` force the choice. The diagram is the
   * same either way.
   */
  collapse?: 'auto' | 'never' | 'always';
}

/** Options for {@link rustCubicalPersistence2D}. */
export interface RustCubical2DOptions {
  /**
   * `'T'` (default): values on pixels, lower cells take the minimum of
   * their cofaces (GUDHI's `top_dimensional_cells`). `'V'`: values on
   * vertices, cells take the maximum of their vertices (lower star).
   */
  construction?: 'T' | 'V';
}

/**
 * Vietoris–Rips persistence of a point cloud (`points` row-major,
 * `dimension` coordinates per point). Distances are computed in double
 * precision exactly as GUDHI computes them.
 */
export function rustRipsPersistence(
  points: NumericArray,
  dimension: number,
  options: RustRipsOptions = {}
): Float64Array {
  const c = requireCore();
  requirePositiveInteger(dimension, 'dimension');
  const o = ripsOptions(options);
  return call(() =>
    c.ripsFromPoints(toF64(points), dimension, o.maxDim, o.threshold, o.modulus, o.collapse)
  );
}

/**
 * Vietoris–Rips persistence of a dense row-major `numPoints x numPoints`
 * distance matrix. Only the strict lower triangle is read (as GUDHI's
 * `Rips_complex` does); `Infinity` entries are absent edges.
 */
export function rustRipsPersistenceFromDistanceMatrix(
  matrix: NumericArray,
  numPoints: number,
  options: RustRipsOptions = {}
): Float64Array {
  const c = requireCore();
  requirePositiveInteger(numPoints, 'numPoints');
  const o = ripsOptions(options);
  return call(() =>
    c.ripsFromDistanceMatrix(toF64(matrix), numPoints, o.maxDim, o.threshold, o.modulus, o.collapse)
  );
}

/**
 * Sublevel-set persistence of a 2D image (`values` row-major, x fastest,
 * `width * height` entries). H0 and H1; the one essential class is H0.
 */
export function rustCubicalPersistence2D(
  values: NumericArray,
  width: number,
  height: number,
  options: RustCubical2DOptions = {}
): Float64Array {
  const c = requireCore();
  requirePositiveInteger(width, 'width');
  requirePositiveInteger(height, 'height');
  const construction = options.construction ?? 'T';
  if (construction !== 'T' && construction !== 'V') {
    throw validationError(`construction must be 'T' or 'V', got ${String(construction)}`);
  }
  return call(() => c.cubical2D(toF64(values), width, height, construction === 'T' ? 0 : 1));
}

/** Options for {@link rustCubicalPersistence3D}. */
export interface RustCubical3DOptions {
  /**
   * Prime coefficient modulus in [2, 251]. Default 2 (GUDHI's default
   * `coeffField`). Only H1 can depend on it: H0 and H2 are the same over
   * every field.
   */
  modulus?: number;
}

/**
 * Sublevel-set persistence of a 3D volume, T-construction (values on
 * voxels; x fastest, then y, then z). H0, H1 and H2.
 */
export function rustCubicalPersistence3D(
  values: NumericArray,
  width: number,
  height: number,
  depth: number,
  options: RustCubical3DOptions = {}
): Float64Array {
  const c = requireCore();
  requirePositiveInteger(width, 'width');
  requirePositiveInteger(height, 'height');
  requirePositiveInteger(depth, 'depth');
  const modulus = options.modulus ?? 2;
  if (!Number.isInteger(modulus) || modulus < 2 || modulus > 251) {
    throw validationError(`modulus must be a prime in [2, 251], got ${modulus}`);
  }
  return call(() => c.cubical3D(toF64(values), width, height, depth, modulus));
}

/**
 * Converts a flat `[dim, birth, death, ...]` array to the
 * `PersistenceResult` shape returned by `GudhiPersistentCohomology`.
 */
export function flatPairsToPersistenceResult(flat: Float64Array): PersistenceResult {
  if (flat.length % 3 !== 0) {
    throw validationError('flat pair array length must be a multiple of 3');
  }
  const pairs: PersistencePair[] = [];
  const pairsByDimension: Record<number, number> = {};
  let essentialCount = 0;
  let dimension = 0;
  for (let i = 0; i < flat.length; i += 3) {
    const d = flat[i] as number;
    const death = flat[i + 2] as number;
    pairs.push({ dimension: d, birth: flat[i + 1] as number, death });
    pairsByDimension[d] = (pairsByDimension[d] ?? 0) + 1;
    if (death === Infinity) essentialCount++;
    if (d > dimension) dimension = d;
  }
  return { pairs, dimension, pairsByDimension, essentialCount };
}

function isNode(): boolean {
  return typeof process !== 'undefined' && typeof process.versions?.node === 'string';
}

function requireCore(): WasmExports {
  if (!core) {
    throw new Error('Rust core not initialized. Await initRustCore() first.');
  }
  return core;
}

function validationError(message: string): Error {
  return Object.assign(new Error(message), { name: 'ValidationError' });
}

function requirePositiveInteger(value: number, name: string): void {
  if (!Number.isInteger(value) || value <= 0) {
    throw validationError(`${name} must be a positive integer, got ${value}`);
  }
}

function ripsOptions(options: RustRipsOptions) {
  const threshold = options.threshold ?? Number.POSITIVE_INFINITY;
  const maxDim = options.maxDim ?? 1;
  const modulus = options.modulus ?? 2;
  const collapse = options.collapse ?? 'auto';
  if (typeof threshold !== 'number' || Number.isNaN(threshold) || threshold < 0) {
    throw validationError(`threshold must be non-negative or Infinity, got ${threshold}`);
  }
  if (!Number.isInteger(maxDim) || maxDim < 0) {
    throw validationError(`maxDim must be a non-negative integer, got ${maxDim}`);
  }
  if (!Number.isInteger(modulus) || modulus < 2 || modulus > 251) {
    throw validationError(`modulus must be a prime in [2, 251], got ${modulus}`);
  }
  const code = { auto: 0, never: 1, always: 2 }[collapse];
  if (code === undefined) {
    throw validationError(`collapse must be 'auto', 'never' or 'always', got ${String(collapse)}`);
  }
  return { threshold, maxDim, modulus, collapse: code };
}

function toF64(values: NumericArray): Float64Array {
  return values instanceof Float64Array ? values : Float64Array.from(values);
}

/** Runs a wasm call, turning the Rust error into a ValidationError. */
function call(fn: () => Float64Array): Float64Array {
  try {
    return fn();
  } catch (error) {
    const message = error instanceof Error ? error.message : String(error);
    if (/^(invalid input|input too large):/.test(message)) {
      throw validationError(message);
    }
    throw error;
  }
}
