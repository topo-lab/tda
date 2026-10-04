/**
 * Flat typed-array ABI.
 *
 * The wasm side returns one plain object of typed arrays per call instead of
 * an embind vector of embind objects:
 *
 *   simplices  { vertices: Int32Array, offsets: Uint32Array, filtrations: Float64Array }
 *              CSR layout: simplex i is vertices[offsets[i] .. offsets[i + 1]),
 *              entered at filtrations[i]; same order and same per-simplex vertex
 *              order as the object API.
 *   pairs      Float64Array [dimension, birth, death] * m
 *
 * Everything here is pure JS over those arrays: the lazy object layer that
 * keeps `AlphaComplexResult.simplices` working, the persistence-result shaping,
 * and the `ComplexHandle` that owns a simplex tree kept inside wasm.
 */
import type { PersistencePair, PersistenceResult } from './persistent_cohomology_types.js';
import type { AlphaComplexResult, Simplex } from './types.js';

/** A filtered complex as three typed arrays (CSR). */
export interface FlatSimplices {
  /** Concatenated vertex ids of every simplex, in filtration order. */
  vertices: Int32Array;
  /** Length numSimplices + 1; simplex i is vertices[offsets[i]..offsets[i+1]). */
  offsets: Uint32Array;
  /** Filtration value of simplex i. */
  filtrations: Float64Array;
}

/**
 * The object-API result over flat storage. `simplices` is materialized on
 * first read (and memoized); `flat` is non-enumerable, so JSON, spread and
 * structured clone see exactly the legacy shape.
 */
export type LazyComplexResult<Extra extends object = object> = AlphaComplexResult &
  Extra & { readonly flat: FlatSimplices };

/** Simplex i as a plain array, without materializing the rest. */
export function simplexVertices(flat: FlatSimplices, i: number): number[] {
  const a = flat.offsets[i]!;
  const b = flat.offsets[i + 1]!;
  const v = flat.vertices;
  // Array literals for the common sizes keep the arrays PACKED (fast) in V8.
  switch (b - a) {
    case 1: return [v[a]!];
    case 2: return [v[a]!, v[a + 1]!];
    case 3: return [v[a]!, v[a + 1]!, v[a + 2]!];
    case 4: return [v[a]!, v[a + 1]!, v[a + 2]!, v[a + 3]!];
    default: {
      const out: number[] = [];
      for (let j = a; j < b; j++) out.push(v[j]!);
      return out;
    }
  }
}

/** Every simplex as a `{ vertices, filtration }` object (the legacy shape). */
export function materializeSimplices(flat: FlatSimplices): Simplex[] {
  const n = flat.filtrations.length;
  const out: Simplex[] = [];
  for (let i = 0; i < n; i++) {
    out.push({ vertices: simplexVertices(flat, i), filtration: flat.filtrations[i]! });
  }
  return out;
}

/**
 * `vertices` / `dimension` / `dimensionCounts` exactly as the legacy wrapper
 * derives them from the simplex list (distinct vertex ids, highest simplex
 * dimension or -1, count per dimension).
 */
export function flatComplexStats(flat: FlatSimplices): {
  vertices: number;
  dimension: number;
  dimensionCounts: Record<number, number>;
} {
  const { vertices, offsets } = flat;
  const n = offsets.length - 1;
  const counts: number[] = [];
  for (let i = 0; i < n; i++) {
    const d = offsets[i + 1]! - offsets[i]! - 1;
    counts[d] = (counts[d] ?? 0) + 1;
  }
  const dimensionCounts: Record<number, number> = {};
  let dimension = -1;
  for (let d = 0; d < counts.length; d++) {
    if (counts[d] !== undefined) {
      dimensionCounts[d] = counts[d]!;
      dimension = d;
    }
  }
  // Empty simplices (size 0) would be dimension -1; the engines never emit one.
  if (counts[-1] !== undefined) dimensionCounts[-1] = counts[-1]!;
  let maxId = -1;
  let negative = false;
  for (let j = 0; j < vertices.length; j++) {
    const v = vertices[j]!;
    if (v > maxId) maxId = v;
    if (v < 0) negative = true;
  }
  let distinct = 0;
  if (!negative) {
    const seen = new Uint8Array(maxId + 1);
    for (let j = 0; j < vertices.length; j++) {
      const v = vertices[j]!;
      if (seen[v] === 0) {
        seen[v] = 1;
        distinct++;
      }
    }
  } else {
    distinct = new Set(vertices).size;
  }
  return { vertices: distinct, dimension, dimensionCounts };
}

/** Wrap flat simplices (plus any builder extras) in the lazy object API. */
export function lazyComplexResult<Extra extends object>(
  flat: FlatSimplices,
  extra: Extra
): LazyComplexResult<Extra> {
  const stats = flatComplexStats(flat);
  let simplices: Simplex[] | undefined;
  const result = {} as Record<string, unknown>;
  // Same enumerable key order as the legacy object: simplices first.
  Object.defineProperty(result, 'simplices', {
    enumerable: true,
    configurable: true,
    get(): Simplex[] {
      if (simplices === undefined) simplices = materializeSimplices(flat);
      return simplices;
    },
    set(value: Simplex[]) {
      Object.defineProperty(result, 'simplices', {
        value,
        writable: true,
        enumerable: true,
        configurable: true
      });
    }
  });
  result.vertices = stats.vertices;
  result.dimension = stats.dimension;
  result.dimensionCounts = stats.dimensionCounts;
  Object.assign(result, extra);
  Object.defineProperty(result, 'flat', { value: flat, enumerable: false });
  return result as unknown as LazyComplexResult<Extra>;
}

/** `[dim, birth, death]*` as `PersistencePair[]`. */
export function materializePairs(flatPairs: Float64Array): PersistencePair[] {
  const pairs: PersistencePair[] = [];
  for (let i = 0; i + 2 < flatPairs.length; i += 3) {
    pairs.push({ dimension: flatPairs[i]!, birth: flatPairs[i + 1]!, death: flatPairs[i + 2]! });
  }
  return pairs;
}

/** The legacy `PersistenceResult` from flat pairs (same derivations). */
export function persistenceResultFromFlat(
  flatPairs: Float64Array
): PersistenceResult & { readonly flatPairs: Float64Array } {
  const pairs = materializePairs(flatPairs);
  const pairsByDimension: Record<number, number> = {};
  let essentialCount = 0;
  for (const pair of pairs) {
    pairsByDimension[pair.dimension] = (pairsByDimension[pair.dimension] || 0) + 1;
    if (pair.death === Infinity) essentialCount++;
  }
  const dimension = pairs.reduce((max, p) => (p.dimension > max ? p.dimension : max), 0);
  const result = { pairs, dimension, pairsByDimension, essentialCount };
  Object.defineProperty(result, 'flatPairs', { value: flatPairs, enumerable: false });
  return result as PersistenceResult & { readonly flatPairs: Float64Array };
}

/** Raw module result of a flat builder: the three arrays plus builder extras. */
export interface RawFlatSimplices extends FlatSimplices {
  [extra: string]: unknown;
}

/** The subset of the module a handle needs. */
export interface HandleModule {
  complexHandleSimplices(id: number): RawFlatSimplices;
  complexHandlePersistence(id: number, coeffField: number): { pairs?: Float64Array; empty?: boolean };
  complexHandleFree(id: number): boolean;
}

interface HandleToken {
  module: HandleModule;
  id: number;
}

/**
 * Safety net only. The wasm heap is invisible to the JS collector: a handle
 * object of a few dozen bytes can pin hundreds of MB of simplex tree, and
 * nothing about that small object makes GC run sooner. So `dispose()` (or
 * `using`) is the contract; this registry frees what a caller forgot, at an
 * unspecified time, if the collector ever runs.
 */
const handleFinalizer: FinalizationRegistry<HandleToken> | null =
  typeof FinalizationRegistry === 'function'
    ? new FinalizationRegistry<HandleToken>((token) => {
        try {
          token.module.complexHandleFree(token.id);
        } catch {
          // module already torn down: nothing left to free
        }
      })
    : null;

/** Counters for the leak test (how many handles the finalizer freed). */
export const handleFinalizerStats = { registered: 0, disposed: 0 };

/**
 * An opaque simplex tree held inside wasm. Persistence and simplices are
 * computed from it on demand; nothing crosses the boundary until asked for.
 */
export class ComplexHandle<Extra extends object = object> {
  readonly id: number;
  readonly numSimplices: number;
  readonly extras: Extra;
  private module: HandleModule | null;
  private readonly describe: (error: unknown) => string;
  private readonly validateCoeffField: (coeffField: number) => void;

  constructor(
    module: HandleModule,
    raw: { id: number; numSimplices: number } & Extra,
    hooks: {
      describe: (error: unknown) => string;
      /** The wrapper's own field check, so 2.5 is refused rather than truncated to 2. */
      validateCoeffField: (coeffField: number) => void;
    }
  ) {
    const { id, numSimplices, ...extras } = raw;
    this.id = id;
    this.numSimplices = numSimplices;
    this.extras = extras as unknown as Extra;
    this.module = module;
    this.describe = hooks.describe;
    this.validateCoeffField = hooks.validateCoeffField;
    handleFinalizer?.register(this, { module, id }, this);
    handleFinalizerStats.registered++;
  }

  get disposed(): boolean {
    return this.module === null;
  }

  private live(): HandleModule {
    if (!this.module) throw new Error(`ComplexHandle ${this.id} has been disposed`);
    return this.module;
  }

  /** Persistence of the held tree; same pairs as computePersistence(simplices). */
  persistence(coeffField: number = 2): PersistenceResult & { readonly flatPairs: Float64Array } {
    const module = this.live();
    this.validateCoeffField(coeffField);
    let raw: { pairs?: Float64Array; empty?: boolean };
    try {
      raw = module.complexHandlePersistence(this.id, coeffField);
    } catch (error) {
      const message = this.describe(error).replace(/^\[persistence\] /, '');
      throw new Error(`Persistence computation failed: ${message}`);
    }
    if (raw.empty) throw new Error('Cannot compute persistence from empty complex');
    return persistenceResultFromFlat(raw.pairs!);
  }

  /** The held complex as flat arrays (copied out now), with the lazy object API. */
  simplices(): LazyComplexResult<Extra> {
    const raw = this.live().complexHandleSimplices(this.id);
    const flat: FlatSimplices = {
      vertices: raw.vertices,
      offsets: raw.offsets,
      filtrations: raw.filtrations
    };
    return lazyComplexResult(flat, this.extras);
  }

  /** Free the wasm-side tree. Idempotent. */
  dispose(): void {
    if (!this.module) return;
    const module = this.module;
    this.module = null;
    handleFinalizer?.unregister(this);
    handleFinalizerStats.disposed++;
    module.complexHandleFree(this.id);
  }
}

// `using handle = gudhi.buildRipsComplexHandle(...)` where explicit resource
// management is available (Symbol.dispose exists from Node 20 / TS 5.2 lib).
const disposeSymbol = (Symbol as unknown as { dispose?: symbol }).dispose;
if (disposeSymbol) {
  Object.defineProperty(ComplexHandle.prototype, disposeSymbol, {
    value: function (this: ComplexHandle) {
      this.dispose();
    }
  });
}
