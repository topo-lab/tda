/**
 * The typed-array forms every builder and persistence method returns, and the
 * helpers around them.
 *
 *   FlatSimplices        { vertices: Int32Array, offsets: Uint32Array, filtrations: Float64Array }
 *                        CSR layout: simplex i is vertices[offsets[i] .. offsets[i + 1]),
 *                        its vertex ids in decreasing order, entered at filtrations[i].
 *   CubicalCells         { shape, cells: Uint32Array, dimensions: Uint8Array, filtrations: Float64Array }
 *   pairs                Float64Array [dimension, birth, death] * m
 *   VolumeOptimalCycles  the volume-optimal cycles, CSR per result (persistent_cohomology_types.ts)
 *   RipsRepresentatives  the pairs and their representatives, CSR per representative
 *                        (persistent_cohomology_types.ts)
 *
 * The simplex order. Every builder lists its simplices in a filtration order
 * (values non-decreasing, every face before its cofaces). The builders and
 * the persistence functions, which re-order whatever they are given, use one
 * documented order:
 *   1. by filtration value (-0 equal to +0);
 *   2. then by dimension;
 *   3. then by colex order of the vertex ids: largest vertex first, then the
 *      next largest, and so on (reverse lexicographic order within one
 *      dimension).
 * It depends on the complex only, not on how its simplices were listed, so
 * the pairs of `computePersistence` come out in the same order for any
 * listing of the same complex. Every builder but two uses it (Rips,
 * Rips-type ellipsoid, wing and box through the Rust core's flag builder;
 * k-fold, Čech, ellipsoidal Čech and witness through its explicit path; since
 * 2026-10-05 for all but Rips). Weighted alpha and Delaunay–Čech list the
 * simplex-tree order instead (value, then reverse lexicographic across
 * dimensions), also a filtration order. The full Čech complex can carry a
 * face one ulp above a coface where the input's ties are not exact in double
 * precision (WASM_HONESTY.md); it is listed by its values as built, so such
 * a coface comes before its face. Cubical cells come in the bitmap order
 * (value, dimension, bitmap position).
 *
 * The pair order. Pairs are grouped by dimension; within a dimension the
 * finite pairs come in the order of their death simplex, then the essential
 * classes (death `Infinity`) in the order of their birth simplex, in the
 * order the complex was reduced in (for a Pipeline or a Handle, the
 * builder's; for `computePersistence`, the documented order).
 *
 * Objects (`Simplex[]`, `PersistencePair[]`, `VolumeOptimalCycleResult[]`,
 * `RipsRepresentative[]`) are built only on request, by `materialize()`;
 * `flatten()` turns a `Simplex[]` back into a complex.
 */
import type {
  PersistencePair,
  RipsRepresentative,
  RipsRepresentatives,
  VolumeOptimalCycleResult,
  VolumeOptimalCycles
} from './persistent_cohomology_types.js';
import type { Simplex } from './types.js';
import { ensureDisposeKeys } from './dispose_keys.js';

/** A filtered simplicial complex as three typed arrays (CSR). */
export interface FlatSimplices {
  /** Concatenated vertex ids of every simplex (decreasing within a simplex), in filtration order. */
  vertices: Int32Array;
  /** Length numSimplices + 1; simplex i is vertices[offsets[i]..offsets[i+1]). */
  offsets: Uint32Array;
  /** Filtration value of simplex i (non-decreasing). */
  filtrations: Float64Array;
}

/**
 * What the functions that take a complex accept: `FlatSimplices`, or the same
 * three arrays as plain number arrays (converted, with integer checks).
 */
export interface ComplexLike {
  vertices: ArrayLike<number>;
  offsets: ArrayLike<number>;
  filtrations: ArrayLike<number>;
}

/** A builder's result: the complex, plus whatever the builder reports beside it. */
export type ComplexResult<Extra extends object = object> = FlatSimplices & Extra;

/**
 * Every cell of a T-construction cubical complex, in GUDHI's bitmap order
 * (value, then dimension, then bitmap position).
 */
export interface CubicalCells {
  /** Grid extents, fastest-varying axis first (the `dimensions` argument). */
  shape: number[];
  /**
   * Bitmap position of each cell: the bitmap has `2 * shape[i] + 1`
   * positions along axis i (axis 0 fastest), a cell's coordinate is odd
   * along the axes it spans, and pixel (p0, p1, ...) is the cell at
   * (2 p0 + 1, 2 p1 + 1, ...). GUDHI's cell numbering.
   */
  cells: Uint32Array;
  /** Dimension of each cell (the number of its odd coordinates). */
  dimensions: Uint8Array;
  /** Value of each cell: the smallest value of the pixels containing it. */
  filtrations: Float64Array;
}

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

/** Rows of `width` ids from flat `values`, rows [from, to). */
function idRows(values: Int32Array, from: number, to: number, width: number): number[][] {
  const out: number[][] = [];
  for (let s = from; s < to; s++) {
    const row: number[] = [];
    for (let j = s * width; j < (s + 1) * width; j++) row.push(values[j]!);
    out.push(row);
  }
  return out;
}

/** Volume-optimal cycles as result objects, in the arrays' order. */
function materializeCycles(cycles: VolumeOptimalCycles): VolumeOptimalCycleResult[] {
  const { dimension, births, deaths, found, method } = cycles;
  // Volume rows are (dimension + 2)-simplices of the ambient dimension n =
  // dimension + 1, boundary rows its (dimension + 1)-vertex facets.
  const ambientDim = dimension + 1;
  const out: VolumeOptimalCycleResult[] = [];
  for (let r = 0; r < births.length; r++) {
    out.push({
      dimension,
      birth: births[r]!,
      death: deaths[r]!,
      cycleVertices: Array.from(cycles.cycleVertices.subarray(cycles.cycleVertexOffsets[r]!, cycles.cycleVertexOffsets[r + 1]!)),
      cycleSimplices: idRows(cycles.boundaryVertices, cycles.boundaryOffsets[r]!, cycles.boundaryOffsets[r + 1]!, ambientDim),
      volumeSimplices: idRows(cycles.volumeVertices, cycles.volumeOffsets[r]!, cycles.volumeOffsets[r + 1]!, ambientDim + 1),
      found: found[r] === 1,
      method
    });
  }
  return out;
}

/** Rips representatives as objects, in pair order. */
function materializeRepresentatives(result: RipsRepresentatives): RipsRepresentative[] {
  const { pairs, pairIndex, simplexOffsets, vertexOffsets, vertices, coefficients } = result;
  const out: RipsRepresentative[] = [];
  for (let i = 0; i < pairIndex.length; i++) {
    const p = pairIndex[i]!;
    const dimension = pairs[3 * p]!;
    const size = dimension + 1;
    const simplices: number[][] = [];
    const coefs: number[] = [];
    let at = vertexOffsets[i]!;
    for (let s = simplexOffsets[i]!; s < simplexOffsets[i + 1]!; s++) {
      const simplex: number[] = [];
      for (let k = 0; k < size; k++) simplex.push(vertices[at++]!);
      simplices.push(simplex);
      coefs.push(coefficients[s]!);
    }
    const touched = Array.from(new Set(vertices.subarray(vertexOffsets[i]!, vertexOffsets[i + 1]!)));
    touched.sort((a, b) => a - b);
    out.push({
      pairIndex: p,
      dimension,
      birth: pairs[3 * p + 1]!,
      death: pairs[3 * p + 2]!,
      simplices,
      coefficients: coefs,
      vertices: touched
    });
  }
  return out;
}

/**
 * Objects from typed arrays, built only when asked for: a complex as
 * `{ vertices, filtration }[]` (same order, same vertex order); pairs as
 * `{ dimension, birth, death }[]`; volume-optimal cycles as
 * `VolumeOptimalCycleResult[]`; Rips representatives as
 * `RipsRepresentative[]` (in pair order; `materialize(result.pairs)` gives
 * their pairs).
 */
export function materialize(complex: FlatSimplices): Simplex[];
export function materialize(pairs: Float64Array): PersistencePair[];
export function materialize(cycles: VolumeOptimalCycles): VolumeOptimalCycleResult[];
export function materialize(representatives: RipsRepresentatives): RipsRepresentative[];
export function materialize(
  input: FlatSimplices | Float64Array | VolumeOptimalCycles | RipsRepresentatives
): Simplex[] | PersistencePair[] | VolumeOptimalCycleResult[] | RipsRepresentative[] {
  if (input instanceof Float64Array) {
    const pairs: PersistencePair[] = [];
    for (let i = 0; i + 2 < input.length; i += 3) {
      pairs.push({ dimension: input[i]!, birth: input[i + 1]!, death: input[i + 2]! });
    }
    return pairs;
  }
  if ('pairIndex' in input) return materializeRepresentatives(input);
  if ('births' in input) return materializeCycles(input);
  const n = input.filtrations.length;
  const out: Simplex[] = [];
  for (let i = 0; i < n; i++) {
    out.push({ vertices: simplexVertices(input, i), filtration: input.filtrations[i]! });
  }
  return out;
}

/**
 * A `{ vertices, filtration }[]` list as a flat complex (same order, vertex
 * lists as given): the inverse of `materialize()` on a complex, for feeding
 * object lists (hand-written ones, or ones kept from `materialize()`) to the
 * functions that take a complex. Vertex ids must be integers
 * that fit 32 bits and values numbers; anything else is refused here rather
 * than truncated by the Int32Array.
 */
export function flatten(simplices: Simplex[]): FlatSimplices {
  const refuse = (message: string): never => {
    throw Object.assign(new Error(message), { name: 'ValidationError' });
  };
  if (!Array.isArray(simplices)) refuse('flatten() takes an array of { vertices, filtration } simplices');
  const offsets = new Uint32Array(simplices.length + 1);
  let total = 0;
  for (let i = 0; i < simplices.length; i++) {
    const s = simplices[i] as Partial<Simplex> | undefined;
    if (!s || !Array.isArray(s.vertices)) refuse(`simplices[${i}].vertices must be an array of vertex ids`);
    if (typeof s!.filtration !== 'number') {
      refuse(`simplices[${i}].filtration must be a number, got ${String(s!.filtration)}`);
    }
    const vs = s!.vertices!;
    for (let j = 0; j < vs.length; j++) {
      const v = vs[j];
      if (!Number.isInteger(v) || v! < -2147483648 || v! > 2147483647) {
        refuse(`simplices[${i}].vertices[${j}] must be an integer in [-2147483648, 2147483647], got ${String(v)}`);
      }
    }
    total += vs.length;
    offsets[i + 1] = total;
  }
  const vertices = new Int32Array(total);
  const filtrations = new Float64Array(simplices.length);
  let at = 0;
  for (let i = 0; i < simplices.length; i++) {
    for (const v of simplices[i]!.vertices) vertices[at++] = v;
    filtrations[i] = simplices[i]!.filtration;
  }
  return { vertices, offsets, filtrations };
}

/**
 * The number of distinct vertex ids, the highest simplex dimension (-1 when
 * empty) and the count per dimension of a flat complex.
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
  let maxId = -1;
  let negative = false;
  for (let j = 0; j < vertices.length; j++) {
    const v = vertices[j]!;
    if (v > maxId) maxId = v;
    if (v < 0) negative = true;
  }
  let distinct = 0;
  if (!negative && maxId < 4 * vertices.length + 1024) {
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

/** The subset of the module a handle needs. */
export interface HandleModule {
  complexHandleSimplices(id: number): FlatSimplices;
  complexHandlePersistence(id: number, coeffField: number): { pairs?: Float64Array; empty?: boolean };
  complexHandleFree(id: number): boolean;
}

interface HandleToken {
  module: HandleModule;
  id: number;
}

/**
 * Safety net only. The wasm heap is invisible to the JS collector: a handle
 * object of a few dozen bytes can pin hundreds of MB of complex, and nothing
 * about that small object makes GC run sooner. So `dispose()` (or `using`) is
 * the contract; this registry frees what a caller forgot, at an unspecified
 * time, if the collector ever runs.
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
 * A complex held inside wasm. Persistence and simplices are computed from it
 * on demand; nothing crosses the boundary until asked for.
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
    ensureDisposeKeys(ComplexHandle.prototype, disposeThisHandle);
  }

  get disposed(): boolean {
    return this.module === null;
  }

  private live(): HandleModule {
    if (!this.module) throw new Error(`ComplexHandle ${this.id} has been disposed`);
    return this.module;
  }

  /** Persistence pairs of the held complex, `[dimension, birth, death] * m`. */
  persistence(coeffField: number = 2): Float64Array {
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
    return raw.pairs!;
  }

  /** The held complex as typed arrays (copied out now). */
  simplices(): FlatSimplices {
    const raw = this.live().complexHandleSimplices(this.id);
    return { vertices: raw.vertices, offsets: raw.offsets, filtrations: raw.filtrations };
  }

  /** Free the wasm-side complex. Idempotent. */
  dispose(): void {
    if (!this.module) return;
    const module = this.module;
    this.module = null;
    handleFinalizer?.unregister(this);
    handleFinalizerStats.disposed++;
    module.complexHandleFree(this.id);
  }
}

// `using handle = gudhi.buildRipsComplexHandle(...)` in every engine: the
// method sits under Symbol.for("Symbol.dispose"), where esbuild (Vite) and
// Babel output looks when the engine has no Symbol.dispose (released Safari),
// and under Symbol.dispose when the engine or a polyfill defines one; the
// constructor re-checks, so a polyfill that runs after this module loads
// still works. See src/dispose_keys.ts.
function disposeThisHandle(this: ComplexHandle): void {
  this.dispose();
}
ensureDisposeKeys(ComplexHandle.prototype, disposeThisHandle);
