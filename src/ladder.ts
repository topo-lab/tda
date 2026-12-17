/**
 * Persistence modules over commutative ladders CL(n), computed from data.
 *
 * Input is a *ladder filtration*: one simplicial complex in which every
 * simplex carries the column (1..n) at which it enters the LOWER row and the
 * column at which it enters the UPPER row (0 = never). The complex at vertex
 * `(c, r)` of CL(n) holds the simplices that entered row `r` at a column
 * `≤ c`; the upper row must contain the lower one and faces must enter no
 * later than their cofaces. This is the general model ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023), (5.1)).
 *
 * Two computations, both over GF(p) and both by zigzag persistence of
 * subcomplexes (the representation itself is never formed):
 *
 * - {@link decomposeCL4}: for CL(n), n ≤ 4, the exact indecomposable
 *   decomposition — on CL(4) the multiplicity of each of the 76
 *   indecomposables (55 intervals, 21 non-intervals N1…N21), from the ranks of
 *   the 76 alternating zigzag courses of the CL(4) course list
 *   ({@link cl4Catalogue}) and the inverse of their 76 × 76 matrix (§4.1); CL(1),
 *   CL(2) and CL(3) by extension by zero into CL(4), reported on CL(n).
 * - {@link intervalApproximation} and {@link connectedPersistenceDiagram}:
 *   for CL(n), the source-sink interval approximation δ (Definition 3.25,
 *   Remark 3.26) and the connected persistence diagram (Definitions 4.5,
 *   4.7) as a `topolab.cpd.v2` record
 *   (https://topolab.ai/tda/docs/guides/commutative-ladders/).
 *
 * The engine is a WebAssembly module separate from the package root's
 * (`@topolab/tda/ladder.wasm`). Call {@link load} once; the
 * functions are then plain calls. A bad argument throws a `TypeError` (wrong
 * type) or a `RangeError` (out of range) whose message names the parameter;
 * a failure inside the engine throws an `Error`. An allocation trap replaces the instance and throws `TOO_LARGE`; the
 * next call needs no `load()`. An empty-record trap remains an internal error.
 *
 * @packageDocumentation
 */

// @ts-ignore - the ladder module's glue (wasm-bindgen --target web), built with the module
import * as rawModule from '../dist/ladder/tda_ladder.js';
import { coeff as checkCoeff, int, isTyped, kind, options, points } from './check.js';
import type { Keys } from './check.js';
import { compileSource } from './source.js';
import type { LoadSource } from './source.js';
import type { PointCloud } from './check.js';

export type { PointCloud } from './check.js';

/** What the wasm-bindgen module exports, as this wrapper uses it. */
interface RawObject {
  free(): void;
  /** wasm-bindgen's: zeroes the pointer and unregisters the finalizer, JavaScript only. */
  __destroy_into_raw(): number;
}
interface RawApproximation extends RawObject {
  readonly intervals: Uint32Array;
  readonly compressed: Uint32Array;
  readonly delta: Int32Array;
  readonly deltaTilde: Int32Array;
}
interface RawDecomposition extends RawObject {
  readonly courseRanks: Uint32Array;
  readonly multiplicities: Uint32Array;
}
interface RawCatalogue extends RawObject {
  readonly names: string;
  readonly dimensionVectors: Uint32Array;
  readonly courseOffsets: Uint32Array;
  readonly courseLabels: Uint32Array;
  readonly courseIds: string;
  readonly courseRemarks: string;
}
interface RawClnCatalogue extends RawObject {
  readonly cl4Indices: Uint32Array;
  readonly names: string;
  readonly dimensionVectors: Uint32Array;
}
interface RawFiltration extends RawObject {
  readonly n: number;
  readonly offsets: Uint32Array;
  readonly vertices: Uint32Array;
  readonly lower: Uint32Array;
  readonly upper: Uint32Array;
}
interface RawLadder {
  initSync(input: { module: WebAssembly.Module }): unknown;
  version(): string;
  __ladder_unload(): void;
  __oom_status(): {epoch:number};
  intervalApproximation(
    n: number,
    offsets: Uint32Array,
    vertices: Uint32Array,
    lower: Uint32Array,
    upper: Uint32Array,
    q: number,
    p: number,
  ): RawApproximation;
  decomposeCL4(
    n: number,
    offsets: Uint32Array,
    vertices: Uint32Array,
    lower: Uint32Array,
    upper: Uint32Array,
    q: number,
    p: number,
  ): RawDecomposition;
  courseRank(
    n: number,
    offsets: Uint32Array,
    vertices: Uint32Array,
    lower: Uint32Array,
    upper: Uint32Array,
    labels: Uint32Array,
    q: number,
    p: number,
  ): number;
  cl4Catalogue(): RawCatalogue;
  clnCatalogue(n: number): RawClnCatalogue;
  ripsThinningModel(
    points: Float64Array,
    dim: number,
    inLower: Uint8Array,
    thresholds: Float64Array,
    maxDim: number,
  ): RawFiltration;
}

export type { LoadSource };

const raw = rawModule as unknown as RawLadder;

/** The load in progress or done, `null` when none is. */
let ready: Promise<void> | null = null;
/** Only needed to share identical sources while a load is pending. */
let readySource: LoadSource | undefined;
/** Settles when the last load started has settled: a new load waits for it. */
let settled: Promise<unknown> = Promise.resolve();
let loaded = false;
/** Incremented by every `unload()`, so a load it overtook drops its instance. */
let generation = 0;

/**
 * Load the engine. Without `source` it is read from `ladder.wasm` next to
 * the package's code (`@topolab/tda/ladder.wasm`): from the file in
 * Node, by `fetch` in a browser, where bundlers that understand
 * `new URL(…, import.meta.url)` resolve it. Nothing is written to
 * `globalThis`.
 *
 * Concurrent calls behave as the root module's `load` does. Once the engine
 * is loaded, `load` returns the same resolved promise and ignores `source`.
 * While a load is in progress, a call with the same `source` (the same
 * value, or none both times) shares that load and its outcome. A call with
 * another `source` waits for the load in progress: if it succeeds, the call
 * resolves too, without using its own `source`; if it fails, the call does
 * not share that failure but loads from its own `source`. A failed load is
 * not kept, so a later call can retry with a corrected source;
 * {@link unload} rejects every load in progress.
 */
export function load(source?: LoadSource): Promise<void> {
  if (ready && !loaded && !Object.is(source, readySource)) {
    const mine = generation;
    const overtaken = () => new Error('@topolab/tda/ladder: unload() was called while load() was in progress');
    return ready.then(
      () => {
        if (mine !== generation) throw overtaken();
      },
      () => {
        if (mine !== generation) throw overtaken();
        return load(source);
      }
    );
  }
  if (!ready) {
    readySource = source;
    const mine = generation;
    const p = settled
      .then(() =>
        compileSource(source, () => new URL('./ladder/tda_ladder_bg.wasm', import.meta.url), {
          exports: ['version', 'intervalApproximation', '__oom_record'],
          file: 'ladder.wasm',
          pkg: '@topolab/tda/ladder'
        })
      )
      // The glue's initSync instantiates a compiled module without reading
      // the global Request, Response or fetch.
      .then((module) => {
        raw.initSync({ module });
      })
      .then(
        () => {
          if (mine !== generation) {
            // unload() ran while this load was in flight: it wins
            raw.__ladder_unload();
            throw new Error('@topolab/tda/ladder: unload() was called while load() was in progress');
          }
          readySource = undefined;
          loaded = true;
        },
        (e: unknown) => {
          if (mine === generation) {
            readySource = undefined;
            ready = null;
          }
          throw e;
        }
      );
    ready = p;
    settled = p.catch(() => undefined);
  }
  return ready;
}

/**
 * Drop the engine, so that its memory can be reclaimed. Results already
 * returned are copies and stay valid; functions that need the engine throw
 * until {@link load} is called again; a load in progress rejects.
 */
export function unload(): void {
  generation++;
  readySource = undefined;
  ready = null;
  if (!loaded) return;
  loaded = false;
  catalogue = null;
  clnCatalogues.clear();
  // JavaScript only: the glue forgets its instance (no call into it).
  raw.__ladder_unload();
}

/** Whether the engine is loaded (a {@link load} has resolved and no {@link unload} followed). */
export function isLoaded(): boolean {
  return loaded;
}

function engine(): RawLadder {
  if (!loaded) throw new Error('@topolab/tda/ladder is not loaded: await load() first');
  return raw;
}

/**
 * Run `f` on the engine. The engine refuses input it does not accept with a
 * message starting "invalid input:" (a `RangeError` here); any other failure
 * stays an `Error`.
 */
function run<T>(f: (r: RawLadder) => T): T {
  const r = engine();
  try {
    return f(r);
  } catch (e) {
    if (e instanceof Error && e.message.startsWith('invalid input:')) throw new RangeError(e.message);
    throw e;
  }
}

/** The version of the loaded engine (equal to the package's). */
export function version(): string {
  return run((r) => r.version());
}

// ---------------------------------------------------------------------------
// Input
// ---------------------------------------------------------------------------

/**
 * A ladder filtration on CL(n). Give the simplices either as vertex lists
 * (`simplices`) or flat (`offsets` of length count + 1 starting at 0, and the
 * concatenated `vertices`), each simplex's vertices in any order (the engine
 * sorts them; a vertex listed twice is a `RangeError`). `lower[i]` /
 * `upper[i]` is the column (1..n) at which simplex `i` enters the lower /
 * upper row, 0 for never.
 */
export interface LadderFiltration {
  readonly n: number;
  readonly simplices?: ReadonlyArray<ReadonlyArray<number>>;
  readonly offsets?: ArrayLike<number>;
  readonly vertices?: ArrayLike<number>;
  readonly lower: ArrayLike<number>;
  readonly upper: ArrayLike<number>;
}

/** A ladder filtration in the flat form the engine takes and returns. */
export interface FlatLadderFiltration extends LadderFiltration {
  readonly offsets: Uint32Array;
  readonly vertices: Uint32Array;
  readonly lower: Uint32Array;
  readonly upper: Uint32Array;
}

/** Homology dimension and coefficient field. */
export interface LadderOptions {
  /** The homology dimension q, an integer from 0 to 61 (a simplex has at most 64 vertices). Required. */
  readonly dim: number;
  /** The prime p of the coefficient field GF(p), from 2 to `2^31 − 1`. Default 2. */
  readonly coeff?: number;
}

const LADDER_KEYS: Keys<LadderOptions> = { dim: true, coeff: true };

/** An entry of an integer array, named `name` in messages: an integer from 0 to 2^32 - 1. */
function entry(v: unknown, name: string): number {
  if (typeof v !== 'number') throw new TypeError(`${name} must be a number, got ${kind(v)}`);
  if (!Number.isInteger(v) || v < 0 || v > 0xffffffff) {
    throw new RangeError(`${name} must be an integer from 0 to 4294967295, got ${v}`);
  }
  return v;
}

/** An array-like (an array or a typed array) or a `TypeError` saying what `name` must be. */
function arrayLike(v: unknown, name: string, what: string): ArrayLike<unknown> {
  if (v === null || typeof v !== 'object' || typeof (v as ArrayLike<unknown>).length !== 'number') {
    throw new TypeError(`${name} must be ${what}, got ${kind(v)}`);
  }
  return v as ArrayLike<unknown>;
}

function u32(name: string, values: ArrayLike<number>): Uint32Array {
  if (isTyped(values, 'Uint32Array')) return values;
  arrayLike(values, name, 'an array of integers');
  const out = new Uint32Array(values.length);
  for (let i = 0; i < values.length; i++) out[i] = entry(values[i], `${name}[${i}]`);
  return out;
}

/** The flat form of a filtration (no copy when it already is flat). */
export function flattenLadderFiltration(f: LadderFiltration): FlatLadderFiltration {
  if (f === null || typeof f !== 'object') throw new TypeError(`filtration must be a ladder filtration, got ${kind(f)}`);
  int(f.n, 'n', 1);
  let offsets: Uint32Array;
  let vertices: Uint32Array;
  if (f.simplices !== undefined) {
    // Entries are named by the caller's own indices (`simplices[2][1]`).
    const simplices = arrayLike(f.simplices, 'simplices', 'an array of vertex lists');
    offsets = new Uint32Array(simplices.length + 1);
    for (let i = 0; i < simplices.length; i++) {
      const s = arrayLike(simplices[i], `simplices[${i}]`, 'an array of vertex ids');
      offsets[i + 1] = offsets[i]! + s.length;
    }
    vertices = new Uint32Array(offsets[simplices.length]!);
    for (let i = 0; i < simplices.length; i++) {
      const s = simplices[i] as ArrayLike<unknown>;
      for (let j = 0; j < s.length; j++) vertices[offsets[i]! + j] = entry(s[j], `simplices[${i}][${j}]`);
    }
  } else if (f.offsets && f.vertices) {
    offsets = u32('offsets', f.offsets);
    vertices = u32('vertices', f.vertices);
  } else {
    throw new TypeError('filtration must give its simplices as `simplices` or as `offsets` and `vertices`');
  }
  return { n: f.n, offsets, vertices, lower: u32('lower', f.lower), upper: u32('upper', f.upper) };
}

function ladderOptions(opts: LadderOptions, fn: string): { q: number; p: number } {
  const o = options<LadderOptions>(opts, fn, LADDER_KEYS);
  return { q: int(o.dim, 'dim', 0, 61), p: checkCoeff(o.coeff) };
}

/**
 * Reads a result object and frees it. If the instance traps while the
 * object is read (its getters copy out of the instance), the object is
 * abandoned with `__destroy_into_raw()` (no free() in the trapped instance,
 * whose borrow of the object the abort may have left set, and no finalizer
 * left to run later) and the engine is dropped.
 */
function take<T extends RawObject, R>(obj: T, read: (o: T) => R): R {
  let out: R;
  const epoch = raw.__oom_status().epoch;
  try {
    out = read(obj);
  } catch (e) {
    if (raw.__oom_status().epoch !== epoch) {
      obj.__destroy_into_raw();
      throw e;
    }
    if (e instanceof WebAssembly.RuntimeError) {
      obj.__destroy_into_raw();
      throw e;
    }
    obj.free();
    throw e;
  }
  obj.free();
  return out;
}

// ---------------------------------------------------------------------------
// Intervals of CL(n)
// ---------------------------------------------------------------------------

/**
 * An interval of CL(n), (4.2): a run `[birth, last]` in the upper row, the
 * lower row, or both with `upper.birth ≤ lower.birth ≤ upper.last ≤
 * lower.last`. Ends are INCLUSIVE.
 */
export interface LadderInterval {
  readonly upper: readonly [birth: number, last: number] | null;
  readonly lower: readonly [birth: number, last: number] | null;
}

/** A row of an interval: `null`, or `[birth, last]` with `1 ≤ birth ≤ last` integers. */
function span(v: unknown, name: string): readonly [number, number] | null {
  if (v === null) return null;
  if (!Array.isArray(v) || v.length !== 2) throw new TypeError(`${name} must be null or a [birth, last] pair, got ${kind(v)}`);
  const [b, d] = [int(v[0], `${name}[0]`, 1, 0xffffffff), int(v[1], `${name}[1]`, 1, 0xffffffff)];
  if (b > d) throw new RangeError(`${name} must have birth <= last, got [${b}, ${d}]`);
  return [b, d];
}

/** The checks of a {@link LadderInterval}: one row or two, and for two rows the order (4.2). */
function checkInterval(iv: unknown, name: string): LadderInterval {
  if (iv === null || typeof iv !== 'object') throw new TypeError(`${name} must be a ladder interval { upper, lower }, got ${kind(iv)}`);
  const { upper, lower } = iv as LadderInterval;
  const up = span(upper, `${name}.upper`);
  const low = span(lower, `${name}.lower`);
  if (up === null && low === null) throw new RangeError(`${name} must have an upper row, a lower row or both`);
  if (up && low && !(up[0] <= low[0] && low[0] <= up[1] && up[1] <= low[1])) {
    throw new RangeError(
      `${name} = [${up[0]},${up[1]}]_2 ⊔ [${low[0]},${low[1]}]_1 is not an interval of CL(n): (4.2) needs upper birth <= lower birth <= upper last <= lower last`
    );
  }
  return { upper: up, lower: low };
}

/** `[b,d]_1`, `[b,d]_2` or `[b2,d2]_2 ⊔ [b1,d1]_1`; a value that is not a {@link LadderInterval} is a `TypeError` or `RangeError`. */
export function intervalName(iv: LadderInterval): string {
  const { upper, lower } = checkInterval(iv, 'iv');
  const parts: string[] = [];
  if (upper) parts.push(`[${upper[0]},${upper[1]}]_2`);
  if (lower) parts.push(`[${lower[0]},${lower[1]}]_1`);
  return parts.join(' ⊔ ');
}

function intervalsFrom(flat: Uint32Array): LadderInterval[] {
  const out: LadderInterval[] = [];
  for (let i = 0; i < flat.length; i += 4) {
    const [b2, d2, b1, d1] = [flat[i]!, flat[i + 1]!, flat[i + 2]!, flat[i + 3]!];
    out.push({ upper: b2 === 0 ? null : [b2, d2], lower: b1 === 0 ? null : [b1, d1] });
  }
  return out;
}

// ---------------------------------------------------------------------------
// Interval approximation and the connected persistence diagram
// ---------------------------------------------------------------------------

/** The source-sink interval approximation of the homology in degree `q` (arrays in interval order). */
export interface IntervalApproximation {
  readonly n: number;
  /** The homology dimension. */
  readonly dim: number;
  /** The prime of the coefficient field. */
  readonly coeff: number;
  /** Every interval of CL(n): `[b,d]_1`, `[b,d]_2`, then two-row, each lexicographic. */
  readonly intervals: readonly LadderInterval[];
  /** `c^ξss(I)`: the ξss-compressed multiplicity (Definition 3.16). */
  readonly compressed: Uint32Array;
  /** `δ(I)`: the interval approximation (Definition 3.25); may be negative. */
  readonly delta: Int32Array;
  /** δ̃ on a one-row interval gives the corresponding diagram multiplicity. See [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023), Definition 4.5 and Proposition 4.6. */
  readonly deltaTilde: Int32Array;
  /** A negative δ: by Proposition 6.2 the module has a non-interval summand. */
  readonly hasNegative: boolean;
}

/**
 * The source-sink interval approximation of the homology in degree `q` of a ladder filtration,
 * from `n(n+1)/2` zigzag persistence computations.
 */
export function intervalApproximation(f: LadderFiltration, opts: LadderOptions): IntervalApproximation {
  const flat = flattenLadderFiltration(f);
  const { q, p } = ladderOptions(opts, 'intervalApproximation');
  return take(run((r) => r.intervalApproximation(flat.n, flat.offsets, flat.vertices, flat.lower, flat.upper, q, p)), (a) => {
    const delta = a.delta;
    return {
      n: flat.n,
      dim: q,
      coeff: p,
      intervals: intervalsFrom(a.intervals),
      compressed: a.compressed,
      delta,
      deltaTilde: a.deltaTilde,
      hasNegative: delta.some((x) => x < 0),
    };
  });
}

/** A point of `topolab.cpd.v2`: `(birth, death)` with death EXCLUSIVE. */
export interface CpdPointV2 {
  readonly id: string;
  readonly birth: number;
  readonly death: number;
  readonly multiplicity: number;
  readonly note: string | null;
}

/** A line segment of `topolab.cpd.v2`, endpoints by coordinate. */
export interface CpdLineSegmentV2 {
  readonly id: string;
  readonly upper: { readonly birth: number; readonly death: number };
  readonly lower: { readonly birth: number; readonly death: number };
  readonly multiplicity: number;
  readonly note: string | null;
}

/** The versioned record uses an exclusive right endpoint, one greater than the last included column. The `topolab.cpd.v2` record contains the connected persistence diagram with line segments between the rows (https://topolab.ai/tda/docs/guides/commutative-ladders/). */
export interface CpdRecordV2 {
  readonly schema: 'topolab.cpd.v2';
  readonly title: string;
  /** `true` when the multiplicities were invented rather than computed from data. */
  readonly synthetic: boolean;
  readonly provenance: string;
  readonly generator: string;
  readonly citation: string;
  readonly ladder: { readonly length: number; readonly orientation: string; readonly rows: Readonly<Record<string, string>> };
  readonly homologyDimension: number;
  readonly essentialAssignment: string;
  readonly death: { readonly convention: 'exclusive'; readonly note: string };
  readonly lifetime: string;
  readonly multiplicity: string;
  readonly upper: readonly CpdPointV2[];
  readonly lower: readonly CpdPointV2[];
  readonly lineSegments: readonly CpdLineSegmentV2[];
}

/** What a record says about its data; everything else is filled in. */
export interface CpdRecordMeta {
  /** A non-empty title. */
  readonly title: string;
  /** One non-empty sentence: where the numbers came from (data set, model, thresholds). */
  readonly provenance: string;
  /** What each row is, e.g. `{ 1: 'the thinned cloud', 2: 'the full cloud' }`: the keys `'1'` and `'2'`, each a non-empty string; a row left out keeps its default, the lower row (1) or the upper row (2). */
  readonly rows?: Readonly<Record<string, string>>;
  /** What wrote the record. Default: this function and the package version. */
  readonly generator?: string;
  /** `true` when the multiplicities were invented rather than computed from data (an example). Default `false`. */
  readonly synthetic?: boolean;
}

const META_KEYS: Keys<CpdRecordMeta> = { title: true, provenance: true, rows: true, generator: true, synthetic: true };

/** A non-empty string. */
function text(v: unknown, name: string): string {
  if (typeof v !== 'string') throw new TypeError(`${name} must be a string, got ${kind(v)}`);
  if (v.trim() === '') throw new RangeError(`${name} must not be empty`);
  return v;
}

/** The checks of an {@link IntervalApproximation} as {@link connectedPersistenceDiagram} reads it. */
function checkApproximation(a: unknown): IntervalApproximation {
  if (a === null || typeof a !== 'object') throw new TypeError(`a must be an interval approximation, got ${kind(a)}`);
  const x = a as IntervalApproximation;
  const n = int(x.n, 'a.n', 2);
  int(x.dim, 'a.dim', 0);
  int(x.coeff, 'a.coeff', 2);
  if (!Array.isArray(x.intervals)) throw new TypeError(`a.intervals must be an array of ladder intervals, got ${kind(x.intervals)}`);
  if (!isTyped(x.deltaTilde, 'Int32Array')) throw new TypeError(`a.deltaTilde must be an Int32Array, got ${kind(x.deltaTilde)}`);
  if (x.deltaTilde.length !== x.intervals.length) {
    throw new RangeError(`a.deltaTilde must have one entry per interval (${x.intervals.length}), got length ${x.deltaTilde.length}`);
  }
  x.intervals.forEach((iv, i) => {
    const { upper, lower } = checkInterval(iv, `a.intervals[${i}]`);
    if ((upper && upper[1] > n) || (lower && lower[1] > n)) throw new RangeError(`a.intervals[${i}] leaves CL(${n})`);
  });
  return x;
}

const CITATION =
  'Hiraoka, Nakashima, Obayashi, Xu, "Refinement of Interval Approximations for Fully Commutative Quivers", arXiv:2310.03649: ' +
  'Definition 3.16 (ξ-compressed multiplicity), Example 3.14 and Remark 4.9 (source-sink assignment ξss), Definition 3.25 and ' +
  'Remark 3.26 (interval approximation by Möbius inversion), Definition 4.5 (δ̃), Definition 4.7 (connected persistence diagram), ' +
  'Proposition 4.6 (rows are the row diagrams), Proposition 6.2 (a negative multiplicity witnesses a non-interval summand), (4.2).';

/**
 * The connected persistence diagram (Definition 4.7) as a `topolab.cpd.v2`
 * record. Points carry EXCLUSIVE deaths: the interval `[b, d]` of a row is
 * the point `(b, d + 1)`, and a two-row interval `[b2,d2]_2 ⊔ [b1,d1]_1` is
 * the line segment from `(b2, d2 + 1)` to `(b1, d1 + 1)`. Zero multiplicities are
 * omitted. Line segment multiplicities can be negative. `a` is what {@link intervalApproximation}
 * returns (a ladder of length at least 2: CL(1) has no diagram); `meta` is
 * checked as {@link CpdRecordMeta} describes, an unknown key included.
 */
export function connectedPersistenceDiagram(a: IntervalApproximation, meta: CpdRecordMeta): CpdRecordV2 {
  checkApproximation(a);
  if (meta === undefined) throw new TypeError('meta must be an object, got undefined');
  const m = options<CpdRecordMeta>(meta, 'connectedPersistenceDiagram', META_KEYS, 'meta', '', 'meta field');
  const title = text(m.title, 'meta.title');
  const provenance = text(m.provenance, 'meta.provenance');
  const generator = m.generator === undefined ? undefined : text(m.generator, 'meta.generator');
  if (m.synthetic !== undefined && typeof m.synthetic !== 'boolean') {
    throw new TypeError(`meta.synthetic must be a boolean, got ${kind(m.synthetic)}`);
  }
  let rows: Readonly<Record<string, string>> = { 1: 'the lower row', 2: 'the upper row' };
  if (m.rows !== undefined) {
    if (m.rows === null || typeof m.rows !== 'object' || Array.isArray(m.rows)) {
      throw new TypeError(`meta.rows must be an object { 1: string, 2: string }, got ${kind(m.rows)}`);
    }
    for (const [k, v] of Object.entries(m.rows)) {
      if (k !== '1' && k !== '2') throw new RangeError(`meta.rows may only describe rows "1" and "2", got "${k}"`);
      text(v, `meta.rows[${k}]`);
    }
    // A row the caller does not describe keeps its default description.
    rows = { ...rows, ...m.rows };
  }
  const upper: CpdPointV2[] = [];
  const lower: CpdPointV2[] = [];
  const lineSegments: CpdLineSegmentV2[] = [];
  a.intervals.forEach((iv, i) => {
    const k = a.deltaTilde[i]!;
    if (k === 0) return;
    if (iv.upper && iv.lower) {
      lineSegments.push({
        id: '',
        upper: { birth: iv.upper[0], death: iv.upper[1] + 1 },
        lower: { birth: iv.lower[0], death: iv.lower[1] + 1 },
        multiplicity: k,
        note: k < 0 ? 'negative: by Proposition 6.2 the module has a summand that is not an interval' : null,
      });
    } else {
      const row = (iv.upper ?? iv.lower)!;
      (iv.upper ? upper : lower).push({ id: '', birth: row[0], death: row[1] + 1, multiplicity: k, note: null });
    }
  });
  const byPoint = (x: { birth: number; death: number }, y: { birth: number; death: number }) => x.birth - y.birth || x.death - y.death;
  upper.sort(byPoint);
  lower.sort(byPoint);
  lineSegments.sort((x, y) => byPoint(x.upper, y.upper) || byPoint(x.lower, y.lower));
  const ids = <T extends { id: string }>(list: T[], prefix: string): T[] => list.map((x, k) => ({ ...x, id: `${prefix}${k + 1}` }));
  const n = a.n;
  return {
    schema: 'topolab.cpd.v2',
    title,
    synthetic: m.synthetic ?? false,
    provenance,
    generator: generator ?? `@topolab/tda/ladder ${version()} (connectedPersistenceDiagram)`,
    citation: CITATION,
    ladder: {
      length: n,
      orientation: `equi-oriented CL(${n}): arrows point right along each row and up from row 1 to row 2`,
      rows,
    },
    homologyDimension: a.dim,
    essentialAssignment: 'source-sink ξss (Example 3.14, Remark 4.9)',
    death: {
      convention: 'exclusive',
      note: `A point (b, d) records the interval [b, d−1]: the class is present at every ladder index from b through d−1 and absent at d. Deaths therefore run to n+1 = ${n + 1} for a class present at the last index.`,
    },
    lifetime: 'death − birth, in ladder indices: the number of indices at which the class is present.',
    multiplicity: `Computed over GF(${a.coeff}). A point's multiplicity is δ̃ of its one-row interval, which by Proposition 4.6 is the multiplicity in that row's persistence diagram; a line segment's is δ of its two-row interval and may be negative, which by Proposition 6.2 witnesses a summand that is not an interval.`,
    upper: ids(upper, 'u'),
    lower: ids(lower, 'l'),
    lineSegments: ids(lineSegments, 'k'),
  };
}

// ---------------------------------------------------------------------------
// CL(n), n ≤ 4: the exact decomposition
// ---------------------------------------------------------------------------

/** One of the 76 indecomposables of CL(4). */
export interface CL4Indecomposable {
  /** `[b,d]_1`, `[b,d]_2`, `[b2,d2]_2 ⊔ [b1,d1]_1`, or `N1` … `N21` ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023), Fig. 15). */
  readonly name: string;
  /** The interval, or null for a non-interval N_k. */
  readonly interval: LadderInterval | null;
  /** Dimensions at the 8 vertices, index `(row − 1)·4 + column − 1`. */
  readonly dimensionVector: readonly number[];
}

/** One of the 76 alternating zigzag courses of the CL(4) course list. */
export interface CL4Course {
  readonly id: string;
  readonly remark: string;
  /** Labels as `[column, row]`, alternating forward/backward from the first arrow. */
  readonly labels: ReadonlyArray<readonly [column: number, row: number]>;
}

let catalogue: { indecomposables: CL4Indecomposable[]; courses: CL4Course[] } | null = null;

/** The 76 indecomposables (decomposition order) and the 76 courses. */
export function cl4Catalogue(): { readonly indecomposables: readonly CL4Indecomposable[]; readonly courses: readonly CL4Course[] } {
  if (!catalogue) {
    catalogue = take(run((r) => r.cl4Catalogue()), (c) => {
      const names = c.names.split('\n');
      const dv = c.dimensionVectors;
      const indecomposables = names.map((name, k) => ({
        name,
        interval: parseIntervalName(name),
        dimensionVector: Array.from(dv.subarray(8 * k, 8 * k + 8)),
      }));
      const ids = c.courseIds.split('\n');
      const remarks = c.courseRemarks.split('\n');
      const off = c.courseOffsets;
      const lab = c.courseLabels;
      const courses = ids.map((id, i) => {
        const labels: Array<readonly [number, number]> = [];
        for (let k = off[i]!; k < off[i + 1]!; k++) labels.push([lab[2 * k]!, lab[2 * k + 1]!] as const);
        return { id, remark: remarks[i]!, labels };
      });
      return { indecomposables, courses };
    });
  }
  return catalogue;
}

/**
 * An indecomposable representation of the equioriented commutative ladder CL(n). This catalogue covers 1 ≤ n ≤ 4.
 * The catalogue uses extension by zero into
 * CL(4) (the first `4 − n` columns padded with zero spaces).
 */
export interface CLnIndecomposable {
  /**
   * The name on CL(n): an interval in CL(n) columns (`[b,d]_1`, `[b,d]_2`,
   * `[b2,d2]_2 ⊔ [b1,d1]_1`); a non-interval is `N1` … `N21` on CL(4) and, for
   * n < 4, `N[upper row/lower row]` by its CL(n) dimension vector — CL(3) has
   * two, `N[121/011]` and `N[110/121]` ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023), Remark 6.1); CL(1) and
   * CL(2) have none.
   */
  readonly name: string;
  /** The interval in CL(n) coordinates, or null for a non-interval. */
  readonly interval: LadderInterval | null;
  /** Dimensions on CL(n), index `(row − 1)·n + column − 1`. */
  readonly dimensionVector: readonly number[];
  /** Index of the extension by zero in {@link cl4Catalogue}`().indecomposables`. */
  readonly cl4Index: number;
  /** Name of the extension by zero on CL(4). */
  readonly cl4Name: string;
}

const clnCatalogues = new Map<number, CLnIndecomposable[]>();

function parseIntervalName(name: string): LadderInterval | null {
  if (name.startsWith('N')) return null;
  let upper: [number, number] | null = null;
  let lower: [number, number] | null = null;
  for (const r of name.matchAll(/\[(\d+),(\d+)\]_(\d)/g)) {
    const span: [number, number] = [Number(r[1]), Number(r[2])];
    if (r[3] === '2') upper = span;
    else lower = span;
  }
  return { upper, lower };
}

/**
 * The indecomposables of CL(n), `n ≤ 4`, in the order of their extensions by
 * zero in {@link cl4Catalogue} — 3, 11, 29 and 76 of them for n = 1…4.
 */
export function clnCatalogue(n: number): readonly CLnIndecomposable[] {
  int(n, 'n', 1, 4);
  let cat = clnCatalogues.get(n);
  if (!cat) {
    const cl4Names = cl4Catalogue().indecomposables.map((x) => x.name);
    cat = take(run((r) => r.clnCatalogue(n)), (c) => {
      const names = c.names.split('\n');
      return names.map((name, i) => ({
        name,
        interval: parseIntervalName(name),
        dimensionVector: Array.from(c.dimensionVectors.subarray(2 * n * i, 2 * n * (i + 1))),
        cl4Index: c.cl4Indices[i]!,
        cl4Name: cl4Names[c.cl4Indices[i]!]!,
      }));
    });
    clnCatalogues.set(n, cat);
  }
  return cat;
}

/** The decomposition of the homology in degree `q` of a ladder filtration on CL(n), `n ≤ 4`. */
export interface CL4Decomposition {
  /** The ladder length of the input, 1 … 4. */
  readonly n: number;
  /** The homology dimension. */
  readonly dim: number;
  /** The prime of the coefficient field. */
  readonly coeff: number;
  /** The 76 course ranks (of the extension by zero when n < 4), in the order of {@link cl4Catalogue}`().courses`. */
  readonly courseRanks: Uint32Array;
  /** The 76 multiplicities on CL(4), in the order of {@link cl4Catalogue}`().indecomposables`. */
  readonly multiplicities: Uint32Array;
  /** The summands with non-zero multiplicity, named and placed on CL(n) (with their CL(4) names). */
  readonly summands: ReadonlyArray<CLnIndecomposable & { readonly multiplicity: number }>;
  readonly isIntervalDecomposable: boolean;
}

/**
 * The exact indecomposable decomposition of the degree-`q` homology over GF(p) of a ladder
 * filtration on CL(n), `n ≤ 4`: 76 zigzag persistence computations (one per
 * course), then `d = A⁻¹ r` solved exactly. For `n < 4` the filtration is
 * extended by zero into CL(4) — every entry column shifted by `4 − n`, so the
 * first `4 − n` columns are empty — and the summands are mapped back to CL(n)
 * by dropping those columns. The embedding is exact: extension by zero is
 * fully faithful, so it preserves indecomposability and multiplicities, and
 * the engine checks that no summand meets the padded columns. The engine
 * refuses (throws) rather than return a non-integral or negative
 * multiplicity.
 */
export function decomposeCL4(f: LadderFiltration, opts: LadderOptions): CL4Decomposition {
  const flat = flattenLadderFiltration(f);
  if (flat.n > 4)
    throw new RangeError(`n must be at most 4 (CL(1)…CL(3) embed in CL(4)), got ${flat.n}`);
  const { q, p } = ladderOptions(opts, 'decomposeCL4');
  const { courseRanks, multiplicities } = take(
    run((r) => r.decomposeCL4(flat.n, flat.offsets, flat.vertices, flat.lower, flat.upper, q, p)),
    (d) => ({ courseRanks: d.courseRanks, multiplicities: d.multiplicities }),
  );
  const summands = clnCatalogue(flat.n).flatMap((x) => {
    const m = multiplicities[x.cl4Index]!;
    return m > 0 ? [{ ...x, multiplicity: m }] : [];
  });
  const listed = summands.reduce((acc, s) => acc + s.multiplicity, 0);
  const total = multiplicities.reduce((acc, m) => acc + m, 0);
  if (listed !== total) throw new Error('@topolab/tda/ladder: a summand meets the padded columns (engine bug)');
  return {
    n: flat.n,
    dim: q,
    coeff: p,
    courseRanks,
    multiplicities,
    summands,
    isIntervalDecomposable: summands.every((s) => s.interval !== null),
  };
}

/**
 * The course function (4.1) of the degree-`q` homology: the multiplicity of the longest
 * interval in the tour along an alternating zigzag course, labels as
 * `[column, row]` (`F(1) → F(2) ← F(3) → …`). One zigzag computation.
 */
export function courseRank(
  f: LadderFiltration,
  labels: ReadonlyArray<readonly [number, number]>,
  opts: LadderOptions,
): number {
  const flat = flattenLadderFiltration(f);
  const { q, p } = ladderOptions(opts, 'courseRank');
  if (!Array.isArray(labels)) throw new TypeError(`labels must be an array of [column, row] pairs, got ${kind(labels)}`);
  // Entries are named by the caller's own indices (`labels[1][0]`).
  const lab = new Uint32Array(2 * labels.length);
  for (let i = 0; i < labels.length; i++) {
    const label = arrayLike(labels[i], `labels[${i}]`, 'a [column, row] pair');
    if (label.length !== 2) throw new RangeError(`labels[${i}] must be a [column, row] pair, got length ${label.length}`);
    for (let j = 0; j < 2; j++) lab[2 * i + j] = entry(label[j], `labels[${i}][${j}]`);
  }
  return run((r) => r.courseRank(flat.n, flat.offsets, flat.vertices, flat.lower, flat.upper, lab, q, p));
}

// ---------------------------------------------------------------------------
// A model: nested point clouds
// ---------------------------------------------------------------------------

/** Options of {@link ripsThinningModel}. */
export interface RipsThinningModelOptions {
  /** Whether each point survives the thinning (is in the lower row's cloud), one entry per point: `true` or `1` to keep it, `false` or `0`. Required. */
  readonly keep: ArrayLike<boolean | number>;
  /** The edge lengths `ℓ_1 < … < ℓ_n`, finite, non-negative and strictly increasing: a simplex enters at the first `ℓ_i` at least its diameter (its longest edge). Required. */
  readonly edgeLengths: ArrayLike<number>;
  /** The largest simplex dimension built (degree `q` needs `q + 1`), an integer from 0 to 8. Default 2. */
  readonly maxSimplexDim?: number;
}

const RIPS_THINNING_KEYS: Keys<RipsThinningModelOptions> = { keep: true, edgeLengths: true, maxSimplexDim: true };

/**
 * The thinning model ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023), §5.2) with Vietoris–Rips complexes:
 * the upper row is the Rips filtration of the cloud, the lower row the Rips
 * filtration of the points kept, both at the given edge lengths. Rips of a
 * subset is the full subcomplex of Rips of the whole cloud, so the rows
 * nest.
 */
export function ripsThinningModel(cloud: PointCloud, opts: RipsThinningModelOptions): FlatLadderFiltration {
  engine();
  const o = options<RipsThinningModelOptions>(opts, 'ripsThinningModel', RIPS_THINNING_KEYS);
  const n = points(cloud, 'points', { squaredDistances: true });
  const keep = o.keep;
  if (keep === null || typeof keep !== 'object' || typeof keep.length !== 'number') {
    throw new TypeError(`keep must be an array of booleans, got ${kind(keep)}`);
  }
  if (keep.length !== n) throw new RangeError(`keep must have one entry per point (${n}), got length ${keep.length}`);
  const inLower = new Uint8Array(n);
  for (let i = 0; i < n; i++) {
    const k = keep[i];
    if (k !== true && k !== false && k !== 0 && k !== 1) {
      throw new TypeError(`keep[${i}] must be a boolean (or 0 or 1), got ${kind(k)}`);
    }
    inLower[i] = k ? 1 : 0;
  }
  const lengths = o.edgeLengths;
  if (lengths === null || typeof lengths !== 'object' || typeof lengths.length !== 'number') {
    throw new TypeError(`edgeLengths must be an array of numbers, got ${kind(lengths)}`);
  }
  const edgeLengths = new Float64Array(lengths.length);
  for (let i = 0; i < lengths.length; i++) {
    const x = lengths[i];
    if (typeof x !== 'number') throw new TypeError(`edgeLengths[${i}] must be a number, got ${kind(x)}`);
    edgeLengths[i] = x;
  }
  if (edgeLengths.length === 0) throw new RangeError('edgeLengths must hold at least one edge length');
  for (let i = 0; i < edgeLengths.length; i++) {
    if (!Number.isFinite(edgeLengths[i])) throw new RangeError(`edgeLengths[${i}] must be finite, got ${edgeLengths[i]}`);
    if (!(edgeLengths[i]! >= 0)) throw new RangeError(`edgeLengths[${i}] must be non-negative, got ${edgeLengths[i]}`);
    if (i > 0 && !(edgeLengths[i]! > edgeLengths[i - 1]!)) {
      throw new RangeError(`edgeLengths must be strictly increasing, but edgeLengths[${i}] = ${edgeLengths[i]} follows ${edgeLengths[i - 1]}`);
    }
  }
  const maxSimplexDim = o.maxSimplexDim === undefined ? 2 : int(o.maxSimplexDim, 'maxSimplexDim', 0, 8);
  return take(run((e) => e.ripsThinningModel(cloud.coords, cloud.d, inLower, edgeLengths, maxSimplexDim)), (r) => ({
    n: r.n,
    offsets: r.offsets,
    vertices: r.vertices,
    lower: r.lower,
    upper: r.upper,
  }));
}
