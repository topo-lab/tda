/**
 * Argument checks shared by the API (internal). A value of the wrong type is
 * a `TypeError`, a value out of range a `RangeError`; both messages name the
 * parameter as the caller wrote it (`maxEdgeLength`, `points.d`). Typed
 * arrays are recognised by their kind, not by `instanceof`, so arrays made
 * in another realm (an iframe, a `vm` context, a test runner's sandbox) are
 * accepted.
 */

/** Weights, matrices and values: a `Float64Array`, or an array of numbers (converted). */
export type Vec = Float64Array | number[];

/** The kinds of typed array the API reads. */
type TypedArrayName = 'Float64Array' | 'Float32Array' | 'Int32Array' | 'Uint32Array' | 'Uint8Array';
interface TypedArrays {
  Float64Array: Float64Array;
  Float32Array: Float32Array;
  Int32Array: Int32Array;
  Uint32Array: Uint32Array;
  Uint8Array: Uint8Array;
}

/** The kind of a typed array or `DataView` (`'Float64Array'`, …), from any realm; `undefined` for anything else. */
export function viewKind(v: unknown): string | undefined {
  if (!ArrayBuffer.isView(v)) return undefined;
  // The tag of a typed array is read from its internal slot, so it is the
  // same in every realm and cannot be forged by a plain object.
  return Object.prototype.toString.call(v).slice(8, -1);
}

/** Whether `v` is a typed array of kind `name`, from this realm or another. */
export function isTyped<K extends TypedArrayName>(v: unknown, name: K): v is TypedArrays[K] {
  return viewKind(v) === name;
}

/** How a wrong value is described in a message. */
export function kind(v: unknown): string {
  if (v === null || v === undefined) return String(v);
  if (Array.isArray(v)) return 'an array';
  const view = viewKind(v);
  if (view !== undefined) return `a ${view}`;
  return typeof v === 'object' ? 'an object' : `${typeof v} ${String(v)}`;
}

/**
 * A `Float64Array` as it is, an array of numbers converted; an entry that is
 * not a number (a string, `null`, `undefined`, a boolean, a hole) is a
 * `TypeError` naming its index, and anything else is a `TypeError`.
 */
export function f64(v: unknown, name: string): Float64Array {
  if (isTyped(v, 'Float64Array')) return v;
  if (Array.isArray(v)) {
    for (let i = 0; i < v.length; i++) {
      if (typeof v[i] !== 'number') throw new TypeError(`${name}[${i}] must be a number, got ${kind(v[i])}`);
    }
    return Float64Array.from(v);
  }
  throw new TypeError(`${name} must be a Float64Array or an array of numbers, got ${kind(v)}`);
}

/**
 * Every key of an options type, for {@link options}: listing them as an
 * object of this type makes the compiler check that none is missing or
 * extra.
 */
export type Keys<T> = { readonly [K in keyof T]-?: true };

/**
 * The `TypeError` for an option `key` that `known` does not list: `fn: unknown
 * option "key"`, with the known key it differs from only in case when there
 * is one.
 */
function unknownKey(fn: string, key: string, known: object, prefix: string, what: string): TypeError {
  const lower = key.toLowerCase();
  const near = Object.keys(known).find((k) => k.toLowerCase() === lower);
  const hint = near === undefined ? '' : ` (did you mean "${prefix}${near}"?)`;
  return new TypeError(`${fn}: unknown ${what} "${prefix}${key}"${hint}`);
}

/**
 * An options object (`undefined` reads as `{}`) of function `fn`: every own
 * key must be one of `known` (a key set to `undefined` is allowed), or the
 * call is refused with a `TypeError` naming the function and the key. `name`
 * is the parameter's name in messages, and `prefix` what goes before a key in
 * them (`'representatives.'` for an options object nested in another).
 */
export function options<T extends object>(
  v: unknown,
  fn: string,
  known: Keys<T>,
  name = 'opts',
  prefix = '',
  what = 'option'
): Partial<T> {
  if (v === undefined) return {};
  if (v === null || typeof v !== 'object' || Array.isArray(v)) {
    throw new TypeError(`${name} must be an object, got ${kind(v)}`);
  }
  for (const key of Object.keys(v)) {
    if (!Object.prototype.hasOwnProperty.call(known, key)) throw unknownKey(fn, key, known, prefix, what);
  }
  return v as Partial<T>;
}

/** A number (any value; ranges are checked where they are known). */
export function num(v: unknown, name: string): number {
  if (typeof v !== 'number') throw new TypeError(`${name} must be a number, got ${kind(v)}`);
  return v;
}

/** Largest value of an integer control: the wasm boundary takes u32. */
export const U32_MAX = 0xffffffff;

/** An integer control in `[min, 2³² − 1]`: the wasm boundary would truncate a fraction and wrap anything else. */
export function u32(v: unknown, name: string, min: number, max = U32_MAX): number {
  num(v, name);
  if (!Number.isSafeInteger(v) || (v as number) < min || (v as number) > max)
    throw new RangeError(`${name} must be an integer from ${min} to ${max}, got ${v}`);
  return v as number;
}

/** A boolean. */
export function bool(v: unknown, name: string): boolean {
  if (typeof v !== 'boolean') throw new TypeError(`${name} must be a boolean, got ${kind(v)}`);
  return v;
}

/** One of `allowed`. */
export function oneOf<T extends string>(v: unknown, name: string, allowed: readonly T[]): T {
  if (typeof v !== 'string') throw new TypeError(`${name} must be a string, got ${kind(v)}`);
  if (!allowed.includes(v as T)) {
    throw new RangeError(`${name} must be ${allowed.map((a) => `"${a}"`).join(' or ')}, got "${v}"`);
  }
  return v as T;
}

/** A point cloud: `n` points of `d` coordinates, row-major (`coords[i·d + c]`). */
export interface PointCloud {
  /** The coordinates, point after point (length `n · d`). */
  coords: Float64Array;
  /** Coordinates per point (a positive integer). */
  d: number;
}

/**
 * A point cloud with at least one point; returns its number of points. When
 * `coords` is given but is not a `Float64Array`, the message says so, and
 * for a plain array names `pointCloud`, which builds a cloud from rows.
 */
export function cloud(v: unknown, name: string): number {
  if (v === null || typeof v !== 'object')
    throw new TypeError(`${name} must be a point cloud { coords: Float64Array, d: number }, got ${kind(v)}`);
  const given = (v as { coords?: unknown }).coords;
  if (!isTyped(given, 'Float64Array')) {
    if (given === undefined)
      throw new TypeError(`${name} must be a point cloud { coords: Float64Array, d: number }, got ${kind(v)}`);
    const hint = Array.isArray(given) ? '; pointCloud(rows) builds a point cloud from one array of numbers per point' : '';
    throw new TypeError(`${name}.coords must be a Float64Array, got ${kind(given)}${hint}`);
  }
  const { coords, d } = v as PointCloud;
  u32(d, `${name}.d`, 1);
  if (coords.length === 0 || coords.length % d !== 0)
    throw new RangeError(`${name}.coords must hold a positive whole number of points of ${d} coordinates, got length ${coords.length}`);
  return coords.length / d;
}

/** `length` must be `expected`. */
export function sized(length: number, expected: number, name: string, what: string): void {
  if (length !== expected) throw new RangeError(`${name} must have ${what} (${expected}), got length ${length}`);
}

/** A number that is not NaN. */
export function notNaN(v: unknown, name: string): number {
  num(v, name);
  if (Number.isNaN(v)) throw new RangeError(`${name} must not be NaN`);
  return v as number;
}

/** A positive number or `Infinity` (a cutoff). */
export function positive(v: unknown, name: string): number {
  num(v, name);
  if (!((v as number) > 0)) throw new RangeError(`${name} must be positive, got ${v}`);
  return v as number;
}

/** A non-negative number or `Infinity` (a cutoff that may be 0). */
export function nonNegative(v: unknown, name: string): number {
  num(v, name);
  if (!((v as number) >= 0)) throw new RangeError(`${name} must be non-negative, got ${v}`);
  return v as number;
}

/** A finite number. */
export function finite(v: unknown, name: string): number {
  num(v, name);
  if (!Number.isFinite(v)) throw new RangeError(`${name} must be finite, got ${v}`);
  return v as number;
}

/** Every entry of `values` finite, naming the first that is not. */
export function allFinite(values: ArrayLike<number>, name: string): void {
  for (let i = 0; i < values.length; i++) {
    if (!Number.isFinite(values[i])) throw new RangeError(`${name}[${i}] must be finite, got ${values[i]}`);
  }
}

/** No entry of `values` NaN, naming the first that is. */
export function noNaN(values: ArrayLike<number>, name: string): void {
  for (let i = 0; i < values.length; i++) {
    if (Number.isNaN(values[i])) throw new RangeError(`${name}[${i}] must not be NaN`);
  }
}

/**
 * The largest coefficient field: `2^31 - 1`, a prime. The engines are exact
 * up to it: sums of two elements stay below `2^32`, products are taken in 64
 * bits, inverses come from a table below `2^16` and from Fermat's
 * `a^(p - 2)` above, and the field reaches the engines as a 32-bit `int`.
 */
export const MAX_COEFF = 2147483647;

/** Trial division up to the square root (at most 46,340 divisions). */
function isPrime(n: number): boolean {
  if (n % 2 === 0) return n === 2;
  for (let d = 3; d * d <= n; d += 2) if (n % d === 0) return false;
  return true;
}

/** A prime coefficient field `coeff` in `[2, MAX_COEFF]`, default 2. */
export function coeff(v: unknown): number {
  if (v === undefined) return 2;
  num(v, 'coeff');
  if (!Number.isSafeInteger(v) || (v as number) < 2 || (v as number) > MAX_COEFF || !isPrime(v as number)) {
    throw new RangeError(`coeff must be a prime from 2 to ${MAX_COEFF}, got ${v}`);
  }
  return v as number;
}

/** The `minPersistence` option: a finite non-negative number, default 0. */
export function minPersistence(v: unknown): number {
  if (v === undefined) return 0;
  num(v, 'minPersistence');
  if (!Number.isFinite(v) || !((v as number) >= 0)) {
    throw new RangeError(`minPersistence must be a finite non-negative number, got ${v}`);
  }
  return v as number;
}

/** The `relativeProjectionTolerance` option: a finite non-negative number, or `undefined` (off). */
export function relativeProjectionTolerance(v: unknown): number | undefined {
  if (v === undefined) return undefined;
  num(v, 'relativeProjectionTolerance');
  if (!Number.isFinite(v) || !((v as number) >= 0)) {
    throw new RangeError(`relativeProjectionTolerance must be a finite non-negative number, got ${v}`);
  }
  return v as number;
}

/** An integer in `[min, max]` (a count or a dimension; `max` at most `2^31 - 1`, the module's 32-bit `int` arguments). */
export function int(v: unknown, name: string, min: number, max = 0x7fffffff): number {
  return u32(v, name, min, max);
}

/**
 * A point cloud (`cloud`) whose coordinates are finite, with `d` among
 * `dims` when given and at least `min` points; returns its number of points.
 * With `squaredDistances`, for the builders that compute distances from
 * squared coordinate differences in double precision, no pair of points may
 * have a squared distance that overflows (computed as those builders compute
 * it), or the call is a `RangeError` that says to rescale.
 */
export function points(
  v: unknown,
  name: string,
  opts: { min?: number; dims?: readonly number[]; squaredDistances?: boolean } = {}
): number {
  const n = cloud(v, name);
  const { coords, d } = v as PointCloud;
  if (opts.dims !== undefined && !opts.dims.includes(d)) {
    throw new RangeError(`${name}.d must be ${opts.dims.join(' or ')}, got ${d}`);
  }
  if (opts.min !== undefined && n < opts.min) {
    throw new RangeError(`${name} must hold at least ${opts.min} points, got ${n}`);
  }
  allFinite(coords, `${name}.coords`);
  if (opts.squaredDistances) squaredDistances(coords, d, name);
  return n;
}

/**
 * Refuses a cloud with a pair of points whose squared distance overflows
 * double precision, computed as the builders compute it: the squares of the
 * coordinate differences added in coordinate order. Rounding is monotone, so
 * every pair's sum is at most the same sum over the extents of the bounding
 * box; only when that one overflows are the pairs themselves checked (in
 * time quadratic in the number of points, as the builders' own distances).
 */
function squaredDistances(coords: Float64Array, d: number, name: string): void {
  let bound = 0;
  for (let c = 0; c < d; c++) {
    let lo = Infinity;
    let hi = -Infinity;
    for (let i = c; i < coords.length; i += d) {
      const x = coords[i]!;
      if (x < lo) lo = x;
      if (x > hi) hi = x;
    }
    const extent = hi - lo;
    bound += extent * extent;
  }
  if (bound !== Infinity) return;
  const n = coords.length / d;
  for (let i = 0; i < n; i++) {
    for (let j = i + 1; j < n; j++) {
      let sum = 0;
      for (let c = 0; c < d; c++) {
        const diff = coords[i * d + c]! - coords[j * d + c]!;
        sum += diff * diff;
      }
      if (sum === Infinity) {
        throw new RangeError(
          `${name}.coords: the squared distance between points ${i} and ${j} overflows double precision; rescale the points`
        );
      }
    }
  }
}

/** An integer option with a default. */
export function intOption(v: unknown, name: string, fallback: number, min: number, max?: number): number {
  return v === undefined ? fallback : int(v, name, min, max);
}

/** A boolean option with a default. */
export function boolOption(v: unknown, name: string, fallback: boolean): boolean {
  return v === undefined ? fallback : bool(v, name);
}
