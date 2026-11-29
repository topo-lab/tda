/**
 * RIVET input data files, the input format RIVET 1.1's documentation
 * specifies, read into plain data. A file holds one of six kinds of data
 * (a point cloud, a point cloud with a function, a metric space, a metric
 * space with a function, a bifiltration or a short chain complex), with
 * the flags that tell RIVET how to build a bifiltration from it.
 *
 * A line that starts with `#` is a comment and a blank line is ignored.
 * A line that starts with `--` is a flag, `--name value`, the value the
 * rest of the line (`true` when the flag has none); a repeated flag keeps
 * its last line. Where the documentation allows commas, numbers are
 * separated by spaces or commas; the bifiltration and firep formats
 * separate their numbers by spaces only.
 *
 * A file that does not follow the documentation is refused with a
 * `TypeError` (a value of the wrong kind, such as a token that is not a
 * number) or a `RangeError` (a wrong count, an index out of range, an
 * unknown `--datatype`), and every message names the 1-based line the
 * error is on.
 */
import { int, kind, options, points as checkPoints } from './check.js';
import { distanceMatrix as checkMatrix, isMatrix } from './complex.js';
import { call, module } from './load.js';
import type { Keys, PointCloud } from './check.js';
import type { DistanceMatrix } from './types.js';
import {
  bifiltrationPresentation,
  degreeRipsPresentation,
  firepPresentation,
  functionRipsPresentation
} from './two_parameter.js';
import type { Bifiltration, Firep, Presentation } from './two_parameter.js';

/**
 * One RIVET input data file as plain data. The kind of file decides which
 * fields are present: `points` a cloud, `points_fn` values and a cloud,
 * `metric` a distance matrix, `metric_fn` values and a distance matrix,
 * `bifiltration` a bifiltration, `firep` a chain complex.
 */
export interface RivetInput {
  /** The kind of data, from `--datatype`; `points` when the flag is absent. */
  datatype: 'points' | 'points_fn' | 'metric' | 'metric_fn' | 'bifiltration' | 'firep';
  /** Every flag of the file: `--name value` as `name` -> value, a flag with no value as `true`. */
  flags: Record<string, string | true>;
  /** `points` and `points_fn`: the cloud. */
  points?: PointCloud;
  /** `metric` and `metric_fn`: the full `n x n` matrix, row-major (the upper-triangular form expanded). */
  distances?: DistanceMatrix;
  /** `points_fn` and `metric_fn`: the function values, one per point. */
  values?: Float64Array;
  /** `--maxdist` as a number; `Infinity` when the flag is absent. */
  maxDistance: number;
  /**
   * `bifiltration`: the simplices as cells, in the file's order, every
   * facet a cell of the file; `gradeOffsets` when any simplex has several
   * grades. With `--xreverse` (`--yreverse`) the x (y) coordinate of every
   * grade is negated, so that the result is an increasing bifiltration.
   */
  bifiltration?: Bifiltration;
  /** `firep`: the chain complex `C2 -> C1 -> C0` over Z/2, both maps as CSR arrays. */
  firep?: Firep;
}

/** The six kinds of RIVET input data file. */
const DATATYPES = ['points', 'points_fn', 'metric', 'metric_fn', 'bifiltration', 'firep'] as const;
type Datatype = (typeof DATATYPES)[number];
const DATATYPE_LIST = '"points", "points_fn", "metric", "metric_fn", "bifiltration" or "firep"';

/** A decimal number as the documentation writes them: digits, with optional sign, point and exponent. */
const DECIMAL = /^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$/;

/** One data line: its text and its 1-based number in the file. */
interface DataLine {
  n: number;
  text: string;
}

/** One token as a decimal number; a token of another kind is a `TypeError` naming the line. */
function decimalToken(token: string, n: number, name: string): number {
  if (!DECIMAL.test(token)) throw new TypeError(`line ${n}: ${name} must be a decimal number, got "${token}"`);
  const v = Number(token);
  if (!Number.isFinite(v)) throw new RangeError(`line ${n}: ${name} must be a finite decimal number, got "${token}"`);
  return v;
}

/**
 * One token as a non-negative integer; a token of another kind is a
 * `TypeError`, a negative, fractional or too large one a `RangeError`, both
 * naming the line.
 */
function wholeToken(token: string, n: number, name: string): number {
  if (!DECIMAL.test(token)) throw new TypeError(`line ${n}: ${name} must be a non-negative integer, got "${token}"`);
  const v = Number(token);
  if (!Number.isSafeInteger(v) || v < 0)
    throw new RangeError(`line ${n}: ${name} must be a non-negative integer, got "${token}"`);
  return v;
}

/** The whitespace-separated tokens of a line (the bifiltration and firep formats allow no commas). */
function words(text: string): string[] {
  return text.split(/\s+/).filter((t) => t !== '');
}

/** The numbers of a data line, separated by spaces or commas. */
function numbers(line: DataLine, name: string): number[] {
  const tokens = line.text.split(/[\s,]+/).filter((t) => t !== '');
  if (tokens.length === 0) throw new RangeError(`line ${line.n}: a data line must hold at least one ${name}, got none`);
  return tokens.map((t) => decimalToken(t, line.n, name));
}

/** The cloud of the point lines; every line must have as many coordinates as the first. */
function pointCloud(lines: DataLine[]): PointCloud {
  const first = numbers(lines[0]!, 'coordinate');
  const d = first.length;
  const coords = new Float64Array(lines.length * d);
  coords.set(first);
  for (let i = 1; i < lines.length; i++) {
    const row = numbers(lines[i]!, 'coordinate');
    if (row.length !== d)
      throw new RangeError(`line ${lines[i]!.n}: point must have ${d} coordinates, got ${row.length}`);
    coords.set(row, i * d);
  }
  return { coords, d };
}

/**
 * The distance matrix of the file's lines, in either of the two forms the
 * documentation gives: the full matrix, one row per line, or only the
 * entries above the diagonal, line `i` holding the distances from point
 * `i` to the points after it. Both forms' first line has one number per
 * line of the file, so the second line's length tells them apart; one
 * line alone is a full 1 x 1 matrix, unless `valuesCount` (the number of
 * function values) says the space has two points. The upper-triangular
 * form is expanded to the full symmetric matrix.
 */
function distanceMatrix(lines: DataLine[], valuesCount: number | undefined): { distances: Float64Array; n: number } {
  const rows = lines.map((l) => numbers(l, 'distance'));
  const count = rows.length;
  if (rows[0]!.length !== count)
    throw new RangeError(`line ${lines[0]!.n}: matrix row must have ${count} entries, got ${rows[0]!.length}`);
  const full = count === 1 ? valuesCount !== 2 : rows[1]!.length === count;
  if (full) {
    for (let i = 1; i < count; i++) {
      if (rows[i]!.length !== count)
        throw new RangeError(`line ${lines[i]!.n}: matrix row must have ${count} entries, got ${rows[i]!.length}`);
    }
    const distances = new Float64Array(count * count);
    for (let i = 0; i < count; i++) distances.set(rows[i]!, i * count);
    return { distances, n: count };
  }
  const n = count + 1;
  for (let i = 1; i < count; i++) {
    const expected = count - i;
    if (rows[i]!.length !== expected)
      throw new RangeError(
        `line ${lines[i]!.n}: matrix row must have ${expected} ${expected === 1 ? 'entry' : 'entries'}, got ${rows[i]!.length}`
      );
  }
  const distances = new Float64Array(n * n);
  for (let i = 0; i < count; i++) {
    for (let j = 0; j < count - i; j++) {
      const v = rows[i]![j]!;
      distances[i * n + i + 1 + j] = v;
      distances[(i + 1 + j) * n + i] = v;
    }
  }
  return { distances, n };
}

/** One simplex of a bifiltration file, parsed: its vertices, sorted, and its grades `[x, y, x, y, ...]`. */
interface SimplexLine {
  n: number;
  vertices: number[];
  grades: number[];
}

/**
 * The bifiltration of the file's simplex lines, one simplex per line: the
 * vertex indices, a semicolon, then the bigrades `[x, y]` of appearance,
 * as many pairs as the simplex has grades. The cells keep the file's
 * order and their facets are cell indices; every facet must itself be
 * listed as a simplex, on any line of the file. `gradeOffsets` is present
 * as soon as any simplex has several grades. With `xreverse` (`yreverse`)
 * the x (y) coordinate of every grade is negated (a negated zero stays
 * zero), so that the result is an increasing bifiltration.
 */
function bifiltrationOf(data: DataLine[], eof: number, xreverse: boolean, yreverse: boolean): Bifiltration {
  if (data.length === 0) throw new RangeError(`line ${eof}: bifiltration must list at least one simplex, got none`);
  const simplices: SimplexLine[] = [];
  const indexOf = new Map<string, number>();
  for (const line of data) {
    const parts = line.text.split(';');
    if (parts.length !== 2)
      throw new TypeError(`line ${line.n}: a simplex line must be "vertices ; bigrades", got "${line.text}"`);
    const vertices = words(parts[0]!).map((t) => wholeToken(t, line.n, 'vertex'));
    if (vertices.length === 0)
      throw new RangeError(`line ${line.n}: a simplex must have at least one vertex, got none`);
    if (vertices.length > 256)
      throw new RangeError(`line ${line.n}: a simplex must have at most 256 vertices, got ${vertices.length}`);
    vertices.sort((a, b) => a - b);
    for (let i = 1; i < vertices.length; i++) {
      if (vertices[i] === vertices[i - 1])
        throw new RangeError(`line ${line.n}: a simplex's vertices must be distinct, got ${vertices[i]} twice`);
    }
    const gradeTokens = words(parts[1]!);
    if (gradeTokens.length === 0 || gradeTokens.length % 2 !== 0)
      throw new RangeError(
        `line ${line.n}: bigrades must be pairs "x y", got ${gradeTokens.length} ${gradeTokens.length === 1 ? 'number' : 'numbers'}`
      );
    const grades = gradeTokens.map((t) => decimalToken(t, line.n, 'bigrade'));
    const key = vertices.join(' ');
    if (indexOf.has(key))
      throw new RangeError(`line ${line.n}: a simplex must be listed once, got a second line for "${key}"`);
    indexOf.set(key, simplices.length);
    simplices.push({ n: line.n, vertices, grades });
  }
  const count = simplices.length;
  const dims = new Uint8Array(count);
  const offsets = new Uint32Array(count + 1);
  const facets: number[] = [];
  for (let k = 0; k < count; k++) {
    const s = simplices[k]!;
    dims[k] = s.vertices.length - 1;
    if (s.vertices.length > 1) {
      for (let i = 0; i < s.vertices.length; i++) {
        const key = s.vertices.filter((_, j) => j !== i).join(' ');
        const f = indexOf.get(key);
        if (f === undefined)
          throw new RangeError(`line ${s.n}: the facet with vertices "${key}" must be listed as a simplex, got no such line`);
        facets.push(f);
      }
    }
    offsets[k + 1] = facets.length;
  }
  const gradeCount = simplices.reduce((a, s) => a + s.grades.length / 2, 0);
  const grades = new Float64Array(gradeCount * 2);
  const gradeOffsets = simplices.some((s) => s.grades.length > 2) ? new Uint32Array(count + 1) : undefined;
  let g = 0;
  for (let k = 0; k < count; k++) {
    const s = simplices[k]!;
    for (let i = 0; i < s.grades.length; i += 2) {
      const x = s.grades[i]!;
      const y = s.grades[i + 1]!;
      grades[g * 2] = xreverse && x !== 0 ? -x : x;
      grades[g * 2 + 1] = yreverse && y !== 0 ? -y : y;
      g++;
    }
    if (gradeOffsets !== undefined) gradeOffsets[k + 1] = g;
  }
  const bifiltration: Bifiltration = { dims, grades, offsets, facets: new Uint32Array(facets) };
  if (gradeOffsets !== undefined) bifiltration.gradeOffsets = gradeOffsets;
  return bifiltration;
}

/**
 * The chain complex `C2 -> C1 -> C0` of the file's lines: the ranks
 * `t s r` on the first line, then `t` generator lines for C2 and `s` for
 * C1, each `x y ; row indices`, the rows of a C2 column indexing C1 and
 * those of a C1 column indexing C0, from 0. The grades are as the file
 * gives them.
 */
function firepOf(data: DataLine[], eof: number): Firep {
  if (data.length === 0) throw new RangeError(`line ${eof}: firep must list the ranks "t s r", got none`);
  const rankTokens = words(data[0]!.text);
  if (rankTokens.length !== 3)
    throw new RangeError(`line ${data[0]!.n}: the firep ranks must be 3 numbers "t s r", got ${rankTokens.length}`);
  const t = wholeToken(rankTokens[0]!, data[0]!.n, 'rank');
  const s = wholeToken(rankTokens[1]!, data[0]!.n, 'rank');
  const r = wholeToken(rankTokens[2]!, data[0]!.n, 'rank');
  const expected = 1 + t + s;
  if (data.length < expected)
    throw new RangeError(
      `line ${data[0]!.n}: firep must have ${expected} data lines (the ranks, ${t} of C2 and ${s} of C1), got ${data.length}`
    );
  if (data.length > expected)
    throw new RangeError(
      `line ${data[expected]!.n}: firep must have ${expected} data lines (the ranks, ${t} of C2 and ${s} of C1), got an extra line`
    );
  const matrix = (lines: DataLine[], rank: number, what: string): Firep['high'] => {
    const grades = new Float64Array(lines.length * 2);
    const offsets = new Uint32Array(lines.length + 1);
    const rows: number[] = [];
    for (let j = 0; j < lines.length; j++) {
      const line = lines[j]!;
      const parts = line.text.split(';');
      if (parts.length !== 2)
        throw new TypeError(`line ${line.n}: a generator line must be "x y ; row indices", got "${line.text}"`);
      const bigrade = words(parts[0]!);
      if (bigrade.length !== 2)
        throw new RangeError(`line ${line.n}: a generator's bigrade must be 2 numbers "x y", got ${bigrade.length}`);
      grades[j * 2] = decimalToken(bigrade[0]!, line.n, 'bigrade');
      grades[j * 2 + 1] = decimalToken(bigrade[1]!, line.n, 'bigrade');
      for (const token of words(parts[1]!)) {
        const row = wholeToken(token, line.n, 'row index');
        if (row >= rank)
          throw new RangeError(`line ${line.n}: row index must be below ${rank} (the rank of ${what}), got ${row}`);
        rows.push(row);
      }
      offsets[j + 1] = rows.length;
    }
    return { grades, offsets, rows: new Uint32Array(rows) };
  };
  return {
    high: matrix(data.slice(1, 1 + t), s, 'C1'),
    low: matrix(data.slice(1 + t, expected), r, 'C0'),
    lowRank: r
  };
}

/**
 * Reads the text of a RIVET input data file into plain data, as
 * {@link RivetInput}. The six kinds of file of RIVET 1.1 are read:
 * `points`, `points_fn`, `metric`, `metric_fn`, `bifiltration`
 * (multicritical allowed) and `firep`; `--datatype` selects the kind and
 * `points` when the flag is absent. A distance matrix is read in either of
 * the two forms the documentation gives, and the upper-triangular one is
 * expanded to the full symmetric matrix. A bifiltration keeps the file's
 * simplex order, and every facet must itself be listed as a simplex, on
 * any line of the file; with `--xreverse` (`--yreverse`) the x (y)
 * coordinate of every grade is negated, so that the result is an
 * increasing bifiltration. The grades of a firep are as the file gives
 * them; a firep's reverse flags are kept in `flags` only.
 */
export function parseRivetInput(text: string): RivetInput {
  if (typeof text !== 'string') throw new TypeError(`text must be a string, got ${kind(text)}`);
  const lines = text.split('\n');
  const eof = Math.max(1, lines.length - (lines[lines.length - 1] === '' ? 1 : 0));
  const flags: Record<string, string | true> = {};
  const flagLine: Record<string, number> = {};
  const data: DataLine[] = [];
  for (let i = 0; i < lines.length; i++) {
    const t = lines[i]!.trim();
    if (t === '' || t.startsWith('#')) continue;
    if (t.startsWith('--')) {
      const m = /^(\S+)(?:\s+(.*))?$/.exec(t.slice(2));
      if (m === null) throw new TypeError(`line ${i + 1}: a flag must have a name after "--", got "${t}"`);
      const name = m[1]!;
      const value = (m[2] ?? '').trim();
      flags[name] = value === '' ? true : value;
      flagLine[name] = i + 1;
      continue;
    }
    data.push({ n: i + 1, text: t });
  }
  const given = flags['datatype'];
  let datatype: Datatype;
  if (given === undefined) datatype = 'points';
  else if (given === true)
    throw new TypeError(`line ${flagLine['datatype']}: --datatype must be followed by one of ${DATATYPE_LIST}, got no value`);
  else if (!(DATATYPES as readonly string[]).includes(given))
    throw new RangeError(`line ${flagLine['datatype']}: --datatype must be one of ${DATATYPE_LIST}, got "${given}"`);
  else datatype = given as Datatype;
  const maxdist = flags['maxdist'];
  let maxDistance = Infinity;
  if (maxdist !== undefined) {
    if (maxdist === true || !DECIMAL.test(maxdist))
      throw new TypeError(
        `line ${flagLine['maxdist']}: --maxdist must be a decimal number, got ${maxdist === true ? 'no value' : `"${maxdist}"`}`
      );
    maxDistance = Number(maxdist);
  }
  switch (datatype) {
    case 'points': {
      if (data.length === 0) throw new RangeError(`line ${eof}: points must list at least one point, got none`);
      return { datatype, flags, points: pointCloud(data), maxDistance };
    }
    case 'points_fn': {
      if (data.length === 0)
        throw new RangeError(`line ${eof}: points_fn must list the function values and the points, got none`);
      const values = numbers(data[0]!, 'function value');
      if (values.length !== data.length - 1)
        throw new RangeError(
          `line ${data[0]!.n}: values must have one value per point (${data.length - 1}), got length ${values.length}`
        );
      return {
        datatype,
        flags,
        points: pointCloud(data.slice(1)),
        values: Float64Array.from(values),
        maxDistance
      };
    }
    case 'metric': {
      if (data.length === 0) throw new RangeError(`line ${eof}: metric must list a distance matrix, got none`);
      return { datatype, flags, distances: { distances: distanceMatrix(data, undefined).distances }, maxDistance };
    }
    case 'metric_fn': {
      if (data.length === 0)
        throw new RangeError(`line ${eof}: metric_fn must list the function values and the distance matrix, got none`);
      const values = numbers(data[0]!, 'function value');
      if (data.length === 1)
        throw new RangeError(`line ${eof}: metric_fn must list a distance matrix after the function values, got none`);
      const matrix = distanceMatrix(data.slice(1), values.length);
      if (values.length !== matrix.n)
        throw new RangeError(
          `line ${data[0]!.n}: values must have one value per point (${matrix.n}), got length ${values.length}`
        );
      return {
        datatype,
        flags,
        distances: { distances: matrix.distances },
        values: Float64Array.from(values),
        maxDistance
      };
    }
    case 'bifiltration': {
      return {
        datatype,
        flags,
        bifiltration: bifiltrationOf(data, eof, flags['xreverse'] !== undefined, flags['yreverse'] !== undefined),
        maxDistance
      };
    }
    case 'firep': {
      return { datatype, flags, firep: firepOf(data, eof), maxDistance };
    }
  }
}

/** Options of {@link rivetPresentation}. */
export interface RivetPresentationOptions {
  /** Homology degree, a non-negative integer (RIVET's `--homology`). Default 0, as in RIVET. */
  degree?: number;
}
const RIVET_PRESENTATION_KEYS: Keys<RivetPresentationOptions> = { degree: true };

/** RIVET's built-in functions, `--function name[parameter]`, and their code in the module. */
const BUILT_IN: Record<string, number> = { balldensity: 0, gaussian: 1, eccentricity: 2 };
const FUNCTION_FORMS = '"user", "balldensity[r]", "gaussian[σ]" or "eccentricity[p]" (the brackets may be empty)';

/** `--function` read: `undefined` when absent, `'user'`, or a built-in function with its parameter (`NaN`: RIVET's default). */
function functionFlag(value: string | true | undefined): undefined | 'user' | { code: number; parameter: number } {
  if (value === undefined) return undefined;
  if (value === 'user') return 'user';
  const m = value === true ? null : /^([a-z]+)\[\s*([^\]]*?)\s*\]$/.exec(value);
  if (m === null || !Object.hasOwn(BUILT_IN, m[1]!) || (m[2] !== '' && !DECIMAL.test(m[2]!))) {
    throw new RangeError(`rivetPresentation: --function must be ${FUNCTION_FORMS}, got ${value === true ? 'no value' : `"${value}"`}`);
  }
  return { code: BUILT_IN[m[1]!]!, parameter: m[2] === '' ? NaN : Number(m[2]) };
}

/** The values of a built-in function on the points or the metric space. */
function builtInValues(space: PointCloud | DistanceMatrix, f: { code: number; parameter: number }): Float64Array {
  if (isMatrix(space, 'points')) {
    checkMatrix(space, 'points');
    const { distances } = space as DistanceMatrix;
    return call('rivetPresentation', (m) => m.pointFunctionFlat(distances, 0, f.code, f.parameter)) as Float64Array;
  }
  checkPoints(space, 'points');
  const { coords, d } = space as PointCloud;
  return call('rivetPresentation', (m) => m.pointFunctionFlat(coords, d, f.code, f.parameter)) as Float64Array;
}

/** The values negated, so that the filtration is by decreasing value (no `-0`). */
function negated(values: Float64Array): Float64Array {
  return values.map((v) => (v === 0 ? 0 : -v));
}

/**
 * The minimal presentation of the module a RIVET input file describes, in
 * degree `degree`, the file given as its text or as {@link parseRivetInput}
 * read it, built as RIVET 1.1 builds it:
 *
 * - A point cloud or a metric space with function values (`points_fn`,
 *   `metric_fn`) gives the function-Rips bifiltration
 *   (`functionRipsPresentation`); `--xreverse` filters by decreasing value
 *   (the values negated), and `--bifil degree` gives the degree-Rips
 *   bifiltration instead.
 * - Without function values (`points`, `metric`) it is the degree-Rips
 *   bifiltration (`degreeRipsPresentation`, whose first coordinate is minus
 *   the degree); `--bifil function` gives the function-Rips bifiltration of
 *   `balldensity[]`, by decreasing value.
 * - `--function balldensity[r]`, `gaussian[σ]` or `eccentricity[p]`
 *   computes the function on the points or the metric space (values in the
 *   file are not used) and gives its function-Rips bifiltration, whatever
 *   `--bifil` says: the ball density `C·#{y : d(x, y) <= r}`, the Gaussian
 *   density `C·Σ_y exp(−d(x, y)²/(2σ²))` (`C` makes the values sum to 1) and
 *   the eccentricity `(Σ_y d(x, y)^p / n)^(1/p)`. Empty brackets take
 *   RIVET's defaults: `r` and `σ` RIVET 1.1's 20th percentile of the
 *   distances (entry `⌊M/5⌋ − 1` of the distances of all `M` pairs in
 *   increasing order, coincident points' zeros counted; 0 when `M < 5`, and
 *   then a point's density counts the points that coincide with it), and
 *   `p = 1`. `p` may be any real number at least 1, as RIVET's documentation
 *   defines it (RIVET 1.1 truncates it to an integer). The filtration is by
 *   decreasing value, with or without `--xreverse`, as RIVET's documentation
 *   sets it.
 * - A bifiltration gives `bifiltrationPresentation`, a FIRep
 *   `firepPresentation`.
 *
 * Rips bifiltrations go up to `--maxdist`. `--function user` on a file
 * without function values, and `--yreverse` on a Rips bifiltration, are
 * refused with a `RangeError`.
 */
export function rivetPresentation(input: RivetInput | string, opts?: RivetPresentationOptions): Presentation {
  module();
  const r: RivetInput = typeof input === 'string' ? parseRivetInput(input) : input;
  if (r === null || typeof r !== 'object' || Array.isArray(r)) {
    throw new TypeError(`input must be the text of a RIVET input file or parseRivetInput's result, got ${kind(r)}`);
  }
  const o = options<RivetPresentationOptions>(opts, 'rivetPresentation', RIVET_PRESENTATION_KEYS);
  const degree = o.degree === undefined ? 0 : int(o.degree, 'degree', 0, 254);
  const flags = r.flags ?? {};
  const fn = r.datatype === 'bifiltration' || r.datatype === 'firep' ? undefined : functionFlag(flags['function']);
  if (flags['yreverse'] !== undefined && r.datatype !== 'bifiltration' && r.datatype !== 'firep') {
    throw new RangeError('rivetPresentation: --yreverse would reverse the distances of a Rips bifiltration');
  }
  const maxEdgeLength = r.maxDistance ?? Infinity;
  const space = (r.points ?? r.distances)!;
  switch (r.datatype) {
    case 'points':
    case 'metric': {
      if (fn === 'user') {
        throw new RangeError(
          `rivetPresentation: --function user needs function values in the file (--datatype ${r.datatype}_fn)`
        );
      }
      const f = fn ?? (flags['bifil'] === 'function' ? { code: BUILT_IN['balldensity']!, parameter: NaN } : undefined);
      if (f === undefined) return degreeRipsPresentation(space, { degree, maxEdgeLength });
      return functionRipsPresentation(space, negated(builtInValues(space, f)), { degree, maxEdgeLength });
    }
    case 'points_fn':
    case 'metric_fn': {
      if (fn !== undefined && fn !== 'user') {
        return functionRipsPresentation(space, negated(builtInValues(space, fn)), { degree, maxEdgeLength });
      }
      if (flags['bifil'] === 'degree') return degreeRipsPresentation(space, { degree, maxEdgeLength });
      const values = flags['xreverse'] !== undefined ? negated(r.values!) : r.values!;
      return functionRipsPresentation(space, values, { degree, maxEdgeLength });
    }
    case 'bifiltration':
      return bifiltrationPresentation(r.bifiltration!, { degree });
    case 'firep':
      return firepPresentation(r.firep!, { degree });
    default:
      throw new RangeError(`rivetPresentation: unknown datatype ${kind((r as { datatype: unknown }).datatype)}`);
  }
}
