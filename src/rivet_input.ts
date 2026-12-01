/**
 * RIVET input data files, the input format RIVET 1.1's documentation
 * specifies, read into plain data, and the module a file describes. The
 * Rust crate reads them (`parse_rivet_input` and `rivet_presentation` in
 * `rust/tda-core/src/two_parameter/rivet.rs`); these functions check their
 * arguments and shape the result. A file holds one of six kinds of data (a
 * point cloud, a point cloud with a function, a metric space, a metric
 * space with a function, a bifiltration or a short chain complex), with
 * the flags that tell RIVET how to build a bifiltration from it.
 *
 * A line that starts with `#` is a comment and a blank line is ignored.
 * A line that starts with `--` is a flag, `--name value`, the value the
 * rest of the line (`true` when the flag has none); a repeated flag keeps
 * its last line. Where the documentation allows commas, numbers are
 * separated by spaces or commas; the bifiltration and firep formats
 * separate their numbers by spaces only. Whitespace is JavaScript's (`\s`).
 *
 * A file that does not follow the documentation is refused with a
 * `TypeError` (a value of the wrong kind, such as a token that is not a
 * number) or a `RangeError` (a wrong count, an index out of range, an
 * unknown `--datatype`), and every message names the 1-based line the
 * error is on.
 */
import { int, kind, options } from './check.js';
import { call, module } from './load.js';
import type { Keys, PointCloud } from './check.js';
import type { DistanceMatrix } from './types.js';
import { presentationOf } from './two_parameter.js';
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
   * grades; no cells when the file lists no simplex. With `--xreverse`
   * (`--yreverse`) the x (y) coordinate of every grade is negated, so that
   * the result is an increasing bifiltration.
   */
  bifiltration?: Bifiltration;
  /** `firep`: the chain complex `C2 -> C1 -> C0` over Z/2, both maps as CSR arrays. */
  firep?: Firep;
}

/** What the module's `rivetInputFlat` returns: the data of the file's kind as flat arrays. */
interface RawInput {
  datatype: RivetInput['datatype'];
  flags: [string, string | true][];
  maxDistance: number;
  coords?: Float64Array;
  d?: number;
  distances?: Float64Array;
  values?: Float64Array;
  dims?: Uint8Array;
  grades?: Float64Array;
  offsets?: Uint32Array;
  facets?: Uint32Array;
  gradeOffsets?: Uint32Array;
  highGrades?: Float64Array;
  highOffsets?: Uint32Array;
  highRows?: Uint32Array;
  lowGrades?: Float64Array;
  lowOffsets?: Uint32Array;
  lowRows?: Uint32Array;
  lowRank?: number;
}

/** The file's text as the UTF-8 bytes the module reads (a lone surrogate as U+FFFD). */
const encoder = new TextEncoder();

function textOf(v: unknown): Uint8Array {
  if (typeof v !== 'string') throw new TypeError(`text must be a string, got ${kind(v)}`);
  return encoder.encode(v);
}

/** The module's result as a {@link RivetInput}, its fields in the order of the kind. */
function inputOf(raw: RawInput): RivetInput {
  const r = { datatype: raw.datatype, flags: Object.fromEntries(raw.flags) } as RivetInput;
  switch (raw.datatype) {
    case 'points':
    case 'points_fn':
      r.points = { coords: raw.coords!, d: raw.d! };
      break;
    case 'metric':
    case 'metric_fn':
      r.distances = { distances: raw.distances! };
      break;
    case 'bifiltration': {
      const b: Bifiltration = { dims: raw.dims!, grades: raw.grades!, offsets: raw.offsets!, facets: raw.facets! };
      if (raw.gradeOffsets !== undefined) b.gradeOffsets = raw.gradeOffsets;
      r.bifiltration = b;
      break;
    }
    case 'firep':
      r.firep = {
        high: { grades: raw.highGrades!, offsets: raw.highOffsets!, rows: raw.highRows! },
        low: { grades: raw.lowGrades!, offsets: raw.lowOffsets!, rows: raw.lowRows! },
        lowRank: raw.lowRank!
      };
      break;
  }
  if (raw.values !== undefined) r.values = raw.values;
  r.maxDistance = raw.maxDistance;
  return r;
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
 * any line of the file (a file with no simplex is the empty bifiltration,
 * as in RIVET); with `--xreverse` (`--yreverse`) the x (y) coordinate of
 * every grade is negated, so that the result is an increasing
 * bifiltration. The grades of a firep are as the file gives them; a
 * firep's reverse flags are kept in `flags` only. `--maxdist` must be a
 * decimal number, `--homology` an integer from 0 to 254, `--xbins` and
 * `--ybins` non-negative integers. The Rust crate reads the file
 * (`parse_rivet_input`), so it needs the module.
 */
export function parseRivetInput(text: string): RivetInput {
  module();
  const bytes = textOf(text);
  return call('parseRivetInput', (m) => inputOf(m.rivetInputFlat(bytes) as RawInput));
}

/** Options of {@link rivetPresentation}. */
export interface RivetPresentationOptions {
  /**
   * Homology degree, an integer from 0 to 254 (RIVET's `-H`). Default: the
   * file's `--homology`, else 0, as in RIVET.
   */
  degree?: number;
}
const RIVET_PRESENTATION_KEYS: Keys<RivetPresentationOptions> = { degree: true };

/**
 * The minimal presentation of the module the RIVET input file `text`
 * describes, in degree `degree` or the file's `--homology`, built as
 * RIVET 1.1 builds it (by the Rust crate's `rivet_presentation`):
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
 * - A bifiltration gives `bifiltrationPresentation` (no simplices, the zero
 *   module), a FIRep `firepPresentation`.
 *
 * Rips bifiltrations go up to `--maxdist`. Without `degree` the degree is
 * the file's `--homology`, and 0 without it, as in RIVET (the other
 * presentation functions default to 1); `degree` overrides the file, as
 * `-H` on RIVET's command line does. The result's `degree` is the degree
 * used.
 *
 * `--xbins` and `--ybins` coarsen the module as RIVET does: on an axis with
 * `b` bins whose bifiltration has more than `b` distinct grades (every
 * cell's), the grid is the `b` values `lo + k (hi − lo) / b`, `k = 1 … b`,
 * from the least grade `lo` to the greatest `hi` of the bifiltration on
 * that axis, and every grade is rounded up to it (`coarsenPresentation`'s
 * rounding). An axis with 0 bins or at most `b` distinct grades is left as
 * it is. The grades of a Rips bifiltration are the function values, or
 * minus the degrees from the largest degree to 0, and 0 and the length of
 * every edge up to `--maxdist`; those of a bifiltration every grade of
 * every cell, of a FIRep the grades of its generators.
 *
 * The file is refused as {@link parseRivetInput} refuses it; `--function
 * user` on a file without function values, a `--function` of another form,
 * `--yreverse` on a Rips bifiltration, a negative `--maxdist` on one and a
 * negative distance are refused with a `RangeError`, as is what the builder
 * refuses. To read the file's data, use {@link parseRivetInput}.
 */
export function rivetPresentation(text: string, opts?: RivetPresentationOptions): Presentation {
  module();
  const bytes = textOf(text);
  const o = options<RivetPresentationOptions>(opts, 'rivetPresentation', RIVET_PRESENTATION_KEYS);
  const degree = o.degree === undefined ? undefined : int(o.degree, 'degree', 0, 254);
  return call('rivetPresentation', (m) => {
    const raw = m.rivetPresentationFlat(bytes, degree) as Omit<Presentation, 'degree'> & { degree: number };
    return presentationOf(raw, raw.degree);
  });
}
