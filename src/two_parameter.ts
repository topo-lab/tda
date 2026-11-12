/**
 * Two-parameter persistent homology: minimal presentations, bigraded Betti
 * numbers, the Hilbert function and the fibered barcode (the barcode along a
 * line), over Z/2.
 */
import { allFinite, finite, int, kind, nonNegative, numbers, options, points as checkPoints, sized } from './check.js';
import type { PointCloud } from './check.js';
import { distanceMatrix, isMatrix } from './complex.js';
import { call, module } from './load.js';
import type { DistanceMatrix } from './types.js';

/**
 * A minimal presentation of a two-parameter persistence module: generators
 * and relations with grades `(x, y)`, and each relation as a sum of
 * generators. Grades are stored as indices into the axes `xs` and `ys`.
 * Relations are ordered by `y`, then `x`.
 */
export interface Presentation {
  /** The distinct first coordinates of the grades, increasing. */
  xs: Float64Array;
  /** The distinct second coordinates of the grades, increasing. */
  ys: Float64Array;
  /** `[x index, y index]` for each generator. */
  generators: Uint32Array;
  /** `[x index, y index]` for each relation. */
  relations: Uint32Array;
  /** Relation `j` is the sum of the generators `rows[offsets[j] .. offsets[j + 1]]`. */
  offsets: Uint32Array;
  /** Generator indices of the relations, increasing within a relation. */
  rows: Uint32Array;
  /** The homology degree the module is of. */
  degree: number;
}

/** Options of {@link functionRipsPresentation}. */
export interface FunctionRipsPresentationOptions {
  /** Homology degree, a non-negative integer. Default 1. */
  degree?: number;
  /** Largest edge kept, non-negative. Default `Infinity` (every pair). */
  maxEdgeLength?: number;
}

function presentationOf(raw: Omit<Presentation, 'degree'>, degree: number): Presentation {
  return {
    xs: raw.xs,
    ys: raw.ys,
    generators: raw.generators,
    relations: raw.relations,
    offsets: raw.offsets,
    rows: raw.rows,
    degree
  };
}

/**
 * The minimal presentation of the degree-`degree` homology of the
 * function-Rips bifiltration of a point cloud or a distance matrix: the
 * simplex on a set of points is present at `(a, r)` when every point has
 * function value `<= a` and every pair is at distance `<= r`. `values[i]` is
 * the function at point `i` (for instance a codensity, so that dense
 * regions come first). Degrees 0, 1 and 2 never build the complex (degrees 0
 * and 1 take thousands of points, degree 2 hundreds); higher degrees build it
 * up to dimension `degree + 1`.
 */
export function functionRipsPresentation(
  points: PointCloud | DistanceMatrix,
  values: ArrayLike<number>,
  opts?: FunctionRipsPresentationOptions
): Presentation {
  module();
  const o = options<FunctionRipsPresentationOptions>(opts, 'opts');
  const matrix = isMatrix(points, 'points');
  const n = matrix ? distanceMatrix(points, 'points') : checkPoints(points, 'points');
  const fn = numbers(values, 'values');
  sized(fn.length, n, 'values', 'one function value per point');
  allFinite(fn, 'values');
  const degree = o.degree === undefined ? 1 : int(o.degree, 'degree', 0, 254);
  const threshold = o.maxEdgeLength === undefined ? Infinity : nonNegative(o.maxEdgeLength, 'maxEdgeLength');
  return call((m) => {
    if (matrix) {
      return presentationOf(
        m.functionRipsPresentationFromMatrixFlat((points as DistanceMatrix).distances, n, fn, threshold, degree),
        degree
      );
    }
    const { coords, d } = points as PointCloud;
    return presentationOf(m.functionRipsPresentationFlat(coords, d, fn, threshold, degree), degree);
  });
}

/** Options of {@link degreeRipsPresentation}. */
export interface DegreeRipsPresentationOptions {
  /** Homology degree, a non-negative integer. Default 1. */
  degree?: number;
  /** Largest edge kept, non-negative; degrees are counted among the edges kept. Default `Infinity`. */
  maxEdgeLength?: number;
}

/**
 * The minimal presentation of the degree-`degree` homology of the
 * degree-Rips bifiltration of a point cloud or a distance matrix: at
 * `(−k, r)`, the Rips complex at scale `r` on the points with at least `k`
 * other points within `r`. The first coordinate is minus the degree, so that
 * the complex grows along both axes; it needs no function on the points.
 * Every simplex has one grade per degree its points reach, so the cost
 * grows with the number of simplices times the number of points: for small
 * clouds (about 60 points in degree 1 take a second).
 */
export function degreeRipsPresentation(points: PointCloud | DistanceMatrix, opts?: DegreeRipsPresentationOptions): Presentation {
  module();
  const o = options<DegreeRipsPresentationOptions>(opts, 'opts');
  const matrix = isMatrix(points, 'points');
  const n = matrix ? distanceMatrix(points, 'points') : checkPoints(points, 'points');
  const degree = o.degree === undefined ? 1 : int(o.degree, 'degree', 0, 254);
  const threshold = o.maxEdgeLength === undefined ? Infinity : nonNegative(o.maxEdgeLength, 'maxEdgeLength');
  return call((m) => {
    if (matrix) {
      return presentationOf(m.degreeRipsPresentationFromMatrixFlat((points as DistanceMatrix).distances, n, threshold, degree), degree);
    }
    const { coords, d } = points as PointCloud;
    return presentationOf(m.degreeRipsPresentationFlat(coords, d, threshold, degree), degree);
  });
}

/**
 * A bifiltered cell complex: cell `k` has dimension `dims[k]` and facets
 * `facets[offsets[k] .. offsets[k + 1]]` (cell indices; none for a vertex).
 * Without `gradeOffsets` each cell has one grade, `(grades[2k], grades[2k +
 * 1])`, and every facet's grade must be at most its cell's in both
 * coordinates. With `gradeOffsets` the bifiltration is multicritical: cell
 * `k` is present from each of the grades number `gradeOffsets[k]` to
 * `gradeOffsets[k + 1]` of `grades` on, and a facet must be present wherever
 * its cell is.
 */
export interface Bifiltration {
  /** Dimension of each cell. */
  dims: Uint8Array;
  /** `[x, y]` for each grade: one per cell, or as `gradeOffsets` says. */
  grades: Float64Array;
  /** Multicritical only: offsets of the cells' grades (one more than the cells), counted in grades. */
  gradeOffsets?: Uint32Array;
  /** CSR offsets of the facets (one more than the cells). */
  offsets: Uint32Array;
  /** Facets as cell indices. */
  facets: Uint32Array;
}

/** Options of {@link bifiltrationPresentation}. */
export interface BifiltrationPresentationOptions {
  /** Homology degree, a non-negative integer. Default 1. */
  degree?: number;
}

function typed<T>(v: unknown, ctor: { new (...a: never[]): T; name: string }, name: string): T {
  if (!(v instanceof (ctor as unknown as { new (): object }))) {
    throw new TypeError(`${name} must be a ${ctor.name}, got ${kind(v)}`);
  }
  return v as T;
}

/**
 * The minimal presentation of the degree-`degree` homology of any
 * bifiltered cell complex, one grade a cell or several, over Z/2.
 */
export function bifiltrationPresentation(bifiltration: Bifiltration, opts?: BifiltrationPresentationOptions): Presentation {
  module();
  const b = options<Bifiltration>(bifiltration, 'bifiltration');
  const o = options<BifiltrationPresentationOptions>(opts, 'opts');
  const dims = typed<Uint8Array>(b.dims, Uint8Array, 'bifiltration.dims');
  const grades = typed<Float64Array>(b.grades, Float64Array, 'bifiltration.grades');
  const offsets = typed<Uint32Array>(b.offsets, Uint32Array, 'bifiltration.offsets');
  const facets = typed<Uint32Array>(b.facets, Uint32Array, 'bifiltration.facets');
  const degree = o.degree === undefined ? 1 : int(o.degree, 'degree', 0, 254);
  if (b.gradeOffsets !== undefined) {
    const gradeOffsets = typed<Uint32Array>(b.gradeOffsets, Uint32Array, 'bifiltration.gradeOffsets');
    return call((m) => presentationOf(m.multicriticalPresentationFlat(dims, gradeOffsets, grades, offsets, facets, degree), degree));
  }
  return call((m) => presentationOf(m.bifiltrationPresentationFlat(dims, grades, offsets, facets, degree), degree));
}

function checked(p: Presentation, name: string): Presentation {
  const o = options<Presentation>(p, name);
  typed<Float64Array>(o.xs, Float64Array, `${name}.xs`);
  typed<Float64Array>(o.ys, Float64Array, `${name}.ys`);
  typed<Uint32Array>(o.generators, Uint32Array, `${name}.generators`);
  typed<Uint32Array>(o.relations, Uint32Array, `${name}.relations`);
  typed<Uint32Array>(o.offsets, Uint32Array, `${name}.offsets`);
  typed<Uint32Array>(o.rows, Uint32Array, `${name}.rows`);
  return o as Presentation;
}

/** The bigraded Betti numbers of a module and its Hilbert function. */
export interface BigradedBetti {
  /** Grades `[x, y, …]` of the generators (ξ₀). */
  b0: Float64Array;
  /** Grades `[x, y, …]` of the relations (ξ₁). */
  b1: Float64Array;
  /** Grades `[x, y, …]` of the relations among the relations (ξ₂). */
  b2: Float64Array;
  /** The axes the Hilbert function is given on (the presentation's). */
  xs: Float64Array;
  /** See `xs`. */
  ys: Float64Array;
  /**
   * The Hilbert function: `hilbert[iy · xs.length + ix]` is the dimension of
   * the module at `(xs[ix], ys[iy])`, and at every point up to the next
   * grid line on either axis. The module is zero below `xs[0]` or `ys[0]`.
   */
  hilbert: Uint32Array;
}

function gradesOf(p: Presentation, grid: Uint32Array): Float64Array {
  const out = new Float64Array(grid.length);
  for (let i = 0; i < grid.length; i += 2) {
    out[i] = p.xs[grid[i]!]!;
    out[i + 1] = p.ys[grid[i + 1]!]!;
  }
  return out;
}

/**
 * The bigraded Betti numbers ξ₀, ξ₁, ξ₂ of a presented module (the grades
 * of the generators, the relations and the relations among relations, with
 * multiplicity) and its Hilbert function, the dimension of the module at
 * every point of the plane.
 */
export function bigradedBetti(presentation: Presentation): BigradedBetti {
  module();
  const p = checked(presentation, 'presentation');
  return call((m) => {
    const r = m.presentationInvariantsFlat(p.xs, p.ys, p.generators, p.relations, p.offsets, p.rows);
    return {
      b0: gradesOf(p, p.generators),
      b1: gradesOf(p, p.relations),
      b2: gradesOf(p, r.syzygies),
      xs: p.xs,
      ys: p.ys,
      hilbert: r.hilbert
    };
  });
}

/**
 * A line of non-negative slope: through `point`, along `direction` (both
 * coordinates non-negative, not both zero) or at `angle` degrees from the
 * first axis (0 to 90).
 */
export type SliceLine =
  | { point: ArrayLike<number>; direction: ArrayLike<number> }
  | { point: ArrayLike<number>; angle: number };

/** The barcode of a module along one line. */
export interface FiberedBarcode {
  /**
   * `[birth, death, …]` in the line's parameter `t`: the point of the line
   * at `t` is `point + t · direction`. `death` is `Infinity` for a class
   * that never dies. Sorted by birth, then death.
   */
  pairs: Float64Array;
  /** The point of the line that `t = 0` is. */
  point: [number, number];
  /** The unit direction of the line. */
  direction: [number, number];
}

function lineOf(line: SliceLine, name: string): [number, number, number, number] {
  const l = options<{ point: ArrayLike<number>; direction: ArrayLike<number>; angle: number }>(line, name);
  const point = l.point;
  if (point === null || typeof point !== 'object' || point.length !== 2) {
    throw new TypeError(`${name}.point must be [x, y], got ${kind(point)}`);
  }
  const px = finite(point[0], `${name}.point[0]`);
  const py = finite(point[1], `${name}.point[1]`);
  let dx: number;
  let dy: number;
  if (l.direction !== undefined) {
    const direction = l.direction;
    if (direction === null || typeof direction !== 'object' || direction.length !== 2) {
      throw new TypeError(`${name}.direction must be [dx, dy], got ${kind(direction)}`);
    }
    dx = nonNegative(direction[0], `${name}.direction[0]`);
    dy = nonNegative(direction[1], `${name}.direction[1]`);
    if (!Number.isFinite(dx) || !Number.isFinite(dy) || (dx === 0 && dy === 0)) {
      throw new RangeError(`${name}.direction must be finite and not zero, got [${dx}, ${dy}]`);
    }
  } else {
    const angle = finite(l.angle, `${name}.angle`);
    if (angle < 0 || angle > 90) throw new RangeError(`${name}.angle must be between 0 and 90 degrees, got ${angle}`);
    // 0, 45 and 90 exactly: the pushes of (a, b) and (b, a) then agree.
    if (angle === 0) [dx, dy] = [1, 0];
    else if (angle === 90) [dx, dy] = [0, 1];
    else if (angle === 45) [dx, dy] = [1, 1];
    else [dx, dy] = [Math.cos((angle * Math.PI) / 180), Math.sin((angle * Math.PI) / 180)];
  }
  const norm = Math.hypot(dx, dy);
  return [px, py, dx / norm, dy / norm];
}

/**
 * The fibered barcode of a presented module: its barcode along each given
 * line of non-negative slope. Restricted to such a line, a two-parameter
 * module is a one-parameter module, and this is its barcode, in the line's
 * parameter. One line gives one barcode; an array of lines an array of
 * barcodes, in one call.
 */
export function fiberedBarcode(presentation: Presentation, line: SliceLine): FiberedBarcode;
export function fiberedBarcode(presentation: Presentation, lines: readonly SliceLine[]): FiberedBarcode[];
export function fiberedBarcode(presentation: Presentation, lines: SliceLine | readonly SliceLine[]): FiberedBarcode | FiberedBarcode[] {
  module();
  const p = checked(presentation, 'presentation');
  const many = Array.isArray(lines);
  const list = (many ? lines : [lines]) as readonly SliceLine[];
  const flat = new Float64Array(4 * list.length);
  list.forEach((l, i) => flat.set(lineOf(l, many ? `lines[${i}]` : 'line'), 4 * i));
  return call((m) => {
    const r = m.presentationSliceFlat(p.xs, p.ys, p.generators, p.relations, p.offsets, p.rows, flat);
    const out: FiberedBarcode[] = [];
    for (let i = 0; i < list.length; i++) {
      out.push({
        pairs: r.pairs.slice(2 * r.offsets[i], 2 * r.offsets[i + 1]),
        point: [flat[4 * i]!, flat[4 * i + 1]!],
        direction: [flat[4 * i + 2]!, flat[4 * i + 3]!]
      });
    }
    return many ? out : out[0]!;
  });
}
