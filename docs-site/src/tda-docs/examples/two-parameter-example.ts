/**
 * Pure helpers and sample data for the two-parameter persistence figure (TwoParameterExample.tsx): the
 * point clouds and their function values, the Hilbert function as rectangles of the plane, the part of a
 * line inside the plane, the bars drawn beside it, the complex at a point of the plane, and the RIVET input
 * files the figure starts from. Coordinates are rounded to three decimals and the function values are
 * ranks, so every browser and JavaScript engine gives `@topolab/tda` the same input. No DOM, no colour.
 */

export type PointSetKind = "circle" | "two" | "eight" | "blob";

/** The point clouds, in the order of the figure's menu. */
export const POINT_SETS: readonly { id: PointSetKind; label: string }[] = [
  { id: "circle", label: "Circle with outliers" },
  { id: "two", label: "Two circles with outliers" },
  { id: "eight", label: "Figure eight with outliers" },
  { id: "blob", label: "One blob" },
];

/** Number of points: slider bounds, step and default. */
export const N_MIN = 50;
export const N_MAX = 600;
export const N_STEP = 50;
export const DEFAULT_N = 200;

/** k of the k-th nearest neighbour whose distance ranks the points. */
export const K_MIN = 1;
export const K_MAX = 30;
export const DEFAULT_K = 8;

/** Bins per axis of the coarsening (RIVET's `--xbins`, `--ybins`); 0 leaves the module as it is. */
export const BIN_CHOICES = [0, 10, 20, 40] as const;
export const DEFAULT_BINS = 40;

/** Homology degree of the module at first. */
export const DEFAULT_DEGREE: 0 | 1 = 1;

/** A line of non-negative slope as `fiberedBarcode` takes it: a point and an angle in degrees. */
export interface Line {
  point: [number, number];
  angle: number;
}

/** The line the figure opens with. */
export const DEFAULT_LINE: Line = { point: [0.6, 1], angle: 70 };

/** Angle slider bounds and step, in degrees. */
export const ANGLE_MIN = 0;
export const ANGLE_MAX = 90;
export const ANGLE_STEP = 1;

/** Arrow keys move the line's point by this much on either axis; with Shift, by the larger step. */
export const KEY_STEP = 0.01;
export const KEY_STEP_LARGE = 0.05;

/** The complex at the line's point draws its edges up to this many; above it, it counts them. */
export const EDGE_CAP = 5000;

/** Lanes of bars beside the line in the plane. */
export const MAX_LANES = 10;

/** Rows of the barcode panel. */
export const MAX_ROWS = 16;

/** A rectangle of the plane, `[x0, y0, x1, y1]`, in data coordinates. */
export type Rect = [number, number, number, number];

/** A part of the plane in data coordinates. */
export interface View {
  x0: number;
  x1: number;
  y0: number;
  y1: number;
}

export interface Bar {
  birth: number;
  death: number;
}

const round3 = (v: number) => Math.round(v * 1000) / 1000;
const plain = (v: number) => (Object.is(v, -0) ? 0 : v);

/** The seeded generator of the figure's clouds (a 32-bit mix; the same numbers in every engine). */
function generator(seed: number): () => number {
  let s = seed >>> 0;
  return () => {
    s = (s + 0x6d2b79f5) >>> 0;
    let t = s;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/**
 * `n` points in the square [-1.5, 1.5]², `[x0, y0, x1, y1, …]`, rounded to three decimals. Every sixth
 * point (from the first) is an outlier spread over the square, except in the blob. The circle has radius 1
 * and width 0.16; the two circles radii 0.85 and 0.45, the smaller with half as many points; the figure eight
 * two circles of radius 0.6 that touch; the blob is a disc of radius 0.9. Each point draws two numbers in
 * turn, so the first `m` points of `n` are the `m` points.
 */
export function makePoints(kind: PointSetKind, n: number): Float64Array {
  const u = generator(7);
  const c = new Float64Array(2 * n);
  const set = (i: number, x: number, y: number) => {
    c[2 * i] = plain(round3(x));
    c[2 * i + 1] = plain(round3(y));
  };
  const ring = (i: number, cx: number, cy: number, r: number, w: number) => {
    const a = 2 * Math.PI * u();
    const q = r + w * (u() - 0.5);
    set(i, cx + q * Math.cos(a), cy + q * Math.sin(a));
  };
  for (let i = 0; i < n; i++) {
    if (kind !== "blob" && i % 6 === 0) {
      const x = 3 * u() - 1.5;
      set(i, x, 3 * u() - 1.5);
    } else if (kind === "circle") ring(i, 0, 0, 1, 0.16);
    else if (kind === "two") {
      if (i % 3 === 0) ring(i, 0.85, 0.75, 0.45, 0.1);
      else ring(i, -0.35, -0.2, 0.85, 0.14);
    } else if (kind === "eight") {
      if (i % 2 === 0) ring(i, -0.62, 0, 0.6, 0.12);
      else ring(i, 0.62, 0, 0.6, 0.12);
    } else {
      const a = 2 * Math.PI * u();
      const q = 0.9 * Math.sqrt(u());
      set(i, q * Math.cos(a), q * Math.sin(a));
    }
  }
  return c;
}

/**
 * The function on the points: the rank of each point's distance to its k-th nearest neighbour (itself not
 * counted), divided by the number of points, so the values are 1/n, 2/n, …, 1, smallest where the cloud is
 * densest. Squared distances order the points, so the ranks are exact; equal distances rank by index.
 */
export function codensityRank(coords: Float64Array, k: number): Float64Array {
  if (!Number.isInteger(k) || k < 1) throw new RangeError(`k must be a positive integer, got ${k}`);
  const n = coords.length / 2;
  const kk = Math.min(k, n - 1);
  const kth = new Float64Array(n);
  const row = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) {
      const dx = coords[2 * i]! - coords[2 * j]!;
      const dy = coords[2 * i + 1]! - coords[2 * j + 1]!;
      row[j] = dx * dx + dy * dy;
    }
    row.sort();
    kth[i] = row[kk]!;
  }
  const order = Array.from(kth.keys()).sort((p, q) => kth[p]! - kth[q]! || p - q);
  const values = new Float64Array(n);
  order.forEach((i, r) => {
    values[i] = (r + 1) / n;
  });
  return values;
}

/** 1, 2, 2.5 or 5 times a power of ten, the smallest at least `raw`. */
function niceStep(raw: number): number {
  const mag = 10 ** Math.floor(Math.log10(raw));
  return [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= raw * (1 - 1e-12))!;
}

/** About `count` round ticks from `lo` to `hi`, both included when they fall on the step. */
export function niceTicks(lo: number, hi: number, count = 4): number[] {
  if (!(hi > lo)) return [plain(lo)];
  const step = niceStep((hi - lo) / count);
  const out: number[] = [];
  for (let k = Math.ceil(lo / step - 1e-9); k * step <= hi + step * 1e-9; k++) {
    out.push(plain(Math.round(k * step * 1e10) / 1e10) + 0);
  }
  return out;
}

/** A round number at least `v`, for the end of an axis. */
function niceCeil(v: number): number {
  const step = niceStep(v / 4);
  return Math.ceil(v / step - 1e-9) * step;
}

/**
 * The plane of the point-cloud module: function values from 0 to 1 (they are ranks), distances from 0 to a
 * round number at least 5% above the largest grade.
 */
export function cloudView(ys: ArrayLike<number>): View {
  const top = ys.length ? ys[ys.length - 1]! : 0;
  return { x0: 0, x1: 1, y0: 0, y1: top > 0 ? niceCeil(top * 1.05) : 1 };
}

/** The plane of any module: its grades, with a tenth of the span before them and a fifth after. */
export function moduleView(xs: ArrayLike<number>, ys: ArrayLike<number>): View {
  const axis = (a: ArrayLike<number>): [number, number] => {
    const first = a.length ? a[0]! : 0;
    const last = a.length ? a[a.length - 1]! : 0;
    const span = last - first || 1;
    return [first - 0.1 * span, last + 0.2 * span];
  };
  const [x0, x1] = axis(xs);
  const [y0, y1] = axis(ys);
  return { x0, x1, y0, y1 };
}

/**
 * The Hilbert function as rectangles of the plane, grouped by dimension (increasing), zero left out. Cell
 * `(ix, iy)` is `[xs[ix], xs[ix + 1]) × [ys[iy], ys[iy + 1])`, the last column and row reaching the edge of
 * the view; equal neighbours in a row are one rectangle, and everything is clipped to the view.
 */
export function heatRects(
  xs: ArrayLike<number>,
  ys: ArrayLike<number>,
  hilbert: ArrayLike<number>,
  view: View,
): { value: number; rects: Rect[] }[] {
  const byValue = new Map<number, Rect[]>();
  const nx = xs.length;
  for (let iy = 0; iy < ys.length; iy++) {
    const y0 = Math.max(ys[iy]!, view.y0);
    const y1 = Math.min(iy + 1 < ys.length ? ys[iy + 1]! : view.y1, view.y1);
    if (!(y1 > y0)) continue;
    let ix = 0;
    while (ix < nx) {
      const value = hilbert[iy * nx + ix]!;
      let end = ix + 1;
      while (end < nx && hilbert[iy * nx + end] === value) end++;
      if (value !== 0) {
        const x0 = Math.max(xs[ix]!, view.x0);
        const x1 = Math.min(end < nx ? xs[end]! : view.x1, view.x1);
        if (x1 > x0) {
          if (!byValue.has(value)) byValue.set(value, []);
          byValue.get(value)!.push([x0, y0, x1, y1]);
        }
      }
      ix = end;
    }
  }
  return [...byValue.keys()].sort((a, b) => a - b).map((value) => ({ value, rects: byValue.get(value)! }));
}

/** One SVG path of rectangles, in the scales given. */
export function rectsPath(rects: readonly Rect[], sx: (x: number) => number, sy: (y: number) => number): string {
  return rects
    .map(([x0, y0, x1, y1]) => {
      const a = sx(x0).toFixed(1);
      const b = sx(x1).toFixed(1);
      return `M${a},${sy(y0).toFixed(1)}H${b}V${sy(y1).toFixed(1)}H${a}Z`;
    })
    .join("");
}

/** Index of the last entry of an increasing array at most `v`, or -1. */
function below(a: ArrayLike<number>, v: number): number {
  let lo = 0;
  let hi = a.length;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (a[mid]! <= v) lo = mid + 1;
    else hi = mid;
  }
  return lo - 1;
}

/** The dimension of the module at `(a, r)`: the Hilbert function at the grid point below, 0 below the grid. */
export function dimensionAt(
  xs: ArrayLike<number>,
  ys: ArrayLike<number>,
  hilbert: ArrayLike<number>,
  a: number,
  r: number,
): number {
  const ix = below(xs, a);
  const iy = below(ys, r);
  return ix < 0 || iy < 0 ? 0 : hilbert[iy * xs.length + ix]!;
}

/** The point of the line at `t`. */
export function pointAt(point: readonly number[], direction: readonly number[], t: number): [number, number] {
  return [point[0]! + t * direction[0]!, point[1]! + t * direction[1]!];
}

/** The parameters `[t0, t1]` of the part of the line inside the view, or null when it misses the view. */
export function clipLine(point: readonly number[], direction: readonly number[], view: View): [number, number] | null {
  let t0 = -Infinity;
  let t1 = Infinity;
  const axes: [number, number, number, number][] = [
    [point[0]!, direction[0]!, view.x0, view.x1],
    [point[1]!, direction[1]!, view.y0, view.y1],
  ];
  for (const [p, d, lo, hi] of axes) {
    if (d === 0) {
      if (p < lo || p > hi) return null;
      continue;
    }
    const a = (lo - p) / d;
    const b = (hi - p) / d;
    t0 = Math.max(t0, Math.min(a, b));
    t1 = Math.min(t1, Math.max(a, b));
  }
  return t0 <= t1 ? [plain(t0), plain(t1)] : null;
}

/** `[birth, death, …]` as bars, in the given order. */
export function barsOf(pairs: ArrayLike<number>): Bar[] {
  const out: Bar[] = [];
  for (let i = 0; i + 1 < pairs.length; i += 2) out.push({ birth: pairs[i]!, death: pairs[i + 1]! });
  return out;
}

/**
 * The range of the barcode's axis: the part of the line in the plane (`segment`), widened to every birth
 * and every finite death. Infinite bars run to its end.
 */
export function barcodeRange(bars: readonly Bar[], segment: [number, number] | null): [number, number] {
  let lo = segment ? segment[0] : Infinity;
  let hi = segment ? segment[1] : -Infinity;
  for (const b of bars) {
    lo = Math.min(lo, b.birth);
    hi = Math.max(hi, b.birth);
    if (Number.isFinite(b.death)) hi = Math.max(hi, b.death);
  }
  if (!Number.isFinite(lo)) return [0, 1];
  if (!(hi > lo)) hi = lo + 1;
  return [lo, hi];
}

/** A bar placed in a lane beside the line: `from` and `to` are its ends clipped to the axis. */
export interface Placed {
  index: number;
  lane: number;
  from: number;
  to: number;
}

/**
 * Lanes for the bars drawn beside the line, the longest nearest it: each bar takes the first lane where it
 * stays `gap` away from every bar already there. Bars clipped to `[t0, t1]`; a bar outside it is skipped,
 * and a bar that finds no lane among `maxLanes` is counted in `hidden`.
 */
export function lanes(
  bars: readonly Bar[],
  [t0, t1]: [number, number],
  gap: number,
  maxLanes: number,
): { placed: Placed[]; hidden: number } {
  const items = bars
    .map((b, index) => ({ index, from: Math.max(b.birth, t0), to: Math.min(b.death, t1) }))
    .filter((b) => b.to > b.from)
    .sort((p, q) => q.to - q.from - (p.to - p.from) || p.index - q.index);
  const taken: { from: number; to: number }[][] = [];
  const placed: Placed[] = [];
  let hidden = 0;
  for (const b of items) {
    let lane = taken.findIndex((l) => l.every((o) => b.to + gap <= o.from || o.to + gap <= b.from));
    if (lane < 0) {
      if (taken.length >= maxLanes) {
        hidden++;
        continue;
      }
      lane = taken.length;
      taken.push([]);
    }
    taken[lane]!.push(b);
    placed.push({ index: b.index, lane, from: b.from, to: b.to });
  }
  return { placed, hidden };
}

/** The complex of the function-Rips bifiltration at `(a, r)`, as the figure draws it. */
export interface ComplexAt {
  /** 1 for a point with value at most `a`. */
  admitted: Uint8Array;
  /** How many points that is. */
  points: number;
  /** The edges `[i, j, …]` (i < j) among them of length at most `r`; null when there are more than EDGE_CAP. */
  edges: Uint32Array | null;
  edgeCount: number;
}

export function complexAt(coords: Float64Array, values: ArrayLike<number>, a: number, r: number): ComplexAt {
  const n = coords.length / 2;
  const admitted = new Uint8Array(n);
  const ids: number[] = [];
  for (let i = 0; i < n; i++) {
    if (values[i]! <= a) {
      admitted[i] = 1;
      ids.push(i);
    }
  }
  const list: number[] = [];
  let edgeCount = 0;
  for (let p = 0; p < ids.length; p++) {
    const i = ids[p]!;
    for (let q = p + 1; q < ids.length; q++) {
      const j = ids[q]!;
      const dx = coords[2 * i]! - coords[2 * j]!;
      const dy = coords[2 * i + 1]! - coords[2 * j + 1]!;
      if (Math.sqrt(dx * dx + dy * dy) <= r) {
        edgeCount++;
        if (edgeCount <= EDGE_CAP) list.push(i, j);
      }
    }
  }
  return { admitted, points: ids.length, edges: edgeCount <= EDGE_CAP ? Uint32Array.from(list) : null, edgeCount };
}

/**
 * The angle, in whole degrees from 0 to 90, of the line of non-negative slope through `point` nearest to
 * `target`: the target's own direction, or its opposite, or the nearer axis. Null at the point itself.
 */
export function angleToward(point: readonly number[], target: readonly number[]): number | null {
  let dx = target[0]! - point[0]!;
  let dy = target[1]! - point[1]!;
  if (dx === 0 && dy === 0) return null;
  if (dx <= 0 && dy <= 0) {
    dx = -dx;
    dy = -dy;
  }
  if (dx < 0) return ANGLE_MAX;
  if (dy < 0) return ANGLE_MIN;
  return Math.round((Math.atan2(dy, dx) * 180) / Math.PI);
}

/** A point of the plane kept inside the view, rounded to three decimals. */
export function clampToView(p: readonly number[], view: View): [number, number] {
  return [
    plain(round3(Math.min(view.x1, Math.max(view.x0, p[0]!)))),
    plain(round3(Math.min(view.y1, Math.max(view.y0, p[1]!)))),
  ];
}

/** The line's point after an arrow key (Shift: the larger step), or null for another key. */
export function nudgePoint(point: readonly number[], key: string, large: boolean, view: View): [number, number] | null {
  const s = large ? KEY_STEP_LARGE : KEY_STEP;
  const [x, y] = point as [number, number];
  const moved: Record<string, [number, number]> = {
    ArrowLeft: [x - s, y],
    ArrowRight: [x + s, y],
    ArrowDown: [x, y - s],
    ArrowUp: [x, y + s],
  };
  return key in moved ? clampToView(moved[key]!, view) : null;
}

/** Grades `[x, y, …]` with their multiplicity, ordered by y, then x. */
export function gradeGroups(grades: ArrayLike<number>): { x: number; y: number; count: number }[] {
  const byKey = new Map<string, { x: number; y: number; count: number }>();
  for (let i = 0; i + 1 < grades.length; i += 2) {
    const x = grades[i]!;
    const y = grades[i + 1]!;
    const key = `${x},${y}`;
    const g = byKey.get(key);
    if (g) g.count++;
    else byKey.set(key, { x, y, count: 1 });
  }
  return [...byKey.values()].sort((p, q) => p.y - q.y || p.x - q.x);
}

/** A number to `digits` decimals, `∞` for Infinity, never `-0.000`. */
export function fmt(x: number, digits = 3): string {
  if (x === Infinity) return "∞";
  if (x === -Infinity) return "−∞";
  const s = x.toFixed(digits);
  return /^-0\.?0*$/.test(s) ? s.slice(1) : s;
}

/** The line as the object literal `fiberedBarcode` takes. */
export function lineLiteral(line: Line): string {
  return `{ point: [${line.point[0]}, ${line.point[1]}], angle: ${line.angle} }`;
}

/** A RIVET input file the figure's second tab starts from. */
export interface RivetPreset {
  id: "points" | "bifiltration" | "firep";
  label: string;
  /** The degree the tab selects with it. */
  degree: 0 | 1;
  text: string;
}

export const RIVET_PRESETS: readonly RivetPreset[] = [
  {
    id: "points",
    label: "Points, ball density",
    degree: 0,
    text: `# Two clusters of four points, and two points between them
--datatype points
--function balldensity[]

0,0
0.2,0.1
0.1,-0.2
-0.1,0.15
2,0
2.2,0.1
1.9,-0.15
2.1,0.2
1,0.6
1,-0.7
`,
  },
  {
    id: "bifiltration",
    label: "Bifiltration",
    degree: 1,
    text: `# A square's boundary from (0, 0). A diagonal and the two triangles on it
# fill the square at (2, 0); a vertex in the middle and four triangles fill it
# at (0, 1). Vertex 5 and its edges make a second loop at (1, 0), filled by a
# triangle with two grades, (1, 1) and (3, 0).
--datatype bifiltration

0 ; 0 0
1 ; 0 0
2 ; 0 0
3 ; 0 0
0 1 ; 0 0
1 2 ; 0 0
2 3 ; 0 0
0 3 ; 0 0
0 2 ; 2 0
0 1 2 ; 2 0
0 2 3 ; 2 0
4 ; 0 1
0 4 ; 0 1
1 4 ; 0 1
2 4 ; 0 1
3 4 ; 0 1
0 1 4 ; 0 1
1 2 4 ; 0 1
2 3 4 ; 0 1
0 3 4 ; 0 1
5 ; 1 0
1 5 ; 1 0
2 5 ; 1 0
1 2 5 ; 1 1 3 0
`,
  },
  {
    id: "firep",
    label: "FIRep",
    degree: 1,
    text: `# RIVET's FIRep example: a triangle's boundary present from (0, 0),
# filled in at (1, 0) and at (0, 1)
--datatype firep
2 3 3
1 0 ; 0 1 2
0 1 ; 0 1 2
0 0 ; 1 2
0 0 ; 0 2
0 0 ; 0 1
`,
  },
];

/** What `parseRivetInput` returns, as `describeRivetInput` reads it. */
export interface ParsedRivetInput {
  datatype: string;
  flags: Record<string, string | true>;
  points?: { coords: ArrayLike<number>; d: number };
  distances?: { distances: ArrayLike<number> };
  values?: ArrayLike<number>;
  maxDistance: number;
  bifiltration?: { dims: ArrayLike<number>; grades: ArrayLike<number> };
  firep?: { high: { offsets: ArrayLike<number> }; low: { offsets: ArrayLike<number> }; lowRank: number };
}

const CELL_NAMES = [
  ["vertex", "vertices"],
  ["edge", "edges"],
  ["triangle", "triangles"],
  ["tetrahedron", "tetrahedra"],
];

/**
 * The data `parseRivetInput` read from a file, in a line: its kind, then what that kind holds (points, a
 * distance matrix, function values, cells and grades, or the two maps of a FIRep), then `--maxdist` and the
 * other flags.
 */
export function describeRivetInput(input: ParsedRivetInput): string {
  const parts = [`datatype ${input.datatype}`];
  if (input.points) {
    const n = input.points.coords.length / input.points.d;
    parts.push(`${n} points in ${input.points.d} dimensions`);
  }
  if (input.distances) {
    const m = Math.round(Math.sqrt(input.distances.distances.length));
    parts.push(`a ${m} × ${m} distance matrix`);
  }
  if (input.values) parts.push(`${input.values.length} function values`);
  if (input.bifiltration) {
    const { dims, grades } = input.bifiltration;
    const counts: number[] = [];
    for (let i = 0; i < dims.length; i++) counts[dims[i]!] = (counts[dims[i]!] ?? 0) + 1;
    const byDim = Array.from(counts, (c = 0, k) => `${c} ${CELL_NAMES[k]?.[c === 1 ? 0 : 1] ?? `${k}-cells`}`).join(", ");
    parts.push(`${dims.length} cells (${byDim}) with ${grades.length / 2} grades`);
  }
  if (input.firep) {
    const { high, low, lowRank } = input.firep;
    parts.push(`C2 → C1 ${high.offsets.length - 1} columns, C1 → C0 ${low.offsets.length - 1} columns, C0 rank ${lowRank}`);
  }
  if (Number.isFinite(input.maxDistance)) parts.push(`--maxdist ${input.maxDistance}`);
  for (const [k, v] of Object.entries(input.flags)) {
    if (k === "datatype" || k === "maxdist") continue;
    parts.push(v === true ? `--${k}` : `--${k} ${v}`);
  }
  return parts.join(" · ");
}
