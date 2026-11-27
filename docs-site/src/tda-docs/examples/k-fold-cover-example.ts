/**
 * Pure helpers for the k-fold cover live figure (KFoldCoverExample.tsx).
 * No DOM, no colour literals.
 */

/**
 * Nineteen points in R^3: eighteen around the unit circle with small deterministic z offsets
 * (|z| <= 0.005) so the cloud has full 3D affine rank (required by `kFoldCoverPersistence`),
 * plus one interior outlier near the origin. At k = 1 the interior outlier destroys the ring's
 * H1 class early; from k = 2 on, a single point cannot be covered k times on its own, so the
 * ring's cavity persists across a much wider range of squared radii.
 */
export const KFOLD_POINTS: readonly (readonly [number, number, number])[] = [
  [1.0, 0.0, 0.004],
  [0.985, 0.358, -0.003],
  [0.742, 0.622, 0.005],
  [0.525, 0.909, -0.004],
  [0.167, 0.946, 0.003],
  [-0.174, 0.985, -0.005],
  [-0.53, 0.918, 0.004],
  [-0.742, 0.622, -0.003],
  [-0.905, 0.329, 0.005],
  [-1.0, 0.0, -0.004],
  [-0.985, -0.358, 0.003],
  [-0.742, -0.622, -0.005],
  [-0.525, -0.909, 0.004],
  [-0.167, -0.946, -0.003],
  [0.174, -0.985, 0.005],
  [0.53, -0.918, -0.004],
  [0.742, -0.622, 0.003],
  [0.905, -0.329, -0.005],
  [0.08, -0.06, 0.006],
];

/** Index of the lone interior outlier in {@link KFOLD_POINTS}. */
export const OUTLIER_INDEX = 18;

/** Cover multiplicities offered by the k selector. */
export const K_VALUES = [1, 2, 3, 4] as const;

/** Default cover multiplicity on load. */
export const DEFAULT_K = 1;

/** Default squared radius on load: past the k = 1 H1 death (0.319) and inside the k = 2 cavity. */
export const DEFAULT_T = 0.45;

/** Fixed upper end of the squared-radius slider and diagram axes. */
export const T_MAX = 1.05;

/** Vertical coordinate of the infinity line on the persistence diagram. */
export const DIAGRAM_INF = T_MAX * 1.12;

/** Axis tick values for the persistence diagram. */
export const DIAGRAM_TICKS = [0, 0.25, 0.5, 0.75, 1] as const;

/** Linear scale mapping domain `[d0, d1]` onto range `[r0, r1]`. */
export function linScale(d0: number, d1: number, r0: number, r1: number): (v: number) => number {
  return (v: number) => r0 + ((v - d0) / (d1 - d0)) * (r1 - r0);
}

/** Planar viewport extent [-BOUND, BOUND] for the z = 0 slice. */
export const SLICE_BOUND = 1.85;

/** Interior grid resolution for contouring Cover_k(X, sqrt(t)) at z = 0. */
export const GRID_N = 76;

export interface Pair {
  dim: number;
  birth: number;
  death: number;
}

/** Converts flat `[b0, d0, ...]` arrays per dimension into sorted pairs (longest first per dim). */
export function pairsOf(raw: ArrayLike<number>[]): Pair[] {
  const out: Pair[] = [];
  raw.forEach((flat, dim) => {
    const own: Pair[] = [];
    for (let i = 0; i + 1 < flat.length; i += 2) {
      own.push({ dim, birth: flat[i]!, death: flat[i + 1]! });
    }
    own.sort((a, b) => b.death - b.birth - (a.death - a.birth));
    out.push(...own);
  });
  return out;
}

/** Returns fresh mutable rows for `pointCloud()`. */
export function kFoldRows(): number[][] {
  return KFOLD_POINTS.map((p) => [p[0], p[1], p[2]]);
}

/**
 * Evaluates the k-th smallest squared 3D distance from `(x, y, 0)` to `points` on an
 * `(n + 2) x (n + 2)` grid over `[-bound, bound]^2`, with a 1-cell `+Infinity` sentinel
 * border so every marching-squares contour loop is guaranteed closed.
 */
export function kthSquaredDistanceGrid(
  points: readonly (readonly [number, number, number])[],
  k: number,
  n = GRID_N,
  bound = SLICE_BOUND,
): Float64Array {
  const stride = n + 2;
  const grid = new Float64Array(stride * stride);
  grid.fill(Infinity);
  const m = points.length;
  if (k < 1 || k > m) return grid;
  const dists = new Float64Array(m);
  const step = (2 * bound) / (n - 1);

  for (let iy = 0; iy < n; iy++) {
    const y = -bound + iy * step;
    const rowOff = (iy + 1) * stride + 1;
    for (let ix = 0; ix < n; ix++) {
      const x = -bound + ix * step;
      for (let p = 0; p < m; p++) {
        const pt = points[p]!;
        const dx = x - pt[0];
        const dy = y - pt[1];
        const dz = pt[2];
        dists[p] = dx * dx + dy * dy + dz * dz;
      }
      // Partial selection for small k (1..4): O(m * k), avoids full sort allocation.
      for (let s = 0; s < k; s++) {
        let minIdx = s;
        let minVal = dists[s]!;
        for (let j = s + 1; j < m; j++) {
          if (dists[j]! < minVal) {
            minVal = dists[j]!;
            minIdx = j;
          }
        }
        dists[minIdx] = dists[s]!;
        dists[s] = minVal;
      }
      grid[rowOff + ix] = dists[k - 1]!;
    }
  }
  return grid;
}

interface Pt {
  x: number;
  y: number;
}

/**
 * Builds an SVG path string (closed loops for `fill-rule="evenodd"`) of the sublevel set
 * `{ (x, y) : grid(x, y) <= threshold }` using marching squares with an asymptotic decider
 * on ambiguous saddle cells.
 */
export function sublevelContourPath(
  grid: Float64Array,
  threshold: number,
  sx: (x: number) => number,
  sy: (y: number) => number,
  n = GRID_N,
  bound = SLICE_BOUND,
): string {
  if (!(threshold > 0)) return "";
  const stride = n + 2;
  const step = (2 * bound) / (n - 1);
  // World coordinate for padded grid index i in [0, n + 1].
  const coord = (idx: number) => -bound + (idx - 1) * step;

  // Directed segments keyed by unique edge id: horizontal edge (ix, iy, 0), vertical edge (ix, iy, 1).
  // Orientation keeps the inside (val <= threshold) to the left of each directed segment.
  const nextEdge = new Map<number, { to: number; x: number; y: number }>();

  const edgeKey = (ix: number, iy: number, orient: 0 | 1) => ((iy * (stride + 1) + ix) << 1) | orient;

  const interp = (v0: number, v1: number, p0: number, p1: number): number => {
    if (!Number.isFinite(v0) && !Number.isFinite(v1)) return (p0 + p1) * 0.5;
    if (!Number.isFinite(v0)) return p1;
    if (!Number.isFinite(v1)) return p0;
    const denom = v1 - v0;
    if (Math.abs(denom) < 1e-12) return (p0 + p1) * 0.5;
    const t = Math.min(Math.max((threshold - v0) / denom, 0.001), 0.999);
    return p0 + t * (p1 - p0);
  };

  const addSeg = (from: number, to: number, pt: Pt) => {
    nextEdge.set(from, { to, x: pt.x, y: pt.y });
  };

  // Cell (ix, iy) spans corners:
  //   0: (ix, iy)       bottom-left  (smaller y)
  //   1: (ix+1, iy)     bottom-right
  //   2: (ix+1, iy+1)   top-right    (larger y)
  //   3: (ix, iy+1)     top-left
  // Edges:
  //   B (bottom): (ix, iy, 0)     between 0 and 1
  //   R (right):  (ix+1, iy, 1)   between 1 and 2
  //   T (top):    (ix, iy+1, 0)   between 3 and 2
  //   L (left):   (ix, iy, 1)     between 0 and 3
  for (let iy = 0; iy < stride - 1; iy++) {
    const y0 = coord(iy);
    const y1 = coord(iy + 1);
    const row0 = iy * stride;
    const row1 = (iy + 1) * stride;
    for (let ix = 0; ix < stride - 1; ix++) {
      const v0 = grid[row0 + ix]!;
      const v1 = grid[row0 + ix + 1]!;
      const v2 = grid[row1 + ix + 1]!;
      const v3 = grid[row1 + ix]!;
      const mask = (v0 <= threshold ? 1 : 0) | (v1 <= threshold ? 2 : 0) | (v2 <= threshold ? 4 : 0) | (v3 <= threshold ? 8 : 0);
      if (mask === 0 || mask === 15) continue;

      const x0 = coord(ix);
      const x1 = coord(ix + 1);
      const kB = edgeKey(ix, iy, 0);
      const kR = edgeKey(ix + 1, iy, 1);
      const kT = edgeKey(ix, iy + 1, 0);
      const kL = edgeKey(ix, iy, 1);

      const pB = (): Pt => ({ x: interp(v0, v1, x0, x1), y: y0 });
      const pR = (): Pt => ({ x: x1, y: interp(v1, v2, y0, y1) });
      const pT = (): Pt => ({ x: interp(v3, v2, x0, x1), y: y1 });
      const pL = (): Pt => ({ x: x0, y: interp(v0, v3, y0, y1) });

      // Directed edges (inside on left, in math coordinates with y up):
      switch (mask) {
        case 1:
          addSeg(kL, kB, pL());
          break;
        case 2:
          addSeg(kB, kR, pB());
          break;
        case 3:
          addSeg(kL, kR, pL());
          break;
        case 4:
          addSeg(kR, kT, pR());
          break;
        case 5: {
          // Corners 0 and 2 inside: asymptotic decider via cell centre average.
          const avg = 0.25 * (v0 + v1 + v2 + v3);
          if (avg <= threshold) {
            addSeg(kL, kT, pL());
            addSeg(kR, kB, pR());
          } else {
            addSeg(kL, kB, pL());
            addSeg(kR, kT, pR());
          }
          break;
        }
        case 6:
          addSeg(kB, kT, pB());
          break;
        case 7:
          addSeg(kL, kT, pL());
          break;
        case 8:
          addSeg(kT, kL, pT());
          break;
        case 9:
          addSeg(kT, kB, pT());
          break;
        case 10: {
          // Corners 1 and 3 inside.
          const avg = 0.25 * (v0 + v1 + v2 + v3);
          if (avg <= threshold) {
            addSeg(kB, kL, pB());
            addSeg(kT, kR, pT());
          } else {
            addSeg(kB, kR, pB());
            addSeg(kT, kL, pT());
          }
          break;
        }
        case 11:
          addSeg(kT, kR, pT());
          break;
        case 12:
          addSeg(kR, kL, pR());
          break;
        case 13:
          addSeg(kR, kB, pR());
          break;
        case 14:
          addSeg(kB, kL, pB());
          break;
      }
    }
  }

  const visited = new Set<number>();
  const parts: string[] = [];
  for (const start of nextEdge.keys()) {
    if (visited.has(start)) continue;
    let cur: number | undefined = start;
    const pts: string[] = [];
    while (cur !== undefined && !visited.has(cur)) {
      visited.add(cur);
      const node = nextEdge.get(cur);
      if (!node) break;
      pts.push(`${sx(node.x).toFixed(1)},${sy(node.y).toFixed(1)}`);
      cur = node.to;
    }
    if (pts.length >= 3) {
      parts.push(`M${pts.join("L")}Z`);
    }
  }
  return parts.join("");
}

/** Three-decimal display formatter for squared radii and persistence values. */
export function fmt3(x: number): string {
  if (x === Infinity) return "∞";
  if (Object.is(x, -0) || x === 0) return "0.000";
  return x.toFixed(3);
}
