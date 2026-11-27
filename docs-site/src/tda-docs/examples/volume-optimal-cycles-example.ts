/**
 * Pure helpers for the Volume-optimal cycles live figure (VolumeOptimalCyclesExample.tsx).
 * No DOM, no colour literals.
 */

/**
 * Twenty-one planar points embedded in z = 0 (`alphaComplex` takes d = 3 and builds the exact
 * planar Delaunay/alpha triangulation when all points lie in a plane). They form three main loops
 * of different sizes plus two smaller pockets between them, giving five finite H1 pairs above
 * `minPersistence = 0.02`.
 */
export const VOC_POINTS: readonly (readonly [number, number, number])[] = [
  [-0.07, 0.02, 0],
  [-0.22, 0.44, 0],
  [-0.58, 0.68, 0],
  [-1.02, 0.64, 0],
  [-1.34, 0.36, 0],
  [-1.44, -0.06, 0],
  [-1.28, -0.46, 0],
  [-0.92, -0.68, 0],
  [-0.48, -0.62, 0],
  [-0.18, -0.34, 0],
  [0.36, 0.26, 0],
  [0.54, 0.64, 0],
  [0.94, 0.7, 0],
  [1.26, 0.46, 0],
  [1.3, 0.06, 0],
  [1.04, -0.24, 0],
  [0.62, -0.2, 0],
  [0.34, -0.58, 0],
  [0.72, -0.78, 0],
  [1.08, -0.62, 0],
  [0.14, 0.66, 0],
];

/** Persistence threshold passed to `volumeOptimalCycles` to filter out near-zero sliver triangles. */
export const MIN_PERSISTENCE = 0.02;

/** World-coordinate viewport bounds of the planar triangulation panel. */
export const MESH_BOUNDS = { xMin: -1.62, xMax: 1.48, yMin: -0.95, yMax: 0.9 } as const;

/** Fixed upper end of the H1 persistence diagram axes. */
export const DIAGRAM_MAX = 0.5;

/** Axis tick values for the H1 persistence diagram. */
export const DIAGRAM_TICKS = [0, 0.1, 0.2, 0.3, 0.4, 0.5] as const;

/** Linear scale mapping domain `[d0, d1]` onto range `[r0, r1]`. */
export function linScale(d0: number, d1: number, r0: number, r1: number): (v: number) => number {
  return (v: number) => r0 + ((v - d0) / (d1 - d0)) * (r1 - r0);
}

/** Extracts 1-simplices `[u, v]` from a materialized simplicial complex. */
export function meshEdgesOf(simplices: Iterable<{ vertices: readonly number[] }>): [number, number][] {
  const edges: [number, number][] = [];
  for (const s of simplices) {
    if (s.vertices.length === 2) edges.push([s.vertices[0]!, s.vertices[1]!]);
  }
  return edges;
}

export interface CycleItem {
  birth: number;
  death: number;
  persistence: number;
  cycleVertices: number[];
  cycleSimplices: number[][];
  volumeSimplices: number[][];
}

/** Returns fresh mutable 3D rows (z = 0) for `pointCloud()`. */
export function vocRows(): number[][] {
  return VOC_POINTS.map((p) => [p[0], p[1], p[2]]);
}

/** Sorts materialized volume-optimal cycles by persistence descending, then birth ascending. */
export function sortCycles(
  items: {
    birth: number;
    death: number;
    cycleVertices: number[];
    cycleSimplices: number[][];
    volumeSimplices: number[][];
    found: boolean;
  }[],
): CycleItem[] {
  return items
    .filter((c) => c.found)
    .map((c) => ({
      birth: c.birth,
      death: c.death,
      persistence: c.death - c.birth,
      cycleVertices: c.cycleVertices,
      cycleSimplices: c.cycleSimplices,
      volumeSimplices: c.volumeSimplices,
    }))
    .sort((a, b) => b.persistence - a.persistence || a.birth - b.birth);
}

/** Three-decimal display formatter for squared radii. */
export function fmt3(x: number): string {
  if (x === Infinity) return "∞";
  if (Object.is(x, -0) || x === 0) return "0.000";
  return x.toFixed(3);
}
