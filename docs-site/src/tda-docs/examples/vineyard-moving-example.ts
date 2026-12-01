/**
 * The data and the computation of the moving-points vineyard figure (VineyardMovingExample.tsx): eight points near
 * a circle stretched horizontally, the vineyard of the motion by `ripsVineyard(clouds)` or by
 * `vineyard(complex, frames)` on `ripsComplex` of the first cloud, and its H0 and H1 vines. Pure apart from the
 * module passed in, so the integration test runs the figure's own call.
 */
import type * as Tda from "@topolab/tda";

/** Eight points near the unit circle, at irregular angles (evenly spaced points would tie their distances). */
export const MV_POINTS: readonly (readonly [number, number])[] = [
  [0.993, -0.118],
  [0.747, 0.665],
  [-0.072, 0.997],
  [-0.736, 0.677],
  [-0.995, -0.095],
  [-0.696, -0.719],
  [0.011, -1],
  [0.654, -0.756],
];

export const STRETCH_MIN = 1.2;
export const STRETCH_MAX = 3;
export const STRETCH_STEP = 0.1;
export const DEFAULT_STRETCH = 2.5;
export const DIAGRAM_MAX = 3;

export type Builder = "rips" | "general";
export const BUILDERS: readonly { value: Builder; label: string }[] = [
  { value: "rips", label: "ripsVineyard" },
  { value: "general", label: "vineyard" },
];

/** The second cloud: every x coordinate times `stretch`, rounded to 3 decimals. */
export function stretched(stretch: number): [number, number][] {
  return MV_POINTS.map(([x, y]) => [Math.round(stretch * x * 1000) / 1000, y]);
}

/** One vine: its dimension and its knots (time, birth, death). */
export interface Vine {
  dim: number;
  times: number[];
  births: number[];
  deaths: number[];
}

export interface MovingVineyard {
  /** The H0 and H1 vines, in the result's order. */
  vines: Vine[];
  /** Vines of higher dimension the result holds and the figure does not draw. */
  higher: number;
  transpositions: number;
  switches: number;
  /** The number of simplices of the complex the vineyard runs on. */
  simplices: number;
}

/** Each simplex's value in `cloud`: the length of its longest edge, as `ripsComplex` values it. */
export function longestEdges(
  complex: { vertices: ArrayLike<number>; offsets: ArrayLike<number>; filtrations: ArrayLike<number> },
  cloud: readonly (readonly number[])[],
): number[] {
  const out: number[] = [];
  for (let i = 0; i < complex.filtrations.length; i++) {
    let m = 0;
    for (let a = complex.offsets[i]!; a < complex.offsets[i + 1]!; a++)
      for (let b = a + 1; b < complex.offsets[i + 1]!; b++) {
        const p = cloud[complex.vertices[a]!]!;
        const q = cloud[complex.vertices[b]!]!;
        m = Math.max(m, Math.sqrt((p[0]! - q[0]!) ** 2 + (p[1]! - q[1]!) ** 2));
      }
    out.push(m);
  }
  return out;
}

export function computeMovingVineyard(tda: typeof Tda, builder: Builder, stretch: number): MovingVineyard {
  const first = tda.pointCloud(MV_POINTS);
  const second = stretched(stretch);
  let V: Tda.Vineyard;
  let simplices: number;
  if (builder === "rips") {
    const R = tda.ripsVineyard([first, tda.pointCloud(second)], { maxDim: 1 });
    V = R;
    simplices = R.complex.filtrations.length;
  } else {
    const complex = tda.ripsComplex(first, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
    V = tda.vineyard(complex, [longestEdges(complex, second)]);
    simplices = complex.filtrations.length;
  }
  const vines: Vine[] = [];
  let higher = 0;
  for (let v = 0; v < V.dims.length; v++) {
    if (V.dims[v]! > 1) {
      higher++;
      continue;
    }
    const a = V.offsets[v]!;
    const b = V.offsets[v + 1]!;
    vines.push({
      dim: V.dims[v]!,
      times: Array.from(V.times.subarray(a, b)),
      births: Array.from(V.births.subarray(a, b)),
      deaths: Array.from(V.deaths.subarray(a, b)),
    });
  }
  return { vines, higher, transpositions: V.transpositions, switches: V.switches, simplices };
}
