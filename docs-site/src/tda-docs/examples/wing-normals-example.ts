/**
 * The data and the computation of the wing complex figure on normals (WingNormalsExample.tsx): the twenty-four
 * points of the guide's first figure (wing-example.ts), `wingComplex` at the reader's `maxEpsilon` with normals
 * estimated from k neighbours or supplied as the curve's outward normals, the wings `wings` returns for the same
 * options, and the loops open at that ε. Pure apart from the module passed in, so the integration test runs the
 * figure's own call.
 */
import type * as Tda from "@topolab/tda";
import { POINTS_COUNT, SPINE_RATIO, sampleBean } from "./wing-example.ts";
import { cellsByDim, type Cell } from "./live-figure.ts";

export { SPINE_RATIO };

/** The guide figure's points on `(1.7 cos t, 0.95 sin t + 0.45 cos 2t)`, rounded to three decimals. */
export const WN_POINTS: readonly (readonly [number, number])[] = sampleBean();

/** The wing angle θ of the figure: 60°. */
export const THETA = Math.PI / 3;

/**
 * The unit outward normals of the curve at the sample parameters t = 2πi/24: the tangent
 * `(−1.7 sin t, 0.95 cos t − 0.9 sin 2t)` turned clockwise by 90°, rounded to 6 decimals.
 */
export const OUTWARD_NORMALS: readonly number[] = (() => {
  const out: number[] = [];
  for (let i = 0; i < POINTS_COUNT; i++) {
    const t = (2 * Math.PI * i) / POINTS_COUNT;
    const dx = -1.7 * Math.sin(t);
    const dy = 0.95 * Math.cos(t) - 0.9 * Math.sin(2 * t);
    const l = Math.hypot(dx, dy);
    out.push(Math.round((dy / l) * 1e6) / 1e6, Math.round((-dx / l) * 1e6) / 1e6);
  }
  return out;
})();

/** The normals choices: a neighbour count, or the curve's outward normals supplied. */
export type NormalsChoice = 4 | 6 | 10 | "outward";
export const NORMALS_CHOICES: readonly { value: NormalsChoice; label: string }[] = [
  { value: 4, label: "k = 4" },
  { value: 6, label: "k = 6" },
  { value: 10, label: "k = 10" },
  { value: "outward", label: "outward, supplied" },
];
export const DEFAULT_NORMALS: NormalsChoice = 6;

export const EPS_MIN = 0.05;
export const EPS_MAX = 1.3;
export const EPS_STEP = 0.01;
export const DEFAULT_EPS = 0.5;

export interface WingNormalsResult {
  /** The wing of each point: its unit normal and its outline at unit scale (six offsets). */
  wings: { normal: [number, number]; outline: [number, number][]; source: string }[];
  /** `wingComplex(maxEpsilon: ε)` by dimension. */
  cells: Cell[][];
  /** The points whose normal points into the curve (negative dot product with the outward normal). */
  inward: number[];
  /** Essential H1 classes of the truncated complex: the loops open at ε. */
  loops: number;
}

/** The `normals` option of a choice. */
export function normalsOption(choice: NormalsChoice): number | number[] {
  return choice === "outward" ? [...OUTWARD_NORMALS] : choice;
}

/** `wings` and `wingComplex` at `maxEpsilon` ε with the chosen normals. */
export function computeWingNormals(tda: typeof Tda, choice: NormalsChoice, eps: number): WingNormalsResult {
  const points = tda.pointCloud(WN_POINTS);
  const opts = { q: SPINE_RATIO, theta: THETA, normals: normalsOption(choice) };
  const wings = tda.wings(points, opts).map((w) => ({
    normal: [w.normal[0]!, w.normal[1]!] as [number, number],
    outline: w.outline.map((o) => [o[0]!, o[1]!] as [number, number]),
    source: w.normalSource,
  }));
  const complex = tda.wingComplex(points, { ...opts, maxEpsilon: eps, maxSimplexDim: 2 });
  const inward = wings
    .map((w, i) =>
      w.normal[0] * OUTWARD_NORMALS[2 * i]! + w.normal[1] * OUTWARD_NORMALS[2 * i + 1]! < 0 ? i : -1,
    )
    .filter((i) => i >= 0);
  const h1 = tda.persistence(complex).pairs[1] ?? new Float64Array();
  let loops = 0;
  for (let i = 1; i < h1.length; i += 2) if (h1[i] === Infinity) loops++;
  return { wings, cells: cellsByDim(complex), inward, loops };
}

/** The wing of point `i` at scale ε as six world points. */
export function wingPolygon(
  i: number,
  outline: readonly (readonly [number, number])[],
  eps: number,
): [number, number][] {
  const [x, y] = WN_POINTS[i]!;
  return outline.map(([dx, dy]) => [x + eps * dx, y + eps * dy]);
}
