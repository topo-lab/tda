/**
 * The data and the computation of the bifiltration and FIRep figure (BifiltrationFirepExample.tsx): one module,
 * a triangle's boundary present from (0, 0) and filled in at two grades the reader sets, given to
 * `bifiltrationPresentation` as a bifiltered complex (the triangle with two grades) or to `firepPresentation` as
 * a chain complex of free modules (two generators of C2, one per filling), with its Hilbert function and bigraded
 * Betti numbers from `bigradedBetti`. Pure apart from the module passed in.
 */
import type * as Tda from "@topolab/tda";

export type Grade = readonly [number, number];
export type Form = "bifiltration" | "firep";

export const FORMS: readonly { value: Form; label: string }[] = [
  { value: "bifiltration", label: "bifiltrationPresentation" },
  { value: "firep", label: "firepPresentation" },
];

/** The grades are whole numbers from 0 to GRADE_MAX on both axes. */
export const GRADE_MAX = 3;
export const DEFAULT_FIRST: Grade = [3, 1];
export const DEFAULT_SECOND: Grade = [1, 2];

/** The part of the plane drawn: both coordinates from −0.5 to 4. */
export const PLANE = { x0: -0.5, x1: GRADE_MAX + 1, y0: -0.5, y1: GRADE_MAX + 1 } as const;

/**
 * The triangle as a bifiltered complex: vertices 0–2 and edges 3–5 (01, 12, 02) at (0, 0), and the triangle,
 * cell 6, present from `first` and from `second` (multicritical: `gradeOffsets`).
 */
export function triangleBifiltration(first: Grade, second: Grade) {
  return {
    dims: Uint8Array.of(0, 0, 0, 1, 1, 1, 2),
    grades: Float64Array.of(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, ...first, ...second),
    gradeOffsets: Uint32Array.of(0, 1, 2, 3, 4, 5, 6, 8),
    offsets: Uint32Array.of(0, 0, 0, 0, 2, 4, 6, 9),
    facets: Uint32Array.of(0, 1, 1, 2, 0, 2, 3, 4, 5),
  };
}

/**
 * The same module as a FIRep `C2 → C1 → C0`: C2 one generator per filling, at its grade, with boundary all three
 * edges; C1 the three edges at (0, 0); C0 the three vertices.
 */
export function triangleFirep(first: Grade, second: Grade) {
  return {
    high: { grades: Float64Array.of(...first, ...second), offsets: Uint32Array.of(0, 3, 6), rows: Uint32Array.of(0, 1, 2, 0, 1, 2) },
    low: { grades: Float64Array.of(0, 0, 0, 0, 0, 0), offsets: Uint32Array.of(0, 2, 4, 6), rows: Uint32Array.of(0, 1, 1, 2, 0, 2) },
    lowRank: 3,
  };
}

export interface ModuleResult {
  betti: ReturnType<typeof Tda.bigradedBetti>;
  generators: number;
  relations: number;
}

/** The H1 module of the triangle in the form chosen. */
export function computeTriangleModule(tda: typeof Tda, form: Form, first: Grade, second: Grade): ModuleResult {
  const p =
    form === "bifiltration"
      ? tda.bifiltrationPresentation(triangleBifiltration(first, second), { degree: 1 })
      : tda.firepPresentation(triangleFirep(first, second), { degree: 1 });
  return { betti: tda.bigradedBetti(p), generators: p.generators.length / 2, relations: p.relations.length / 2 };
}

/** `[x, y]` pairs of a flat grade array, as `(x, y)` text joined by commas; `none` when empty. */
export function gradesText(grades: ArrayLike<number>): string {
  const out: string[] = [];
  for (let i = 0; i + 1 < grades.length; i += 2) out.push(`(${grades[i]}, ${grades[i + 1]})`);
  return out.length ? out.join(", ") : "none";
}

/** Whether grade `a` is at most `b` in both coordinates. */
export function below(a: Grade, b: Grade): boolean {
  return a[0] <= b[0] && a[1] <= b[1];
}

/** The dimension of the module at (x, y) on paper: 1 where the boundary is present and no filling is. */
export function expectedDimension(first: Grade, second: Grade, x: number, y: number): number {
  if (x < 0 || y < 0) return 0;
  return below(first, [x, y]) || below(second, [x, y]) ? 0 : 1;
}

const list = (a: ArrayLike<number>) => `[${Array.from(a).join(", ")}]`;
const pairs = (a: ArrayLike<number>) => {
  const out: string[] = [];
  for (let i = 0; i + 1 < a.length; i += 2) out.push(`${a[i]},${a[i + 1]}`);
  return `[${out.join(", ")}]`;
};

/** The argument of the function chosen, as it is passed, one field per line (grades in pairs). */
export function inputText(form: Form, first: Grade, second: Grade): string[] {
  if (form === "bifiltration") {
    const b = triangleBifiltration(first, second);
    return [
      `dims: ${list(b.dims)}`,
      `grades: ${pairs(b.grades)}`,
      `gradeOffsets: ${list(b.gradeOffsets)}`,
      `offsets: ${list(b.offsets)}`,
      `facets: ${list(b.facets)}`,
    ];
  }
  const f = triangleFirep(first, second);
  return [
    `high.grades: ${pairs(f.high.grades)}`,
    `high.offsets: ${list(f.high.offsets)}`,
    `high.rows: ${list(f.high.rows)}`,
    `low.grades: ${pairs(f.low.grades)}`,
    `low.offsets: ${list(f.low.offsets)}`,
    `low.rows: ${list(f.low.rows)}`,
    `lowRank: ${f.lowRank}`,
  ];
}

/** Whether two results have the same Betti numbers and Hilbert function. */
export function sameModule(a: ModuleResult, b: ModuleResult): boolean {
  const eq = (x: ArrayLike<number>, y: ArrayLike<number>) => x.length === y.length && Array.from(x).every((v, i) => v === y[i]);
  return (
    eq(a.betti.b0, b.betti.b0) &&
    eq(a.betti.b1, b.betti.b1) &&
    eq(a.betti.b2, b.betti.b2) &&
    eq(a.betti.xs, b.betti.xs) &&
    eq(a.betti.ys, b.betti.ys) &&
    eq(a.betti.hilbert, b.betti.hilbert)
  );
}
