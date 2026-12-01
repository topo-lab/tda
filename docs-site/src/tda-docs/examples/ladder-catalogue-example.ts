/**
 * The computation of the catalogue figure (LadderCatalogueExample.tsx): the indecomposables of CL(n) from
 * `clnCatalogue(n)`, each with its extension by zero in CL(4) from `cl4Catalogue()`. Pure apart from the module
 * passed in, so the integration test runs the figure's own calls.
 */
import type * as Ladder from "@topolab/tda/ladder";

export const CATALOGUE_NS = [1, 2, 3, 4] as const;
export const DEFAULT_CATALOGUE_N = 3;

export interface CatalogueItem {
  name: string;
  isInterval: boolean;
  /** `dims[row − 1][column − 1]` on CL(n). */
  dims: number[][];
  cl4Index: number;
  cl4Name: string;
  /** The extension by zero on CL(4), `cl4Dims[row − 1][column − 1]`. */
  cl4Dims: number[][];
}

export interface CatalogueResult {
  n: number;
  items: CatalogueItem[];
  intervals: number;
  nonIntervals: number;
  cl4Indecomposables: number;
  cl4Courses: number;
}

/** A dimension vector (index `(row − 1)·n + column − 1`) as rows: `[row 1, row 2]`. */
export function rowsOf(dimensionVector: readonly number[], n: number): number[][] {
  return [dimensionVector.slice(0, n), dimensionVector.slice(n, 2 * n)];
}

export function computeCatalogue(ladder: typeof Ladder, n: number): CatalogueResult {
  const cl4 = ladder.cl4Catalogue();
  const items = ladder.clnCatalogue(n).map((x) => ({
    name: x.name,
    isInterval: x.interval !== null,
    dims: rowsOf(x.dimensionVector, n),
    cl4Index: x.cl4Index,
    cl4Name: x.cl4Name,
    cl4Dims: rowsOf(cl4.indecomposables[x.cl4Index]!.dimensionVector, 4),
  }));
  const intervals = items.filter((x) => x.isInterval).length;
  return {
    n,
    items,
    intervals,
    nonIntervals: items.length - intervals,
    cl4Indecomposables: cl4.indecomposables.length,
    cl4Courses: cl4.courses.length,
  };
}

/** The total dimension of a dimension vector given as rows. */
export function totalDim(dims: readonly (readonly number[])[]): number {
  return dims.flat().reduce((a, b) => a + b, 0);
}
