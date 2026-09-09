/**
 * Scalar lenses (filter functions) for the Mapper instrument.
 *
 * M2 ships two: one ambient coordinate, and a caller-supplied per-point
 * channel. Anything else (PCA, density, eccentricity) is a channel the caller
 * computes and passes as `user`, so the record still says exactly what ran.
 */

import type { MapperFilterOptions } from './types.js';

export interface EvaluatedLens {
  method: string;
  params: Record<string, unknown>;
  /** Length n, every entry finite. */
  values: number[];
}

/**
 * Evaluate the lens on every point. Validates the lens options against the
 * point set (axis in range, user values of length n and finite).
 */
export function evaluateLens(
  points: ArrayLike<number>,
  dimension: number,
  numPoints: number,
  filter: MapperFilterOptions
): EvaluatedLens {
  if (filter === null || typeof filter !== 'object') {
    throw new Error('filter must be an object with a method field');
  }
  switch (filter.method) {
    case 'coordinate': {
      const axis = filter.axis;
      if (!Number.isInteger(axis) || axis < 0 || axis >= dimension) {
        throw new Error(
          `Filter axis must be an integer in [0, ${dimension}), got ${axis}`
        );
      }
      const values = new Array<number>(numPoints);
      for (let p = 0; p < numPoints; p++) {
        values[p] = points[p * dimension + axis]!;
      }
      return { method: 'coordinate', params: { axis }, values };
    }
    case 'user': {
      const supplied = filter.values;
      if (supplied === null || typeof supplied !== 'object' || typeof supplied.length !== 'number') {
        throw new Error('Filter values must be an array-like of numbers');
      }
      if (supplied.length !== numPoints) {
        throw new Error(
          `Filter values length (${supplied.length}) must equal the number of points (${numPoints})`
        );
      }
      const values = new Array<number>(numPoints);
      for (let p = 0; p < numPoints; p++) {
        const v = supplied[p];
        if (typeof v !== 'number' || !Number.isFinite(v)) {
          throw new Error('All filter values must be finite numbers');
        }
        values[p] = v;
      }
      const params: Record<string, unknown> = {};
      if (filter.name !== undefined) {
        if (typeof filter.name !== 'string') {
          throw new Error(`Filter name must be a string when given, got ${String(filter.name)}`);
        }
        params.name = filter.name;
      }
      return { method: 'user', params, values };
    }
    default: {
      const method = (filter as { method?: unknown }).method;
      throw new Error(
        `Unknown filter method ${JSON.stringify(method)}; expected 'coordinate' or 'user'`
      );
    }
  }
}
