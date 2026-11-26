/**
 * Wrong usage the shipped declarations must reject. Every `@ts-expect-error`
 * is itself an error when the line below it compiles, so each line proves a
 * rejection. Type-checked under every configuration; never run.
 */
import {
  bettiNumbers,
  cechComplex,
  cubicalPersistence,
  diagramWasserstein,
  flatten,
  load,
  materialize,
  persistence,
  persistenceLandscape,
  pointCloud,
  removeOp,
  ripsPersistence,
  vineyard,
  cubicalVineyard,
  ripsVineyard,
  volumeOptimalCycles,
  zigzagPersistence,
  type CapacityError,
  type Diagram,
  type InsertOp,
  type Scale
} from '@topolab/tda';
import { connectedPersistenceDiagram, decomposeCL4, intervalApproximation, type LadderFiltration } from '@topolab/tda/ladder';
import { prepareComplex } from '@topolab/tda/experimental';
// @ts-expect-error built files are private: only the exports map resolves
import type * as Internal from '@topolab/tda/dist/index.js';
// @ts-expect-error prepareComplex is exported from ./experimental only
import { prepareComplex as fromRoot } from '@topolab/tda';
// @ts-expect-error a 0.2 name is not kept as an alias
import { GudhiAlphaComplex } from '@topolab/tda';

export type Unused = [typeof Internal, typeof fromRoot, typeof GudhiAlphaComplex];

export function rejected(diagram: Diagram, error: CapacityError, f: LadderFiltration): void {
  const cloud = pointCloud([[0, 0], [1, 0]]);
  const complex = flatten([{ vertices: [0], filtration: 0 }]);

  // Wrong argument types.
  // @ts-expect-error coords must be a Float64Array, not number[]
  ripsPersistence({ coords: [0, 0, 1, 0], d: 2 });
  // @ts-expect-error t is a number
  bettiNumbers(diagram, '1');
  // @ts-expect-error coeff is a number
  persistence(complex, { coeff: '3' });
  // @ts-expect-error construction is 'T' or 'V'
  cubicalPersistence({ values: new Float64Array(4), shape: [2, 2] }, { construction: 'X' });
  // @ts-expect-error a removal is not an insertion
  const op: InsertOp = removeOp(0);
  // @ts-expect-error zigzag takes operations, not cell ids
  zigzagPersistence([0, 1, 2]);
  // @ts-expect-error frames is an array of value arrays, not one array of numbers
  vineyard(complex, [0, 1, 2]);
  // @ts-expect-error cubicalVineyard takes an array of images
  cubicalVineyard({ values: new Float64Array(1), shape: [1] });
  // @ts-expect-error ripsVineyard takes an array of point clouds
  ripsVineyard({ coords: new Float64Array(2), d: 2 });
  // @ts-expect-error materialize takes a complex, cycles or representatives
  materialize({ births: new Float64Array(0) });
  // @ts-expect-error scale is one of the documented quantities
  const s: Scale = 'diameter';
  // @ts-expect-error flatten takes { vertices, filtration } objects
  flatten([[0, 1]]);

  // Misspelled options (excess property checks).
  // @ts-expect-error maxEdgeLength, not maxEdgeLenght
  ripsPersistence(cloud, { maxEdgeLenght: 1 });
  // @ts-expect-error minPersistence, not min_persistence
  persistence(complex, { min_persistence: 0.1 });
  // @ts-expect-error coeff, not coef
  decomposeCL4(f, { dim: 1, coef: 3 });

  // Missing required fields and arguments.
  // @ts-expect-error maxRadius is required
  cechComplex(cloud, { maxSimplexDim: 2 });
  // @ts-expect-error grid is required
  persistenceLandscape([0, 1], { layers: 2 });
  // @ts-expect-error order is required (no silent default)
  diagramWasserstein([0, 1], [0, 2]);
  // @ts-expect-error dim is required
  volumeOptimalCycles(complex, {});
  // @ts-expect-error dim is required
  intervalApproximation(f, {});
  // @ts-expect-error provenance is required
  connectedPersistenceDiagram(intervalApproximation(f, { dim: 0 }), { title: 'no provenance' });

  // exactOptionalPropertyTypes: an optional option is left out, not set to undefined.
  // @ts-expect-error maxDim?: number does not take undefined
  ripsPersistence(cloud, { maxDim: undefined });

  // noUncheckedIndexedAccess: a dimension may be missing from pairs.
  // @ts-expect-error pairs[1] is Float64Array | undefined
  const h1: Float64Array = diagram.pairs[1];

  // Read-only results.
  // @ts-expect-error CapacityError.code is readonly
  error.code = 'TOO_LARGE';
  // @ts-expect-error CapacityDetails fields are readonly
  error.details.requestedBytes = 0;
  const handle = prepareComplex(complex);
  // @ts-expect-error PreparedComplex.size is readonly
  handle.size = 3;
  // @ts-expect-error a ladder filtration is read-only
  f.n = 3;

  void [op, s, h1];
}

// @ts-expect-error a number is not a module source
void load(42);
