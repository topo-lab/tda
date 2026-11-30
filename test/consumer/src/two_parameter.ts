/**
 * The two-parameter exports of `@topolab/tda` and the augmented arrangement
 * of `@topolab/tda/experimental`, on the README's square with a late centre
 * (exact by hand: the square is born at (0, 1) and dies at (0, √2), its
 * diagonals, and at (1, 1), the centre).
 */
import {
  bifiltrationPresentation,
  bigradedBetti,
  coarsenPresentation,
  degreeRipsPresentation,
  fiberedBarcode,
  firepPresentation,
  functionRipsPresentation,
  parseRivetInput,
  pointCloud,
  rivetPresentation,
  type Bifiltration,
  type BigradedBetti,
  type CoarsenPresentationOptions,
  type FiberedBarcode,
  type Firep,
  type Presentation,
  type RivetInput,
  type SliceLine
} from '@topolab/tda';
import { augmentedArrangement, type AugmentedArrangement } from '@topolab/tda/experimental';
import { expect, same } from './expect.js';

export function useTwoParameter(): void {
  const points = pointCloud([[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0.5]]);
  const p: Presentation = functionRipsPresentation(points, [0, 0, 0, 0, 1], { degree: 1 });
  const b: BigradedBetti = bigradedBetti(p);
  same(b.b0, [0, 1], 'one generator at (0, 1)');
  same(b.b1, [1, 1, 0, Math.SQRT2], 'killed at (1, 1) and at (0, √2)');
  const up: SliceLine = { point: [0, 0], angle: 90 };
  const bar: FiberedBarcode = fiberedBarcode(p, up);
  same(bar.pairs, [1, Math.SQRT2], 'the square up the distance axis');
  const both: FiberedBarcode[] = fiberedBarcode(p, [up, { point: [1, 0], direction: [0, 1] }]);
  expect(both.length === 2 && both[1]!.pairs.length === 0, 'no bar once the centre is in');

  const arrangement: AugmentedArrangement = augmentedArrangement(p);
  expect(arrangement.cells >= 1 && arrangement.templates >= 1 && !arrangement.disposed, 'an arrangement');
  same(arrangement.fiberedBarcode(up).pairs, Array.from(bar.pairs), 'the arrangement answers as fiberedBarcode');
  const many: FiberedBarcode[] = arrangement.fiberedBarcode([up, { point: [0, 1], angle: 0 }]);
  same(many[1]!.pairs, [0, 1], 'along the function axis at distance 1');
  arrangement.dispose();
  expect(arrangement.disposed, 'disposed');

  const opts: CoarsenPresentationOptions = { ybins: 1 };
  const coarse: Presentation = coarsenPresentation(p, opts);
  // One distance bin, ending at √2: the square is born and filled at the
  // same grade, so the module is zero.
  expect(coarse.degree === 1 && coarse.generators.length === 0, 'one distance bin kills the square');

  const triangle: Bifiltration = {
    dims: Uint8Array.of(0, 0, 0, 1, 1, 1, 2),
    grades: Float64Array.of(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0),
    offsets: Uint32Array.of(0, 0, 0, 0, 2, 4, 6, 9),
    facets: Uint32Array.of(0, 1, 1, 2, 0, 2, 3, 4, 5)
  };
  const filled: Presentation = bifiltrationPresentation(triangle, { degree: 1 });
  same(bigradedBetti(filled).b1, [1, 0], 'the triangle is filled at (1, 0)');
  const degree: Presentation = degreeRipsPresentation(points, { degree: 0 });
  expect(degree.generators.length > 0, 'degree-Rips has components');

  // RIVET's FIRep example: a triangle's boundary at (0, 0), filled at (1, 0) and at (0, 1).
  const text = '--datatype firep\n2 3 3\n1 0 ; 0 1 2\n0 1 ; 0 1 2\n0 0 ; 1 2\n0 0 ; 0 2\n0 0 ; 0 1\n';
  const input: RivetInput = parseRivetInput(text);
  expect(input.datatype === 'firep' && input.firep !== undefined, 'a FIRep file');
  const firep: Firep = input.firep;
  same(bigradedBetti(firepPresentation(firep, { degree: 1 })).b1, [1, 0, 0, 1], 'the FIRep is filled at (1, 0) and (0, 1)');
  same(bigradedBetti(rivetPresentation(text, { degree: 1 })).b2, [1, 1], 'a second syzygy at (1, 1)');
}
