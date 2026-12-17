/**
 * Every value export of `@topolab/tda/ladder`, typed as a user would
 * type it. The octagon and its square are the README's example.
 */
import { pointCloud } from '@topolab/tda';
import {
  cl4Catalogue,
  clnCatalogue,
  connectedPersistenceDiagram,
  courseRank,
  decomposeCL4,
  flattenLadderFiltration,
  intervalApproximation,
  intervalName,
  isLoaded as isLadderLoaded,
  load as loadLadder,
  ripsThinningModel,
  unload as unloadLadder,
  version as ladderVersion,
  type CL4Course,
  type CL4Decomposition,
  type CL4Indecomposable,
  type CLnIndecomposable,
  type CpdLineSegmentV2,
  type CpdPointV2,
  type CpdRecordMeta,
  type CpdRecordV2,
  type FlatLadderFiltration,
  type IntervalApproximation,
  type LadderFiltration,
  type LadderInterval,
  type LadderOptions,
  type LoadSource,
  type PointCloud,
  type RipsThinningModelOptions
} from '@topolab/tda/ladder';
import { expect, same } from './expect.js';

export async function useLadder(expectedVersion: string, source?: LoadSource): Promise<void> {
  await loadLadder(source);
  expect(isLadderLoaded(), 'ladder isLoaded()');
  expect(ladderVersion() === expectedVersion, `ladder version() ${ladderVersion()}`);

  // The README's octagon: cos(π/4) = √½ is the constant Math.SQRT1_2.
  const s = Math.SQRT1_2;
  const rows: number[][] = [[1, 0], [s, s], [0, 1], [-s, s], [-1, 0], [-s, -s], [0, -1], [s, -s]];
  const cloud: PointCloud = pointCloud(rows);
  const thinning: RipsThinningModelOptions = { keep: rows.map((_, i) => i % 2 === 0), edgeLengths: [0.8, 1.5, 1.9, 2.1] };
  const ladder: FlatLadderFiltration = ripsThinningModel(cloud, thinning);
  expect(ladder.n === 4 && ladder.lower.length === 92, `ripsThinningModel: n ${ladder.n}, ${ladder.lower.length} simplices`);

  const h1: LadderOptions = { dim: 1 };
  const d: CL4Decomposition = decomposeCL4(ladder, h1);
  expect(d.isIntervalDecomposable, 'the octagon ladder is interval decomposable');
  expect(d.summands.map((s) => `${s.name} × ${s.multiplicity}`).join() === '[1,2]_2 ⊔ [2,3]_1 × 1', 'decomposeCL4 summands');

  const approx: IntervalApproximation = intervalApproximation(ladder, h1);
  const named: string[] = approx.intervals.filter((_, i) => approx.delta[i] !== 0).map(intervalName);
  expect(named.join() === '[1,2]_2 ⊔ [2,3]_1', `interval approximation ${named.join()}`);
  const coupled: LadderInterval = { upper: [1, 2], lower: [2, 3] };
  expect(intervalName(coupled) === '[1,2]_2 ⊔ [2,3]_1', 'intervalName of a typed interval');

  const meta: CpdRecordMeta = { title: 'Octagon and its square', provenance: 'consumer test' };
  const record: CpdRecordV2 = connectedPersistenceDiagram(approx, meta);
  const lineSegment: CpdLineSegmentV2 | undefined = record.lineSegments[0];
  const points: readonly CpdPointV2[] = record.upper;
  expect(record.schema === 'topolab.cpd.v2' && record.lineSegments.length === 1 && lineSegment !== undefined, 'cPD record');
  // Exclusive deaths: [1,2]_2 ⊔ [2,3]_1 is the line segment (1, 3) → (2, 4).
  const ends = [lineSegment.upper.birth, lineSegment.upper.death, lineSegment.lower.birth, lineSegment.lower.death];
  same(ends, [1, 3, 2, 4], 'the line segment of the octagon and its square');
  expect(lineSegment.multiplicity === 1 && points.every((p) => p.multiplicity !== 0), 'cPD multiplicities');

  const { indecomposables, courses } = cl4Catalogue();
  const firstIndecomposable: CL4Indecomposable | undefined = indecomposables[0];
  expect(indecomposables.length === 76 && courses.length === 76 && firstIndecomposable !== undefined, 'cl4Catalogue');
  const cl3: readonly CLnIndecomposable[] = clnCatalogue(3);
  same([1, 2, 3, 4].map((n) => clnCatalogue(n).length), [3, 11, 29, 76], 'clnCatalogue sizes');
  expect(cl3.filter((x) => x.interval === null).length === 2, 'CL(3) has two non-intervals');

  // courseRank along each course agrees with the ranks decomposeCL4 used.
  courses.forEach((course: CL4Course, i: number) => {
    const rank: number = courseRank(ladder, course.labels, h1);
    expect(rank === d.courseRanks[i], `courseRank of course ${course.id}`);
  });

  // A hand-written filtration: a hollow triangle in both rows, filled at
  // column 2 in the upper row only.
  const hollow: LadderFiltration = {
    n: 2,
    simplices: [[0], [1], [2], [0, 1], [1, 2], [0, 2], [0, 1, 2]],
    lower: [1, 1, 1, 1, 1, 1, 0],
    upper: [1, 1, 1, 1, 1, 1, 2]
  };
  const flat: FlatLadderFiltration = flattenLadderFiltration(hollow);
  expect(flat.offsets instanceof Uint32Array && flat.offsets.length === 8, 'flattenLadderFiltration offsets');
  same(flat.upper, [1, 1, 1, 1, 1, 1, 2], 'flattenLadderFiltration upper');
  const c = connectedPersistenceDiagram(intervalApproximation(flat, { dim: 1, coeff: 3 }), { title: 'hollow', provenance: 'consumer test' }).lineSegments[0];
  expect(c !== undefined && c.upper.death === 2 && c.lower.death === 3, 'the hollow triangle line segment');

  unloadLadder();
  expect(!isLadderLoaded(), 'ladder unload()');
}
