/**
 * Distance primitive for `src/mapper`. Written here so the Mapper artefact
 * has no link into `src/geom` and can stand alone.
 */

/** Squared Euclidean distance between points `i` and `j` of a flat array. */
export function squaredDistance(
  points: ArrayLike<number>,
  dimension: number,
  i: number,
  j: number
): number {
  const a = i * dimension;
  const b = j * dimension;
  let acc = 0;
  for (let k = 0; k < dimension; k++) {
    const d = points[a + k]! - points[b + k]!;
    acc += d * d;
  }
  return acc;
}
