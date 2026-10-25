/**
 * The consumer's own assertions: platform-neutral (no `node:` import), so the
 * files that use them also compile under the browser configuration.
 */

export function expect(condition: unknown, what: string): asserts condition {
  if (!condition) throw new Error(`consumer check failed: ${what}`);
}

/** `actual` equals `expected` entry by entry, exactly or within `tolerance`. */
export function same(actual: ArrayLike<number>, expected: readonly number[], what: string, tolerance = 0): void {
  const got = Array.from(actual);
  const ok =
    got.length === expected.length &&
    got.every((v, i) => {
      const e = expected[i]!;
      return Object.is(v, e) || (tolerance > 0 && Math.abs(v - e) <= tolerance);
    });
  expect(ok, `${what}: expected ${JSON.stringify(expected)}, got ${JSON.stringify(got)}`);
}

/** The first `[birth, death]` of a flat pair array (an H_k of a diagram). */
export function firstPair(pairs: Float64Array | undefined, what: string): [number, number] {
  expect(pairs !== undefined && pairs.length >= 2, `${what} has a pair`);
  return [pairs[0]!, pairs[1]!];
}
