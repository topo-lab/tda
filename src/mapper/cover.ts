/**
 * The cover options of the Mapper instrument. The cover itself (N closed
 * intervals of common length over the lens range, overlap fraction g; the
 * endpoint rule is in docs/MAPPER_INSTRUMENT.md) and its pull-back are
 * computed by the Rust core, rust/tda-core/src/mapper.
 */

/** The checks of `cover.intervals` and `cover.overlap`, with the API's messages. */
export function validateCoverOptions(intervals: number, overlap: number): void {
  if (typeof intervals !== 'number') throw new TypeError(`cover.intervals must be a number, got ${typeof intervals}`);
  if (!Number.isInteger(intervals) || intervals < 1) {
    throw new RangeError(`cover.intervals must be a positive integer, got ${intervals}`);
  }
  if (typeof overlap !== 'number') throw new TypeError(`cover.overlap must be a number, got ${typeof overlap}`);
  if (!(overlap >= 0 && overlap < 1)) {
    throw new RangeError(`cover.overlap must lie in [0, 1), got ${overlap}`);
  }
}
