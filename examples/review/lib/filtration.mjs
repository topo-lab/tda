/**
 * Pure filtration helpers for the review page. DOM-free by design: everything
 * in examples/review/lib/ is tested by test/review_components.test.mjs under
 * plain `node scripts/run_test_files.mjs`.
 */

/**
 * Sort simplices by (filtration, dimension) ascending, dropping non-finite
 * filtrations (k-fold emits +Infinity for clamped cells; those are never
 * rendered and never fed to persistence). Returns a new array.
 */
export function sortedFiniteSimplices(simplices) {
  return simplices
    .filter((s) => Number.isFinite(s.filtration))
    .sort((a, b) => a.filtration - b.filtration || a.vertices.length - b.vertices.length);
}

/**
 * Split simplices into per-dimension arrays: { 0: [...], 1: [...], 2: [...] }.
 * Dimensions above `maxDim` are dropped (tetrahedra are computed for correct
 * H2 deaths but never rendered).
 */
export function splitByDimension(simplices, maxDim = 2) {
  const out = {};
  for (let d = 0; d <= maxDim; d++) out[d] = [];
  for (const s of simplices) {
    const d = s.vertices.length - 1;
    if (d <= maxDim) out[d].push(s);
  }
  return out;
}

/**
 * Number of simplices with filtration <= t in a filtration-sorted array.
 * Binary search: O(log n) per slider tick.
 */
export function visibleCount(sortedSimplices, t) {
  let lo = 0;
  let hi = sortedSimplices.length;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (sortedSimplices[mid].filtration <= t) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

/**
 * Cut a filtration-sorted simplex array into at most `numBuckets` contiguous
 * buckets of near-equal size. Each bucket is { start, end, maxFiltration }
 * (end exclusive). The renderer turns each bucket into ONE SVG path and
 * toggles whole buckets on slider moves; only the single boundary bucket is
 * re-emitted per tick, so per-tick work is O(n / numBuckets), not O(n).
 * Bucket boundaries never split a run of equal filtration values, so
 * "bucket.maxFiltration <= t" is exact.
 */
export function bucketize(sortedSimplices, numBuckets) {
  const n = sortedSimplices.length;
  if (n === 0) return [];
  const buckets = [];
  const target = Math.max(1, Math.ceil(n / numBuckets));
  let start = 0;
  while (start < n) {
    let end = Math.min(n, start + target);
    // Do not split equal filtration values across buckets.
    while (end < n && sortedSimplices[end].filtration === sortedSimplices[end - 1].filtration) end++;
    buckets.push({ start, end, maxFiltration: sortedSimplices[end - 1].filtration });
    start = end;
  }
  return buckets;
}

/**
 * Slider range for one panel: [0, displayMax].
 *
 * Default is the max finite filtration, as specified. One guard: the alpha
 * panel passes no maxSquaredRadius, so its complex keeps near-degenerate
 * simplices whose squared circumradii are astronomically large but finite
 * (observed 7e7 on sphere_3d, versus p90 = 0.88 — the k-fold builder clamps
 * exactly these cells to +Infinity, the alpha path does not). Mapping the
 * slider to [0, 7e7] would park every visible event at t = 0. When the max
 * finite filtration exceeds `guardRatio` times the 99th percentile, fall back
 * to 1.15x the largest finite persistence-pair endpoint — the end of the range
 * where homology actually changes.
 */
export function displayMaxFiltration(sortedSimplices, pairs, guardRatio = 8) {
  const n = sortedSimplices.length;
  if (n === 0) return 1;
  const maxF = sortedSimplices[n - 1].filtration;
  if (maxF <= 0) return 1;
  const p99 = sortedSimplices[Math.min(n - 1, Math.floor(0.99 * n))].filtration;
  if (maxF <= guardRatio * Math.max(p99, Number.MIN_VALUE)) return maxF;
  let pairEnd = 0;
  for (const p of pairs) {
    if (Number.isFinite(p.birth)) pairEnd = Math.max(pairEnd, p.birth);
    if (p.death !== null && Number.isFinite(p.death)) pairEnd = Math.max(pairEnd, p.death);
  }
  return pairEnd > 0 ? Math.min(maxF, 1.15 * pairEnd) : maxF;
}
