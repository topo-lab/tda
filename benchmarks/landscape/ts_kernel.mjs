// The pure-TypeScript landscape kernel that was tried and not shipped (see
// RESULTS.md): the same algorithm as the C++ kernel that the Rust one,
// rust/tda-core/src/representations/landscape.rs, replaced (pairs laid on
// their runs of the sorted grid, top-k buffers per point up to level 16, a
// sweep with selection above), written in JavaScript so profile.mjs can time
// it against the module call on the same inputs. Same values bit for bit
// (profile.mjs checks every output against the module's).
function firstAbove(xs, lo, g, v) {
  let hi = g;
  while (lo < hi) { const m = (lo + hi) >>> 1; if (xs[m] > v) hi = m; else lo = m + 1; }
  return lo;
}
function firstAtLeast(xs, lo, g, v) {
  let hi = g;
  while (lo < hi) { const m = (lo + hi) >>> 1; if (xs[m] >= v) hi = m; else lo = m + 1; }
  return lo;
}

function kthLargest(a, c, k) {
  const t = k - 1;
  let lo = 0, hi = c - 1;
  while (hi > lo) {
    const mid = (lo + hi) >>> 1;
    const x0 = a[lo], x1 = a[mid], x2 = a[hi];
    const p = x0 < x1 ? (x1 < x2 ? x1 : x0 < x2 ? x2 : x0) : x0 < x2 ? x0 : x1 < x2 ? x2 : x1;
    let i = lo, j = hi;
    while (i <= j) {
      while (a[i] > p) i++;
      while (a[j] < p) j--;
      if (i <= j) { const s = a[i]; a[i] = a[j]; a[j] = s; i++; j--; }
    }
    if (t <= j) hi = j; else if (t >= i) lo = i; else return a[t];
  }
  return a[t];
}

function sorted(bd, n, level, xs, out) {
  const g = xs.length;
  // One loop per case (V8 optimizes each on its own; a branch on the level
  // inside the inner loop cost 1.5x at 10,000 pairs).
  if (level === 1) {
    for (let j = 0; j < n; j++) {
      const b = bd[2 * j], d = bd[2 * j + 1];
      const hi = firstAtLeast(xs, 0, g, d);
      for (let i = firstAbove(xs, 0, hi, b); i < hi; i++) {
        const x = xs[i], u = x - b, w = d - x, v = u < w ? u : w;
        if (v > out[i]) out[i] = v;
      }
    }
    return;
  }
  if (level === 2) {
    const first = new Float64Array(g);
    for (let j = 0; j < n; j++) {
      const b = bd[2 * j], d = bd[2 * j + 1];
      const hi = firstAtLeast(xs, 0, g, d);
      for (let i = firstAbove(xs, 0, hi, b); i < hi; i++) {
        const x = xs[i], u = x - b, w = d - x, v = u < w ? u : w;
        if (v > out[i]) { const f = first[i]; if (v > f) { out[i] = f; first[i] = v; } else out[i] = v; }
      }
    }
    return;
  }
  if (level <= 16) {
    const top = new Float64Array(g * level);
    for (let j = 0; j < n; j++) {
      const b = bd[2 * j], d = bd[2 * j + 1];
      const hi = firstAtLeast(xs, 0, g, d);
      for (let i = firstAbove(xs, 0, hi, b); i < hi; i++) {
        const x = xs[i], u = x - b, w = d - x, v = u < w ? u : w;
        const base = i * level;
        let p = base + level - 1;
        if (!(v > top[p])) continue;
        while (p > base && top[p - 1] < v) { top[p] = top[p - 1]; p--; }
        top[p] = v;
      }
    }
    for (let i = 0; i < g; i++) out[i] = top[i * level + level - 1];
    return;
  }
  const enter = new Int32Array(g + 1), start = new Int32Array(n);
  let live = 0;
  for (let j = 0; j < n; j++) {
    const s = firstAbove(xs, 0, g, bd[2 * j]);
    if (s >= g || !(xs[s] < bd[2 * j + 1])) { start[j] = -1; continue; }
    start[j] = s; enter[s + 1]++; live++;
  }
  if (live < level) return;
  for (let i = 0; i < g; i++) enter[i + 1] += enter[i];
  const order = new Int32Array(live), fill = enter.slice(0, g);
  for (let j = 0; j < n; j++) if (start[j] >= 0) order[fill[start[j]]++] = j;
  const ab = new Float64Array(live), ad = new Float64Array(live), tents = new Float64Array(live);
  let m = 0, next = 0;
  for (let i = 0; i < g; i++) {
    const x = xs[i];
    for (const end = enter[i + 1]; next < end; next++) { const j = order[next]; ab[m] = bd[2 * j]; ad[m] = bd[2 * j + 1]; m++; }
    let c = 0;
    for (let a = 0; a < m;) {
      const d = ad[a];
      if (d <= x) { m--; ab[a] = ab[m]; ad[a] = ad[m]; continue; }
      const u = x - ab[a], w = d - x;
      tents[c++] = u < w ? u : w;
      a++;
    }
    if (c >= level) out[i] = kthLargest(tents, c, level);
  }
}

/** The whole TypeScript path for PersistencePair[] input (no validation): extraction, kernel, plain array. */
export function landscapeTS(pairs, level, points) {
  const bd = new Float64Array(2 * pairs.length);
  let n = 0;
  for (const p of pairs) if (p.birth < p.death && p.death !== Infinity) { bd[2 * n] = p.birth; bd[2 * n + 1] = p.death; n++; }
  const g = points.length;
  let ascending = true;
  for (let i = 1; i < g && ascending; i++) if (points[i] < points[i - 1]) ascending = false;
  const out = new Float64Array(g);
  if (ascending) {
    if (level <= n) sorted(bd, n, level, Float64Array.from(points), out);
    return Array.from(out);
  }
  const order = new Uint32Array(g).map((_, i) => i).sort((p, q) => points[p] - points[q]);
  const xs = Float64Array.from(order, (i) => points[i]);
  if (level <= n) sorted(bd, n, level, xs, out);
  const result = new Float64Array(g);
  for (let i = 0; i < g; i++) result[order[i]] = out[i];
  return Array.from(result);
}
