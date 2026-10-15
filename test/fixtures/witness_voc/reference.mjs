/**
 * Test-only references for the Euclidean witness complex, written from the
 * definitions (see rust/tda-core/src/geometry/witness.rs and rust/tda-core/src/geometry/sampling.rs for
 * the same definitions; nothing here is shared with them).
 *
 *   farthestPointLandmarks   the greedy permutation (Gonzalez 1985) seeded at
 *       index 0: each next landmark is a point not chosen yet whose squared
 *       distance to the chosen set is largest, the smallest index on a tie.
 *   slotOrderLandmarks       the rule of the engine before 2026-10-05 (GUDHI's
 *       choose_n_farthest_points): the same distances, but a chosen point's
 *       slot is refilled by the last slot's point and a tie goes to the first
 *       slot. Only to relate recordings made before that date.
 *   witnessComplex           the relaxed weak witness complex by brute force
 *       over every set of at most maxSimplexDimension + 1 landmarks: s is
 *       a-witnessed by w when D - a <= m (D the largest squared distance from w
 *       to s, m the smallest to a landmark outside s, +Infinity if none), its
 *       value for w is D - m when D > m and 0 otherwise, and
 *       f(s) = max(min over the witnesses that a-witness s, max over facets),
 *       s kept when some witness a-witnesses it and every facet is kept.
 *
 * Squared distances are (witness - landmark) per coordinate, squared and
 * summed in coordinate order, as the engine computes them, so values compare
 * bit for bit. Vertex ids are positions in the landmark list.
 */

function dist2(points, dim, a, b) {
  let s = 0;
  for (let d = 0; d < dim; d++) {
    const t = points[a * dim + d] - points[b * dim + d];
    s += t * t;
  }
  return s;
}

export function farthestPointLandmarks(points, dim, numLandmarks) {
  const n = points.length / dim;
  const k = Math.min(numLandmarks, n);
  if (k === 0) return [];
  const chosen = new Uint8Array(n);
  const toSet = new Float64Array(n).fill(Infinity);
  const out = [0];
  chosen[0] = 1;
  let latest = 0;
  while (out.length < k) {
    let best = -1;
    let bestDist = 0;
    for (let i = 0; i < n; i++) {
      if (chosen[i]) continue;
      const d = dist2(points, dim, i, latest);
      if (d < toSet[i]) toSet[i] = d;
      if (best < 0 || toSet[i] > bestDist) {
        best = i;
        bestDist = toSet[i];
      }
    }
    chosen[best] = 1;
    out.push(best);
    latest = best;
  }
  return out;
}

export function slotOrderLandmarks(points, dim, numLandmarks) {
  const n = points.length / dim;
  const k = Math.min(numLandmarks, n);
  if (k === 0) return [];
  const slots = Array.from({ length: n }, (_, i) => i);
  const toSet = slots.map((i) => dist2(points, dim, i, 0));
  const out = [0];
  let current = 0;
  let size = n;
  while (out.length < k) {
    const latest = slots[current];
    if (current !== size - 1) {
      slots[current] = slots[size - 1];
      toSet[current] = toSet[size - 1];
    }
    size--;
    let best = 0;
    let bestDist = 0;
    for (let i = 0; i < size; i++) {
      const d = dist2(points, dim, slots[i], latest);
      if (d < toSet[i]) toSet[i] = d;
      if (i === 0 || toSet[i] > bestDist) {
        best = i;
        bestDist = toSet[i];
      }
    }
    current = best;
    out.push(slots[current]);
  }
  return out;
}

function* subsets(n, size, start = 0, prefix = []) {
  if (prefix.length === size) {
    yield prefix.slice();
    return;
  }
  for (let i = start; i <= n - (size - prefix.length); i++) {
    prefix.push(i);
    yield* subsets(n, size, i + 1, prefix);
    prefix.pop();
  }
}

/** [{ vertices: ascending landmark positions, filtration }], by dimension, then lexicographic. */
export function witnessComplex(points, dim, landmarks, maxAlphaSquare, maxSimplexDimension) {
  const n = points.length / dim;
  const L = landmarks.length;
  const d = [];
  for (let w = 0; w < n; w++) d.push(landmarks.map((l) => dist2(points, dim, w, l)));
  const kept = new Map();
  const out = [];
  for (let k = 0; k <= Math.min(maxSimplexDimension, L - 1); k++) {
    for (const s of subsets(L, k + 1)) {
      let facetMax = -Infinity;
      let facetsIn = true;
      if (k > 0) {
        for (let drop = 0; drop <= k; drop++) {
          const v = kept.get(s.filter((_, i) => i !== drop).join(','));
          if (v === undefined) {
            facetsIn = false;
            break;
          }
          if (v > facetMax) facetMax = v;
        }
      }
      if (!facetsIn) continue;
      const inS = new Uint8Array(L);
      for (const l of s) inS[l] = 1;
      let best = Infinity;
      let witnessed = false;
      for (let w = 0; w < n; w++) {
        let D = -Infinity;
        for (const l of s) if (d[w][l] > D) D = d[w][l];
        let m = Infinity;
        for (let l = 0; l < L; l++) if (!inS[l] && d[w][l] < m) m = d[w][l];
        if (!(D - maxAlphaSquare <= m)) continue;
        witnessed = true;
        const rel = D > m ? D - m : 0;
        if (rel < best) best = rel;
      }
      if (!witnessed) continue;
      const value = k > 0 && facetMax > best ? facetMax : best;
      kept.set(s.join(','), value);
      out.push({ vertices: s, filtration: value });
    }
  }
  return out;
}

/** The landmark lists name the same points (as coordinate tuples, with multiplicity). */
export function samePoints(points, dim, a, b) {
  if (a.length !== b.length) return false;
  const key = (i) => Array.from(points.slice(i * dim, (i + 1) * dim)).join(',');
  const count = new Map();
  for (const i of a) count.set(key(i), (count.get(key(i)) ?? 0) + 1);
  for (const i of b) {
    const c = count.get(key(i));
    if (!c) return false;
    count.set(key(i), c - 1);
  }
  return true;
}

/** For each position in `from`, a position in `to` holding the same point (a bijection). */
export function relabeling(points, dim, from, to) {
  const key = (i) => Array.from(points.slice(i * dim, (i + 1) * dim)).join(',');
  const taken = new Uint8Array(to.length);
  return from.map((i) => {
    for (let j = 0; j < to.length; j++) {
      if (!taken[j] && key(to[j]) === key(i)) {
        taken[j] = 1;
        return j;
      }
    }
    throw new Error(`landmark ${i} has no counterpart`);
  });
}
