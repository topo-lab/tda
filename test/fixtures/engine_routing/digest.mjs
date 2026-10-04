// Digests for the engine-routing oracle (record.mjs) and its test
// (test/engine_routing.test.mjs). Built on ../alpha_oracle/digest.mjs: the
// same byte layout, the same canonical NaN.
//
// A diagram is summarized three ways:
//   ordered   sha256 of [dimension, birth, death] * m in the order returned;
//   multiset  sha256 of the same pairs sorted by (dimension, birth, death),
//             -0 before +0, so two diagrams with the same multiset of pairs
//             (every bit of every value) have the same digest;
//   byDim     per dimension, the pair count and the multiset digest, so a
//             diagram can be compared on the dimensions two engines share.
import { createHash } from 'node:crypto';
import { pairsDigest, hexBits } from '../alpha_oracle/digest.mjs';

export {
  complexDigest, simplicesToFlat, pairsToFlat, pairsDigest, hexBits, errorMessage,
} from '../alpha_oracle/digest.mjs';

/** Total order on doubles for canonical sorting: -0 before +0, NaN last. */
export function compareDoubles(x, y) {
  if (Number.isNaN(x) || Number.isNaN(y)) return Number.isNaN(x) - Number.isNaN(y);
  if (x < y) return -1;
  if (x > y) return 1;
  const nx = Object.is(x, -0), ny = Object.is(y, -0);
  return nx === ny ? 0 : nx ? -1 : 1;
}

/** Flat pairs as [[dim, birth, death], ...]. */
export function triples(flatPairs) {
  const out = [];
  for (let i = 0; i + 2 < flatPairs.length; i += 3) out.push([flatPairs[i], flatPairs[i + 1], flatPairs[i + 2]]);
  return out;
}

export function sortTriples(list) {
  return list.slice().sort((a, b) => a[0] - b[0] || compareDoubles(a[1], b[1]) || compareDoubles(a[2], b[2]));
}

function flatOfTriples(list) {
  const out = new Float64Array(3 * list.length);
  list.forEach((t, i) => out.set(t, 3 * i));
  return out;
}

export function multisetDigest(flatPairs) {
  return pairsDigest(flatOfTriples(sortTriples(triples(flatPairs))));
}

/** The three summaries of a diagram given as flat pairs. */
export function diagramSummary(flatPairs, { full = false } = {}) {
  const all = triples(flatPairs);
  const byDim = {};
  const groups = new Map();
  for (const t of all) {
    if (!groups.has(t[0])) groups.set(t[0], []);
    groups.get(t[0]).push(t);
  }
  for (const d of [...groups.keys()].sort((a, b) => a - b)) {
    const list = groups.get(d);
    byDim[d] = { count: list.length, multiset: pairsDigest(flatOfTriples(sortTriples(list))) };
  }
  const out = {
    count: all.length,
    ordered: pairsDigest(Float64Array.from(flatPairs)),
    multiset: multisetDigest(flatPairs),
    byDim,
  };
  if (full) out.pairs = sortTriples(all).map(([d, b, e]) => [d, ...hexBits([b, e])]);
  return out;
}

/** byDim restricted to dimensions <= maxDim (what a Rips engine with maxDim reports). */
export function restrictByDim(byDim, maxDim) {
  const out = {};
  for (const [d, v] of Object.entries(byDim)) if (Number(d) <= maxDim) out[d] = v;
  return out;
}

/** Bits of one double as 16 hex digits (NaN canonical). */
export function bitsOf(x) {
  return hexBits([x])[0];
}

export function sha256(text) {
  return createHash('sha256').update(text).digest('hex');
}

/** `[{ dimension, birth, death }]` from flat pairs. */
export function flatToPairs(flatPairs) {
  return triples(flatPairs).map(([dimension, birth, death]) => ({ dimension, birth, death }));
}
