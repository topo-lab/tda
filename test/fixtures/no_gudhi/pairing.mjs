// The persistence pairing of a closed filtered complex in the documented
// order, by the plain column reduction: a reference for the simplex pairs of
// getPersistentPairs (test/no_gudhi.test.mjs, test/exact_simplex_pairs.test.mjs)
// that shares no code with the engine (no clearing, no twist, no cohomology,
// no union-find).

/** a^-1 mod p (p prime, a != 0). */
function inverse(a, p) {
  let [r0, r1, s0, s1] = [p, a % p, 0, 1];
  while (r1 !== 0) {
    const q = Math.floor(r0 / r1);
    [r0, r1] = [r1, r0 - q * r1];
    [s0, s1] = [s1, s0 - q * s1];
  }
  return ((s0 % p) + p) % p;
}

/**
 * The persistence pairing of the documented index filtration of a closed
 * complex, by the plain column reduction (no clearing, no twist, no
 * cohomology, no union-find): simplices sorted by (value, dimension,
 * lexicographic on the increasing vertex lists), boundary of a simplex with
 * the sign (-1)^j on the facet omitting its j-th largest vertex. Pairs of positive length only;
 * essential classes with an empty death simplex.
 */
export function referencePairing(flat, p) {
  const n = flat.filtrations.length;
  const simplices = [];
  for (let i = 0; i < n; i++) {
    const ids = Array.from(flat.vertices.subarray(flat.offsets[i], flat.offsets[i + 1])).sort((a, b) => b - a);
    simplices.push({ ids, value: flat.filtrations[i] });
  }
  // ids are decreasing: the increasing list is read from the end.
  const lexicographic = (a, b) => {
    for (let j = a.length - 1; j >= 0; j--) if (a[j] !== b[j]) return a[j] - b[j];
    return 0;
  };
  simplices.sort((a, b) => (a.value < b.value ? -1 : a.value > b.value ? 1 : a.ids.length - b.ids.length || lexicographic(a.ids, b.ids)));
  const index = new Map(simplices.map((s, i) => [s.ids.join(','), i]));
  const lowOwner = new Map();
  const columns = [];
  const pairs = [];
  const killed = new Set();
  for (let k = 0; k < n; k++) {
    const ids = simplices[k].ids;
    let col = new Map();
    if (ids.length > 1) {
      for (let j = 0; j < ids.length; j++) {
        const face = ids.filter((_, t) => t !== j).join(',');
        col.set(index.get(face), j % 2 === 0 ? 1 : p - 1);
      }
    }
    const low = () => (col.size === 0 ? -1 : Math.max(...col.keys()));
    for (let l = low(); l >= 0 && lowOwner.has(l); l = low()) {
      const other = columns[lowOwner.get(l)];
      const factor = ((p - col.get(l)) * inverse(other.get(l), p)) % p;
      for (const [row, v] of other) {
        const x = ((col.get(row) ?? 0) + factor * v) % p;
        if (x === 0) col.delete(row); else col.set(row, x);
      }
    }
    columns.push(col);
    const l = low();
    if (l >= 0) {
      lowOwner.set(l, k);
      killed.add(l);
      if (simplices[k].value - simplices[l].value > 0) pairs.push({ dimension: simplices[l].ids.length - 1, birth: simplices[l].ids.slice().sort((a, b) => a - b), death: ids.slice().sort((a, b) => a - b) });
    }
  }
  for (let k = 0; k < n; k++) {
    if (columns[k].size === 0 && !killed.has(k)) pairs.push({ dimension: simplices[k].ids.length - 1, birth: simplices[k].ids.slice().sort((a, b) => a - b), death: [] });
  }
  return pairs;
}

