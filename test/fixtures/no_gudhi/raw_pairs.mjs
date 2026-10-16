// The raw export getPersistentPairs (an internal test hook, not the API) as
// test/no_gudhi.test.mjs and test/exact_simplex_pairs.test.mjs call it: the
// simplex list `{ vertices, filtration }[]` as flat typed arrays in, and its
// result read back as `{ dimension, birth_simplex, death_simplex,
// birth_time, death_time }[]` (each simplex's ids ascending; an essential
// class has an empty death simplex and death +infinity).

/** `{ vertices, filtration }[]` as the arrays getPersistentPairs takes. */
export function flatSimplexList(simplices) {
  const offsets = [0];
  const vertices = [];
  for (const s of simplices) {
    vertices.push(...s.vertices);
    offsets.push(vertices.length);
  }
  return {
    vertices: Int32Array.from(vertices),
    offsets: Uint32Array.from(offsets),
    filtrations: Float64Array.from(simplices, (s) => s.filtration),
  };
}

/** getPersistentPairs(list, field) on the loaded module `m`, read back as simplex pairs. */
export function persistentPairs(m, list, field) {
  const r = m.getPersistentPairs(list.vertices, list.offsets, list.filtrations, field);
  const simplex = (k) => Array.from(r.vertices.subarray(r.simplexOffsets[k], r.simplexOffsets[k + 1]));
  const out = [];
  for (let i = 0; 3 * i < r.pairs.length; i++) {
    out.push({
      dimension: r.pairs[3 * i],
      birth_simplex: simplex(2 * i),
      death_simplex: simplex(2 * i + 1),
      birth_time: r.pairs[3 * i + 1],
      death_time: r.pairs[3 * i + 2],
    });
  }
  return out;
}
