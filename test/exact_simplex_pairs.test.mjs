/**
 * getPersistentPairs (raw export) against Python GUDHI's simplex pairs
 * (test/fixtures/python_pairs.json, scripts/generate_pair_oracles.py), with
 * the input listed as given and reversed (list and vertex lists).
 *
 * Since 2026-10-05 GUDHI is no longer in the module: the pairs are the
 * pairing of the documented index filtration (value, dimension,
 * lexicographic on the increasing vertex lists; see the reducer,
 * rust/tda-core/src/persistence since 2026-10-11 (the port of
 * src/geom/twist_persistence.hpp, now test/native/twist_persistence.hpp),
 * dimension 0 by the elder rule), which is
 * GUDHI's pairing wherever no two simplices tie in a way the two orders break
 * differently, and another valid pairing of the same diagram where they do
 * (case 12: vertices 1 and 2 both born at -3; GUDHI kills the class of 1,
 * the elder rule in the documented order the class of 2). Checked:
 *   - the diagram, as a multiset of (dimension, birth, death), is GUDHI's;
 *   - the simplex pairs are THE pairing of the documented index filtration,
 *     by a separate column reduction (test/fixtures/no_gudhi/pairing.mjs);
 *   - where the pairing differs from GUDHI's, the two differ only in which of
 *     two equally-valued simplices is paired (same values, same dimensions);
 *   - the pairs are a pairing: a birth or death simplex is never reused, and
 *     their dimensions and values are consistent.
 *
 * getPersistentPairs is not part of the 0.3 API: it is reached as an oracle
 * hook through the loaded module (`module()` of dist/load.js, after load()).
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { load } from '@topolab/tda-wasm';
import { module as loadedModule } from '../dist/load.js';
import { closeLikeGudhi } from './fixtures/flat_api/digest.mjs';
import { referencePairing } from './fixtures/no_gudhi/pairing.mjs';

const fixture = JSON.parse(readFileSync(process.env.TDA_PAIR_ORACLE_FILE || new URL('./fixtures/python_pairs.json', import.meta.url), 'utf8'));
await load();
const raw = loadedModule();
const take = v => { try { return Array.from({length:v.size()}, (_,i)=>v.get(i)).sort((a,b)=>a-b); } finally { v.delete(); } };
const sort = pairs => pairs.sort((a,b) => a.dimension-b.dimension || JSON.stringify(a.birth_simplex).localeCompare(JSON.stringify(b.birth_simplex)) || JSON.stringify(a.death_simplex).localeCompare(JSON.stringify(b.death_simplex)));
/** `{ vertices, filtration }[]` as the embind VectorSimplexData getPersistentPairs takes (the caller deletes it). */
function vectorSimplexData(input) {
  const out = new raw.VectorSimplexData();
  try {
    for (const simplex of input) {
      const data = new raw.SimplexData();
      try {
        const vertices = new raw.VectorInt();
        try {
          for (const v of simplex.vertices) vertices.push_back(v);
          data.vertices = vertices;
        } finally {
          vertices.delete();
        }
        data.filtration = simplex.filtration;
        out.push_back(data);
      } finally {
        data.delete();
      }
    }
    return out;
  } catch (error) {
    out.delete();
    throw error;
  }
}
function extract(input, field) {
  const simplices = vectorSimplexData(input);
  let result;
  try {
    result = raw.getPersistentPairs(simplices, field);
    return sort(Array.from({length:result.size()}, (_,i) => {
      const p = result.get(i);
      try { return {dimension:p.dimension, birth_simplex:take(p.birth_simplex), death_simplex:take(p.death_simplex), birth_time:p.birth_time, death_time:p.death_time}; }
      finally { p.delete(); }
    }));
  } finally { result?.delete(); simplices.delete(); }
}
const values = pairs => pairs.map(p => `${p.dimension}:${p.birth_time}:${p.death_time}`).sort();

let sameAsGudhi = 0;
for (const c of fixture.cases) test(`exact simplex pairs ${c.name}`, () => {
  const expected = sort(c.pairs.map(p=>({...p,death_time:p.death_time===null?Infinity:p.death_time})));
  const reference = referencePairing(closeLikeGudhi(c.simplices), c.field)
    .map(q => `${q.dimension}|${q.birth.join(',')}|${q.death.join(',')}`).sort();
  for (const input of [c.simplices, [...c.simplices].reverse().map(s=>({...s,vertices:[...s.vertices].reverse()}))]) {
    const actual = extract(input,c.field);
    assert.deepEqual(values(actual), values(expected), 'the diagram is GUDHI\'s');
    assert.deepEqual(actual.map(q => `${q.dimension}|${q.birth_simplex.join(',')}|${q.death_simplex.join(',')}`).sort(), reference,
      'the pairing of the documented index filtration');
    if (JSON.stringify(actual) === JSON.stringify(expected)) sameAsGudhi++;
    const births = new Set(), deaths = new Set();
    for (const p of actual) {
      assert.equal(p.birth_simplex.length,p.dimension+1);
      assert.ok(!births.has(p.birth_simplex.join(',')), 'a birth simplex cannot be reused');
      births.add(p.birth_simplex.join(','));
      if (p.death_time===Infinity) assert.deepEqual(p.death_simplex,[]);
      else {
        assert.equal(p.death_simplex.length,p.dimension+2);
        assert.ok(!deaths.has(p.death_simplex.join(',')), 'a death simplex cannot be reused');
        deaths.add(p.death_simplex.join(','));
        assert.ok(p.death_time>p.birth_time);
      }
    }
  }
});

test('most cases have GUDHI\'s own pairing (ties broken alike)', () => {
  // 72 cases x 2 listings; recorded for the report, and a floor so a
  // reducer that pairs arbitrarily cannot pass the per-case checks above by
  // coincidence of values alone. GUDHI breaks ties of value in reverse
  // lexicographic order (largest vertices first); the documented order
  // breaks them lexicographically on the increasing lists since 2026-10-11,
  // so fewer listings tie alike: 120 of 144 (132 with the colex order before).
  assert.ok(sameAsGudhi >= 2 * fixture.cases.length - 24, `${sameAsGudhi} of ${2 * fixture.cases.length} listings`);
});
