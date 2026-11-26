/**
 * Coefficient-field regression tests.
 *
 * The minimal six-vertex triangulation of RP^2 distinguishes characteristic 2
 * from odd characteristic.  This is stronger than checking that the optional
 * `coeff` option is accepted: it proves that the selected field reaches the
 * engine and changes the homology computed by the compiled WASM module.
 *
 * `coeff` is any prime up to 2^31 − 1 = 2147483647 (MAX_COEFF in
 * src/check.ts). Every function that takes a
 * field runs here at the bound, end to end through the wasm: persistence of
 * an explicit complex, ripsPersistence (a distance matrix and a point
 * cloud), ripsPersistence with representatives, cubicalPersistence of a 3-D
 * volume and alphaPersistence. On inputs with 2-torsion (RP^2, and the Rips
 * filtration of its barycentric subdivision) the diagram at the bound must be
 * the odd-prime diagram, equal to the one over Z/3 and not the one over Z/2;
 * on torsion-free inputs (a point cloud, a volume, an alpha complex in R^3)
 * every field gives the same diagram.
 *
 * Checks:
 *  C1 the field not reaching an engine (Z/2 whatever coeff says) ........... RP^2, sd(RP^2)
 *  C2 arithmetic overflowing at p = 2^31 − 1 (a sum of two elements above
 *     2^32, a product taken in 32 bits, an inverse of 2 = (p + 1)/2 computed
 *     wrongly): another diagram than Z/3's on 2-torsion input, than Z/2's
 *     and Z/3's on torsion-free input ......................... every engine at the bound
 *  C3 representatives at the bound: a coefficient zero or outside
 *     (−p/2, p/2], a cycle with a boundary, a cocycle with a coboundary
 *     below its death (mod p), pairs other than the plain call's ...... checkCycle, checkCocycle
 *  C4 a field refused or accepted wrongly: 2147483659 (the next prime past
 *     the bound), 4, 2.5, NaN, '3', -2, 0, 1 refused by every function
 *     (RangeError, TypeError for a string); 46349 (past the 0.2 bound)
 *     accepted ............................................. refusals
 *  C5 the result's `coeff` not the field it was computed over .............. coeff
 *
 * checkCycle and checkCocycle (fixtures/rips_representatives/check.mjs) only
 * add and subtract coefficients, so they are exact in doubles at this p (each
 * sum has at most k + 2 terms below 2^31).
 */

import { test } from 'node:test';
import assert from 'node:assert';
import * as tda from '@topolab/tda';
import { Filtration, checkCycle, checkCocycle } from './fixtures/rips_representatives/check.mjs';

await tda.load();

const MAX_COEFF = 2147483647;

const RP2_FACETS = [
  [0, 1, 2],
  [0, 1, 3],
  [0, 2, 4],
  [0, 3, 5],
  [0, 4, 5],
  [1, 2, 5],
  [1, 3, 4],
  [1, 4, 5],
  [2, 3, 4],
  [2, 3, 5],
];

/** Every face of RP^2 (6 vertices, 15 edges, 10 triangles), sorted by size then ids. */
function projectivePlaneFaces() {
  const faces = new Map();
  for (const facet of RP2_FACETS) {
    for (let mask = 1; mask < 8; mask++) {
      const vertices = facet.filter((_, index) => mask & (1 << index));
      faces.set(vertices.join(','), vertices);
    }
  }
  return [...faces.values()].sort((a, b) =>
    a.length - b.length ||
    a.join(',').localeCompare(b.join(','))
  );
}

function projectivePlane(value = () => 0) {
  return projectivePlaneFaces().map((vertices) => ({ vertices, filtration: value(vertices) }));
}

/** A diagram as `{ dimension, birth, death }` objects, dimension after dimension. */
const pairObjects = (D) =>
  D.pairs.flatMap((p, dimension) => {
    const out = [];
    for (let i = 0; i < p.length; i += 2) out.push({ dimension, birth: p[i], death: p[i + 1] });
    return out;
  });

function essentialDimensions(D) {
  return pairObjects(D)
    .filter(pair => pair.death === Infinity)
    .map(pair => pair.dimension)
    .sort((a, b) => a - b);
}

function pairsByDimension(D) {
  const counts = {};
  for (const pair of pairObjects(D)) counts[pair.dimension] = (counts[pair.dimension] ?? 0) + 1;
  return counts;
}

/** A diagram as a sorted multiset of `dimension:birth:death` keys (field-independent order). */
const multiset = (D) => pairObjects(D).map((p) => `${p.dimension}:${p.birth}:${p.death}`).sort();

function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/**
 * The barycentric subdivision of RP^2 (31 vertices, one per face; an edge per
 * pair of comparable faces) as a distance matrix: its edges at seeded lengths
 * in [1, 1.5), every other pair at 2. A barycentric subdivision is a flag
 * complex, so from 1.5 to 2 the Rips complex is sd(RP^2), and the classes of
 * H1 and H2 over Z/2 (2-torsion of H1(RP^2; Z)) are bars no odd field has.
 */
function subdividedProjectivePlane(seed) {
  const faces = projectivePlaneFaces();
  const n = faces.length;
  const below = (a, b) => a.length < b.length && a.every((x) => b.includes(x));
  const random = mulberry32(seed);
  const distances = new Float64Array(n * n);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < i; j++) {
      const v = below(faces[i], faces[j]) || below(faces[j], faces[i]) ? 1 + Math.floor(random() * 64) / 128 : 2;
      distances[i * n + j] = v;
      distances[j * n + i] = v;
    }
  }
  return { distances, n };
}

const SD_RP2 = subdividedProjectivePlane(3);

test('RP2 detects characteristic 2 and loses torsion over odd fields, up to 2^31 − 1', () => {
  const simplices = projectivePlane();
  assert.strictEqual(simplices.length, 31, 'RP2 has 6 vertices, 15 edges, and 10 faces');
  const complex = tda.flatten(simplices);

  const over2 = tda.persistence(complex, { coeff: 2 });
  assert.strictEqual(over2.coeff, 2);
  assert.deepStrictEqual(essentialDimensions(over2), [0, 1, 2]);
  assert.deepStrictEqual(pairsByDimension(over2), { 0: 1, 1: 1, 2: 1 });

  for (const prime of [3, 5, 46349, MAX_COEFF]) {
    const result = tda.persistence(complex, { coeff: prime });
    assert.strictEqual(result.coeff, prime);
    assert.deepStrictEqual(
      essentialDimensions(result),
      [0],
      `H1(RP2; F_${prime}) and H2(RP2; F_${prime}) should vanish`
    );
    assert.deepStrictEqual(pairsByDimension(result), { 0: 1 });
  }
});

test('RP2 filtered by dimension: the torsion is a finite bar over odd fields, at the bound too', () => {
  // Vertices at 0, edges at 1, triangles at 2: the triangles kill 9 of the 10
  // loops over Z/2 (one essential loop and one essential 2-cycle are left),
  // all 10 over an odd field, where killing the torsion loop takes the
  // inverse of 2.
  const complex = tda.flatten(projectivePlane((vertices) => vertices.length - 1));
  const over2 = tda.persistence(complex, { coeff: 2 });
  assert.strictEqual(over2.pairs[1].length / 2, 10);
  assert.deepStrictEqual(essentialDimensions(over2), [0, 1, 2]);
  assert.deepStrictEqual(Array.from(over2.pairs[2]), [2, Infinity]);
  const over3 = tda.persistence(complex, { coeff: 3 });
  assert.deepStrictEqual(essentialDimensions(over3), [0]);
  assert.deepStrictEqual(pairsByDimension(over3), { 0: 6, 1: 10 });
  assert.ok(pairObjects(over3).filter((p) => p.dimension === 1).every((p) => p.birth === 1 && p.death === 2));
  const atBound = tda.persistence(complex, { coeff: MAX_COEFF });
  assert.strictEqual(atBound.coeff, MAX_COEFF);
  assert.deepStrictEqual(multiset(atBound), multiset(over3));
  assert.notDeepStrictEqual(multiset(atBound), multiset(over2));
});

test('ripsPersistence of sd(RP2) (a distance matrix): the bound gives the Z/3 diagram, not the Z/2 one', () => {
  const input = { distances: SD_RP2.distances };
  const over2 = tda.ripsPersistence(input, { maxDim: 2, coeff: 2 });
  const over3 = tda.ripsPersistence(input, { maxDim: 2, coeff: 3 });
  const atBound = tda.ripsPersistence(input, { maxDim: 2, coeff: MAX_COEFF });
  assert.strictEqual(atBound.coeff, MAX_COEFF);
  // Z/2 sees the 2-cycle of RP2 (alive until every pair is an edge, at 2); no odd field does.
  assert.strictEqual(over2.pairs[2].length, 2);
  assert.strictEqual(over2.pairs[2][1], 2);
  assert.strictEqual(over3.pairs[2].length, 0);
  assert.ok(over3.pairs[1].length > 0, 'the subdivision has short-lived loops in every field');
  assert.deepStrictEqual(multiset(atBound), multiset(over3));
  assert.notDeepStrictEqual(multiset(atBound), multiset(over2));
});

test('ripsPersistence of a point cloud: every field gives the same diagram, the bound included', () => {
  const random = mulberry32(11);
  const coords = new Float64Array(3 * 40);
  for (let i = 0; i < 40; i++) {
    const a = 2 * Math.PI * random();
    const r = 1 + 0.3 * (random() - 0.5);
    coords.set([r * Math.cos(a), r * Math.sin(a), 0.3 * random()], 3 * i);
  }
  const over2 = tda.ripsPersistence({ coords, d: 3 }, { maxDim: 2, coeff: 2 });
  assert.ok(over2.pairs[1].length > 0 && over2.pairs[2].length > 0, 'the cloud has H1 and H2 bars');
  for (const coeff of [3, 46349, MAX_COEFF]) {
    const D = tda.ripsPersistence({ coords, d: 3 }, { maxDim: 2, coeff });
    assert.strictEqual(D.coeff, coeff);
    assert.deepStrictEqual(multiset(D), multiset(over2), `Z/${coeff}`);
  }
});

test('ripsPersistence with representatives at the bound: coefficients in (−p/2, p/2], cycles and cocycles mod p', () => {
  const p = MAX_COEFF;
  const input = { distances: SD_RP2.distances };
  const F = new Filtration({ matrix: SD_RP2.distances, n: SD_RP2.n });
  const plain = tda.ripsPersistence(input, { maxDim: 2, coeff: p });
  let beyondUnits = 0;
  for (const kind of ['cycles', 'cocycles']) {
    const result = tda.ripsPersistence(input, { maxDim: 2, coeff: p, representatives: { kind } });
    assert.strictEqual(result.coeff, p);
    assert.strictEqual(result.representatives.kind, kind);
    // The same diagram as the plain call (the same multiset, every value bit).
    assert.deepStrictEqual(multiset(result), multiset(plain), `${kind}: pairs`);
    const coefficients = result.representatives.coefficients;
    assert.ok(coefficients instanceof Int32Array);
    for (const c of coefficients) assert.ok(c !== 0 && c > -p / 2 && c <= p / 2, `${kind}: coefficient ${c}`);
    beyondUnits += coefficients.filter((c) => c !== 1 && c !== -1).length;
    const reps = tda.materialize(result.representatives);
    // Cycles of the finite pairs, cocycles of every pair; no H2 over an odd field.
    const finite = pairObjects(plain).filter((q) => q.death !== Infinity).length;
    assert.strictEqual(reps.length, kind === 'cycles' ? finite : pairObjects(plain).length);
    assert.ok(reps.every((r) => r.dim <= 1));
    const problems = [];
    for (const rep of reps) {
      const asChecked = { ...rep, dimension: rep.dim };
      problems.push(...(kind === 'cycles' ? checkCycle(F, asChecked, p) : checkCocycle(F, asChecked, p)));
    }
    assert.deepStrictEqual(problems.slice(0, 10), [], `${kind}: ${problems.length} problems`);
  }
  // The torsion makes the reduction leave Z/2's values: some coefficient is not ±1.
  assert.ok(beyondUnits > 0, 'every coefficient is ±1: the field was not exercised');
  // Over Z/2 the same input has H2 representatives (the RP2 2-cycle), coefficients all 1.
  const over2 = tda.ripsPersistence(input, { maxDim: 2, coeff: 2, representatives: { kind: 'cocycles', dims: [2] } });
  assert.strictEqual(over2.representatives.pairIndex.length, 1);
  assert.ok(over2.representatives.coefficients.every((c) => c === 1));
  assert.strictEqual(tda.ripsPersistence(input, { maxDim: 2, coeff: p, representatives: { kind: 'cocycles', dims: [2] } })
    .representatives.pairIndex.length, 0);
});

test('cubicalPersistence of a 3-D volume: every field gives the same diagram, the bound included', () => {
  const random = mulberry32(5);
  const shape = [6, 7, 8];
  const values = Float64Array.from({ length: 6 * 7 * 8 }, () => Math.floor(random() * 20));
  const over2 = tda.cubicalPersistence({ values, shape }, { coeff: 2 });
  assert.ok(over2.pairs[1].length > 0 && over2.pairs[2].length > 0, 'the volume has H1 and H2 bars');
  for (const coeff of [3, 46349, MAX_COEFF]) {
    const D = tda.cubicalPersistence({ values, shape }, { coeff });
    assert.strictEqual(D.coeff, coeff);
    assert.deepStrictEqual(multiset(D), multiset(over2), `Z/${coeff}`);
  }
});

test('alphaPersistence: every field gives the same diagram, the bound included', () => {
  const random = mulberry32(9);
  const coords = Float64Array.from({ length: 3 * 60 }, () => random());
  const over2 = tda.alphaPersistence({ coords, d: 3 }, { coeff: 2 });
  assert.ok(over2.pairs[1].length > 0 && over2.pairs[2].length > 0, 'the cloud has H1 and H2 bars');
  for (const coeff of [3, 46349, MAX_COEFF]) {
    const D = tda.alphaPersistence({ coords, d: 3 }, { coeff });
    assert.strictEqual(D.coeff, coeff);
    assert.deepStrictEqual(multiset(D), multiset(over2), `Z/${coeff}`);
  }
});

test('every function refuses a coefficient that is not a prime from 2 to 2147483647', () => {
  const complex = tda.flatten(projectivePlane());
  const cloud = { coords: Float64Array.from([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]), d: 3 };
  const calls = {
    persistence: (coeff) => tda.persistence(complex, { coeff }),
    'ripsPersistence (points)': (coeff) => tda.ripsPersistence(cloud, { coeff }),
    'ripsPersistence (distances)': (coeff) => tda.ripsPersistence({ distances: SD_RP2.distances }, { coeff }),
    'ripsPersistence (representatives)': (coeff) => tda.ripsPersistence(cloud, { coeff, representatives: { kind: 'cocycles' } }),
    cubicalPersistence: (coeff) => tda.cubicalPersistence({ values: Float64Array.from([1, 2, 3, 4, 5, 6, 7, 8]), shape: [2, 2, 2] }, { coeff }),
    alphaPersistence: (coeff) => tda.alphaPersistence(cloud, { coeff }),
    vineyard: (coeff) => tda.vineyard(complex, [complex.filtrations], { coeff }),
    cubicalVineyard: (coeff) => tda.cubicalVineyard([{ values: Float64Array.from([1, 2, 3, 4]), shape: [2, 2] }], { coeff }),
    ripsVineyard: (coeff) => tda.ripsVineyard([cloud], { coeff }),
  };
  for (const [name, call] of Object.entries(calls)) {
    for (const invalid of [2147483659, 4, 2.5, NaN, -2, 0, 1, 2 ** 31]) {
      assert.throws(
        () => call(invalid),
        { name: 'RangeError', message: `coeff must be a prime from 2 to 2147483647, got ${invalid}` },
        `${name}: coefficient ${invalid} must be rejected`
      );
    }
    assert.throws(() => call('3'), { name: 'TypeError', message: 'coeff must be a number, got string 3' }, `${name}: '3'`);
    // Past the 0.2 bound (46337): accepted now.
    assert.strictEqual(call(46349).coeff, 46349, `${name}: 46349`);
    assert.strictEqual(call(MAX_COEFF).coeff, MAX_COEFF, `${name}: 2147483647`);
  }
});
