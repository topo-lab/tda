/**
 * Ellipsoidal Čech complex (arXiv:2606.01548) through the public wrapper.
 *
 * The numerical correctness of the builder is pinned in test/native/
 * (test_ellipsoid_cech.cpp, 19 tests, four oracles including the paper's own
 * published Section 2.4 number). What this suite covers is the WASM boundary:
 * the nerve contract against the flag complex it must be a subcomplex of, the
 * reduction to the Euclidean Čech complex in the isotropic limit, the
 * filtration convention, argument validation, and persistence end to end.
 *
 * Labelling: this one IS a nerve, and the argument is one line. Ellipsoids are
 * convex, so every subfamily intersection is convex and hence empty or
 * contractible; that makes the cover good at every radius and the nerve lemma
 * applies. `computeEllipsoidRipsComplex` is the *flag* complex over the same
 * ellipsoids and is not a nerve, because pairwise intersection does not imply a
 * common point.
 *
 * Convention trap worth stating twice: this builder and
 * `computeEllipsoidRipsComplex` both emit 2 * radius (the Rips-comparable
 * scale), while `computeCechComplex` emits the radius. Comparisons against the
 * latter halve these values.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { GudhiPersistentCohomology, materialize, flatten, flatComplexStats } from '../dist/persistent_cohomology.js';

const __dirname = dirname(fileURLToPath(import.meta.url));

/** Deterministic xorshift64 so the clouds are stable across runs. */
function makeRng(seed) {
  let s = BigInt(seed);
  return () => {
    s ^= s << 13n; s &= 0xffffffffffffffffn;
    s ^= s >> 7n;
    s ^= s << 17n; s &= 0xffffffffffffffffn;
    return Number(BigInt.asIntN(64, s)) / 9223372036854775807;
  };
}

function randomCloud(n, dim, seed, scale = 2) {
  const rng = makeRng(seed);
  const pts = [];
  for (let i = 0; i < n * dim; i++) pts.push(rng() * scale);
  return pts;
}

function key(vertices) {
  return [...vertices].sort((a, b) => a - b).join(',');
}

/**
 * The simplices of a builder result as objects (both ellipsoid builders
 * return typed arrays since the integration of the flat API).
 */
function simplicesOf(result) {
  return materialize(result);
}

function valueMap(result) {
  return new Map(simplicesOf(result).map((s) => [key(s.vertices), s.filtration]));
}

let shared;
async function instance() {
  if (!shared) {
    shared = new GudhiPersistentCohomology();
    await shared.initialize();
  }
  return shared;
}

async function dataset(name) {
  const raw = await readFile(
    join(__dirname, 'fixtures', 'datasets', `${name}.json`), 'utf-8');
  return JSON.parse(raw);
}

test('computeEllipsoidCechComplex - builds a closed, monotone filtered complex', async () => {
  const gudhi = await instance();
  const points = randomCloud(24, 2, 0xCEC4);
  const result = gudhi.computeEllipsoidCechComplex(points, 2, 8, 2, 3, 1.5);

  assert.strictEqual(flatComplexStats(result).vertices, 24);
  assert.strictEqual(flatComplexStats(result).dimensionCounts[0], 24);
  assert.ok(flatComplexStats(result).dimensionCounts[1] > 0, 'expected edges');
  assert.ok(flatComplexStats(result).dimensionCounts[2] > 0, 'expected triangles');

  const values = valueMap(result);
  for (const s of simplicesOf(result)) {
    assert.ok(Number.isFinite(s.filtration) && s.filtration >= 0);
    assert.ok(s.filtration <= 1.5, `${s.vertices} exceeds the cutoff`);
    if (s.vertices.length < 2) continue;
    // Closed under faces, and every face is born no later. A filtration that is
    // non-monotone by even one ulp is not a filtration, so this is a hard check
    // rather than a tolerance.
    for (let drop = 0; drop < s.vertices.length; drop++) {
      const face = s.vertices.filter((_, i) => i !== drop);
      const faceValue = values.get(key(face));
      assert.ok(faceValue !== undefined,
        `face ${face} of ${s.vertices} is missing from the complex`);
      assert.ok(faceValue <= s.filtration,
        `face ${face} born at ${faceValue} after its coface ${s.vertices} at ${s.filtration}`);
    }
  }
});

test('computeEllipsoidCechComplex - 1-skeleton is identical to the Rips-type one', async () => {
  // MIR of a two-element family IS the pairwise touch radius, so the nerve and
  // the flag complex must agree on edges exactly, not to a tolerance: the Čech
  // builder reuses the same pairwise solver on the same fitted ellipsoids.
  const gudhi = await instance();
  for (const dim of [2, 3]) {
    for (const axes of [1, 2, 'pca']) {
      const points = randomCloud(20, dim, 0xE06E + dim);
      const nerve = gudhi.computeEllipsoidCechComplex(points, dim, 7, axes, 2);
      const flag = gudhi.computeEllipsoidRipsComplex(points, dim, 7, axes, 2);
      const flagEdges = new Map(
        materialize(flag).filter((s) => s.vertices.length === 2)
          .map((s) => [key(s.vertices), s.filtration]));
      const nerveEdges = simplicesOf(nerve).filter((s) => s.vertices.length === 2);
      assert.strictEqual(nerveEdges.length, flagEdges.size,
        `dim ${dim} axes ${axes}: edge counts differ`);
      for (const s of nerveEdges) {
        assert.strictEqual(s.filtration, flagEdges.get(key(s.vertices)),
          `dim ${dim} axes ${axes}: edge ${s.vertices} differs`);
      }
    }
  }
});

test('computeEllipsoidCechComplex - is a subcomplex of the flag complex, never the reverse', async () => {
  // The structural claim. Two facts, both measured:
  //   * every nerve simplex is a flag simplex, born no earlier there;
  //   * the containment is strict once a cutoff is active, because a triple can
  //     touch pairwise long before it shares a point.
  const gudhi = await instance();
  const points = randomCloud(40, 3, 0x5AB3);
  const nerve = gudhi.computeEllipsoidCechComplex(points, 3, 8, 2, 3, 1.6);
  const flag = gudhi.computeEllipsoidRipsComplex(points, 3, 8, 2, 3, 1.6);
  const flagValues = valueMap(flag);

  for (const s of simplicesOf(nerve)) {
    const flagValue = flagValues.get(key(s.vertices));
    assert.ok(flagValue !== undefined,
      `${s.vertices} is in the nerve but not in the flag complex`);
    assert.ok(s.filtration >= flagValue - 1e-12 * (1 + flagValue),
      `${s.vertices} is born at ${s.filtration} in the nerve, EARLIER than ${flagValue} in the flag complex`);
  }

  // Measured (n = 40, 3D, k = 8, q = 2, cutoff 1.6): nerve 418 simplices
  // (40 / 104 / 135 / 139 by dimension) against flag 490 (40 / 104 / 153 / 193).
  // The 1-skeletons agree exactly and the difference is entirely in dimension
  // 2 and up, which is where the two definitions part company.
  const flagCounts = flatComplexStats(flag).dimensionCounts;
  assert.ok(nerve.filtrations.length < flag.filtrations.length,
    `expected strict containment, got nerve ${nerve.filtrations.length} vs flag ${flag.filtrations.length}`);
  assert.strictEqual(flatComplexStats(nerve).dimensionCounts[1], flagCounts[1]);
  assert.ok(flatComplexStats(nerve).dimensionCounts[2] < flagCounts[2],
    `expected fewer nerve triangles: ${flatComplexStats(nerve).dimensionCounts[2]} vs ${flagCounts[2]}`);
  assert.ok(flatComplexStats(nerve).dimensionCounts[3] < flagCounts[3],
    `expected fewer nerve tetrahedra: ${flatComplexStats(nerve).dimensionCounts[3]} vs ${flagCounts[3]}`);
});

test('computeEllipsoidCechComplex - without a cutoff the two complexes differ only in their values', async () => {
  // Worth pinning because it is the counter-intuitive half of the story: every
  // pair of ellipsoids eventually touches AND every family eventually shares a
  // point, so an uncapped nerve has the same simplices as the uncapped flag
  // complex. The constructions differ in WHEN simplices arrive, which is what
  // the persistence sees — not in which simplices exist.
  const gudhi = await instance();
  const points = randomCloud(18, 2, 0x0FF);
  const nerve = gudhi.computeEllipsoidCechComplex(points, 2, 7, 2, 2);
  const flag = gudhi.computeEllipsoidRipsComplex(points, 2, 7, 2, 2);
  assert.strictEqual(nerve.filtrations.length, flag.filtrations.length);
  assert.deepStrictEqual(flatComplexStats(nerve).dimensionCounts, flatComplexStats(flag).dimensionCounts);

  const flagValues = valueMap(flag);
  let later = 0;
  for (const s of simplicesOf(nerve)) {
    if (s.vertices.length !== 3) continue;
    const flagValue = flagValues.get(key(s.vertices));
    assert.ok(s.filtration >= flagValue - 1e-12 * (1 + flagValue));
    if (s.filtration > flagValue * (1 + 1e-9)) later++;
  }
  assert.ok(later > 0,
    'expected at least some triangles to be born strictly later in the nerve');
});

test('computeEllipsoidCechComplex - isotropic limit reproduces the Euclidean Čech complex', async () => {
  // The reduction that makes the label checkable against existing code: with
  // axesMode = 1 every ellipsoid is the unit ball, so the minimal intersection
  // radius of a family is the minimum enclosing ball radius of its centres and
  // this complex must be `computeCechComplex`, which computes that with Welzl.
  // Mind the factor two: this builder emits 2 * radius.
  const gudhi = await instance();
  let worst = 0;
  for (const dim of [2, 3]) {
    const points = randomCloud(20, dim, 0x1234 + dim);
    const radius = 0.8;
    const nerve = gudhi.computeEllipsoidCechComplex(points, dim, 6, 1, 3, 2 * radius);
    const cech = gudhi.computeCechComplex(points, dim, radius, 3);

    assert.strictEqual(nerve.filtrations.length, cech.filtrations.length,
      `dim ${dim}: simplex counts differ (${nerve.filtrations.length} vs ${cech.filtrations.length})`);
    const want = valueMap(cech);
    for (const s of simplicesOf(nerve)) {
      const expected = want.get(key(s.vertices));
      assert.ok(expected !== undefined,
        `dim ${dim}: ${s.vertices} is not in the MEB Čech complex`);
      const got = s.filtration / 2;
      const deviation = Math.abs(got - expected) / Math.max(expected, 1e-300);
      worst = Math.max(worst, deviation);
    }
  }
  // Measured: 1.8e-16 in 2D and 3.0e-16 in 3D, i.e. last-bit agreement between
  // an iterative dual solver and Welzl's exact combinatorial one. The bound is
  // stated as 1e-12 to leave room for other compilers, not because the observed
  // error is anywhere near it.
  assert.ok(worst < 1e-12,
    `worst relative deviation from computeCechComplex is ${worst.toExponential(3)} (measured 3.0e-16)`);
});

test('computeEllipsoidCechComplex - maxSimplexDimension 0 gives vertices only', async () => {
  const gudhi = await instance();
  const points = randomCloud(9, 2, 0x0D1);
  const result = gudhi.computeEllipsoidCechComplex(points, 2, 4, 2, 0);
  assert.strictEqual(simplicesOf(result).length, 9);
  for (const s of simplicesOf(result)) {
    assert.strictEqual(s.vertices.length, 1);
    assert.strictEqual(s.filtration, 0);
  }
});

test('computeEllipsoidCechComplex - the cutoff drops exactly what it should', async () => {
  const gudhi = await instance();
  const points = randomCloud(20, 2, 0xCAB);
  const uncapped = gudhi.computeEllipsoidCechComplex(points, 2, 7, 2, 2);
  const cap = 1.3;
  const capped = gudhi.computeEllipsoidCechComplex(points, 2, 7, 2, 2, cap);
  const have = valueMap(capped);

  let expected = 0;
  for (const s of simplicesOf(uncapped)) {
    if (s.filtration > cap) continue;
    expected++;
    const got = have.get(key(s.vertices));
    assert.ok(got !== undefined, `${s.vertices} was dropped despite being under the cutoff`);
    assert.ok(Math.abs(got - s.filtration) <= 1e-12 * (1 + s.filtration),
      `${s.vertices} changed value under the cutoff: ${got} vs ${s.filtration}`);
  }
  assert.strictEqual(have.size, expected);
  assert.ok(capped.filtrations.length < uncapped.filtrations.length);
});

test('computeEllipsoidCechComplex - rejects invalid arguments', async () => {
  const gudhi = await instance();
  const points = randomCloud(8, 2, 0xBAD);

  assert.throws(() => gudhi.computeEllipsoidCechComplex(points, 4, 5, 2, 2),
    /dimension 2 and 3 only/);
  assert.throws(() => gudhi.computeEllipsoidCechComplex(points, 1, 5, 2, 2),
    /dimension 2 and 3 only/);
  assert.throws(() => gudhi.computeEllipsoidCechComplex([0, 1, 2], 2, 5, 2, 2),
    /multiple of dimension/);
  assert.throws(() => gudhi.computeEllipsoidCechComplex([0, 1], 2, 5, 2, 2),
    /at least 2 points/);
  assert.throws(() => gudhi.computeEllipsoidCechComplex(points, 2, 1, 2, 2),
    /integer >= 2/);
  assert.throws(() => gudhi.computeEllipsoidCechComplex(points, 2, 5.5, 2, 2),
    /integer >= 2/);
  assert.throws(() => gudhi.computeEllipsoidCechComplex(points, 2, 5, 0.5, 2),
    /ratio >= 1 or 'pca'/);
  assert.throws(() => gudhi.computeEllipsoidCechComplex(points, 2, 5, 'ratio', 2),
    /ratio >= 1 or 'pca'/);
  assert.throws(() => gudhi.computeEllipsoidCechComplex(points, 2, 5, Infinity, 2),
    /ratio >= 1 or 'pca'/);
  assert.throws(() => gudhi.computeEllipsoidCechComplex(points, 2, 5, 2, -1),
    /non-negative/);
  assert.throws(() => gudhi.computeEllipsoidCechComplex(points, 2, 5, 2, 2, 0),
    /must be positive/);
  assert.throws(() => gudhi.computeEllipsoidCechComplex(points, 2, 5, 2, 2, -3),
    /must be positive/);
});

test('computeEllipsoidCechComplex - requires initialization', async () => {
  const fresh = new GudhiPersistentCohomology();
  assert.throws(
    () => fresh.computeEllipsoidCechComplex([0, 0, 1, 1], 2, 2, 2, 1),
    /not initialized/);
});

test('computeEllipsoidCechComplex - feeds persistence and outlives the flag complex on a loop', async () => {
  // End to end, and the reason the construction is worth having. The flag
  // complex fills a loop as soon as its triples touch pairwise, which is
  // earlier than they share a point, so it kills the loop early. The nerve
  // does not, and the difference is large.
  const gudhi = await instance();
  const { points } = await dataset('noisy_circle_2d');
  // computePersistence takes a flat complex: flatten() the nerve's object
  // list; the flag builder already returns typed arrays.
  const bars = (result) => materialize(gudhi.computePersistence(simplicesOf(result) ? flatten(simplicesOf(result)) : result, 2))
    .filter((p) => p.dimension === 1 && Number.isFinite(p.death))
    .map((p) => ({ birth: p.birth, death: p.death, life: p.death - p.birth }))
    .sort((a, b) => b.life - a.life);

  const nerve = bars(gudhi.computeEllipsoidCechComplex(points, 2, 8, 2, 2, 4.5));
  const flag = bars(gudhi.computeEllipsoidRipsComplex(points, 2, 8, 2, 2, 4.5));

  // Measured (60 points, k = 8, q = 2):
  //   nerve H1: 3.3067 [0.278, 3.585], then 0.0474 -> a 69.8x prominence gap
  //   flag  H1: 2.1810 [0.278, 2.459], then 0.0469
  // Same birth (the widest sampling gap is where an EDGE appears, and the
  // 1-skeletons are identical); the death moves from 2.459 to 3.585.
  assert.ok(nerve.length > 0 && flag.length > 0);
  assert.ok(nerve[0].life > 15 * nerve[1].life,
    `expected one dominant H1 bar, got ${nerve[0].life.toFixed(4)} then ${nerve[1].life.toFixed(4)}`);
  assert.ok(Math.abs(nerve[0].birth - flag[0].birth) < 1e-12,
    `the loop must be born at the same value in both: ${nerve[0].birth} vs ${flag[0].birth}`);
  assert.ok(nerve[0].death > 1.3 * flag[0].death,
    `the nerve must hold the loop longer: died at ${nerve[0].death.toFixed(3)} vs ${flag[0].death.toFixed(3)} (measured 3.585 vs 2.459)`);
});
