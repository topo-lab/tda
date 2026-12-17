/**
 * Ellipsoidal Čech complex (arXiv:2606.01548) through the public API.
 *
 * The numerical correctness of the builder is pinned in
 * rust/tda-core/tests/ellipsoidal_cech_properties.rs, including the
 * paper's published Section 2.4 number. What this suite covers is the WASM boundary: the nerve
 * contract against the flag complex it must be a subcomplex of, the reduction
 * to the Euclidean Čech complex in the isotropic limit, the filtration
 * convention (the radius scale), argument validation, and persistence end to
 * end.
 *
 * Labelling: this one IS a nerve, and the argument is one line. Ellipsoids are
 * convex, so every subfamily intersection is convex and hence empty or
 * contractible; that makes the cover good at every radius and the nerve lemma
 * applies. `ripsTypeEllipsoidComplex` is the *flag* complex over the same
 * ellipsoids and is not a nerve, because pairwise intersection does not imply a
 * common point.
 *
 * Convention trap worth stating twice: this builder emits the radius (scale
 * 'radius', cutoff `maxRadius`), the scale of `cechComplex`, while
 * `ripsTypeEllipsoidComplex` emits 2 * radius (scale 'twiceRadius', cutoff
 * `maxFiltration`). Comparisons against the latter double these values, and
 * a cutoff `maxFiltration: c` there is `maxRadius: c / 2` here. Doubling and
 * halving are exact in binary floating point.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import * as tda from '@topolab/tda';

const __dirname = dirname(fileURLToPath(import.meta.url));

await tda.load();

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

/** A point cloud `{ coords, d }` of `n` points with coordinates in [-scale, scale]. */
function randomCloud(n, d, seed, scale = 2) {
  const rng = makeRng(seed);
  const coords = new Float64Array(n * d);
  for (let i = 0; i < n * d; i++) coords[i] = rng() * scale;
  return { coords, d };
}

function key(vertices) {
  return [...vertices].sort((a, b) => a - b).join(',');
}

/** The simplices of a complex as objects. */
function simplicesOf(result) {
  return tda.materialize(result);
}

function valueMap(result) {
  return new Map(simplicesOf(result).map((s) => [key(s.vertices), s.filtration]));
}

/** Simplices per dimension, read off the offsets (was flatComplexStats(c).dimensionCounts). */
function dimensionCounts(complex) {
  const counts = [];
  for (let i = 0; i + 1 < complex.offsets.length; i++) {
    const k = complex.offsets[i + 1] - complex.offsets[i] - 1;
    while (counts.length <= k) counts.push(0);
    counts[k]++;
  }
  return counts;
}

async function dataset(name) {
  const raw = await readFile(
    join(__dirname, 'fixtures', 'datasets', `${name}.json`), 'utf-8');
  const { points, dimension } = JSON.parse(raw);
  return { points: { coords: Float64Array.from(points), d: dimension } };
}

test('ellipsoidalCechComplex - builds a closed, monotone filtered complex', () => {
  const points = randomCloud(24, 2, 0xCEC4);
  const result = tda.ellipsoidalCechComplex(points, { neighbors: 8, axes: 2, maxSimplexDim: 3, maxRadius: 0.75 });
  const counts = dimensionCounts(result);

  assert.strictEqual(result.scale, 'radius');
  assert.strictEqual(new Set(result.vertices).size, 24);
  assert.strictEqual(counts[0], 24);
  assert.ok(counts[1] > 0, 'expected edges');
  assert.ok(counts[2] > 0, 'expected triangles');

  const values = valueMap(result);
  for (const s of simplicesOf(result)) {
    assert.ok(Number.isFinite(s.filtration) && s.filtration >= 0);
    assert.ok(s.filtration <= 0.75, `${s.vertices} exceeds the cutoff`);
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

test('ellipsoidalCechComplex - 1-skeleton is the Rips-type one at half the value', () => {
  // MIR of a two-element family IS the pairwise touch radius, so the nerve and
  // the flag complex must agree on edges exactly, not to a tolerance: the Čech
  // builder reuses the same pairwise solver on the same fitted ellipsoids, and
  // reports the radius where the flag complex reports twice it.
  for (const d of [2, 3]) {
    for (const axes of [1, 2, 'pca']) {
      const points = randomCloud(20, d, 0xE06E + d);
      const nerve = tda.ellipsoidalCechComplex(points, { neighbors: 7, axes, maxSimplexDim: 2 });
      const flag = tda.ripsTypeEllipsoidComplex(points, { neighbors: 7, axes, maxSimplexDim: 2 });
      const flagEdges = new Map(
        tda.materialize(flag).filter((s) => s.vertices.length === 2)
          .map((s) => [key(s.vertices), s.filtration]));
      const nerveEdges = simplicesOf(nerve).filter((s) => s.vertices.length === 2);
      assert.strictEqual(nerveEdges.length, flagEdges.size,
        `d ${d} axes ${axes}: edge counts differ`);
      for (const s of nerveEdges) {
        assert.strictEqual(2 * s.filtration, flagEdges.get(key(s.vertices)),
          `d ${d} axes ${axes}: edge ${s.vertices} differs`);
      }
    }
  }
});

test('ellipsoidalCechComplex - is a subcomplex of the flag complex, never the reverse', () => {
  // The structural claim. Two facts, both measured:
  //   * every nerve simplex is a flag simplex, born no earlier there (on the
  //     flag complex's scale, twice the radius);
  //   * the containment is strict once a cutoff is active, because a triple can
  //     touch pairwise long before it shares a point.
  const points = randomCloud(40, 3, 0x5AB3);
  const nerve = tda.ellipsoidalCechComplex(points, { neighbors: 8, axes: 2, maxSimplexDim: 3, maxRadius: 0.8 });
  const flag = tda.ripsTypeEllipsoidComplex(points, { neighbors: 8, axes: 2, maxSimplexDim: 3, maxFiltration: 1.6 });
  const flagValues = valueMap(flag);

  for (const s of simplicesOf(nerve)) {
    const flagValue = flagValues.get(key(s.vertices));
    assert.ok(flagValue !== undefined,
      `${s.vertices} is in the nerve but not in the flag complex`);
    assert.ok(2 * s.filtration >= flagValue - 1e-12 * (1 + flagValue),
      `${s.vertices} is born at radius ${s.filtration} in the nerve, EARLIER than ${flagValue} / 2 in the flag complex`);
  }

  // Measured (n = 40, 3D, k = 8, q = 2, radius cutoff 0.8, edge-length cutoff
  // 1.6, the same cutoff on the two scales): nerve 406 simplices
  // (40 / 118 / 143 / 105 by dimension) against flag 444 (40 / 118 / 159 / 127).
  // The 1-skeletons agree exactly and the difference is entirely in dimension
  // 2 and up, which is where the two definitions part company.
  const nerveCounts = dimensionCounts(nerve);
  const flagCounts = dimensionCounts(flag);
  assert.ok(nerve.filtrations.length < flag.filtrations.length,
    `expected strict containment, got nerve ${nerve.filtrations.length} vs flag ${flag.filtrations.length}`);
  assert.strictEqual(nerveCounts[1], flagCounts[1]);
  assert.ok(nerveCounts[2] < flagCounts[2],
    `expected fewer nerve triangles: ${nerveCounts[2]} vs ${flagCounts[2]}`);
  assert.ok(nerveCounts[3] < flagCounts[3],
    `expected fewer nerve tetrahedra: ${nerveCounts[3]} vs ${flagCounts[3]}`);
});

test('ellipsoidalCechComplex - without a cutoff the two complexes differ only in their values', () => {
  // Worth pinning because it is the counter-intuitive half of the story: every
  // pair of ellipsoids eventually touches AND every family eventually shares a
  // point, so an uncapped nerve has the same simplices as the uncapped flag
  // complex. The constructions differ in WHEN simplices arrive, which is what
  // the persistence sees — not in which simplices exist.
  const points = randomCloud(18, 2, 0x0FF);
  const nerve = tda.ellipsoidalCechComplex(points, { neighbors: 7, axes: 2, maxSimplexDim: 2 });
  const flag = tda.ripsTypeEllipsoidComplex(points, { neighbors: 7, axes: 2, maxSimplexDim: 2 });
  assert.strictEqual(nerve.filtrations.length, flag.filtrations.length);
  assert.deepStrictEqual(dimensionCounts(nerve), dimensionCounts(flag));

  const flagValues = valueMap(flag);
  let later = 0;
  for (const s of simplicesOf(nerve)) {
    if (s.vertices.length !== 3) continue;
    const flagValue = flagValues.get(key(s.vertices));
    assert.ok(2 * s.filtration >= flagValue - 1e-12 * (1 + flagValue));
    if (2 * s.filtration > flagValue * (1 + 1e-9)) later++;
  }
  assert.ok(later > 0,
    'expected at least some triangles to be born strictly later in the nerve');
});

test('ellipsoidalCechComplex - isotropic limit reproduces the Euclidean Čech complex', () => {
  // The reduction that makes the label checkable against existing code: with
  // axes = 1 every ellipsoid is the unit ball, so the minimal intersection
  // radius of a family is the minimum enclosing ball radius of its centres and
  // this complex must be `cechComplex`, which computes that with Welzl. Both
  // are on the radius scale and take the same cutoff: no factor two.
  let worst = 0;
  for (const d of [2, 3]) {
    const points = randomCloud(20, d, 0x1234 + d);
    const radius = 0.8;
    const nerve = tda.ellipsoidalCechComplex(points, { neighbors: 6, axes: 1, maxSimplexDim: 3, maxRadius: radius });
    const cech = tda.cechComplex(points, { maxRadius: radius, maxSimplexDim: 3 });

    assert.strictEqual(nerve.scale, cech.scale, `d ${d}: the two scales differ`);
    assert.strictEqual(nerve.filtrations.length, cech.filtrations.length,
      `d ${d}: simplex counts differ (${nerve.filtrations.length} vs ${cech.filtrations.length})`);
    const want = valueMap(cech);
    for (const s of simplicesOf(nerve)) {
      const expected = want.get(key(s.vertices));
      assert.ok(expected !== undefined,
        `d ${d}: ${s.vertices} is not in the MEB Čech complex`);
      const deviation = Math.abs(s.filtration - expected) / Math.max(expected, 1e-300);
      worst = Math.max(worst, deviation);
    }
  }
  // Measured: 2.7e-16 in 2D and 3.1e-16 in 3D, i.e. last-bit agreement between
  // an iterative dual solver and Welzl's exact combinatorial one. The bound is
  // stated as 1e-12 to leave room for other compilers, not because the observed
  // error is anywhere near it.
  assert.ok(worst < 1e-12,
    `worst relative deviation from cechComplex is ${worst.toExponential(3)} (measured 3.1e-16)`);
});

test('ellipsoidalCechComplex - values are radii: half the edge-length scale', () => {
  // The scale this builder reports, pinned three ways.
  //
  // (1) axes = 1: the complex IS cechComplex's, the same simplices with the
  //     same values to the last bits (Welzl against the dual solver, as
  //     above), cutoffs equal. Not always in the same order: a triangle whose
  //     enclosing ball is its longest edge's ties with that edge, and a one-ulp
  //     difference between the two solvers can order the tie either way.
  for (const d of [2, 3]) {
    const points = randomCloud(16, d, 0x5CA1E + d);
    const nerve = tda.ellipsoidalCechComplex(points, { neighbors: 6, axes: 1, maxSimplexDim: 3, maxRadius: 0.9 });
    const cech = tda.cechComplex(points, { maxRadius: 0.9, maxSimplexDim: 3 });
    assert.strictEqual(nerve.scale, 'radius');
    const got = valueMap(nerve);
    const want = valueMap(cech);
    assert.strictEqual(got.size, nerve.filtrations.length, `d ${d}: a simplex is listed twice`);
    assert.deepStrictEqual([...got.keys()].sort(), [...want.keys()].sort(), `d ${d}: the simplices differ`);
    for (const [k, value] of got) {
      assert.ok(Math.abs(value - want.get(k)) <= 1e-12 * Math.max(want.get(k), 1e-300),
        `d ${d}: ${k} at ${value}, cechComplex has ${want.get(k)}`);
    }
  }

  // (2) Where the flag complex shares the value, exactly half of it: vertices
  //     at 0 in both, and every edge, because the two builders run the same
  //     pairwise solver on the same ellipsoids (the flag complex emits twice
  //     the touch radius). The flag complex's triangles and up take the
  //     largest edge, not the family's radius, so they are no identity.
  // (3) Every simplex against the radius definition: at radius r the ellipsoid
  //     of a point has semi-axes r · semiAxes, between 1/q and 1 for a ratio q,
  //     so it lies between the balls of radius r / q and r about the point. A
  //     family therefore shares a point no sooner than its balls of radius r
  //     do (r >= the radius R of the smallest ball enclosing the points, which
  //     cechComplex reports) and no later than its balls of radius r / q do
  //     (r <= q · R). With q = 1.5 < 2 the edge-length scale (2r >= 2R > qR)
  //     fails the upper bound, so this fixes the factor.
  const q = 1.5;
  for (const d of [2, 3]) {
    const points = randomCloud(18, d, 0x2AD1 + d);
    const nerve = tda.ellipsoidalCechComplex(points, { neighbors: 6, axes: q, maxSimplexDim: 3, maxRadius: 0.9 });
    const flag = valueMap(tda.ripsTypeEllipsoidComplex(points, { neighbors: 6, axes: q, maxSimplexDim: 1, maxFiltration: 1.8 }));
    const meb = valueMap(tda.cechComplex(points, { maxRadius: 0.9, maxSimplexDim: 3 }));
    for (const g of tda.ellipsoids(points, { neighbors: 6, axes: q })) {
      assert.deepStrictEqual([g.semiAxes[0], g.semiAxes[d - 1]], [1, 1 / q]);
    }

    let edges = 0;
    let higher = 0;
    for (const s of simplicesOf(nerve)) {
      const k = key(s.vertices);
      if (s.vertices.length <= 2) {
        assert.strictEqual(2 * s.filtration, flag.get(k),
          `d ${d}: ${k} at radius ${s.filtration}, the flag complex has ${flag.get(k)}`);
        if (s.vertices.length === 2) edges++;
      } else {
        higher++;
      }
      const R = meb.get(k);
      assert.ok(R !== undefined, `d ${d}: ${k} has no enclosing ball of radius <= 0.9`);
      assert.ok(s.filtration >= R * (1 - 1e-12),
        `d ${d}: ${k} at radius ${s.filtration}, below the enclosing-ball radius ${R}`);
      assert.ok(s.filtration <= q * R * (1 + 1e-12),
        `d ${d}: ${k} at radius ${s.filtration}, above q times the enclosing-ball radius ${q * R}`);
    }
    assert.ok(edges > 0 && higher > 0, `d ${d}: expected edges and higher simplices, got ${edges} and ${higher}`);
    // The flag complex keeps every edge of the nerve and no other.
    assert.strictEqual([...flag.keys()].filter((k) => k.includes(',')).length, edges);
  }
});

test('ellipsoidalCechComplex - maxSimplexDim 0 gives vertices only', () => {
  const points = randomCloud(9, 2, 0x0D1);
  const result = tda.ellipsoidalCechComplex(points, { neighbors: 4, axes: 2, maxSimplexDim: 0 });
  assert.strictEqual(simplicesOf(result).length, 9);
  for (const s of simplicesOf(result)) {
    assert.strictEqual(s.vertices.length, 1);
    assert.strictEqual(s.filtration, 0);
  }
});

test('ellipsoidalCechComplex - the cutoff drops exactly what it should', () => {
  const points = randomCloud(20, 2, 0xCAB);
  const uncapped = tda.ellipsoidalCechComplex(points, { neighbors: 7, axes: 2, maxSimplexDim: 2 });
  const cap = 0.65;
  const capped = tda.ellipsoidalCechComplex(points, { neighbors: 7, axes: 2, maxSimplexDim: 2, maxRadius: cap });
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

test('ellipsoidalCechComplex - rejects invalid arguments', () => {
  const points = randomCloud(8, 2, 0xBAD);
  const range = (message) => ({ name: 'RangeError', message });

  assert.throws(() => tda.ellipsoidalCechComplex({ coords: points.coords, d: 4 }, { neighbors: 5, axes: 2 }),
    range(/^points\.d must be 2 or 3, got 4$/));
  assert.throws(() => tda.ellipsoidalCechComplex({ coords: points.coords, d: 1 }, { neighbors: 5, axes: 2 }),
    range(/^points\.d must be 2 or 3, got 1$/));
  assert.throws(() => tda.ellipsoidalCechComplex({ coords: Float64Array.of(0, 1, 2), d: 2 }, { neighbors: 5, axes: 2 }),
    range(/^points\.coords must hold a positive whole number of points of 2 coordinates, got length 3$/));
  assert.throws(() => tda.ellipsoidalCechComplex({ coords: Float64Array.of(0, 1), d: 2 }, { neighbors: 5, axes: 2 }),
    range(/^points must hold at least 2 points, got 1$/));
  assert.throws(() => tda.ellipsoidalCechComplex(points, { neighbors: 1, axes: 2 }),
    range(/^neighbors must be an integer from 2 to 2147483647, got 1$/));
  assert.throws(() => tda.ellipsoidalCechComplex(points, { neighbors: 5.5, axes: 2 }),
    range(/^neighbors must be an integer from 2 to 2147483647, got 5\.5$/));
  assert.throws(() => tda.ellipsoidalCechComplex(points, { neighbors: 5, axes: 0.5 }),
    range(/^axes must be a finite ratio >= 1 or 'pca', got 0\.5$/));
  assert.throws(() => tda.ellipsoidalCechComplex(points, { neighbors: 5, axes: 'ratio' }),
    { name: 'TypeError', message: /^axes must be a number or 'pca', got string ratio$/ });
  assert.throws(() => tda.ellipsoidalCechComplex(points, { neighbors: 5, axes: Infinity }),
    range(/^axes must be a finite ratio >= 1 or 'pca', got Infinity$/));
  assert.throws(() => tda.ellipsoidalCechComplex(points, { neighbors: 5, axes: 2, maxSimplexDim: -1 }),
    range(/^maxSimplexDim must be an integer from 0 to 2147483647, got -1$/));
  assert.throws(() => tda.ellipsoidalCechComplex(points, { neighbors: 5, axes: 2, maxRadius: 0 }),
    range(/^maxRadius must be positive, got 0$/));
  assert.throws(() => tda.ellipsoidalCechComplex(points, { neighbors: 5, axes: 2, maxRadius: -3 }),
    range(/^maxRadius must be positive, got -3$/));
});

test('ellipsoidalCechComplex - requires the module to be loaded', async () => {
  const points = { coords: Float64Array.of(0, 0, 1, 1), d: 2 };
  tda.unload();
  try {
    assert.throws(
      () => tda.ellipsoidalCechComplex(points, { neighbors: 2, axes: 2, maxSimplexDim: 1 }),
      { name: 'Error', message: '@topolab/tda is not loaded: await load() first' });
  } finally {
    await tda.load();
  }
  assert.ok(tda.ellipsoidalCechComplex(points, { neighbors: 2, axes: 2, maxSimplexDim: 1 }).filtrations.length > 0);
});

test('ellipsoidalCechComplex - feeds persistence and outlives the flag complex on a loop', async () => {
  // End to end, and the reason the construction is worth having. The flag
  // complex fills a loop as soon as its triples touch pairwise, which is
  // earlier than they share a point, so it kills the loop early. The nerve
  // does not, and the difference is large.
  const { points } = await dataset('noisy_circle_2d');
  const bars = (diagram) => {
    const h1 = diagram.pairs[1];
    const out = [];
    for (let i = 0; i < h1.length; i += 2) {
      if (Number.isFinite(h1[i + 1])) out.push({ birth: h1[i], death: h1[i + 1], life: h1[i + 1] - h1[i] });
    }
    return out.sort((a, b) => b.life - a.life);
  };

  const nerveOptions = { neighbors: 8, axes: 2, maxSimplexDim: 2, maxRadius: 2.25 };
  const nerveComplex = tda.ellipsoidalCechComplex(points, nerveOptions);
  const nerveDiagram = tda.persistence(nerveComplex, { coeff: 2 });
  assert.strictEqual(nerveDiagram.scale, 'radius');
  // The one-call form reduces the same complex: the same diagram, pair for pair.
  assert.deepStrictEqual(tda.ellipsoidalCechPersistence(points, { ...nerveOptions, coeff: 2 }), nerveDiagram);
  const nerve = bars(nerveDiagram);
  const flag = bars(tda.persistence(
    tda.ripsTypeEllipsoidComplex(points, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxFiltration: 4.5 }), { coeff: 2 }));

  // Measured (60 points, k = 8, q = 2):
  //   nerve H1: 1.6534 [0.139, 1.792] (radius), then 0.0237 -> a 69.8x
  //             prominence gap
  //   flag  H1: 2.1810 [0.278, 2.459] (edge length), then 0.0469
  // Same birth (the widest sampling gap is where an EDGE appears, and the
  // 1-skeletons are identical); on the edge-length scale the death moves from
  // 2.459 to 3.585.
  assert.ok(nerve.length > 0 && flag.length > 0);
  assert.ok(nerve[0].life > 15 * nerve[1].life,
    `expected one dominant H1 bar, got ${nerve[0].life.toFixed(4)} then ${nerve[1].life.toFixed(4)}`);
  assert.ok(Math.abs(2 * nerve[0].birth - flag[0].birth) < 1e-12,
    `the loop must be born at the same value in both: 2 * ${nerve[0].birth} vs ${flag[0].birth}`);
  assert.ok(2 * nerve[0].death > 1.3 * flag[0].death,
    `the nerve must hold the loop longer: died at 2 * ${nerve[0].death.toFixed(3)} vs ${flag[0].death.toFixed(3)} (measured 3.585 vs 2.459)`);
});

test('ellipseEdgeAndFaceTie', () => {
  // SciPy intersections of all pairs and triples, reduced by GUDHI over F2.
  const points = { d: 2, coords: new Float64Array([
    1.03, 0.01, 0.78, 0.61, 0.01, 1.05, -0.6, 0.8, -1, 0, 0.01, -0.98, 0.6, -0.8,
  ]) };
  const options = { neighbors: 4, axes: 2, maxSimplexDim: 2 };
  const h1 = tda.ellipsoidalCechPersistence(points, options).pairs[1];
  assert.strictEqual(h1.length / 2, 1);
  assert.ok(Math.abs(h1[0] - 0.8412099102346904) < 1e-6);
  assert.ok(Math.abs(h1[1] - 1.9054046634371795) < 1e-9);
  const cut = tda.ellipsoidalCechPersistence(points, { ...options, maxRadius: 1.8239542 });
  assert.strictEqual(cut.pairs[1].length / 2, 1);
  const values = valueMap(tda.ellipsoidalCechComplex(points, options));
  assert.ok(values.has('0,4'));
  assert.strictEqual(values.get('0,4,5'), values.get('0,4'));
  assert.strictEqual(values.get('0,4,6'), values.get('0,4'));
});
