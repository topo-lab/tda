/**
 * Representative CYCLES from the Ripser path, on the committed fixtures.
 *
 * The house rule is that the Explorer draws no cycle the engine did not
 * return, so the engine has to be able to say what it returned. Every claim
 * `RipserRepresentativeCycle` makes is checked here against the point cloud
 * itself, not against another implementation:
 *
 *   - the chain is a Z/2 cycle: every (d-1)-face of it is shared by an even
 *     number of its d-simplices (for H1 that is "every vertex has even
 *     degree");
 *   - every simplex of it exists at the bar's birth: diameter <= birth (the
 *     vendored Ripser stores filtration values as double, computed in the
 *     same order as below, so the comparison is exact up to TOL = 0);
 *   - the birth is tight for this chain: some simplex has diameter exactly
 *     the birth, AND the part of the chain strictly below the birth is no
 *     longer a cycle. That is the honest form of "removing the longest edge
 *     breaks the loop open": a cycle minus one edge is a path, still
 *     connected, but it is no longer a cycle, so the class is not there
 *     before the birth;
 *   - the diagram is unchanged: the pairs that come back with
 *     representatives are bit for bit computeRipsPersistence's (the Rust
 *     core), as a multiset, and every finite pair in a requested dimension
 *     gets exactly one representative.
 *
 * Then the geometry, which is the point of the feature: the noisy circle's
 * one long H1 bar has to go around the circle (winding number +-1 about the
 * cloud's centroid), and the dogbone's significant H1 bars have to be loops
 * around DIFFERENT holes (neither winds around the other's centroid).
 *
 * A note on the dogbone: the fixture is documented "Two lobes + thin neck ...
 * H1 = 2 expected at the right scale", and that is what its diagram shows —
 * two bars an order of magnitude more persistent than the rest, not three.
 * The assertions below follow the fixture.
 */
import { before, after, describe, test } from 'node:test';
import assert from 'node:assert';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

const __dirname = dirname(fileURLToPath(import.meta.url));
const DIR = join(__dirname, 'fixtures', 'datasets');

// The vendored Ripser stores filtration values as double, and distance()
// below computes an edge length in the same order (sum of squared coordinate
// differences, then sqrt), so lengths compare exactly.
const TOL = 0;

const CASES = [
  { file: 'noisy_circle_2d.json', maxDim: 1, threshold: Number.POSITIVE_INFINITY },
  { file: 'noisy_circle_2d.json', maxDim: 1, threshold: 1.0 },
  { file: 'ellipse_2d.json', maxDim: 1, threshold: Number.POSITIVE_INFINITY },
  { file: 'ellipse_2d.json', maxDim: 1, threshold: 2.0 },
  { file: 'dogbone_2d.json', maxDim: 1, threshold: Number.POSITIVE_INFINITY },
  { file: 'dogbone_2d.json', maxDim: 1, threshold: 0.9 },
  { file: 'sphere_3d.json', maxDim: 1, threshold: 0.7 },
  { file: 'sphere_3d.json', maxDim: 2, threshold: 0.45, subsample: 50 },
  // The one case that reaches H2: the sphere's void, at the enclosing radius.
  { file: 'sphere_3d.json', maxDim: 2, threshold: Number.POSITIVE_INFINITY }
];

function load(file, subsample) {
  const raw = JSON.parse(readFileSync(join(DIR, file), 'utf8'));
  const dim = raw.dimension ?? 2;
  let points = raw.points ?? raw.coords;
  if (subsample) points = points.slice(0, subsample * dim);
  return { points, dim, n: points.length / dim };
}

function distance(points, dim, i, j) {
  let sum = 0;
  for (let d = 0; d < dim; d++) {
    const delta = points[i * dim + d] - points[j * dim + d];
    sum += delta * delta;
  }
  return Math.sqrt(sum);
}

/** Diameter of a simplex given as vertex indices: its longest edge. */
function diameter(points, dim, simplex) {
  let max = 0;
  for (let a = 0; a < simplex.length; a++) {
    for (let b = 0; b < a; b++) {
      const d = distance(points, dim, simplex[a], simplex[b]);
      if (d > max) max = d;
    }
  }
  return max;
}

/**
 * True when every (d-1)-face of `simplices` is covered an even number of
 * times, i.e. the chain's Z/2 boundary vanishes. For d = 1 the faces are
 * vertices and this is the even-degree condition.
 */
function isZ2Cycle(simplices) {
  const counts = new Map();
  for (const simplex of simplices) {
    for (let skip = 0; skip < simplex.length; skip++) {
      const face = simplex.filter((_v, index) => index !== skip).join(',');
      counts.set(face, (counts.get(face) ?? 0) + 1);
    }
  }
  for (const count of counts.values()) {
    if (count % 2 !== 0) return false;
  }
  return true;
}

/** Adjacency of an H1 chain, as vertex -> neighbours. */
function loopAdjacency(rep) {
  const adjacency = new Map();
  for (const [u, v] of rep.simplices) {
    if (!adjacency.has(u)) adjacency.set(u, []);
    if (!adjacency.has(v)) adjacency.set(v, []);
    adjacency.get(u).push(v);
    adjacency.get(v).push(u);
  }
  return adjacency;
}

/**
 * Winding number of an H1 representative about (cx, cy), by summing the
 * signed angle swept between consecutive vertices. Requires a single simple
 * closed walk; returns null when the chain is not one.
 */
function windingNumber(rep, points, dim, cx, cy) {
  const adjacency = loopAdjacency(rep);
  for (const neighbours of adjacency.values()) {
    if (neighbours.length !== 2) return null;
  }
  const start = adjacency.keys().next().value;
  let previous = -1;
  let current = start;
  let total = 0;
  let steps = 0;
  do {
    const [a, b] = adjacency.get(current);
    const next = a === previous ? b : a;
    let delta =
      Math.atan2(points[next * dim + 1] - cy, points[next * dim] - cx) -
      Math.atan2(points[current * dim + 1] - cy, points[current * dim] - cx);
    while (delta > Math.PI) delta -= 2 * Math.PI;
    while (delta < -Math.PI) delta += 2 * Math.PI;
    total += delta;
    previous = current;
    current = next;
    steps++;
  } while (current !== start && steps <= adjacency.size + 1);
  // A single closed walk visits every vertex exactly once; anything else is
  // several loops and the winding number of "the" loop is not defined.
  if (steps !== adjacency.size) return null;
  return total / (2 * Math.PI);
}

function centroidOf(indices, points, dim) {
  let cx = 0;
  let cy = 0;
  for (const index of indices) {
    cx += points[index * dim];
    cy += points[index * dim + 1];
  }
  return [cx / indices.length, cy / indices.length];
}

describe('Ripser representative cycles', () => {
  let gudhi;

  before(async () => {
    gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();
  });

  after(() => {
    gudhi?.cleanup?.();
  });

  for (const testCase of CASES) {
    const label =
      `${testCase.file} maxDim=${testCase.maxDim} threshold=${testCase.threshold}` +
      (testCase.subsample ? ` n=${testCase.subsample}` : '');

    test(`${label}: same diagram as computeRipsPersistence`, () => {
      const { points, dim } = load(testCase.file, testCase.subsample);
      // computeRipsPersistence returns a Float64Array [dimension, birth, death] * m.
      const plain = materialize(gudhi.computeRipsPersistence(
        points, dim, testCase.maxDim, testCase.threshold, 2
      ));
      const withReps = gudhi.computeRipsPersistenceRipserWithRepresentatives(
        points, dim, testCase.maxDim, testCase.threshold, 2
      );

      const key = (p) => `${p.dimension}:${p.birth}:${p.death}`;
      assert.equal(withReps.pairs.length, plain.length, 'pair count');
      assert.deepEqual(withReps.pairs.map(key).sort(), plain.map(key).sort(), 'the same multiset of pairs');

      // Every finite pair of a requested dimension gets exactly one
      // representative; essential bars get none.
      const finitePerDim = new Map();
      for (const pair of plain) {
        if (!Number.isFinite(pair.death)) continue;
        finitePerDim.set(pair.dimension, (finitePerDim.get(pair.dimension) ?? 0) + 1);
      }
      const repsPerDim = new Map();
      for (const rep of withReps.representatives) {
        assert.ok(Number.isFinite(rep.death), 'representatives are only for finite bars');
        assert.ok(rep.death > rep.birth, 'representatives are only for positive-length bars');
        repsPerDim.set(rep.dimension, (repsPerDim.get(rep.dimension) ?? 0) + 1);
      }
      for (const [dimension, count] of finitePerDim) {
        assert.equal(repsPerDim.get(dimension) ?? 0, count, `H${dimension} representative count`);
      }
      assert.equal(repsPerDim.size, finitePerDim.size, 'no representatives in unexpected dimensions');
    });

    test(`${label}: representatives are cycles present at their birth`, () => {
      const { points, dim } = load(testCase.file, testCase.subsample);
      const result = gudhi.computeRipsPersistenceRipserWithRepresentatives(
        points, dim, testCase.maxDim, testCase.threshold, 2
      );

      assert.ok(result.representatives.length > 0, 'fixture produced no representatives');

      for (const rep of result.representatives) {
        if (rep.dimension === 0) continue; // 0-chains, not loops; checked below
        const where = `H${rep.dimension} [${rep.birth}, ${rep.death})`;

        assert.ok(rep.simplices.length > 0, `${where}: empty chain`);
        for (const simplex of rep.simplices) {
          assert.equal(simplex.length, rep.dimension + 1, `${where}: simplex arity`);
          for (const vertex of simplex) {
            assert.ok(Number.isInteger(vertex) && vertex >= 0, `${where}: vertex index`);
          }
          const sorted = [...simplex].sort((a, b) => a - b);
          assert.deepEqual(simplex, sorted, `${where}: vertices ascending`);
        }
        assert.equal(rep.coefficients.length, rep.simplices.length, `${where}: coefficient count`);
        for (const coefficient of rep.coefficients) {
          assert.equal(coefficient, 1, `${where}: Z/2 coefficients are all 1`);
        }

        // (1) It is a cycle over Z/2.
        assert.ok(isZ2Cycle(rep.simplices), `${where}: boundary does not vanish over Z/2`);

        // (2) Every simplex exists at the birth scale, and (3) the birth is
        // attained.
        let maxDiameter = 0;
        for (const simplex of rep.simplices) {
          const d = diameter(points, dim, simplex);
          assert.ok(
            d <= rep.birth + TOL,
            `${where}: simplex [${simplex}] has diameter ${d} > birth ${rep.birth}`
          );
          if (d > maxDiameter) maxDiameter = d;
        }
        assert.ok(
          Math.abs(maxDiameter - rep.birth) <= TOL,
          `${where}: longest simplex is ${maxDiameter}, birth is ${rep.birth}`
        );

        // (4) Not there before the birth: drop the simplices that only appear
        // at the birth and what is left is no longer a cycle.
        const below = rep.simplices.filter(
          (simplex) => diameter(points, dim, simplex) < rep.birth - TOL
        );
        assert.ok(below.length < rep.simplices.length, `${where}: nothing is at the birth scale`);
        assert.ok(
          below.length === 0 || !isZ2Cycle(below),
          `${where}: the part below the birth is already a cycle, so the birth is not tight`
        );

        // The declared vertex set is the one the simplices touch.
        const touched = new Set();
        for (const simplex of rep.simplices) {
          for (const vertex of simplex) touched.add(vertex);
        }
        assert.deepEqual(
          rep.vertices,
          Array.from(touched).sort((a, b) => a - b),
          `${where}: vertices`
        );
      }
    });
  }

  test('H0 representatives are the two components the edge merges', () => {
    const { points, dim } = load('noisy_circle_2d.json');
    const result = gudhi.computeRipsPersistenceRipserWithRepresentatives(
      points, dim, 1, Number.POSITIVE_INFINITY, 2, [0]
    );
    assert.ok(result.representatives.length > 0);
    for (const rep of result.representatives) {
      assert.equal(rep.dimension, 0, 'only H0 was requested');
      assert.equal(rep.simplices.length, 2, 'an H0 representative is a 0-chain on two vertices');
      assert.equal(rep.birth, 0);
      assert.ok(rep.death > 0);
    }
  });

  test('a dimension list restricts which dimensions cost a second reduction', () => {
    const { points, dim } = load('dogbone_2d.json');
    const all = gudhi.computeRipsPersistenceRipserWithRepresentatives(
      points, dim, 1, Number.POSITIVE_INFINITY, 2
    );
    const onlyH1 = gudhi.computeRipsPersistenceRipserWithRepresentatives(
      points, dim, 1, Number.POSITIVE_INFINITY, 2, [1]
    );
    const none = gudhi.computeRipsPersistenceRipserWithRepresentatives(
      points, dim, 1, Number.POSITIVE_INFINITY, 2, []
    );

    assert.equal(none.representatives.length, 0);
    assert.ok(onlyH1.representatives.length > 0);
    assert.ok(onlyH1.representatives.every((rep) => rep.dimension === 1));
    assert.equal(
      all.representatives.filter((rep) => rep.dimension === 1).length,
      onlyH1.representatives.length,
      'asking for fewer dimensions does not change the ones you asked for'
    );
    // The diagram is the same however few dimensions you draw.
    assert.deepEqual(none.pairs, all.pairs);
  });

  test('the distance-matrix entry point agrees with the point-cloud one', () => {
    const { points, dim, n } = load('ellipse_2d.json');
    const matrix = new Array(n * n).fill(0);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < i; j++) {
        const d = distance(points, dim, i, j);
        matrix[i * n + j] = d;
        matrix[j * n + i] = d;
      }
    }

    const fromPoints = gudhi.computeRipsPersistenceRipserWithRepresentatives(
      points, dim, 1, 2.0, 2, [1]
    );
    const fromMatrix = gudhi.computeRipsPersistenceRipserWithRepresentativesFromDistanceMatrix(
      matrix, n, 1, 2.0, 2, [1]
    );

    assert.deepEqual(fromMatrix.pairs, fromPoints.pairs);
    assert.equal(fromMatrix.representatives.length, fromPoints.representatives.length);
    for (let i = 0; i < fromPoints.representatives.length; i++) {
      assert.deepEqual(fromMatrix.representatives[i], fromPoints.representatives[i], `rep ${i}`);
    }
  });

  test('the noisy circle\'s long H1 bar goes around the circle', () => {
    const { points, dim, n } = load('noisy_circle_2d.json');
    const result = gudhi.computeRipsPersistenceRipserWithRepresentatives(
      points, dim, 1, Number.POSITIVE_INFINITY, 2, [1]
    );

    const h1 = result.representatives.filter((rep) => rep.dimension === 1);
    assert.equal(h1.length, 1, 'the fixture is documented H1 = 1');

    const [loop] = h1;
    const adjacency = loopAdjacency(loop);
    for (const [vertex, neighbours] of adjacency) {
      assert.equal(neighbours.length, 2, `vertex ${vertex} is not on a simple loop`);
    }

    const centroid = centroidOf([...Array(n).keys()], points, dim);
    const winding = windingNumber(loop, points, dim, centroid[0], centroid[1]);
    assert.ok(winding !== null, 'the representative is not a single closed walk');
    assert.equal(
      Math.round(winding), Math.sign(winding) || 1,
      `winding number about the centroid is ${winding}, not +-1`
    );
    assert.ok(
      Math.abs(Math.abs(winding) - 1) < 1e-6,
      `winding number about the centroid is ${winding}, not +-1`
    );
  });

  test('the dogbone\'s significant H1 bars are loops around different holes', () => {
    const { points, dim } = load('dogbone_2d.json');
    const result = gudhi.computeRipsPersistenceRipserWithRepresentatives(
      points, dim, 1, Number.POSITIVE_INFINITY, 2, [1]
    );

    const h1 = result.representatives
      .filter((rep) => rep.dimension === 1)
      .sort((a, b) => (b.death - b.birth) - (a.death - a.birth));
    assert.ok(h1.length >= 2, 'fewer than two H1 bars');

    // The fixture is documented H1 = 2, and the diagram separates cleanly:
    // the two long bars are more than twice as persistent as anything else.
    const persistence = h1.map((rep) => rep.death - rep.birth);
    assert.ok(
      h1.length === 2 || persistence[1] > 2 * persistence[2],
      `no clean gap after the second bar: ${persistence.join(', ')}`
    );

    const significant = h1.slice(0, 2);
    for (const [index, loop] of significant.entries()) {
      const adjacency = loopAdjacency(loop);
      for (const [vertex, neighbours] of adjacency) {
        assert.equal(neighbours.length, 2, `bar ${index}: vertex ${vertex} is not on a simple loop`);
      }
      const own = centroidOf(loop.vertices, points, dim);
      const winding = windingNumber(loop, points, dim, own[0], own[1]);
      assert.ok(winding !== null, `bar ${index}: not a single closed walk`);
      assert.ok(
        Math.abs(Math.abs(winding) - 1) < 1e-6,
        `bar ${index}: winding number about its own centroid is ${winding}, not +-1`
      );
    }

    // Different holes: neither loop encircles the other's centre.
    const [first, second] = significant;
    const firstCentre = centroidOf(first.vertices, points, dim);
    const secondCentre = centroidOf(second.vertices, points, dim);
    const firstAboutSecond = windingNumber(first, points, dim, secondCentre[0], secondCentre[1]);
    const secondAboutFirst = windingNumber(second, points, dim, firstCentre[0], firstCentre[1]);
    assert.ok(
      Math.abs(firstAboutSecond) < 1e-6,
      `the two bars enclose the same hole: winding ${firstAboutSecond}`
    );
    assert.ok(
      Math.abs(secondAboutFirst) < 1e-6,
      `the two bars enclose the same hole: winding ${secondAboutFirst}`
    );
  });

  test('the sphere\'s H2 bar is a closed surface of triangles', () => {
    const { points, dim } = load('sphere_3d.json');
    const result = gudhi.computeRipsPersistenceRipserWithRepresentatives(
      points, dim, 2, Number.POSITIVE_INFINITY, 2, [2]
    );

    const h2 = result.representatives.filter((rep) => rep.dimension === 2);
    assert.equal(h2.length, 1, 'the fixture is documented H2 = 1');

    const [surface] = h2;
    assert.ok(surface.simplices.length > 0);
    for (const simplex of surface.simplices) {
      assert.equal(simplex.length, 3, 'H2 representatives are made of triangles');
    }
    // Closed: every edge is shared by an even number of the triangles.
    assert.ok(isZ2Cycle(surface.simplices), 'the surface has a boundary');
    let maxDiameter = 0;
    for (const simplex of surface.simplices) {
      const d = diameter(points, dim, simplex);
      assert.ok(d <= surface.birth + TOL, `triangle [${simplex}] is above the birth`);
      if (d > maxDiameter) maxDiameter = d;
    }
    assert.ok(Math.abs(maxDiameter - surface.birth) <= TOL, 'birth not attained');
  });

  test('coefficients follow the modulus, and the chain is a cycle over Z/p', () => {
    const { points, dim } = load('dogbone_2d.json');
    for (const modulus of [3, 5]) {
      const result = gudhi.computeRipsPersistenceRipserWithRepresentatives(
        points, dim, 1, Number.POSITIVE_INFINITY, modulus, [1]
      );
      for (const rep of result.representatives) {
        const boundary = new Map();
        for (let i = 0; i < rep.simplices.length; i++) {
          const [u, v] = rep.simplices[i];
          const c = rep.coefficients[i];
          assert.ok(c !== 0, `Z/${modulus}: zero coefficient in the chain`);
          assert.ok(
            c > -modulus / 2 && c <= modulus / 2,
            `Z/${modulus}: coefficient ${c} is not normalized`
          );
          boundary.set(v, (boundary.get(v) ?? 0) + c);
          boundary.set(u, (boundary.get(u) ?? 0) - c);
        }
        for (const [vertex, sum] of boundary) {
          assert.equal(
            ((sum % modulus) + modulus) % modulus, 0,
            `Z/${modulus}: boundary at vertex ${vertex} is ${sum}`
          );
        }
        // The birth is still attained and nothing overshoots it.
        let maxDiameter = 0;
        for (const simplex of rep.simplices) {
          const d = diameter(points, dim, simplex);
          assert.ok(d <= rep.birth + TOL, `Z/${modulus}: simplex above the birth`);
          if (d > maxDiameter) maxDiameter = d;
        }
        assert.ok(Math.abs(maxDiameter - rep.birth) <= TOL, `Z/${modulus}: birth not attained`);
      }
    }
  });

  test('validation rejects a bad dimension list', () => {
    const { points, dim } = load('noisy_circle_2d.json');
    assert.throws(
      () => gudhi.computeRipsPersistenceRipserWithRepresentatives(points, dim, 1, 1.0, 2, [-1]),
      /non-negative integers/
    );
    assert.throws(
      () => gudhi.computeRipsPersistenceRipserWithRepresentatives(points, dim, 1, 1.0, 2, [1.5]),
      /non-negative integers/
    );
    assert.throws(
      () => gudhi.computeRipsPersistenceRipserWithRepresentatives(points, dim, 1, 1.0, 2, 1),
      /array of integers/
    );
  });
});
