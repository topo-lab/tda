/**
 * Rips-type ellipsoid complex (arXiv:2408.11450) through the public wrapper.
 *
 * The numerical correctness of the builder is pinned in test/native/
 * (test_ellipsoid.cpp, 29 tests, three oracles). What this suite covers is the
 * WASM boundary: the flag-expansion contract, the filtration convention, the
 * axes-mode marshalling, the renderer metadata, and argument validation.
 *
 * Note on labelling: this is a FLAG complex, which is what the paper builds and
 * says it builds. It is not a nerve. The Čech-like nerve variant is a separate
 * construction that does not exist in this package.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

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

function distance(points, dim, i, j) {
  let sum = 0;
  for (let d = 0; d < dim; d++) {
    const diff = points[i * dim + d] - points[j * dim + d];
    sum += diff * diff;
  }
  return Math.sqrt(sum);
}

function key(vertices) {
  return [...vertices].sort((a, b) => a - b).join(',');
}

let shared;
async function instance() {
  if (!shared) {
    shared = new GudhiPersistentCohomology();
    await shared.initialize();
  }
  return shared;
}

test('computeEllipsoidRipsComplex - builds a filtered complex on a noisy circle', async () => {
  const gudhi = await instance();
  const rng = makeRng(0xC1C1E);
  const points = [];
  const n = 30;
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    points.push(Math.cos(t) + 0.04 * rng(), Math.sin(t) + 0.04 * rng());
  }

  const result = gudhi.computeEllipsoidRipsComplex(points, 2, 8, 2, 2);

  assert.strictEqual(result.vertices, n);
  assert.strictEqual(result.dimensionCounts[0], n);
  assert.ok(result.dimensionCounts[1] > 0, 'expected edges');
  assert.ok(result.dimensionCounts[2] > 0, 'expected triangles');
  for (const s of result.simplices) {
    assert.ok(Number.isFinite(s.filtration));
    assert.ok(s.filtration >= 0);
  }
});

test('computeEllipsoidRipsComplex - output is a flag complex with max-of-edges filtration', async () => {
  // The defining property: a simplex is present exactly when all its edges are,
  // and its filtration is the largest of those edge values.
  const gudhi = await instance();
  const points = randomCloud(22, 2, 0xF1A6);
  const result = gudhi.computeEllipsoidRipsComplex(points, 2, 7, 2.5, 3, 1.4);

  const filtration = new Map();
  for (const s of result.simplices) filtration.set(key(s.vertices), s.filtration);

  let checkedEdges = 0;
  for (const s of result.simplices) {
    const vertices = [...s.vertices].sort((a, b) => a - b);
    if (vertices.length < 3) continue;
    let maxEdge = 0;
    for (let a = 0; a < vertices.length; a++) {
      for (let b = a + 1; b < vertices.length; b++) {
        const edge = filtration.get(key([vertices[a], vertices[b]]));
        assert.ok(edge !== undefined,
          `flag property violated: ${vertices} present but edge ${vertices[a]}-${vertices[b]} missing`);
        maxEdge = Math.max(maxEdge, edge);
        checkedEdges++;
      }
    }
    assert.ok(Math.abs(s.filtration - maxEdge) <= 1e-12 * (1 + maxEdge),
      `filtration ${s.filtration} is not the max edge value ${maxEdge}`);
  }
  assert.ok(checkedEdges > 0, 'expected higher simplices to check');
});

test('computeEllipsoidRipsComplex - isotropic limit reproduces the Rips filtration', async () => {
  // Ratio 1 makes every ellipsoid a ball, so the complex must coincide with the
  // Rips complex, values included. This is the convention check on the emitted
  // filtration (twice the birth radius, i.e. the Rips-comparable scale).
  const gudhi = await instance();
  for (const dim of [2, 3]) {
    const points = randomCloud(18, dim, 0x1507 + dim);
    const ellipsoid = gudhi.computeEllipsoidRipsComplex(points, dim, 6, 1, 2);
    const rips = gudhi.computeRipsComplex(points, dim, 1e9, 2);

    const ripsFiltration = new Map();
    for (const s of rips.simplices) ripsFiltration.set(key(s.vertices), s.filtration);

    assert.strictEqual(ellipsoid.simplices.length, rips.simplices.length,
      `dim ${dim}: simplex counts differ`);
    for (const s of ellipsoid.simplices) {
      const want = ripsFiltration.get(key(s.vertices));
      assert.ok(want !== undefined, `dim ${dim}: ${s.vertices} missing from Rips`);
      assert.strictEqual(s.filtration, want,
        `dim ${dim}: ${s.vertices} got ${s.filtration}, Rips has ${want}`);
    }
  }
});

test('computeEllipsoidRipsComplex - edges obey the Rips sandwich of Prop. 2.5', async () => {
  // R_{eps/q} subset E_eps^q subset R_eps, i.e. dist <= filtration <= q * dist
  // in the emitted units.
  const gudhi = await instance();
  for (const q of [1.5, 3, 8]) {
    for (const dim of [2, 3]) {
      const points = randomCloud(16, dim, 0x5A4D + dim);
      const result = gudhi.computeEllipsoidRipsComplex(points, dim, 6, q, 1);
      let edges = 0;
      for (const s of result.simplices) {
        if (s.vertices.length !== 2) continue;
        const [i, j] = s.vertices;
        const dist = distance(points, dim, i, j);
        assert.ok(s.filtration >= dist * (1 - 1e-9),
          `q=${q} dim=${dim}: filtration ${s.filtration} below dist ${dist}`);
        assert.ok(s.filtration <= q * dist * (1 + 1e-9),
          `q=${q} dim=${dim}: filtration ${s.filtration} above q*dist ${q * dist}`);
        edges++;
      }
      assert.ok(edges > 0);
    }
  }
});

test("computeEllipsoidRipsComplex - 'pca' axes mode is accepted and differs from a fixed ratio", async () => {
  const gudhi = await instance();
  const points = randomCloud(20, 3, 0xBEEF);
  const pca = gudhi.computeEllipsoidRipsComplex(points, 3, 8, 'pca', 1);
  const fixed = gudhi.computeEllipsoidRipsComplex(points, 3, 8, 2, 1);

  assert.ok(pca.simplices.length > 0);
  const pcaEdges = pca.simplices.filter((s) => s.vertices.length === 2);
  const fixedEdges = fixed.simplices.filter((s) => s.vertices.length === 2);
  assert.strictEqual(pcaEdges.length, fixedEdges.length);

  const pcaByKey = new Map(pcaEdges.map((s) => [key(s.vertices), s.filtration]));
  let differing = 0;
  for (const s of fixedEdges) {
    if (Math.abs(pcaByKey.get(key(s.vertices)) - s.filtration) > 1e-9) differing++;
  }
  assert.ok(differing > 0, 'pca and fixed-ratio axes produced identical births');
});

test('computeEllipsoidRipsComplex - maxFiltration caps the emitted values', async () => {
  const gudhi = await instance();
  const points = randomCloud(24, 2, 0xCA9);
  const cap = 0.9;
  const capped = gudhi.computeEllipsoidRipsComplex(points, 2, 7, 2, 2, cap);
  const full = gudhi.computeEllipsoidRipsComplex(points, 2, 7, 2, 2);

  assert.ok(capped.simplices.length < full.simplices.length);
  for (const s of capped.simplices) {
    assert.ok(s.filtration <= cap + 1e-12, `filtration ${s.filtration} exceeds cap`);
  }

  // Every simplex of the full complex under the cap must survive, with the same
  // value: the pruning bound is a rigorous lower bound on the birth.
  const cappedKeys = new Set(capped.simplices.map((s) => key(s.vertices)));
  for (const s of full.simplices) {
    if (s.filtration <= cap) {
      assert.ok(cappedKeys.has(key(s.vertices)),
        `${s.vertices} at ${s.filtration} was pruned below the cap ${cap}`);
    }
  }
});

test('computeEllipsoidRipsComplex - maxSimplexDimension 0 yields vertices only', async () => {
  const gudhi = await instance();
  const points = randomCloud(10, 2, 0xD100);
  const result = gudhi.computeEllipsoidRipsComplex(points, 2, 5, 2, 0);
  assert.strictEqual(result.simplices.length, 10);
  for (const s of result.simplices) {
    assert.strictEqual(s.vertices.length, 1);
    assert.strictEqual(s.filtration, 0);
  }
});

test('computeEllipsoidRipsComplex - duplicate points give a zero-filtration edge', async () => {
  const gudhi = await instance();
  const points = [0, 0, 0, 0, 1, 0, 0, 1, 1, 1];
  const result = gudhi.computeEllipsoidRipsComplex(points, 2, 3, 2, 1);
  const edge = result.simplices.find((s) => key(s.vertices) === '0,1');
  assert.ok(edge !== undefined);
  assert.strictEqual(edge.filtration, 0);
});

test('computeEllipsoidRipsComplex - is deterministic across repeated calls', async () => {
  const gudhi = await instance();
  const points = randomCloud(18, 3, 0xDE7);
  const a = gudhi.computeEllipsoidRipsComplex(points, 3, 7, 2, 2);
  const b = gudhi.computeEllipsoidRipsComplex(points, 3, 7, 2, 2);
  assert.strictEqual(a.simplices.length, b.simplices.length);
  for (let i = 0; i < a.simplices.length; i++) {
    assert.deepStrictEqual(a.simplices[i].vertices, b.simplices[i].vertices);
    assert.strictEqual(a.simplices[i].filtration, b.simplices[i].filtration);
  }
});

test('computeEllipsoidGeometry - returns an orthonormal frame and normalized profile', async () => {
  const gudhi = await instance();
  for (const dim of [2, 3]) {
    const points = randomCloud(14, dim, 0x6E0 + dim);
    const geometry = gudhi.computeEllipsoidGeometry(points, dim, 6, 3);
    assert.strictEqual(geometry.length, 14);

    for (let i = 0; i < geometry.length; i++) {
      const { center, frame, semiAxes } = geometry[i];
      assert.strictEqual(center.length, dim);
      for (let d = 0; d < dim; d++) {
        assert.strictEqual(center[d], points[i * dim + d],
          'centre must be the input point, not the neighbourhood mean');
      }

      assert.strictEqual(frame.length, dim);
      for (let a = 0; a < dim; a++) {
        assert.strictEqual(frame[a].length, dim);
        for (let b = 0; b < dim; b++) {
          let dot = 0;
          for (let d = 0; d < dim; d++) dot += frame[a][d] * frame[b][d];
          assert.ok(Math.abs(dot - (a === b ? 1 : 0)) < 1e-12,
            `frame is not orthonormal: row ${a} . row ${b} = ${dot}`);
        }
      }

      assert.strictEqual(semiAxes.length, dim);
      assert.strictEqual(semiAxes[0], 1, 'profile must be normalized to 1');
      for (let a = 1; a < dim; a++) {
        assert.ok(semiAxes[a] <= semiAxes[a - 1], 'profile must be descending');
        assert.ok(semiAxes[a] > 0);
      }
      assert.ok(Math.abs(semiAxes[dim - 1] - 1 / 3) < 1e-12,
        `normal semi-axis should be 1/q, got ${semiAxes[dim - 1]}`);
    }
  }
});

test('computeEllipsoidGeometry - tangent axis follows a curve', async () => {
  // On a circle the dominant local direction is the tangent, so the leading
  // frame row must be close to perpendicular to the radius.
  const gudhi = await instance();
  const n = 40;
  const points = [];
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    points.push(Math.cos(t), Math.sin(t));
  }
  const geometry = gudhi.computeEllipsoidGeometry(points, 2, 7, 2);
  for (let i = 0; i < n; i++) {
    const [x, y] = geometry[i].center;
    const [tx, ty] = geometry[i].frame[0];
    const radial = Math.abs(x * tx + y * ty);  // both are unit length here
    assert.ok(radial < 0.05,
      `tangent axis at point ${i} is not perpendicular to the radius (|dot| = ${radial})`);
  }
});

test('computeEllipsoidGeometry - matches the complex it is drawn alongside', async () => {
  // The isotropic case ties the two together exactly: with unit balls the edge
  // filtration is the centre distance, and the geometry must report unit axes.
  const gudhi = await instance();
  const points = randomCloud(12, 2, 0x60E);
  const geometry = gudhi.computeEllipsoidGeometry(points, 2, 5, 1);
  for (const g of geometry) {
    assert.deepStrictEqual(g.semiAxes, [1, 1]);
  }
  const complex = gudhi.computeEllipsoidRipsComplex(points, 2, 5, 1, 1);
  for (const s of complex.simplices) {
    if (s.vertices.length !== 2) continue;
    const [i, j] = s.vertices;
    assert.strictEqual(s.filtration, distance(points, 2, i, j));
  }
});

test('ellipsoid entry points reject invalid arguments', async () => {
  const gudhi = await instance();
  const points = randomCloud(8, 2, 0xBAD);

  // Ambient dimension is 2 or 3 only; higher is explicitly out of scope.
  assert.throws(() => gudhi.computeEllipsoidRipsComplex(points, 4, 5, 2, 2),
    /dimension 2 and 3 only/);
  assert.throws(() => gudhi.computeEllipsoidRipsComplex(points, 1, 5, 2, 2),
    /dimension 2 and 3 only/);
  assert.throws(() => gudhi.computeEllipsoidGeometry(points, 4, 5, 2),
    /dimension 2 and 3 only/);

  // Ragged coordinate array.
  assert.throws(() => gudhi.computeEllipsoidRipsComplex([0, 1, 2], 2, 5, 2, 2),
    /multiple of dimension/);

  // Too few points.
  assert.throws(() => gudhi.computeEllipsoidRipsComplex([0, 1], 2, 5, 2, 2),
    /at least 2 points/);

  // Neighbourhood size.
  assert.throws(() => gudhi.computeEllipsoidRipsComplex(points, 2, 1, 2, 2),
    /integer >= 2/);
  assert.throws(() => gudhi.computeEllipsoidRipsComplex(points, 2, 5.5, 2, 2),
    /integer >= 2/);

  // Axes mode: a ratio below 1 is meaningless (the long axis is normalized to 1).
  assert.throws(() => gudhi.computeEllipsoidRipsComplex(points, 2, 5, 0.5, 2),
    /ratio >= 1 or 'pca'/);
  assert.throws(() => gudhi.computeEllipsoidRipsComplex(points, 2, 5, 'ratio', 2),
    /ratio >= 1 or 'pca'/);
  assert.throws(() => gudhi.computeEllipsoidRipsComplex(points, 2, 5, Infinity, 2),
    /ratio >= 1 or 'pca'/);

  // Simplex dimension and cutoff.
  assert.throws(() => gudhi.computeEllipsoidRipsComplex(points, 2, 5, 2, -1),
    /non-negative/);
  assert.throws(() => gudhi.computeEllipsoidRipsComplex(points, 2, 5, 2, 2, 0),
    /must be positive/);
  assert.throws(() => gudhi.computeEllipsoidRipsComplex(points, 2, 5, 2, 2, -3),
    /must be positive/);
});

test('ellipsoid entry points require initialization', async () => {
  const fresh = new GudhiPersistentCohomology();
  assert.throws(() => fresh.computeEllipsoidRipsComplex([0, 0, 1, 1], 2, 2, 2, 1),
    /not initialized/);
  assert.throws(() => fresh.computeEllipsoidGeometry([0, 0, 1, 1], 2, 2, 2),
    /not initialized/);
});

test('computeEllipsoidRipsComplex - feeds persistence', async () => {
  // End-to-end: a noisy circle should show one long-lived H1 class, which is the
  // whole point of the construction (the paper's Fig. 1 argument).
  const gudhi = await instance();
  const rng = makeRng(0x5EED);
  const n = 60;
  const points = [];
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    points.push(Math.cos(t) + 0.08 * rng(), Math.sin(t) + 0.08 * rng());
  }
  const complex = gudhi.computeEllipsoidRipsComplex(points, 2, 10, 3, 2);
  const persistence = gudhi.computePersistence(complex.simplices, 2);
  const loops = persistence.pairs
    .filter((p) => p.dimension === 1)
    .map((p) => (Number.isFinite(p.death) ? p.death - p.birth : Infinity))
    .sort((a, b) => b - a);
  assert.ok(loops.length > 0, 'expected at least one H1 class');
  assert.ok(loops[0] > 0.5, `dominant H1 lifetime too short: ${loops[0]}`);
});
