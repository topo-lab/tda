/**
 * Rips-type ellipsoid complex (arXiv:2408.11450) through the public API.
 *
 * The numerical correctness of the builder is pinned in
 * rust/tda-core/tests/ellipsoid_properties.rs and
 * ellipsoid_pair_recorded.rs. What this suite covers is the WASM
 * boundary: the flag-expansion contract, the filtration convention, the axes
 * marshalling, the renderer metadata (`ellipsoids`), and argument validation.
 *
 * Note on labelling: this is a FLAG complex, which is what the paper builds and
 * says it builds. It is not a nerve. The nerve over the same ellipsoids is
 * `ellipsoidalCechComplex` (test/ellipsoidal_cech.test.mjs).
 */

import { test } from 'node:test';
import assert from 'node:assert';
import * as tda from '@topolab/tda';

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

function distance(points, i, j) {
  const { coords, d } = points;
  let sum = 0;
  for (let c = 0; c < d; c++) {
    const diff = coords[i * d + c] - coords[j * d + c];
    sum += diff * diff;
  }
  return Math.sqrt(sum);
}

function key(vertices) {
  return [...vertices].sort((a, b) => a - b).join(',');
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

/** Distinct vertex ids of a complex (was flatComplexStats(c).vertices). */
const vertexCount = (complex) => new Set(complex.vertices).size;

test('ripsTypeEllipsoidComplex - builds a filtered complex on a noisy circle', () => {
  const rng = makeRng(0xC1C1E);
  const rows = [];
  const n = 30;
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    rows.push([Math.cos(t) + 0.04 * rng(), Math.sin(t) + 0.04 * rng()]);
  }

  const result = tda.ripsTypeEllipsoidComplex(tda.pointCloud(rows), { neighbors: 8, axes: 2, maxSimplexDim: 2 });
  const counts = dimensionCounts(result);

  assert.strictEqual(result.scale, 'twiceRadius');
  assert.strictEqual(vertexCount(result), n);
  assert.strictEqual(counts[0], n);
  assert.ok(counts[1] > 0, 'expected edges');
  assert.ok(counts[2] > 0, 'expected triangles');
  for (const s of tda.materialize(result)) {
    assert.ok(Number.isFinite(s.filtration));
    assert.ok(s.filtration >= 0);
  }
});

test('ripsTypeEllipsoidComplex - output is a flag complex with max-of-edges filtration', () => {
  // The defining property: a simplex is present exactly when all its edges are,
  // and its filtration is the largest of those edge values.
  const points = randomCloud(22, 2, 0xF1A6);
  const result = tda.materialize(
    tda.ripsTypeEllipsoidComplex(points, { neighbors: 7, axes: 2.5, maxSimplexDim: 3, maxFiltration: 1.4 }));

  const filtration = new Map();
  for (const s of result) filtration.set(key(s.vertices), s.filtration);

  let checkedEdges = 0;
  for (const s of result) {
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

test('ripsTypeEllipsoidComplex - isotropic limit reproduces the Rips filtration', () => {
  // Ratio 1 makes every ellipsoid a ball, so the complex must coincide with the
  // Rips complex, values included. This is the convention check on the emitted
  // filtration (twice the birth radius, also the edge length for ordinary Rips).
  for (const d of [2, 3]) {
    const points = randomCloud(18, d, 0x1507 + d);
    const ellipsoidComplex = tda.ripsTypeEllipsoidComplex(points, { neighbors: 6, axes: 1, maxSimplexDim: 2 });
    const ripsComplex = tda.ripsComplex(points, { maxEdgeLength: 1e9, maxSimplexDim: 2 });
    assert.strictEqual(ellipsoidComplex.scale, 'twiceRadius');
    assert.strictEqual(ripsComplex.scale, 'edgeLength');
    const ellipsoid = tda.materialize(ellipsoidComplex);
    const rips = tda.materialize(ripsComplex);

    const ripsFiltration = new Map();
    for (const s of rips) ripsFiltration.set(key(s.vertices), s.filtration);

    assert.strictEqual(ellipsoid.length, rips.length,
      `d ${d}: simplex counts differ`);
    for (const s of ellipsoid) {
      const want = ripsFiltration.get(key(s.vertices));
      assert.ok(want !== undefined, `d ${d}: ${s.vertices} missing from Rips`);
      assert.strictEqual(s.filtration, want,
        `d ${d}: ${s.vertices} got ${s.filtration}, Rips has ${want}`);
    }
  }
});

test('ripsTypeEllipsoidComplex - edges obey the Rips sandwich of Prop. 2.5', () => {
  // R_{eps/q} subset E_eps^q subset R_eps, i.e. dist <= filtration <= q * dist
  // in the emitted units.
  for (const q of [1.5, 3, 8]) {
    for (const d of [2, 3]) {
      const points = randomCloud(16, d, 0x5A4D + d);
      const result = tda.ripsTypeEllipsoidComplex(points, { neighbors: 6, axes: q, maxSimplexDim: 1 });
      let edges = 0;
      for (const s of tda.materialize(result)) {
        if (s.vertices.length !== 2) continue;
        const [i, j] = s.vertices;
        const dist = distance(points, i, j);
        assert.ok(s.filtration >= dist * (1 - 1e-9),
          `q=${q} d=${d}: filtration ${s.filtration} below dist ${dist}`);
        assert.ok(s.filtration <= q * dist * (1 + 1e-9),
          `q=${q} d=${d}: filtration ${s.filtration} above q*dist ${q * dist}`);
        edges++;
      }
      assert.ok(edges > 0);
    }
  }
});

test("ripsTypeEllipsoidComplex - 'pca' axes are accepted and differ from a fixed ratio", () => {
  const points = randomCloud(20, 3, 0xBEEF);
  const pca = tda.ripsTypeEllipsoidComplex(points, { neighbors: 8, axes: 'pca', maxSimplexDim: 1 });
  const fixed = tda.ripsTypeEllipsoidComplex(points, { neighbors: 8, axes: 2, maxSimplexDim: 1 });

  assert.ok(pca.filtrations.length > 0);
  const pcaEdges = tda.materialize(pca).filter((s) => s.vertices.length === 2);
  const fixedEdges = tda.materialize(fixed).filter((s) => s.vertices.length === 2);
  assert.strictEqual(pcaEdges.length, fixedEdges.length);

  const pcaByKey = new Map(pcaEdges.map((s) => [key(s.vertices), s.filtration]));
  let differing = 0;
  for (const s of fixedEdges) {
    if (Math.abs(pcaByKey.get(key(s.vertices)) - s.filtration) > 1e-9) differing++;
  }
  assert.ok(differing > 0, 'pca and fixed-ratio axes produced identical births');
});

test('ripsTypeEllipsoidComplex - maxFiltration caps the emitted values', () => {
  const points = randomCloud(24, 2, 0xCA9);
  const cap = 0.9;
  const capped = tda.materialize(
    tda.ripsTypeEllipsoidComplex(points, { neighbors: 7, axes: 2, maxSimplexDim: 2, maxFiltration: cap }));
  const full = tda.materialize(tda.ripsTypeEllipsoidComplex(points, { neighbors: 7, axes: 2, maxSimplexDim: 2 }));

  assert.ok(capped.length < full.length);
  for (const s of capped) {
    assert.ok(s.filtration <= cap + 1e-12, `filtration ${s.filtration} exceeds cap`);
  }

  // Every simplex of the full complex under the cap must survive, with the same
  // value: the pruning bound is a rigorous lower bound on the birth.
  const cappedKeys = new Set(capped.map((s) => key(s.vertices)));
  for (const s of full) {
    if (s.filtration <= cap) {
      assert.ok(cappedKeys.has(key(s.vertices)),
        `${s.vertices} at ${s.filtration} was pruned below the cap ${cap}`);
    }
  }
});

test('ripsTypeEllipsoidComplex - maxSimplexDim 0 yields vertices only', () => {
  const points = randomCloud(10, 2, 0xD100);
  const result = tda.materialize(tda.ripsTypeEllipsoidComplex(points, { neighbors: 5, axes: 2, maxSimplexDim: 0 }));
  assert.strictEqual(result.length, 10);
  for (const s of result) {
    assert.strictEqual(s.vertices.length, 1);
    assert.strictEqual(s.filtration, 0);
  }
});

test('ripsTypeEllipsoidComplex - duplicate points give a zero-filtration edge', () => {
  const points = { coords: Float64Array.of(0, 0, 0, 0, 1, 0, 0, 1, 1, 1), d: 2 };
  const result = tda.ripsTypeEllipsoidComplex(points, { neighbors: 3, axes: 2, maxSimplexDim: 1 });
  const edge = tda.materialize(result).find((s) => key(s.vertices) === '0,1');
  assert.ok(edge !== undefined);
  assert.strictEqual(edge.filtration, 0);
});

test('ripsTypeEllipsoidComplex - is deterministic across repeated calls', () => {
  const points = randomCloud(18, 3, 0xDE7);
  const a = tda.materialize(tda.ripsTypeEllipsoidComplex(points, { neighbors: 7, axes: 2, maxSimplexDim: 2 }));
  const b = tda.materialize(tda.ripsTypeEllipsoidComplex(points, { neighbors: 7, axes: 2, maxSimplexDim: 2 }));
  assert.strictEqual(a.length, b.length);
  for (let i = 0; i < a.length; i++) {
    assert.deepStrictEqual(a[i].vertices, b[i].vertices);
    assert.strictEqual(a[i].filtration, b[i].filtration);
  }
});

test('ellipsoids - returns an orthonormal frame and normalized profile', () => {
  for (const d of [2, 3]) {
    const points = randomCloud(14, d, 0x6E0 + d);
    const geometry = tda.ellipsoids(points, { neighbors: 6, axes: 3 });
    assert.strictEqual(geometry.length, 14);

    for (let i = 0; i < geometry.length; i++) {
      const { center, frame, semiAxes } = geometry[i];
      assert.strictEqual(center.length, d);
      for (let c = 0; c < d; c++) {
        assert.strictEqual(center[c], points.coords[i * d + c],
          'centre must be the input point, not the neighbourhood mean');
      }

      assert.strictEqual(frame.length, d);
      for (let a = 0; a < d; a++) {
        assert.strictEqual(frame[a].length, d);
        for (let b = 0; b < d; b++) {
          let dot = 0;
          for (let c = 0; c < d; c++) dot += frame[a][c] * frame[b][c];
          assert.ok(Math.abs(dot - (a === b ? 1 : 0)) < 1e-12,
            `frame is not orthonormal: row ${a} . row ${b} = ${dot}`);
        }
      }

      assert.strictEqual(semiAxes.length, d);
      assert.strictEqual(semiAxes[0], 1, 'profile must be normalized to 1');
      for (let a = 1; a < d; a++) {
        assert.ok(semiAxes[a] <= semiAxes[a - 1], 'profile must be descending');
        assert.ok(semiAxes[a] > 0);
      }
      assert.ok(Math.abs(semiAxes[d - 1] - 1 / 3) < 1e-12,
        `normal semi-axis should be 1/q, got ${semiAxes[d - 1]}`);
    }
  }
});

test('ellipsoids - tangent axis follows a curve', () => {
  // On a circle the dominant local direction is the tangent, so the leading
  // frame row must be close to perpendicular to the radius.
  const n = 40;
  const rows = [];
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    rows.push([Math.cos(t), Math.sin(t)]);
  }
  const geometry = tda.ellipsoids(tda.pointCloud(rows), { neighbors: 7, axes: 2 });
  for (let i = 0; i < n; i++) {
    const [x, y] = geometry[i].center;
    const [tx, ty] = geometry[i].frame[0];
    const radial = Math.abs(x * tx + y * ty);  // both are unit length here
    assert.ok(radial < 0.05,
      `tangent axis at point ${i} is not perpendicular to the radius (|dot| = ${radial})`);
  }
});

test('ellipsoids - matches the complex it is drawn alongside', () => {
  // The isotropic case ties the two together exactly: with unit balls the edge
  // filtration is the centre distance, and the geometry must report unit axes.
  const points = randomCloud(12, 2, 0x60E);
  const geometry = tda.ellipsoids(points, { neighbors: 5, axes: 1 });
  for (const g of geometry) {
    assert.deepStrictEqual(g.semiAxes, [1, 1]);
  }
  const complex = tda.ripsTypeEllipsoidComplex(points, { neighbors: 5, axes: 1, maxSimplexDim: 1 });
  for (const s of tda.materialize(complex)) {
    if (s.vertices.length !== 2) continue;
    const [i, j] = s.vertices;
    assert.strictEqual(s.filtration, distance(points, i, j));
  }
});

test('ellipsoid functions reject invalid arguments', () => {
  const points = randomCloud(8, 2, 0xBAD);
  const range = (message) => ({ name: 'RangeError', message });

  // Ambient dimension is 2 or 3 only; higher is explicitly out of scope.
  assert.throws(() => tda.ripsTypeEllipsoidComplex({ coords: points.coords, d: 4 }, { neighbors: 5, axes: 2 }),
    range(/^points\.d must be 2 or 3, got 4$/));
  assert.throws(() => tda.ripsTypeEllipsoidComplex({ coords: points.coords, d: 1 }, { neighbors: 5, axes: 2 }),
    range(/^points\.d must be 2 or 3, got 1$/));
  assert.throws(() => tda.ellipsoids({ coords: points.coords, d: 4 }, { neighbors: 5, axes: 2 }),
    range(/^points\.d must be 2 or 3, got 4$/));

  // Ragged coordinate array; plain arrays are not a point cloud.
  assert.throws(() => tda.ripsTypeEllipsoidComplex({ coords: Float64Array.of(0, 1, 2), d: 2 }, { neighbors: 5, axes: 2 }),
    range(/^points\.coords must hold a positive whole number of points of 2 coordinates, got length 3$/));
  assert.throws(() => tda.ripsTypeEllipsoidComplex({ coords: [0, 0, 1, 1], d: 2 }, { neighbors: 5, axes: 2 }),
    { name: 'TypeError', message: /^points\.coords must be a Float64Array, got an array; pointCloud\(rows\)/ });

  // Too few points.
  assert.throws(() => tda.ripsTypeEllipsoidComplex({ coords: Float64Array.of(0, 1), d: 2 }, { neighbors: 5, axes: 2 }),
    range(/^points must hold at least 2 points, got 1$/));

  // Neighbourhood size.
  assert.throws(() => tda.ripsTypeEllipsoidComplex(points, { neighbors: 1, axes: 2 }),
    range(/^neighbors must be an integer from 2 to 2147483647, got 1$/));
  assert.throws(() => tda.ripsTypeEllipsoidComplex(points, { neighbors: 5.5, axes: 2 }),
    range(/^neighbors must be an integer from 2 to 2147483647, got 5\.5$/));

  // Axes: a ratio below 1 is meaningless (the long axis is normalized to 1).
  assert.throws(() => tda.ripsTypeEllipsoidComplex(points, { neighbors: 5, axes: 0.5 }),
    range(/^axes must be a finite ratio >= 1 or 'pca', got 0\.5$/));
  assert.throws(() => tda.ripsTypeEllipsoidComplex(points, { neighbors: 5, axes: 'ratio' }),
    { name: 'TypeError', message: /^axes must be a number or 'pca', got string ratio$/ });
  assert.throws(() => tda.ripsTypeEllipsoidComplex(points, { neighbors: 5, axes: Infinity }),
    range(/^axes must be a finite ratio >= 1 or 'pca', got Infinity$/));

  // Simplex dimension and cutoff.
  assert.throws(() => tda.ripsTypeEllipsoidComplex(points, { neighbors: 5, axes: 2, maxSimplexDim: -1 }),
    range(/^maxSimplexDim must be an integer from 0 to 2147483647, got -1$/));
  assert.throws(() => tda.ripsTypeEllipsoidComplex(points, { neighbors: 5, axes: 2, maxFiltration: 0 }),
    range(/^maxFiltration must be positive, got 0$/));
  assert.throws(() => tda.ripsTypeEllipsoidComplex(points, { neighbors: 5, axes: 2, maxFiltration: -3 }),
    range(/^maxFiltration must be positive, got -3$/));
});

test('ellipsoid functions require the module to be loaded', async () => {
  const points = { coords: Float64Array.of(0, 0, 1, 1), d: 2 };
  const notLoaded = { name: 'Error', message: '@topolab/tda is not loaded: await load() first' };
  tda.unload();
  try {
    assert.throws(() => tda.ripsTypeEllipsoidComplex(points, { neighbors: 2, axes: 2, maxSimplexDim: 1 }), notLoaded);
    assert.throws(() => tda.ellipsoids(points, { neighbors: 2, axes: 2 }), notLoaded);
  } finally {
    await tda.load();
  }
  assert.ok(tda.ripsTypeEllipsoidComplex(points, { neighbors: 2, axes: 2, maxSimplexDim: 1 }).filtrations.length > 0);
});

test('ripsTypeEllipsoidComplex - feeds persistence', () => {
  // End-to-end: a noisy circle should show one long-lived H1 class, which is the
  // whole point of the construction (the paper's Fig. 1 argument).
  const rng = makeRng(0x5EED);
  const n = 60;
  const rows = [];
  for (let i = 0; i < n; i++) {
    const t = (2 * Math.PI * i) / n;
    rows.push([Math.cos(t) + 0.08 * rng(), Math.sin(t) + 0.08 * rng()]);
  }
  const points = tda.pointCloud(rows);
  const options = { neighbors: 10, axes: 3, maxSimplexDim: 2 };
  const complex = tda.ripsTypeEllipsoidComplex(points, options);
  const diagram = tda.persistence(complex, { coeff: 2 });
  assert.strictEqual(diagram.scale, 'twiceRadius');
  const withComplex = tda.ripsTypeEllipsoidPersistence(points, { ...options, complex: true });
  assert.strictEqual(withComplex.scale, 'twiceRadius');
  assert.strictEqual(withComplex.complex.scale, 'twiceRadius');
  // The one-call form reduces the same complex: the same diagram, pair for pair.
  assert.deepStrictEqual(tda.ripsTypeEllipsoidPersistence(points, { ...options, coeff: 2 }), diagram);

  const h1 = diagram.pairs[1];
  const loops = [];
  for (let i = 0; i < h1.length; i += 2) loops.push(Number.isFinite(h1[i + 1]) ? h1[i + 1] - h1[i] : Infinity);
  loops.sort((a, b) => b - a);
  assert.ok(loops.length > 0, 'expected at least one H1 class');
  assert.ok(loops[0] > 0.5, `dominant H1 lifetime too short: ${loops[0]}`);
});
