/**
 * The Rust persistence core (rust/tda-core, linked into the Emscripten
 * module through rust/tda-core-c) behind the class methods
 * computeRipsPersistence(+FromDistanceMatrix), computeCubicalPersistence (2D
 * and 3D), computeCubicalPersistence2D and computeCubicalPersistenceFromVertices2D,
 * for EXACT equality of diagrams: same multiset of (dimension, birth,
 * death), compared with === on the doubles, no tolerance.
 *
 *   - Rips vs the explicit-complex path in the same build: computeRipsComplex
 *     (the Rust core's flag builder; its simplices and value bits are pinned
 *     to GUDHI's Rips_complex by test/flat_api.test.mjs) + computePersistence
 *     (the twist reducer), dimensions 0..maxDim with maxSimplexDimension =
 *     maxDim + 1. Above maxDim the complex reports classes that cannot die
 *     for want of higher simplices; those are not compared. (Before the flat
 *     API this compared against GUDHI's own Rips_complex and simplex tree in
 *     the same build; the GUDHI side is now the oracle file of
 *     test/flat_api.test.mjs and the Python fixtures below.)
 *   - Rips vs the representative path (computeRipsPersistenceWithRepresentatives:
 *     the same engine on the uncollapsed filtration, where
 *     computeRipsPersistence collapses edges at maxDim >= 2): the same
 *     diagram. Until 2026-10-05 this side was the vendored Ripser.
 *   - GUDHI 3.12 / ripser.py 0.6.15 / CubicalRipser 0.0.34 (tcripser for the
 *     T-construction, cripser for V) fixtures from
 *     scripts/generate_rust_core_fixtures.py; ripser.py stores float32, so it
 *     is compared after Math.fround.
 *   - The engine's former GUDHI cubical paths and C++ union-find are pinned
 *     by test/engine_routing.test.mjs (recorded before they were removed).
 */
import { after, before, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

const __dirname = dirname(fileURLToPath(import.meta.url));
const DATASETS = join(__dirname, 'fixtures', 'datasets');
const ORACLES = JSON.parse(readFileSync(join(__dirname, 'fixtures', 'rust_core', 'oracles.json'), 'utf8'));

const unflat = (flat) => {
  const out = [];
  for (let i = 0; i < flat.length; i += 3) out.push([flat[i], flat[i + 1], flat[i + 2]]);
  return out;
};
const fromPairs = (pairs) => pairs.map((p) => [p.dimension, p.birth, p.death]);
// Every persistence method returns a Float64Array [dimension, birth, death] * m.
const canon = (pairs) =>
  pairs.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1] || (a[2] === b[2] ? 0 : a[2] < b[2] ? -1 : 1));

function assertSameDiagram(got, want, label) {
  const g = canon(got);
  const w = canon(want);
  assert.equal(g.length, w.length, `${label}: ${g.length} pairs vs ${w.length}`);
  for (let i = 0; i < g.length; i++) {
    const [a, b] = [g[i], w[i]];
    assert.ok(
      a[0] === b[0] && a[1] === b[1] && a[2] === b[2],
      `${label}: pair ${i} differs: got [${a}] want [${b}]`
    );
  }
}

/** float32 view of a double diagram, as ripser.py stores it. */
const toFloat32Diagram = (pairs) =>
  pairs
    .map(([d, b, e]) => [d, Math.fround(b), Number.isFinite(e) ? Math.fround(e) : e])
    .filter(([, b, e]) => e > b);

function lcg(seed) {
  let s = seed >>> 0;
  return () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s / 4294967296;
  };
}

const loadCloud = (file, subsample) => {
  const raw = JSON.parse(readFileSync(join(DATASETS, file), 'utf8'));
  const dim = raw.dimension ?? 2;
  let pts = raw.points;
  if (subsample) {
    const n = pts.length / dim;
    const out = [];
    for (let i = 0; i < subsample; i++) {
      const j = Math.floor((i * n) / subsample);
      for (let k = 0; k < dim; k++) out.push(pts[j * dim + k]);
    }
    pts = out;
  }
  return { pts, dim };
};

const CLOUDS = [
  { file: 'noisy_circle_2d.json', maxDim: 1, thresholds: [0.6, 1.0, 1.6, Infinity] },
  { file: 'ellipse_2d.json', maxDim: 1, thresholds: [1.0, 2.0, Infinity] },
  { file: 'dogbone_2d.json', maxDim: 1, thresholds: [0.5, 0.9] },
  { file: 'sphere_3d.json', maxDim: 1, thresholds: [0.4, 0.7] },
  // The sphere's void: essential at 0.5, born and filled by 1.0.
  { file: 'sphere_3d.json', maxDim: 2, thresholds: [0.5, 0.7, 1.0] },
  { file: 'sphere_3d.json', maxDim: 2, thresholds: [0.6, 0.8], subsample: 100 },
  { file: 'dense_ring_sparse_ring_3d.json', maxDim: 1, thresholds: [0.3, 0.6] }
];

describe('Rust core Rips against GUDHI and the uncollapsed representative path in the same build (exact)', () => {
  let g;
  before(async () => {
    g = new GudhiPersistentCohomology();
    await g.initialize();
  });
  after(() => g.dispose());

  const gudhiRips = (pts, dim, threshold, maxDim, p) =>
    unflat(g.computePersistence(g.computeRipsComplex(pts, dim, threshold, maxDim + 1), p))
      .filter((q) => q[0] <= maxDim);
  const rustRips = (pts, dim, threshold, maxDim, p) => unflat(g.computeRipsPersistence(pts, dim, maxDim, threshold, p));

  for (const c of CLOUDS) {
    for (const threshold of c.thresholds) {
      test(`Rips ${c.file}${c.subsample ? ` (${c.subsample} pts)` : ''} maxDim=${c.maxDim} t=${threshold}`, () => {
        const { pts, dim } = loadCloud(c.file, c.subsample);
        const want = gudhiRips(pts, dim, threshold, c.maxDim, 2);
        assert.ok(want.some((q) => q[0] === c.maxDim), 'case should have top-dimension pairs');
        assertSameDiagram(rustRips(Float64Array.from(pts), dim, threshold, c.maxDim, 2), want, `${c.file} t=${threshold}`);
        const reps = g.computeRipsPersistenceWithRepresentatives(pts, dim, c.maxDim, threshold, 2, { dimensions: [] });
        assertSameDiagram(fromPairs(materialize(reps.pairs)), want, `${c.file} t=${threshold} vs the representative path`);
      });
    }
  }

  test('Rips on random clouds with ties, duplicates and Z/3, Z/5, Z/257', () => {
    const rnd = lcg(7);
    for (let trial = 0; trial < 24; trial++) {
      const n = 8 + Math.floor(rnd() * 22);
      const dim = 1 + (trial % 3);
      const lattice = trial % 2 === 0;
      const pts = Array.from({ length: n * dim }, () => (lattice ? Math.floor(rnd() * 4) : rnd()));
      const maxDim = trial % 4 === 0 ? 2 : 1;
      const p = [2, 3, 5, 257][trial % 4];
      const threshold = trial % 3 === 0 ? Infinity : (lattice ? 2.5 : 0.7);
      const want = gudhiRips(pts, dim, threshold, maxDim, p);
      assertSameDiagram(rustRips(pts, dim, threshold, maxDim, p), want, `trial ${trial} n=${n} dim=${dim} p=${p}`);
    }
  });

  test('Rips from a distance matrix vs the GUDHI distance-matrix path', () => {
    const rnd = lcg(11);
    let high = 0;
    for (let trial = 0; trial < 30; trial++) {
      const n = 6 + Math.floor(rnd() * 12);
      const D = new Float64Array(n * n);
      for (let i = 0; i < n; i++) {
        for (let j = 0; j < i; j++) {
          // Not necessarily metric; every other trial has heavy ties.
          const v = trial % 2 ? Math.floor(rnd() * 20) / 4 : rnd() * 5;
          D[i * n + j] = v;
          D[j * n + i] = v;
        }
      }
      const maxDim = n <= 11 ? 3 : trial % 3 === 0 ? 2 : 1;
      const threshold = trial % 2 === 0 ? Infinity : 3;
      const complex = g.computeRipsComplexFromDistanceMatrix(Array.from(D), n, threshold, maxDim + 1);
      const want = unflat(g.computePersistence(complex, 2)).filter((q) => q[0] <= maxDim);
      const got = unflat(g.computeRipsPersistenceFromDistanceMatrix(D, n, maxDim, threshold));
      assertSameDiagram(got, want, `matrix trial ${trial}`);
      high += got.filter((q) => q[0] >= 2).length;
    }
    assert.ok(high > 10, `random matrices should exercise H2/H3 (got ${high} pairs)`);
  });
});

describe('Rust core vs Python oracles (committed fixtures)', () => {
  let g;
  before(async () => {
    g = new GudhiPersistentCohomology();
    await g.initialize();
  });
  after(() => g.dispose());

  test('fixture metadata names the oracle versions', () => {
    assert.equal(ORACLES.meta.gudhi, '3.12.0');
    assert.equal(ORACLES.meta.ripser, '0.6.15');
    assert.ok(ORACLES.cases.length >= 10);
  });

  const toTriples = (list) => list.map(([d, b, e]) => [d, b, e === null ? Infinity : e]);

  for (const c of ORACLES.cases) {
    test(c.name, () => {
      if (c.kind === 'rips') {
        const threshold = c.threshold === null ? Infinity : c.threshold;
        const got = c.points
          ? unflat(g.computeRipsPersistence(c.points, c.dimension, c.maxDim, threshold, c.modulus))
          : unflat(g.computeRipsPersistenceFromDistanceMatrix(
            c.matrix.map((x) => (x === null ? Infinity : x)), c.numPoints, c.maxDim, threshold, c.modulus
          ));
        assertSameDiagram(got, toTriples(c.gudhi), `${c.name} vs GUDHI`);
        if (c.ripser) {
          assertSameDiagram(toFloat32Diagram(got), toTriples(c.ripser), `${c.name} vs ripser.py`);
        }
      } else {
        const ex = c.extents;
        if (ex.length === 2) {
          const t = unflat(g.computeCubicalPersistence2D(c.values, ex[0], ex[1]));
          assertSameDiagram(t, toTriples(c.gudhiT), `${c.name} T vs GUDHI`);
          assertSameDiagram(t, toTriples(c.tcripserT), `${c.name} T vs CubicalRipser (tcripser)`);
          assertSameDiagram(unflat(g.computeCubicalPersistence(ex, c.values, 3)), toTriples(c.gudhiT), `${c.name} T, general method, Z/3`);
          const v = unflat(g.computeCubicalPersistenceFromVertices2D(c.values, ex[0], ex[1]));
          assertSameDiagram(v, toTriples(c.gudhiV), `${c.name} V vs GUDHI`);
          if (c.cripserV) assertSameDiagram(v, toTriples(c.cripserV), `${c.name} V vs CubicalRipser`);
        } else {
          const t = unflat(g.computeCubicalPersistence(ex, c.values));
          assertSameDiagram(t, toTriples(c.gudhiT), `${c.name} vs GUDHI`);
          assertSameDiagram(t, toTriples(c.tcripserT), `${c.name} vs CubicalRipser (tcripser)`);
        }
      }
    });
  }
});

describe('Rust core input validation and result shape', () => {
  let g;
  before(async () => {
    g = new GudhiPersistentCohomology();
    await g.initialize();
  });
  after(() => g.dispose());

  const rejects = (fn, pattern) => assert.throws(fn, (e) => pattern.test(e.message));

  test('Rips arguments', () => {
    rejects(() => g.computeRipsPersistence([0, 0, 1], 2, 1), /points length must be a multiple of dimension/);
    rejects(() => g.computeRipsPersistence([0, 1], 0, 1), /dimension must be a positive integer/);
    rejects(() => g.computeRipsPersistence([0, NaN], 1, 1), /points\[1\] must be a finite number/);
    rejects(() => g.computeRipsPersistence([0, 1], 1, 1, -1), /threshold/);
    rejects(() => g.computeRipsPersistence([0, 1], 1, 1, Infinity, 4), /modulus must be a prime integer in \[2, 46337\]/);
    rejects(() => g.computeRipsPersistence([0, 1], 1, 1.5), /maxDim/);
    rejects(() => g.computeRipsPersistence([0, 1], 1, 10), /maxDim must be an integer in \[0, 9\]/);
    rejects(() => g.computeRipsPersistenceFromDistanceMatrix([0, 1, 1], 2, 1), /numPoints\^2/);
    rejects(() => g.computeRipsPersistenceFromDistanceMatrix([0, -1, -1, 0], 2, 1), /must be non-negative, got -1/);
  });

  test('cubical arguments', () => {
    rejects(() => g.computeCubicalPersistence2D([1, 2, 3], 2, 2), /Data length \(3\) does not match/);
    rejects(() => g.computeCubicalPersistence2D([NaN], 1, 1), /finite numbers/);
    rejects(() => g.computeCubicalPersistence([1, 1, 3], [1, 2]), /Data length \(2\) does not match/);
    rejects(() => g.computeCubicalPersistence([1, 1, 1], [1], 9), /coeffField must be a prime integer/);
    rejects(() => g.computeCubicalPersistenceFromVertices2D([1, 2], 3, 1), /Data length/);
  });

  test('a ring image has its loop; a hollow cube has its void', () => {
    const ring = [100, 100, 100, 100, 100, 100, 0, 0, 0, 100, 100, 0, 100, 0, 100, 100, 0, 0, 0, 100, 100, 100, 100, 100, 100];
    assert.deepEqual(Array.from(g.computeCubicalPersistence2D(ring, 5, 5)), [0, 0, Infinity, 1, 0, 100]);
    const shell = new Float64Array(27).fill(0);
    shell[13] = 7;
    const result = g.computeCubicalPersistence([3, 3, 3], shell);
    // A Float64Array now; the PersistenceResult summary fields (essentialCount,
    // pairsByDimension, dimension) are gone, so their values are derived here.
    assert.ok(result instanceof Float64Array);
    const pairs = materialize(result);
    assert.deepEqual(pairs, [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 2, birth: 0, death: 7 }
    ]);
    assert.equal(pairs.filter((q) => q.death === Infinity).length, 1);
    const byDim = {};
    for (const q of pairs) byDim[q.dimension] = (byDim[q.dimension] ?? 0) + 1;
    assert.deepEqual(byDim, { 0: 1, 2: 1 });
    assert.equal(Math.max(...pairs.map((q) => q.dimension)), 2);
  });

  test('the README example prints what the README says', () => {
    const square = new Float64Array([0, 0, 1, 0, 1, 1, 0, 1]);
    assert.deepEqual(
      Array.from(g.computeRipsPersistence(square, 2, 1)),
      [0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, Infinity, 1, 1, 1.4142135623730951]
    );
  });

  test('a single point and a pair of points', () => {
    assert.deepEqual(Array.from(g.computeRipsPersistence([3, 4], 2, 2)), [0, 0, Infinity]);
    assert.deepEqual(Array.from(g.computeRipsPersistence([0, 0, 3, 4], 2, 1)), [0, 0, 5, 0, 0, Infinity]);
    assert.deepEqual(Array.from(g.computeRipsPersistence([0, 0, 3, 4], 2, 1, 4.9)), [0, 0, Infinity, 0, 0, Infinity]);
    assert.deepEqual(Array.from(g.computeRipsPersistenceFromDistanceMatrix([0], 1, 1)), [0, 0, Infinity]);
  });
});
