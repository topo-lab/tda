/**
 * The Rust persistence core (rust/tda-core, in the module through
 * rust/tda-wasm; through the C ABI archive/cpp:rust/tda-core-c in the
 * Emscripten module until 2026-10-16) behind ripsPersistence (point clouds
 * and distance matrices) and cubicalPersistence (2D and 3D, constructions T
 * and V), for EXACT equality of diagrams: same multiset of (dimension, birth,
 * death), compared with === on the doubles, no tolerance.
 *
 *   - Rips vs the explicit-complex path in the same build: ripsComplex
 *     (the Rust core's flag builder; its simplices and value bits are pinned
 *     to GUDHI's Rips_complex by test/flat_api.test.mjs) + persistence
 *     (the twist reducer), dimensions 0..maxDim with maxSimplexDim =
 *     maxDim + 1. Above maxDim the complex reports classes that cannot die
 *     for want of higher simplices; those are not compared. (Before the flat
 *     API this compared against GUDHI's own Rips_complex and simplex tree in
 *     the same build; the GUDHI side is now the oracle file of
 *     test/flat_api.test.mjs and the Python fixtures below.)
 *   - Rips vs the representative path (ripsPersistence with
 *     `representatives`: the same engine on the uncollapsed filtration, where
 *     ripsPersistence without them collapses edges at maxDim >= 2): the same
 *     diagram. Until 2026-10-05 this side was the vendored Ripser.
 *   - GUDHI 3.12 / ripser.py 0.6.15 / CubicalRipser 0.0.34 (tcripser for the
 *     T-construction, cripser for V) fixtures from
 *     scripts/generate_rust_core_fixtures.py; ripser.py stores float32, so it
 *     is compared after Math.fround.
 *   - The engine's former GUDHI cubical paths and C++ union-find are pinned
 *     by test/engine_routing.test.mjs (recorded before they were removed).
 */
import { describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const __dirname = dirname(fileURLToPath(import.meta.url));
const DATASETS = join(__dirname, 'fixtures', 'datasets');
const ORACLES = JSON.parse(readFileSync(join(__dirname, 'fixtures', 'rust_core', 'oracles.json'), 'utf8'));

// A diagram is { pairs, scale, coeff }, pairs[k] = [birth, death, ...] for H_k:
// as [dimension, birth, death] triples, dimension after dimension.
const unflat = (D) => {
  const out = [];
  D.pairs.forEach((p, k) => {
    for (let i = 0; i < p.length; i += 2) out.push([k, p[i], p[i + 1]]);
  });
  return out;
};
const cloud = (pts, dim) => ({ coords: Float64Array.from(pts), d: dim });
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
  const gudhiRips = (pts, dim, threshold, maxDim, p) =>
    unflat(tda.persistence(tda.ripsComplex(cloud(pts, dim), { maxEdgeLength: threshold, maxSimplexDim: maxDim + 1 }), { coeff: p }))
      .filter((q) => q[0] <= maxDim);
  const rustRips = (pts, dim, threshold, maxDim, p) =>
    unflat(tda.ripsPersistence(cloud(pts, dim), { maxDim, maxEdgeLength: threshold, coeff: p }));

  for (const c of CLOUDS) {
    for (const threshold of c.thresholds) {
      test(`Rips ${c.file}${c.subsample ? ` (${c.subsample} pts)` : ''} maxDim=${c.maxDim} t=${threshold}`, () => {
        const { pts, dim } = loadCloud(c.file, c.subsample);
        const want = gudhiRips(pts, dim, threshold, c.maxDim, 2);
        assert.ok(want.some((q) => q[0] === c.maxDim), 'case should have top-dimension pairs');
        assertSameDiagram(rustRips(Float64Array.from(pts), dim, threshold, c.maxDim, 2), want, `${c.file} t=${threshold}`);
        const reps = tda.ripsPersistence(cloud(pts, dim), {
          maxDim: c.maxDim, maxEdgeLength: threshold, coeff: 2, representatives: { dims: [] }
        });
        assertSameDiagram(unflat(reps), want, `${c.file} t=${threshold} vs the representative path`);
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
      const complex = tda.ripsComplex({ distances: D }, { maxEdgeLength: threshold, maxSimplexDim: maxDim + 1 });
      const want = unflat(tda.persistence(complex, { coeff: 2 })).filter((q) => q[0] <= maxDim);
      const got = unflat(tda.ripsPersistence({ distances: D }, { maxDim, maxEdgeLength: threshold }));
      assertSameDiagram(got, want, `matrix trial ${trial}`);
      high += got.filter((q) => q[0] >= 2).length;
    }
    assert.ok(high > 10, `random matrices should exercise H2/H3 (got ${high} pairs)`);
  });
});

describe('Rust core vs Python oracles (committed fixtures)', () => {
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
        const opts = { maxDim: c.maxDim, maxEdgeLength: threshold, coeff: c.modulus };
        const got = c.points
          ? unflat(tda.ripsPersistence(cloud(c.points, c.dimension), opts))
          : unflat(tda.ripsPersistence({ distances: Float64Array.from(c.matrix, (x) => (x === null ? Infinity : x)) }, opts));
        assertSameDiagram(got, toTriples(c.gudhi), `${c.name} vs GUDHI`);
        if (c.ripser) {
          assertSameDiagram(toFloat32Diagram(got), toTriples(c.ripser), `${c.name} vs ripser.py`);
        }
      } else {
        // The fixture's extents are fastest axis first (width, height, depth);
        // shape is NumPy's order, the reverse.
        const ex = c.extents;
        const image = { values: Float64Array.from(c.values), shape: [...ex].reverse() };
        if (ex.length === 2) {
          const t = unflat(tda.cubicalPersistence(image));
          assertSameDiagram(t, toTriples(c.gudhiT), `${c.name} T vs GUDHI`);
          assertSameDiagram(t, toTriples(c.tcripserT), `${c.name} T vs CubicalRipser (tcripser)`);
          assertSameDiagram(unflat(tda.cubicalPersistence(image, { coeff: 3 })), toTriples(c.gudhiT), `${c.name} T, Z/3`);
          const v = unflat(tda.cubicalPersistence(image, { construction: 'V' }));
          assertSameDiagram(v, toTriples(c.gudhiV), `${c.name} V vs GUDHI`);
          if (c.cripserV) assertSameDiagram(v, toTriples(c.cripserV), `${c.name} V vs CubicalRipser`);
        } else {
          const t = unflat(tda.cubicalPersistence(image));
          assertSameDiagram(t, toTriples(c.gudhiT), `${c.name} vs GUDHI`);
          assertSameDiagram(t, toTriples(c.tcripserT), `${c.name} vs CubicalRipser (tcripser)`);
        }
      }
    });
  }
});

describe('Rust core input validation and result shape', () => {
  const rejects = (fn, name, message) => assert.throws(fn, { name, message });
  const line = (coords) => cloud(coords, 1);
  const grid = (values, shape) => ({ values: Float64Array.from(values), shape });

  test('Rips arguments', () => {
    rejects(() => tda.ripsPersistence(cloud([0, 0, 1], 2)), 'RangeError',
      'points.coords must hold a positive whole number of points of 2 coordinates, got length 3');
    rejects(() => tda.ripsPersistence(cloud([0, 1], 0)), 'RangeError', 'points.d must be an integer from 1 to 4294967295, got 0');
    rejects(() => tda.ripsPersistence(line([0, NaN])), 'RangeError', 'points.coords[1] must be finite, got NaN');
    rejects(() => tda.ripsPersistence(line([0, 1]), { maxEdgeLength: -1 }), 'RangeError', 'maxEdgeLength must be non-negative, got -1');
    rejects(() => tda.ripsPersistence(line([0, 1]), { coeff: 4 }), 'RangeError', 'coeff must be a prime from 2 to 2147483647, got 4');
    rejects(() => tda.ripsPersistence(line([0, 1]), { maxDim: 1.5 }), 'RangeError', 'maxDim must be an integer from 0 to 9, got 1.5');
    rejects(() => tda.ripsPersistence(line([0, 1]), { maxDim: 10 }), 'RangeError', 'maxDim must be an integer from 0 to 9, got 10');
    rejects(() => tda.ripsPersistence({ distances: Float64Array.of(0, 1, 1) }), 'RangeError',
      'points.distances must hold n × n entries for a positive integer n, got length 3');
    rejects(() => tda.ripsPersistence({ distances: Float64Array.of(0, -1, -1, 0) }), 'RangeError',
      'points.distances[2] (row 1, column 0) must be non-negative or Infinity, got -1');
    // Coordinates and distances are Float64Arrays.
    rejects(() => tda.ripsPersistence({ coords: [0, 1], d: 1 }), 'TypeError',
      'points must be a point cloud { coords: Float64Array, d: number }, got an object');
    rejects(() => tda.ripsPersistence({ distances: [0, 1, 1, 0] }), 'TypeError', 'points.distances must be a Float64Array, got an array');
  });

  test('cubical arguments', () => {
    rejects(() => tda.cubicalPersistence(grid([1, 2, 3], [2, 2])), 'RangeError',
      'image.values must have one value per cell of the shape (4), got length 3');
    rejects(() => tda.cubicalPersistence(grid([NaN], [1, 1])), 'RangeError', 'image.values[0] must be finite, got NaN');
    rejects(() => tda.cubicalPersistence(grid([1, 2], [3, 1, 1])), 'RangeError',
      'image.values must have one value per cell of the shape (3), got length 2');
    rejects(() => tda.cubicalPersistence(grid([1], [1, 1, 1]), { coeff: 9 }), 'RangeError',
      'coeff must be a prime from 2 to 2147483647, got 9');
    rejects(() => tda.cubicalPersistence(grid([1, 2], [1, 3]), { construction: 'V' }), 'RangeError',
      'image.values must have one value per cell of the shape (3), got length 2');
    rejects(() => tda.cubicalPersistence({ values: [1, 2, 3, 4], shape: [2, 2] }), 'TypeError',
      'image.values must be a Float64Array, got an array');
  });

  test('a ring image has its loop; a hollow cube has its void', () => {
    const ring = [100, 100, 100, 100, 100, 100, 0, 0, 0, 100, 100, 0, 100, 0, 100, 100, 0, 0, 0, 100, 100, 100, 100, 100, 100];
    const ringDiagram = tda.cubicalPersistence(grid(ring, [5, 5]));
    assert.deepEqual(ringDiagram.pairs.map((p) => Array.from(p)), [[0, Infinity], [0, 100], []]);
    assert.deepEqual(unflat(ringDiagram).flat(), [0, 0, Infinity, 1, 0, 100]);
    const shell = new Float64Array(27).fill(0);
    shell[13] = 7;
    const result = tda.cubicalPersistence({ values: shell, shape: [3, 3, 3] });
    // One array per dimension 0..3 (empty ones included), scale 'value', the field.
    assert.equal(result.pairs.length, 4);
    assert.ok(result.pairs.every((p) => p instanceof Float64Array));
    assert.equal(result.scale, 'value');
    assert.equal(result.coeff, 2);
    const pairs = unflat(result).map(([dimension, birth, death]) => ({ dimension, birth, death }));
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
    const square = { coords: new Float64Array([0, 0, 1, 0, 1, 1, 0, 1]), d: 2 };
    const D = tda.ripsPersistence(square);
    assert.deepEqual(D.pairs.map((p) => Array.from(p)), [[0, 1, 0, 1, 0, 1, 0, Infinity], [1, 1.4142135623730951]]);
    // Concatenated per dimension: the 0.2 flat result, value for value, in order.
    assert.deepEqual(unflat(D).flat(), [0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, Infinity, 1, 1, 1.4142135623730951]);
    assert.equal(D.scale, 'edgeLength');
    assert.equal(D.coeff, 2);
  });

  test('a single point and a pair of points', () => {
    const arrays = (D) => D.pairs.map((p) => Array.from(p));
    assert.deepEqual(arrays(tda.ripsPersistence(cloud([3, 4], 2), { maxDim: 2 })), [[0, Infinity], [], []]);
    assert.deepEqual(arrays(tda.ripsPersistence(cloud([0, 0, 3, 4], 2), { maxDim: 1 })), [[0, 5, 0, Infinity], []]);
    assert.deepEqual(arrays(tda.ripsPersistence(cloud([0, 0, 3, 4], 2), { maxDim: 1, maxEdgeLength: 4.9 })),
      [[0, Infinity, 0, Infinity], []]);
    assert.deepEqual(arrays(tda.ripsPersistence({ distances: Float64Array.of(0) }, { maxDim: 1 })), [[0, Infinity], []]);
  });
});
