/**
 * Every builder returns a valid filtration: value(face) <= value(simplex)
 * for every face, and `persistence` (or, for a cubical grid,
 * `cubicalPersistence`) accepts the output as built.
 *
 * Rounding can put a face one ulp above a coface when the two share one
 * smallest enclosing ball whose radius is recomputed from different point
 * subsets (WASM_HONESTY.md, row "Čech: filtration monotonicity"). The
 * builders raise such a coface to its faces' values (a few ulps at most,
 * faces are never lowered), so the output is a filtration the strict
 * `persistence` accepts.
 *
 * (a) The webmcp-tda reproducer: the symmetric figure-eight cloud, where
 *     [0, 1, 20] came out one ulp below its face [1, 20].
 * (b) A property test over random and symmetric inputs (lattices, regular
 *     polygons, cube and FCC vertices, duplicated distances) for every
 *     builder: Čech, Delaunay–Čech, alpha (weighted and unweighted), k-fold
 *     cover, witness, ellipsoid Rips, ellipsoid Čech, wing, box, Rips,
 *     coupled alpha 2D and cubical.
 */

import { test, describe } from 'node:test';
import assert from 'node:assert';
import {
  load,
  pointCloud,
  persistence,
  cubicalPersistence,
  ripsComplex,
  cechComplex,
  delaunayCechComplex,
  alphaComplex,
  coupledAlphaComplex,
  witnessComplex,
  kFoldCoverComplex,
  ellipsoidRipsComplex,
  ellipsoidCechComplex,
  wingComplex,
  boxFiltration,
  cubicalComplex
} from '@topolab/tda-wasm';

await load();

// ---------------------------------------------------------------------------
// Inputs
// ---------------------------------------------------------------------------

/** mulberry32: a small seeded generator, so the "random" clouds are pinned. */
function rng(seed) {
  let a = seed >>> 0;
  return () => {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function randomCloud(seed, n, d) {
  const next = rng(seed);
  return Array.from({ length: n }, () => Array.from({ length: d }, () => 2 * next() - 1));
}

function grid(extents, spacing = 0.1) {
  const points = [];
  const walk = (prefix, axis) => {
    if (axis === extents.length) {
      points.push(prefix);
      return;
    }
    for (let i = 0; i < extents[axis]; i++) walk([...prefix, i * spacing], axis + 1);
  };
  walk([], 0);
  return points;
}

function polygon(n, radius = 1) {
  return Array.from({ length: n }, (_, i) => [radius * Math.cos((2 * Math.PI * i) / n), radius * Math.sin((2 * Math.PI * i) / n)]);
}

const CUBE = [];
for (const x of [0, 1]) for (const y of [0, 1]) for (const z of [0, 1]) CUBE.push([x, y, z]);

const FCC = [
  [0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, 0, 1], [0, 1, 1], [1, 1, 1],
  [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5], [1, 0.5, 0.5], [0.5, 1, 0.5], [0.5, 0.5, 1]
];

function figureEight(count = 40) {
  return Array.from({ length: count }, (_, index) => {
    const angle = (index / count) * Math.PI * 2;
    return [Math.sin(angle), Math.sin(angle * 2) * 0.72];
  });
}

/** Two translated copies of one pattern: every distance occurs twice. */
function duplicated(base, offset) {
  return [...base, ...base.map((p) => p.map((x, c) => x + offset[c]))];
}

const CLOUDS = [
  { id: 'random2d', points: randomCloud(11, 20, 2) },
  { id: 'random3d', points: randomCloud(12, 16, 3) },
  { id: 'figure-eight', points: figureEight() },
  { id: 'grid3x3', points: grid([3, 3]) },
  { id: 'grid4x4', points: grid([4, 4]) },
  { id: 'grid3x3x3', points: grid([3, 3, 3]) },
  { id: 'hexagon', points: polygon(6) },
  { id: 'circle12', points: polygon(12) },
  { id: 'circle24', points: polygon(24) },
  { id: 'cube', points: CUBE },
  { id: 'fcc', points: FCC },
  { id: 'duplicated2d', points: duplicated(randomCloud(13, 8, 2), [0.4, 0]) },
  { id: 'duplicated3d', points: duplicated(randomCloud(14, 7, 3), [0.4, 0, 0]) }
];

// ---------------------------------------------------------------------------
// Monotonicity checks
// ---------------------------------------------------------------------------

/**
 * The facet/coface inversions of a simplicial complex: `{ face, coface,
 * faceValue, cofaceValue }` for every face valued above its coface.
 */
function inversions(complex) {
  const { vertices, offsets, filtrations } = complex;
  const rows = [];
  const index = new Map();
  for (let s = 0; s < filtrations.length; s++) {
    const row = Array.from(vertices.subarray(offsets[s], offsets[s + 1])).sort((a, b) => a - b);
    rows.push(row);
    index.set(row.join(','), s);
  }
  const bad = [];
  for (let s = 0; s < rows.length; s++) {
    if (rows[s].length < 2) continue;
    for (let omitted = 0; omitted < rows[s].length; omitted++) {
      const faceRow = rows[s].filter((_, at) => at !== omitted);
      const face = index.get(faceRow.join(','));
      assert.notStrictEqual(face, undefined, `the face ${faceRow} of ${rows[s]} is missing (the complex is not closed)`);
      if (filtrations[face] > filtrations[s]) {
        bad.push({ face: faceRow, coface: rows[s], faceValue: filtrations[face], cofaceValue: filtrations[s] });
      }
    }
  }
  return bad;
}

/** The bitmap-position faces of a cubical cell that are valued above it. */
function cubicalInversions(image, complex) {
  const extents = [...image.shape].reverse();
  const strides = [1];
  for (let a = 0; a < extents.length; a++) strides.push(strides[a] * (2 * extents[a] + 1));
  const valueAt = new Map();
  for (let i = 0; i < complex.cells.length; i++) valueAt.set(complex.cells[i], complex.filtrations[i]);
  const bad = [];
  for (let i = 0; i < complex.cells.length; i++) {
    let position = complex.cells[i];
    const coords = [];
    for (let a = 0; a < extents.length; a++) {
      const width = 2 * extents[a] + 1;
      coords.push(position % width);
      position = (position - coords[a]) / width;
    }
    for (let a = 0; a < extents.length; a++) {
      if (coords[a] % 2 === 0) continue;
      for (const delta of [-1, 1]) {
        const face = complex.cells[i] + delta * strides[a];
        const faceValue = valueAt.get(face);
        assert.notStrictEqual(faceValue, undefined, `the face at bitmap ${face} of cell ${complex.cells[i]} is missing`);
        if (faceValue > complex.filtrations[i]) {
          bad.push({ cell: complex.cells[i], face, faceValue, cellValue: complex.filtrations[i] });
        }
      }
    }
  }
  return bad;
}

function assertFiltration(label, complex) {
  const bad = inversions(complex);
  assert.deepStrictEqual(
    bad.map((b) => `${b.face} above its coface ${b.coface} (${b.faceValue} > ${b.cofaceValue})`),
    [],
    `${label}: the output is not a filtration`
  );
  assert.doesNotThrow(() => persistence(complex), `${label}: persistence refused the builder's own complex`);
}

// ---------------------------------------------------------------------------
// (a) The webmcp-tda reproducer
// ---------------------------------------------------------------------------

describe('the webmcp-tda symmetric-cloud case', () => {
  test('cechComplex of the figure-eight is monotone and persistence accepts it', () => {
    // webmcp-tda tests/computeWorker.oracle.test.ts, "lowers a Čech face that
    // rounds one ulp above its coface": without a fix, [0, 1, 20] comes out
    // one ulp below its face [1, 20] and persistence() refuses the complex.
    const complex = cechComplex(pointCloud(figureEight()), { maxRadius: 0.5, maxSimplexDim: 2 });
    assertFiltration('cech figure-eight', complex);
  });
});

// ---------------------------------------------------------------------------
// (a2) The symmetric inputs WASM_HONESTY.md measures inversions on
// ---------------------------------------------------------------------------

describe('cechComplex on the documented symmetric inputs', () => {
  const rotated = (points, angle) =>
    points.map(([x, y]) => [x * Math.cos(angle) - y * Math.sin(angle), x * Math.sin(angle) + y * Math.cos(angle)]);
  const CASES = [
    // 0.1-spaced lattice (0.1 is not exact in binary, so ties round apart):
    // 36 inversions before the fix, and 160 rotated by 30 degrees.
    ['grid 9x9, radius 0.12', grid([9, 9]), 0.12, 3],
    ['grid 9x9 rotated 30 degrees, radius 0.12', rotated(grid([9, 9]), Math.PI / 6), 0.12, 3],
    ['grid 4x4, radius 0.16', grid([4, 4]), 0.16, 3],
    // Two translated copies of one grid: every distance occurs twice.
    ['duplicated grid, radius 0.121', [...grid([4, 4]), ...grid([4, 4]).map(([x, y]) => [x + 0.37, y + 0.11])], 0.121, 3]
  ];
  for (const [label, points, maxRadius, maxSimplexDim] of CASES) {
    test(label, () => {
      assertFiltration(`cech ${label}`, cechComplex(pointCloud(points), { maxRadius, maxSimplexDim }));
    });
  }
});

// ---------------------------------------------------------------------------
// (b) Every builder, random and symmetric inputs
// ---------------------------------------------------------------------------

/** Diameter of a cloud, for thresholds that scale with the input. */
function diameter(points) {
  let max = 0;
  for (let i = 0; i < points.length; i++) {
    for (let j = i + 1; j < points.length; j++) {
      let d2 = 0;
      for (let c = 0; c < points[i].length; c++) d2 += (points[i][c] - points[j][c]) ** 2;
      max = Math.max(max, d2);
    }
  }
  return Math.sqrt(max);
}

const DIMENSION_CAP = (points) => Math.min(3, Math.max(2, Math.ceil(Math.log2(points.length)) - 2));

describe('every builder returns a filtration persistence accepts', () => {
  for (const { id, points } of CLOUDS) {
    const d = points[0].length;
    const n = points.length;
    const cloud = pointCloud(points);
    const diam = diameter(points);
    const cap = DIMENSION_CAP(points);

    test(`rips (${id})`, () => {
      assertFiltration(`rips ${id}`, ripsComplex(cloud, { maxEdgeLength: diam * 0.75, maxSimplexDim: cap }));
    });

    test(`cech (${id})`, () => {
      assertFiltration(`cech ${id}`, cechComplex(cloud, { maxRadius: diam * 0.4, maxSimplexDim: cap }));
    });

    if (d <= 3) {
      test(`delaunay-cech (${id})`, () => {
        assertFiltration(`delaunay-cech ${id}`, delaunayCechComplex(cloud, { maxRadius: diam * 0.4, maxSimplexDim: Math.min(cap, d) }));
      });
    }

    if (d === 3) {
      test(`alpha (${id})`, () => {
        assertFiltration(`alpha ${id}`, alphaComplex(cloud, { maxSquaredRadius: diam * diam * 0.2 }));
      });
      test(`weighted alpha (${id})`, () => {
        const weights = Float64Array.from(randomCloud(100 + n, n, 1), ([x]) => Math.max(0, x) * 0.05);
        assertFiltration(`weighted alpha ${id}`, alphaComplex(cloud, { weights, maxSquaredRadius: diam * diam * 0.2 }));
      });
      test(`k-fold cover (${id})`, () => {
        for (const k of [1, 2]) {
          if (n < k + 3) continue;
          let complex;
          try {
            complex = kFoldCoverComplex(cloud, { k, maxSquaredRadius: diam * diam * 0.25, maxSimplexDim: 2 });
          } catch (error) {
            // Exactly cospherical input is refused by contract (the order-k
            // mosaic is not unique); there is no complex to check.
            if (error instanceof RangeError) continue;
            throw error;
          }
          assertFiltration(`k-fold k=${k} ${id}`, complex);
        }
      });
    }

    if (d === 2) {
      test(`coupled alpha (${id})`, () => {
        if (n > 24) return;
        const colors = points.map((_, i) => i % 2);
        assertFiltration(`coupled alpha ${id}`, coupledAlphaComplex(cloud, { colors, maxSimplexDim: 3 }));
      });
      test(`wing (${id})`, () => {
        assertFiltration(`wing ${id}`, wingComplex(cloud, { q: 0.5, theta: 0.6, normals: Math.min(6, n - 1), maxSimplexDim: 2 }));
      });
    }

    test(`witness (${id})`, () => {
      assertFiltration(`witness ${id}`, witnessComplex(cloud, {
        landmarks: Math.min(8, n),
        maxSquaredRelaxation: diam * diam,
        maxSimplexDim: 2
      }));
    });

    if (d === 2 || d === 3) {
      test(`ellipsoid rips (${id})`, () => {
        assertFiltration(`ellipsoid rips ${id}`, ellipsoidRipsComplex(cloud, {
          neighbors: Math.min(6, n),
          axes: 2,
          maxSimplexDim: 2
        }));
      });
      test(`ellipsoid cech (${id})`, () => {
        assertFiltration(`ellipsoid cech ${id}`, ellipsoidCechComplex(cloud, {
          neighbors: Math.min(6, n),
          axes: 2,
          maxRadius: diam * 0.5,
          maxSimplexDim: 2
        }));
      });
      test(`box (${id})`, () => {
        assertFiltration(`box ${id}`, boxFiltration(cloud, { stepSize: 0.1, growth: 0.5, maxSteps: 4, maxSimplexDim: 2 }));
      });
    }
  }
});

describe('the cubical builder returns a filtration cubicalPersistence accepts', () => {
  const next = rng(17);
  const IMAGES = [
    { id: 'random6x6', shape: [6, 6], values: Array.from({ length: 36 }, () => Math.floor(next() * 7)) },
    { id: 'random4x4x4', shape: [4, 4, 4], values: Array.from({ length: 64 }, () => Math.floor(next() * 5)) },
    { id: 'tied', shape: [5, 5], values: Array.from({ length: 25 }, (_, i) => [0, 1, 1, 2, 3][i % 5]) },
    { id: 'symmetric', shape: [5, 5], values: Array.from({ length: 25 }, (_, i) => Math.abs(2 - (i % 5)) + Math.abs(2 - Math.floor(i / 5))) }
  ];
  for (const { id, shape, values } of IMAGES) {
    test(`cubical (${id})`, () => {
      const image = { values: Float64Array.from(values), shape };
      const complex = cubicalComplex(image);
      const bad = cubicalInversions(image, complex);
      assert.deepStrictEqual(
        bad.map((b) => `cell ${b.cell} below its face ${b.face} (${b.cellValue} < ${b.faceValue})`),
        [],
        `cubical ${id}: the output is not a filtration`
      );
      assert.doesNotThrow(() => cubicalPersistence(image), `cubical ${id}: cubicalPersistence refused the builder's input`);
    });
  }
});
