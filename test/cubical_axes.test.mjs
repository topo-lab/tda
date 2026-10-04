/**
 * Axis-order regression suite for the GUDHI-backed cubical (T-construction)
 * paths.
 *
 * GUDHI's `Bitmap_cubical_complex_base<T>::set_up_containers`
 * (/usr/local/include/gudhi/Bitmap_cubical_complex_base.h:564-576) walks the
 * `sizes` vector front to back with `multiplier` starting at 1, so
 * `multipliers[0] == 1`: **sizes[0] is the fastest-varying axis**. The
 * top-dimensional cell iterator that consumes the caller's flat array
 * (`Top_dimensional_cells_iterator::operator++`, same header lines 325-338)
 * increments `counter[0]` first, confirming it. A ROW-MAJOR image — x fastest,
 * which is what every caller of this library passes — therefore needs
 * `{width, height}`, and a row-major volume needs `{width, height, depth}`.
 *
 * Passing `{height, width}` is not a transpose: it reinterprets the flat array
 * with the wrong stride, which scrambles the picture whenever width != height.
 *
 * The oracle below is an independent implementation written from the
 * definition of the T-construction (top cells carry the pixel values, every
 * lower cell takes the min over its cofaces) followed by a textbook F2
 * boundary-matrix reduction. It shares no code with the engine.
 */

import { test, describe } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

// ===========================================================================
// INDEPENDENT ORACLE: n-D T-construction persistence over F2
// ===========================================================================

/**
 * @param {number[]} shape  extents [n0, n1, ...] with axis 0 varying FASTEST
 *                          in `values` (so a row-major w x h image is [w, h])
 * @param {number[]} values top-dimensional cell (pixel/voxel) values
 * @returns {{dimension:number,birth:number,death:number}[]} sorted pairs
 */
function oracleCubicalPersistence(shape, values) {
  const d = shape.length;

  // A cell is a coordinate vector c with c[i] in [0, 2*n_i]; c[i] odd means the
  // cell spans axis i. Number of odd coordinates = dimension of the cell.
  const bdim = shape.map((n) => 2 * n + 1);
  const mult = [];
  let m = 1;
  for (let i = 0; i < d; i++) { mult.push(m); m *= bdim[i]; }
  const total = m;

  const tmult = [];
  let tm = 1;
  for (let i = 0; i < d; i++) { tmult.push(tm); tm *= shape[i]; }
  assert.strictEqual(values.length, tm, 'oracle: values length must match shape');

  const coordsOf = (idx) => {
    const c = [];
    let r = idx;
    for (let i = 0; i < d; i++) { c.push(r % bdim[i]); r = Math.floor(r / bdim[i]); }
    return c;
  };
  const indexOf = (c) => {
    let s = 0;
    for (let i = 0; i < d; i++) s += c[i] * mult[i];
    return s;
  };

  const fil = new Float64Array(total);
  const dim = new Int32Array(total);

  for (let idx = 0; idx < total; idx++) {
    const c = coordsOf(idx);
    const even = [];
    let cellDim = 0;
    for (let i = 0; i < d; i++) {
      if (c[i] % 2 === 1) cellDim++; else even.push(i);
    }
    dim[idx] = cellDim;

    // Lower-star from top cells: min over every top cell containing this cell.
    let best = Infinity;
    const k = even.length;
    for (let mask = 0; mask < (1 << k); mask++) {
      const t = c.slice();
      let ok = true;
      for (let j = 0; j < k; j++) {
        const i = even[j];
        t[i] = ((mask >> j) & 1) ? c[i] + 1 : c[i] - 1;
        if (t[i] < 0 || t[i] > 2 * shape[i] - 1) { ok = false; break; }
      }
      if (!ok) continue;
      let vi = 0;
      for (let i = 0; i < d; i++) vi += ((t[i] - 1) / 2) * tmult[i];
      if (values[vi] < best) best = values[vi];
    }
    fil[idx] = best;
  }

  // Filtration order: value, then dimension (faces before cofaces), then index.
  const order = Array.from({ length: total }, (_, i) => i);
  order.sort((a, b) => fil[a] - fil[b] || dim[a] - dim[b] || a - b);
  const rank = new Int32Array(total);
  for (let r = 0; r < total; r++) rank[order[r]] = r;

  // Boundary columns as ascending rank lists; F2 reduction with a low->column map.
  const boundaryOf = (idx) => {
    const c = coordsOf(idx);
    const out = [];
    for (let i = 0; i < d; i++) {
      if (c[i] % 2 === 0) continue;
      for (const delta of [-1, 1]) {
        const f = c.slice();
        f[i] = c[i] + delta;
        out.push(rank[indexOf(f)]);
      }
    }
    out.sort((a, b) => a - b);
    return out;
  };

  const symdiff = (a, b) => {
    const out = [];
    let i = 0, j = 0;
    while (i < a.length && j < b.length) {
      if (a[i] === b[j]) { i++; j++; }
      else if (a[i] < b[j]) out.push(a[i++]);
      else out.push(b[j++]);
    }
    while (i < a.length) out.push(a[i++]);
    while (j < b.length) out.push(b[j++]);
    return out;
  };

  const reduced = new Array(total).fill(null);
  const lowToCol = new Map();
  const paired = new Uint8Array(total);
  const pairs = [];

  for (let j = 0; j < total; j++) {
    let col = boundaryOf(order[j]);
    while (col.length > 0 && lowToCol.has(col[col.length - 1])) {
      col = symdiff(col, reduced[lowToCol.get(col[col.length - 1])]);
    }
    if (col.length > 0) {
      const low = col[col.length - 1];
      lowToCol.set(low, j);
      reduced[j] = col;
      paired[low] = 1;
      paired[j] = 1;
      const birth = fil[order[low]];
      const death = fil[order[j]];
      // GUDHI's length_interval policy keeps only death - birth > 0.
      if (death > birth) {
        pairs.push({ dimension: dim[order[low]], birth, death });
      }
    }
  }

  for (let j = 0; j < total; j++) {
    if (!paired[j]) pairs.push({ dimension: dim[order[j]], birth: fil[order[j]], death: Infinity });
  }

  return sortedPairs(pairs);
}

/** Sorted pair objects; persistence methods return a Float64Array [dimension, birth, death] * m. */
function sortedPairs(pairs) {
  return (pairs instanceof Float64Array ? materialize(pairs) : pairs)
    .map(({ dimension, birth, death }) => ({ dimension, birth, death }))
    .sort((a, b) => a.dimension - b.dimension || a.birth - b.birth || a.death - b.death);
}

// ===========================================================================
// FIXTURES
// ===========================================================================

/** Transpose a row-major w x h image into a row-major h x w image. */
function transpose2D(values, width, height) {
  const out = new Array(width * height);
  for (let y = 0; y < height; y++) {
    for (let x = 0; x < width; x++) out[y + x * height] = values[x + y * width];
  }
  return out;
}

/**
 * 11 wide x 9 tall "theta" image, row-major. The 0-valued pixels form a closed
 * rectangular ring (x in 1..9, y in 1..7) with a vertical bar at x = 5; the two
 * 3x5 chambers it encloses, and the outer margin, are 1.
 *
 * Hand-computed T-construction homology:
 *   sublevel t = 0: one connected ring-with-bar, two bounded complementary
 *                   chambers  ->  b0 = 1, b1 = 2
 *   sublevel t = 1: the full 11x9 rectangle          ->  b0 = 1, b1 = 0
 * so the diagram is exactly
 *   H0: (0, inf)
 *   H1: (0, 1), (0, 1)
 */
const THETA_W = 11;
const THETA_H = 9;
function thetaImage() {
  const v = new Array(THETA_W * THETA_H).fill(1);
  const set = (x, y) => { v[x + y * THETA_W] = 0; };
  for (let x = 1; x <= 9; x++) { set(x, 1); set(x, 7); }
  for (let y = 1; y <= 7; y++) { set(1, y); set(5, y); set(9, y); }
  return v;
}
const THETA_EXPECTED = [
  { dimension: 0, birth: 0, death: Infinity },
  { dimension: 1, birth: 0, death: 1 },
  { dimension: 1, birth: 0, death: 1 },
];

/** Deterministic integer noise, so the seeded grids below are reproducible. */
function seeded(n, seed) {
  const out = new Array(n);
  let s = seed >>> 0;
  for (let i = 0; i < n; i++) {
    s = (s * 1664525 + 1013904223) >>> 0;
    out[i] = (s >>> 16) % 17;
  }
  return out;
}

const SEEDED_2D = [
  { width: 11, height: 9, seed: 1 },
  { width: 9, height: 11, seed: 2 },
  { width: 4, height: 7, seed: 3 },
  { width: 7, height: 4, seed: 4 },
  { width: 6, height: 6, seed: 5 },
];

// ===========================================================================
// THE BUG: a non-square image was read with the wrong stride
// ===========================================================================

describe('cubical T-construction axis order (2D)', () => {
  test('11x9 theta image: one component, two loops (hand-computed)', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const image = thetaImage();

    // The oracle agrees with the hand computation stated above.
    assert.deepStrictEqual(
      oracleCubicalPersistence([THETA_W, THETA_H], image),
      THETA_EXPECTED,
      'oracle must reproduce the hand-computed answer'
    );

    // Before the axis fix this reported three H0 classes and no H1 class,
    // because {height, width} made GUDHI read the row-major array with
    // stride 9 instead of stride 11.
    assert.deepStrictEqual(
      sortedPairs(gudhi.computeCubicalPersistence2D(image, THETA_W, THETA_H)),
      THETA_EXPECTED,
      'computeCubicalPersistence2D must see one component and two loops'
    );

    gudhi.dispose();
  });

  test('the theta image and its transpose have the same diagram', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const image = thetaImage();
    const flipped = transpose2D(image, THETA_W, THETA_H);

    // Transposing a grid is a cellular isomorphism, so the diagram is invariant.
    // The bug broke this: each orientation was scrambled a different way.
    assert.deepStrictEqual(
      sortedPairs(gudhi.computeCubicalPersistence2D(flipped, THETA_H, THETA_W)),
      THETA_EXPECTED,
      'the transposed 9x11 image must give the same (correct) diagram'
    );

    gudhi.dispose();
  });

  test('seeded non-square grids match the oracle, both orientations', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    for (const { width, height, seed } of SEEDED_2D) {
      const image = seeded(width * height, seed);
      const expected = oracleCubicalPersistence([width, height], image);

      assert.deepStrictEqual(
        sortedPairs(gudhi.computeCubicalPersistence2D(image, width, height)),
        expected,
        `computeCubicalPersistence2D disagrees with the oracle on ${width}x${height} (seed ${seed})`
      );

      const flipped = transpose2D(image, width, height);
      assert.deepStrictEqual(
        sortedPairs(gudhi.computeCubicalPersistence2D(flipped, height, width)),
        expected,
        `the transpose of ${width}x${height} (seed ${seed}) must give the same diagram`
      );
    }

    gudhi.dispose();
  });

  test('the general binding with [width, height] is the 2D convenience path', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    for (const { width, height, seed } of SEEDED_2D) {
      const image = seeded(width * height, seed);
      assert.deepStrictEqual(
        sortedPairs(gudhi.computeCubicalPersistence2D(image, width, height)),
        sortedPairs(gudhi.computeCubicalPersistence([width, height], image)),
        `computeCubicalPersistence([${width}, ${height}]) must equal computeCubicalPersistence2D on seed ${seed}`
      );
    }

    gudhi.dispose();
  });
});

// ===========================================================================
// 3D
// ===========================================================================

describe('cubical T-construction axis order (3D)', () => {
  /**
   * 3 wide x 4 tall x 5 deep box, row-major (x fastest, then y, then z).
   * Every voxel is 1 except a straight 0-valued tunnel along z at (x=1, y=1),
   * plus a 0-valued shell... kept simple: the sublevel set at t = 0 is a single
   * 1x1x5 bar, which is contractible, so
   *   t = 0: b0 = 1, b1 = 0, b2 = 0
   *   t = 1: full 3x4x5 box, b0 = 1
   * diagram: H0 (0, inf) only.
   */
  test('3x4x5 tunnel volume: a single contractible bar (hand-computed)', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const W = 3, H = 4, D = 5;
    const volume = new Array(W * H * D).fill(1);
    for (let z = 0; z < D; z++) volume[1 + 1 * W + z * W * H] = 0;

    const expected = [{ dimension: 0, birth: 0, death: Infinity }];
    assert.deepStrictEqual(
      oracleCubicalPersistence([W, H, D], volume),
      expected,
      'oracle must reproduce the hand-computed answer'
    );
    assert.deepStrictEqual(
      sortedPairs(gudhi.computeCubicalPersistence([W, H, D], volume)),
      expected
    );

    gudhi.dispose();
  });

  test('seeded 3x4x5 volume matches the oracle under every axis permutation', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    for (const [W, H, D] of [[3, 4, 5], [5, 4, 3], [2, 3, 4]]) {
      const volume = seeded(W * H * D, W * 100 + H * 10 + D);
      assert.deepStrictEqual(
        sortedPairs(gudhi.computeCubicalPersistence([W, H, D], volume)),
        oracleCubicalPersistence([W, H, D], volume),
        `computeCubicalPersistence([${W}, ${H}, ${D}]) disagrees with the oracle`
      );
    }

    gudhi.dispose();
  });

  test('computeCubicalComplex3D orders its axes like the row-major volume', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const W = 3, H = 4, D = 5;
    const volume = seeded(W * H * D, 77);

    const viaWrapper = gudhi.computeCubicalComplex3D(volume, W, H, D);
    const viaGeneral = gudhi.computeCubicalComplex([W, H, D], volume);

    assert.strictEqual(viaWrapper.cells.length, viaGeneral.cells.length);
    for (let i = 0; i < viaWrapper.cells.length; i++) {
      assert.deepStrictEqual(
        [viaWrapper.cells[i], viaWrapper.dimensions[i], viaWrapper.filtrations[i]],
        [viaGeneral.cells[i], viaGeneral.dimensions[i], viaGeneral.filtrations[i]],
        `cell ${i} must match the [width, height, depth] general call`);
    }

    gudhi.dispose();
  });

  test('computeCubicalComplex2D orders its axes like the row-major image', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    const width = 11, height = 9;
    const image = seeded(width * height, 31);

    const viaWrapper = gudhi.computeCubicalComplex2D(image, width, height);
    const viaGeneral = gudhi.computeCubicalComplex([width, height], image);

    assert.strictEqual(viaWrapper.cells.length, viaGeneral.cells.length);
    for (let i = 0; i < viaWrapper.cells.length; i++) {
      assert.deepStrictEqual(
        [viaWrapper.cells[i], viaWrapper.dimensions[i], viaWrapper.filtrations[i]],
        [viaGeneral.cells[i], viaGeneral.dimensions[i], viaGeneral.filtrations[i]],
        `cell ${i} must match the [width, height] general call`);
    }

    gudhi.dispose();
  });
});


// ===========================================================================
// FROZEN BASELINES — these must not move
// ===========================================================================

/**
 * The V-construction (`computeCubicalPersistenceFromVertices2D`) never went
 * through GUDHI's bitmap: it was the hand-written primal/planar-dual path in
 * src/geom/vertex_cubical_persistence.hpp (the Rust core since 2026-10-05),
 * and it was already correct. These diagrams were recorded from the build
 * BEFORE the axis fix; a `null` death is an essential class.
 */
const FROZEN_V_CONSTRUCTION = [
  { width: 11, height: 9, seed: 1, pairs: [[0,0,7],[0,0,8],[0,0,9],[0,0,null],[0,1,7],[0,1,8],[0,1,8],[0,2,5],[0,2,8],[0,2,9],[0,2,10],[0,2,10],[0,3,7],[0,3,8],[0,4,8],[0,5,7],[0,5,8],[0,6,9],[0,8,12],[1,10,14],[1,10,15],[1,10,16],[1,11,15],[1,11,16],[1,11,16]] },
  { width: 9, height: 11, seed: 2, pairs: [[0,0,10],[0,0,10],[0,0,10],[0,0,null],[0,1,3],[0,1,7],[0,1,9],[0,1,10],[0,1,11],[0,2,8],[0,2,10],[0,3,7],[0,3,8],[0,3,9],[0,3,9],[0,5,8],[0,5,9],[0,6,15],[0,7,10],[0,7,11],[1,10,16],[1,11,15],[1,12,13],[1,12,15],[1,12,16],[1,15,16]] },
  { width: 4, height: 7, seed: 3, pairs: [[0,0,null],[0,3,11],[0,3,12],[0,4,6],[0,5,6],[0,5,7],[0,10,13],[1,13,15]] },
  { width: 7, height: 4, seed: 4, pairs: [[0,0,null],[0,2,9],[0,2,10],[0,2,14],[0,3,9],[0,4,9],[0,7,9],[1,15,16]] },
  { width: 6, height: 6, seed: 5, pairs: [[0,0,null],[0,1,6],[0,1,8],[0,1,8],[0,3,12],[0,8,11],[0,9,10],[1,7,16],[1,12,15],[1,12,16],[1,13,16]] },
];

/**
 * T-construction diagrams on SQUARE seeded images, recorded from the build
 * BEFORE the axis fix. On a square grid {height, width} == {width, height} up
 * to an exact transpose of the picture, and transposing a grid is a cellular
 * isomorphism, so the fix must not move a single one of these numbers.
 */
const FROZEN_SQUARE_T_CONSTRUCTION = [
  { n: 5, seed: 11, pairs: [[0,1,null],[0,2,6],[0,2,9],[1,9,14],[1,11,14],[1,11,16]] },
  { n: 6, seed: 5, pairs: [[0,0,null],[0,1,3],[0,1,6],[0,1,6],[0,8,9],[1,3,16],[1,9,12],[1,10,16],[1,11,15],[1,13,16]] },
  { n: 8, seed: 13, pairs: [[0,0,8],[0,0,null],[0,2,3],[0,4,8],[0,5,6],[0,6,9],[0,7,8],[0,8,12],[1,7,8],[1,8,10],[1,9,12],[1,10,14],[1,11,15],[1,12,16],[1,13,16],[1,15,16]] },
];

const expand = (pairs) => pairs
  .map(([dimension, birth, death]) => ({ dimension, birth, death: death === null ? Infinity : death }))
  .sort((a, b) => a.dimension - b.dimension || a.birth - b.birth || a.death - b.death);

describe('cubical baselines that must not move', () => {
  test('V-construction diagrams are unchanged, non-square grids included', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    for (const { width, height, seed, pairs } of FROZEN_V_CONSTRUCTION) {
      const values = seeded(width * height, seed);
      assert.deepStrictEqual(
        sortedPairs(gudhi.computeCubicalPersistenceFromVertices2D(values, width, height)),
        expand(pairs),
        `V-construction moved on ${width}x${height} (seed ${seed})`
      );
    }

    gudhi.dispose();
  });

  test('T-construction on square images is unchanged', async () => {
    const gudhi = new GudhiPersistentCohomology();
    await gudhi.initialize();

    for (const { n, seed, pairs } of FROZEN_SQUARE_T_CONSTRUCTION) {
      const image = seeded(n * n, seed);
      assert.deepStrictEqual(
        sortedPairs(gudhi.computeCubicalPersistence2D(image, n, n)),
        expand(pairs),
        `T-construction moved on the square ${n}x${n} image (seed ${seed})`
      );
      // ... and it was, and still is, the right answer.
      assert.deepStrictEqual(
        oracleCubicalPersistence([n, n], image),
        expand(pairs),
        `oracle disagrees with the frozen square ${n}x${n} baseline (seed ${seed})`
      );
    }

    gudhi.dispose();
  });
});
