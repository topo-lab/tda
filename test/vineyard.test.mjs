/**
 * vineyard(): the classes of a complex followed through a homotopy of its
 * values (Cohen-Steiner, Edelsbrunner and Morozov, SoCG 2006), against the
 * real WASM module.
 *
 * Oracle: persistence() of the same complex with the values of a frame, or
 * with the values interpolated at a time between two frames. The vines'
 * points off the diagonal must be that diagram, in every dimension. The
 * Rust tests (rust/tda-core/tests/vineyard.rs) compare the pairing with the
 * from-scratch reducer after every transposition; these check the binding,
 * the wrapper and the result's shape.
 *
 * cubicalVineyard(): at every image, cubicalPersistence() of that image.
 * ripsVineyard(): at every cloud, ripsPersistence() of that cloud (below
 * maxEdgeLength when it is finite), and the same vines as vineyard() on the
 * complex it returns with the clouds' Rips values.
 */
import { describe, test, before } from 'node:test';
import assert from 'node:assert';
import { cubicalComplex, cubicalPersistence, cubicalVineyard, load, persistence, ripsComplex, ripsPersistence, ripsVineyard, vineyard } from '@topolab/tda';

/** mulberry32 */
function rng(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/** The Rips value of every simplex of `complex` on the points `coords`. */
function ripsValues(complex, coords, d) {
  const out = new Float64Array(complex.filtrations.length);
  for (let i = 0; i < out.length; i++) {
    let v = 0;
    for (let a = complex.offsets[i]; a < complex.offsets[i + 1]; a++) {
      for (let b = a + 1; b < complex.offsets[i + 1]; b++) {
        let s = 0;
        for (let k = 0; k < d; k++) s += (coords[complex.vertices[a] * d + k] - coords[complex.vertices[b] * d + k]) ** 2;
        v = Math.max(v, Math.sqrt(s));
      }
    }
    out[i] = v;
  }
  return out;
}

/** The points of a diagram with death > birth as sorted [dimension, birth, death]. */
function sortedPoints(points) {
  return points
    .filter((p) => p[2] > p[1])
    .sort((p, q) => p[0] - q[0] || p[1] - q[1] || p[2] - q[2]);
}
function diagramPoints(diagram) {
  const out = [];
  diagram.pairs.forEach((p, dim) => {
    for (let i = 0; i < p.length; i += 2) out.push([dim, p[i], p[i + 1]]);
  });
  return sortedPoints(out);
}

/** The vineyard's points at `time`, by linear interpolation between knots. */
function vinePoints(V, time) {
  const out = [];
  for (let v = 0; v + 1 < V.offsets.length; v++) {
    let k = V.offsets[v];
    const end = V.offsets[v + 1];
    while (k + 1 < end && V.times[k + 1] <= time) k++;
    let birth = V.births[k];
    let death = V.deaths[k];
    if (k + 1 < end && V.times[k + 1] > V.times[k]) {
      const s = (time - V.times[k]) / (V.times[k + 1] - V.times[k]);
      const mix = (x, y) => (x === y ? x : (1 - s) * x + s * y);
      birth = mix(birth, V.births[k + 1]);
      death = mix(death, V.deaths[k + 1]);
    }
    out.push([V.dims[v], birth, death]);
  }
  return sortedPoints(out);
}

function assertClose(got, want, tolerance, message) {
  const far = (v) => v.filter((p) => p[2] - p[1] > 4 * tolerance);
  const [g, w] = [far(got), far(want)];
  assert.equal(g.length, w.length, `${message}: ${g.length} points, expected ${w.length}`);
  const left = w.slice();
  for (const p of g) {
    const i = left.findIndex((q) => q[0] === p[0] && Math.abs(q[1] - p[1]) <= tolerance && (q[2] === p[2] || Math.abs(q[2] - p[2]) <= tolerance));
    assert.ok(i >= 0, `${message}: no match for ${p}`);
    left.splice(i, 1);
  }
}

describe('vineyard', () => {
  before(async () => {
    await load();
  });

  test('two points exchanging their order: the worked example', () => {
    // Simplices [7], [-3] and the edge; the vertices swap values.
    const complex = { vertices: [7, -3, -3, 7], offsets: [0, 1, 2, 4], filtrations: [0, 1, 2] };
    const V = vineyard(complex, [[1, 0, 2]]);
    assert.ok(V.dims instanceof Uint8Array && V.offsets instanceof Uint32Array);
    assert.ok(V.times instanceof Float64Array && V.births instanceof Float64Array && V.deaths instanceof Float64Array);
    assert.ok(V.birthSimplices instanceof Uint32Array && V.deathSimplices instanceof Int32Array);
    assert.deepStrictEqual(Array.from(V.dims), [0, 0]);
    assert.deepStrictEqual(Array.from(V.offsets), [0, 3, 6]);
    // The class that dies: born with simplex 1 until the swap at 1/2, then with simplex 0.
    assert.deepStrictEqual(Array.from(V.times), [0, 0.5, 1, 0, 0.5, 1]);
    assert.deepStrictEqual(Array.from(V.births), [1, 0.5, 1, 0, 0.5, 0]);
    assert.deepStrictEqual(Array.from(V.deaths), [2, 2, 2, Infinity, Infinity, Infinity]);
    assert.deepStrictEqual(Array.from(V.birthSimplices), [1, 0, 0, 0, 1, 1]);
    assert.deepStrictEqual(Array.from(V.deathSimplices), [2, 2, 2, -1, -1, -1]);
    assert.equal(V.transpositions, 1);
    assert.equal(V.switches, 1);
    assert.equal(V.scale, 'value');
    assert.equal(V.coeff, 2);
    // Plain data: survives structuredClone whole.
    assert.deepStrictEqual(structuredClone(V), V);
    // The input is not changed.
    assert.deepStrictEqual(complex, { vertices: [7, -3, -3, 7], offsets: [0, 1, 2, 4], filtrations: [0, 1, 2] });
  });

  test('the vines are the diagrams, at the frames and between them (Rips, moving points)', () => {
    const random = rng(20261113);
    for (let round = 0; round < 12; round++) {
      const [n, d] = [8 + Math.floor(random() * 10), 2 + (round % 2)];
      const clouds = [];
      let coords = Float64Array.from({ length: n * d }, () => random());
      for (let m = 0; m < 3; m++) {
        clouds.push(coords);
        coords = coords.map((x) => x + 0.25 * (2 * random() - 1));
      }
      // One complex for every frame: all simplices up to dimension 2.
      const all = ripsComplex({ coords: clouds[0], d }, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
      const values = clouds.map((c) => ripsValues(all, c, d));
      const complex = { vertices: all.vertices, offsets: all.offsets, filtrations: values[0], scale: 'edgeLength' };
      const V = vineyard(complex, values.slice(1), { minPersistence: 0 });
      assert.equal(V.scale, 'edgeLength');
      assert.ok(V.switches <= V.transpositions);
      for (let m = 0; m < values.length; m++) {
        const want = diagramPoints(persistence({ ...complex, filtrations: values[m] }));
        assert.deepStrictEqual(vinePoints(V, m), want, `round ${round}, frame ${m}`);
      }
      for (let trial = 0; trial < 5; trial++) {
        const m = Math.floor(random() * (values.length - 1));
        const s = random();
        const mid = values[m].map((x, i) => (1 - s) * x + s * values[m + 1][i]);
        const want = diagramPoints(persistence({ ...complex, filtrations: mid }));
        assertClose(vinePoints(V, m + s), want, 1e-9, `round ${round}, time ${m + s}`);
      }
      // Every knot names simplices of the vine's dimension.
      for (let v = 0; v + 1 < V.offsets.length; v++) {
        for (let k = V.offsets[v]; k < V.offsets[v + 1]; k++) {
          const size = (i) => all.offsets[i + 1] - all.offsets[i];
          assert.equal(size(V.birthSimplices[k]) - 1, V.dims[v]);
          if (V.deathSimplices[k] >= 0) assert.equal(size(V.deathSimplices[k]) - 2, V.dims[v]);
          else assert.equal(V.deaths[k], Infinity);
          if (k > V.offsets[v]) assert.ok(V.times[k - 1] <= V.times[k]);
        }
      }
    }
  });

  test('ties: integer values, simplices level with their faces', () => {
    const random = rng(7);
    for (let round = 0; round < 20; round++) {
      const n = 5 + Math.floor(random() * 4);
      const coords = Float64Array.from({ length: n * 2 }, () => random());
      const all = ripsComplex({ coords, d: 2 }, { maxEdgeLength: Infinity, maxSimplexDim: 2 });
      // Lower-star values of an integer function on the vertices.
      const frame = () => {
        const g = Array.from({ length: n }, () => Math.floor(random() * 3));
        return Float64Array.from({ length: all.filtrations.length }, (_, i) => {
          let v = -Infinity;
          for (let a = all.offsets[i]; a < all.offsets[i + 1]; a++) v = Math.max(v, g[all.vertices[a]]);
          return v;
        });
      };
      const values = [frame(), frame(), frame()];
      const complex = { vertices: all.vertices, offsets: all.offsets, filtrations: values[0] };
      const V = vineyard(complex, [values[1], values[2]]);
      for (let m = 0; m < 3; m++) {
        const want = diagramPoints(persistence({ ...complex, filtrations: values[m] }));
        assert.deepStrictEqual(vinePoints(V, m), want, `round ${round}, frame ${m}`);
      }
      for (const time of [0.25, 0.5, 1.5, 1.75]) {
        const m = Math.floor(time);
        const s = time - m;
        const mid = values[m].map((x, i) => (1 - s) * x + s * values[m + 1][i]);
        const want = diagramPoints(persistence({ ...complex, filtrations: mid }));
        // Knots at crossings such as 1/3 are rounded: compare to within rounding.
        assertClose(vinePoints(V, time), want, 1e-9, `round ${round}, time ${time}`);
      }
    }
  });

  test('minPersistence leaves out the vines that stay short; no frame is the diagram', () => {
    const complex = { vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 0, 0] };
    // The edge is level with its vertices at time 0 and rises to 1.
    const all = vineyard(complex, [[0, 0, 1]]);
    assert.deepStrictEqual(Array.from(all.offsets), [0, 2, 4]);
    assert.deepStrictEqual(Array.from(all.deaths), [0, 1, Infinity, Infinity]);
    const long = vineyard(complex, [[0, 0, 1]], { minPersistence: 1 });
    assert.deepStrictEqual(Array.from(long.offsets), [0, 2]);
    assert.deepStrictEqual(Array.from(long.deaths), [Infinity, Infinity]);
    const still = vineyard({ ...complex, filtrations: [0, 0, 1] }, []);
    assert.deepStrictEqual(Array.from(still.offsets), [0, 1, 2]);
    assert.deepStrictEqual(Array.from(still.times), [0, 0]);
    assert.equal(still.transpositions, 0);
    const empty = vineyard({ vertices: [], offsets: [0], filtrations: [] }, [[]]);
    assert.deepStrictEqual(Array.from(empty.offsets), [0]);
    assert.equal(empty.dims.length, 0);
  });

  test('bad arguments', () => {
    const complex = { vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 0, 1] };
    assert.throws(() => vineyard(complex), { name: 'TypeError', message: 'frames must be an array of value arrays (Float64Array or arrays of numbers), got undefined' });
    assert.throws(() => vineyard(complex, Float64Array.of(0, 0, 1)), { name: 'TypeError', message: /^frames must be an array of value arrays/ });
    assert.throws(() => vineyard(complex, [0, 0, 1]), { name: 'TypeError', message: 'frames[0] must be a Float64Array or an array of numbers, got number 0' });
    assert.throws(() => vineyard(complex, [[0, 0]]), { name: 'RangeError', message: 'frames[0] must have one value per simplex (3), got 2' });
    assert.throws(() => vineyard(complex, [[0, '0', 1]]), { name: 'TypeError', message: 'frames[0][1] must be a number, got string 0' });
    assert.throws(() => vineyard(complex, [[0, 0, 1]], { minPersistence: -1 }), { name: 'RangeError' });
    assert.throws(() => vineyard(complex, [[0, 0, 1]], 3), { name: 'TypeError' });
    assert.throws(() => vineyard(complex, [[0, 2, 1]]), {
      name: 'RangeError',
      message: 'invalid input: frame 1 is not monotone: simplex 2 [0, 1] has the value 1, below the value 2 of its face [1] (simplex 1); a face must enter no later than its cofaces'
    });
    assert.throws(() => vineyard({ ...complex, filtrations: [0, 5, 1] }, []), {
      name: 'RangeError',
      message: 'invalid input: frame 0 is not monotone: simplex 2 [0, 1] has the value 1, below the value 5 of its face [1] (simplex 1); a face must enter no later than its cofaces'
    });
    assert.throws(() => vineyard(complex, [[0, 0, Infinity]]), {
      name: 'RangeError',
      message: 'invalid input: frame 1: the value of simplex 2 is inf; every value must be finite'
    });
    assert.throws(() => vineyard(complex, [[0, NaN, 1]]), { name: 'RangeError', message: /frame 1: the value of simplex 1 is NaN/ });
    // What persistence() refuses of the complex itself, vineyard() refuses.
    assert.throws(() => vineyard({ vertices: [0, 0, 1], offsets: [0, 1, 3], filtrations: [0, 1] }, []), { name: 'RangeError', message: /the complex is not closed/ });
    assert.throws(() => vineyard(null, []), { name: 'TypeError' });
  });
});

/** A walk of `count` clouds of `n` points in `d` dimensions, steps up to `step`. */
function walk(random, n, d, count, step) {
  const clouds = [];
  let coords = Float64Array.from({ length: n * d }, () => random());
  for (let m = 0; m < count; m++) {
    clouds.push({ coords, d });
    coords = coords.map((x) => x + step * (2 * random() - 1));
  }
  return clouds;
}

describe('cubicalVineyard', () => {
  before(async () => {
    await load();
  });

  test('the vines are the cubical diagrams at every image; cells are bitmap positions', () => {
    const random = rng(20261125);
    for (let round = 0; round < 16; round++) {
      const shape = round % 4 === 3 ? [2, 3, 2] : [2 + Math.floor(random() * 5), 2 + Math.floor(random() * 5)];
      const size = shape.reduce((a, b) => a * b, 1);
      const ties = round % 2 === 0;
      const images = [];
      for (let m = 0; m < 3; m++) {
        images.push({ shape, values: Float64Array.from({ length: size }, () => (ties ? Math.floor(random() * 4) : random())) });
      }
      const V = cubicalVineyard(images);
      assert.ok(V.birthCells instanceof Uint32Array && V.deathCells instanceof Int32Array);
      assert.deepStrictEqual(V.shape, shape);
      assert.equal(V.scale, 'value');
      assert.equal(V.coeff, 2);
      assert.ok(V.switches <= V.transpositions);
      for (let m = 0; m < images.length; m++) {
        const want = diagramPoints(cubicalPersistence(images[m]));
        assert.deepStrictEqual(vinePoints(V, m), want, `round ${round}, image ${m}`);
      }
      // At every frame knot the births and deaths are the values of the
      // named cells in that image's cubical complex.
      const valueAt = images.map((image) => {
        const c = cubicalComplex(image);
        const map = new Map();
        c.cells.forEach((p, k) => map.set(p, c.filtrations[k]));
        return map;
      });
      for (let v = 0; v + 1 < V.offsets.length; v++) {
        for (let k = V.offsets[v]; k < V.offsets[v + 1]; k++) {
          const t = V.times[k];
          if (t !== Math.round(t)) continue;
          assert.equal(V.births[k], valueAt[t].get(V.birthCells[k]), `round ${round}, vine ${v}, knot ${k}`);
          if (V.deathCells[k] >= 0) assert.equal(V.deaths[k], valueAt[t].get(V.deathCells[k]));
          else assert.equal(V.deaths[k], Infinity);
        }
      }
    }
  });

  test('one image: the diagram; minPersistence', () => {
    const image = { shape: [3, 3], values: Float64Array.of(0, 5, 0, 5, 9, 5, 0, 5, 0) };
    const V = cubicalVineyard([image]);
    assert.equal(V.transpositions, 0);
    assert.deepStrictEqual(Array.from(V.times), Array(V.dims.length).fill(0));
    assert.deepStrictEqual(vinePoints(V, 0), diagramPoints(cubicalPersistence(image)));
    const long = cubicalVineyard([image], { minPersistence: 5 });
    assert.ok(long.dims.length < V.dims.length);
    for (let v = 0; v < long.dims.length; v++) assert.ok(long.deaths[long.offsets[v]] - long.births[long.offsets[v]] > 5);
  });

  test('bad arguments', () => {
    const a = { shape: [2, 2], values: Float64Array.of(0, 1, 2, 3) };
    assert.throws(() => cubicalVineyard(), { name: 'TypeError', message: 'images must be an array of images { values: Float64Array, shape: number[] }, got undefined' });
    assert.throws(() => cubicalVineyard(a.values), { name: 'TypeError', message: /^images must be an array of images/ });
    assert.throws(() => cubicalVineyard([]), { name: 'RangeError', message: 'images must hold at least one image, got none' });
    for (const length of [0.5, -1, NaN, Infinity]) {
      assert.throws(() => cubicalVineyard({ 0: a, length }), { name: 'TypeError', message: /^images must be an array of images/ }, String(length));
      assert.throws(() => ripsVineyard({ 0: { coords: Float64Array.of(0, 0), d: 2 }, length }), { name: 'TypeError', message: /^clouds must be an array/ }, String(length));
      assert.throws(() => vineyard({ vertices: [0], offsets: [0, 1], filtrations: [0] }, { length }), { name: 'TypeError', message: /^frames must be an array/ }, String(length));
    }
    assert.throws(() => cubicalVineyard([a, { shape: [4], values: a.values }]), {
      name: 'RangeError',
      message: 'images[1].shape must be the shape of images[0] ([2, 2]), got [4]'
    });
    assert.throws(() => cubicalVineyard([a, { shape: [2, 2], values: Float64Array.of(0, 1, 2) }]), { name: 'RangeError', message: /^images\[1\]\.values/ });
    assert.throws(() => cubicalVineyard([a, { shape: [2, 2], values: [0, 1, 2, 3] }]), { name: 'TypeError', message: /^images\[1\]\.values must be a Float64Array/ });
    assert.throws(() => cubicalVineyard([a, { shape: [2, 2], values: Float64Array.of(0, 1, NaN, 3) }]), { name: 'RangeError', message: /^images\[1\]\.values/ });
    assert.throws(() => cubicalVineyard([a], { minPersistence: -1 }), { name: 'RangeError' });
  });
});

describe('ripsVineyard', () => {
  before(async () => {
    await load();
  });

  test('the vines are the Rips diagrams at every cloud, and vineyard() on the returned complex', () => {
    const random = rng(1125);
    for (let round = 0; round < 12; round++) {
      const d = 2 + (round % 2);
      const n = 6 + Math.floor(random() * 8);
      const maxDim = round % 3 === 2 ? 2 : 1;
      const clouds = walk(random, n, d, 3, 0.2);
      const R = ripsVineyard(clouds, { maxDim });
      assert.equal(R.scale, 'edgeLength');
      assert.equal(R.complex.scale, 'edgeLength');
      assert.ok(Array.from(R.dims).every((k) => k <= maxDim));
      // The complex is every simplex up to maxDim + 1, at its values in clouds[0].
      const all = ripsComplex(clouds[0], { maxEdgeLength: Infinity, maxSimplexDim: maxDim + 1 });
      assert.deepStrictEqual(R.complex.vertices, all.vertices);
      assert.deepStrictEqual(R.complex.offsets, all.offsets);
      assert.deepStrictEqual(R.complex.filtrations, all.filtrations);
      for (let m = 0; m < clouds.length; m++) {
        const want = diagramPoints(ripsPersistence(clouds[m], { maxDim }));
        assert.deepStrictEqual(vinePoints(R, m), want, `round ${round}, cloud ${m}`);
      }
      // The same vines as vineyard() with the Rips values of every cloud.
      const values = clouds.map((c) => ripsValues(R.complex, c.coords, d));
      const V = vineyard(R.complex, values.slice(1));
      const cut = V.dims.findIndex((k) => k > maxDim);
      const vines = cut < 0 ? V.dims.length : cut;
      const knots = V.offsets[vines];
      assert.deepStrictEqual(R.dims, V.dims.slice(0, vines));
      assert.deepStrictEqual(R.offsets, V.offsets.slice(0, vines + 1));
      for (const key of ['times', 'births', 'deaths', 'birthSimplices', 'deathSimplices']) {
        assert.deepStrictEqual(R[key], V[key].slice(0, knots), `round ${round}: ${key}`);
      }
      assert.equal(R.transpositions, V.transpositions);
    }
  });

  test('maxEdgeLength: exact below the threshold', () => {
    const random = rng(42);
    for (let round = 0; round < 12; round++) {
      const d = 2;
      const clouds = walk(random, 10 + Math.floor(random() * 10), d, 3, 0.15);
      const L = 0.25 + 0.3 * random();
      const R = ripsVineyard(clouds, { maxEdgeLength: L });
      const full = ripsVineyard(clouds);
      assert.ok(R.complex.filtrations.length <= full.complex.filtrations.length);
      for (let m = 0; m < clouds.length; m++) {
        const below = (points) => points.filter((p) => p[2] < L);
        const want = below(diagramPoints(ripsPersistence(clouds[m], { maxEdgeLength: L })));
        assert.deepStrictEqual(below(vinePoints(R, m)), want, `round ${round}, cloud ${m}`);
        // The classes created below the threshold that persist past it are
        // created at the same values.
        const past = (points) => points.filter((p) => p[1] < L && p[2] >= L).map((p) => [p[0], p[1]]);
        assert.deepStrictEqual(past(vinePoints(R, m)), past(diagramPoints(ripsPersistence(clouds[m], { maxEdgeLength: L }))));
      }
      // Between two clouds: below the threshold, the vines of every simplex.
      for (let m = 0; m + 1 < clouds.length; m++) {
        for (const s of [0.25, 0.5, 0.8]) {
          const below = (points) => points.filter((p) => p[2] < L);
          assertClose(below(vinePoints(R, m + s)), below(vinePoints(full, m + s)), 1e-9, `round ${round}, time ${m + s}`);
        }
      }
    }
  });

  test('one cloud, one point', () => {
    const R = ripsVineyard([{ coords: Float64Array.of(0.5, 0.5), d: 2 }]);
    assert.deepStrictEqual(Array.from(R.dims), [0]);
    assert.deepStrictEqual(Array.from(R.deaths), [Infinity]);
    assert.deepStrictEqual(Array.from(R.complex.filtrations), [0]);
    assert.deepStrictEqual(structuredClone(R), R);
  });

  test('bad arguments', () => {
    const a = { coords: Float64Array.of(0, 0, 1, 0), d: 2 };
    assert.throws(() => ripsVineyard(), { name: 'TypeError', message: 'clouds must be an array of point clouds { coords: Float64Array, d: number }, got undefined' });
    assert.throws(() => ripsVineyard([]), { name: 'RangeError', message: 'clouds must hold at least one point cloud, got none' });
    assert.throws(() => ripsVineyard([a, { coords: Float64Array.of(0, 0, 1), d: 3 }]), {
      name: 'RangeError',
      message: 'clouds[1] must have the 2 points of 2 coordinates of clouds[0], got 1 points of 3'
    });
    assert.throws(() => ripsVineyard([a, { coords: Float64Array.of(0, 0), d: 2 }]), { name: 'RangeError', message: /^clouds\[1\] must have the 2 points/ });
    assert.throws(() => ripsVineyard([a, { coords: Float64Array.of(0, 0, 1, NaN), d: 2 }]), { name: 'RangeError', message: /^clouds\[1\]\.coords/ });
    assert.throws(() => ripsVineyard([a, [0, 0, 1, 0]]), { name: 'TypeError', message: /^clouds\[1\] must be a point cloud/ });
    assert.throws(() => ripsVineyard([a], { maxDim: 10 }), { name: 'RangeError', message: /maxDim/ });
    assert.throws(() => ripsVineyard([a], { maxEdgeLength: -1 }), { name: 'RangeError', message: /maxEdgeLength/ });
    assert.throws(() => ripsVineyard([a], { minPersistence: -1 }), { name: 'RangeError' });
  });
});

describe('vineyards over Z/p', () => {
  before(async () => {
    await load();
  });

  /** Minimal 6-vertex triangulation of RP^2 (6 vertices, 15 edges, 10 triangles). */
  function rp2Complex() {
    const triangles = [
      [0, 1, 2], [0, 1, 3], [0, 2, 4], [0, 3, 5], [0, 4, 5],
      [1, 2, 5], [1, 3, 4], [1, 4, 5], [2, 3, 4], [2, 3, 5]
    ];
    const byKey = new Map();
    for (const t of triangles) {
      for (let mask = 1; mask < 8; mask++) {
        const verts = t.filter((_, i) => mask & (1 << i));
        byKey.set(verts.join(','), verts);
      }
    }
    const faces = [...byKey.values()].sort((a, b) => a.length - b.length || a.join(',').localeCompare(b.join(',')));
    const vertices = [];
    const offsets = [0];
    for (const f of faces) {
      vertices.push(...f);
      offsets.push(vertices.length);
    }
    return { faces, vertices: Int32Array.from(vertices), offsets: Uint32Array.from(offsets) };
  }

  test('RP^2 homotopy: Z/2 and odd-prime vineyards differ and match persistence() at and between frames', () => {
    const { faces, vertices, offsets } = rp2Complex();
    const indexByKey = new Map(faces.map((f, i) => [f.join(','), i]));
    const random = rng(2922026);
    const makeFrame = () => {
      const vals = new Float64Array(faces.length);
      for (let len = 1; len <= 3; len++) {
        for (let i = 0; i < faces.length; i++) {
          const f = faces[i];
          if (f.length !== len) continue;
          let base = len - 1;
          if (len > 1) {
            for (let drop = 0; drop < len; drop++) {
              const facet = f.filter((_, j) => j !== drop).join(',');
              base = Math.max(base, vals[indexByKey.get(facet)]);
            }
          }
          vals[i] = base + 0.1 + 0.8 * random();
        }
      }
      return vals;
    };
    const frames = [makeFrame(), makeFrame(), makeFrame()];
    const complex = { vertices, offsets, filtrations: frames[0] };

    const over2 = vineyard(complex, frames.slice(1), { coeff: 2 });
    const over3 = vineyard(complex, frames.slice(1), { coeff: 3 });
    const over5 = vineyard(complex, frames.slice(1), { coeff: 5 });
    const overMax = vineyard(complex, frames.slice(1), { coeff: 2147483647 });

    assert.equal(over2.coeff, 2);
    assert.equal(over3.coeff, 3);
    assert.equal(over5.coeff, 5);
    assert.equal(overMax.coeff, 2147483647);

    const essentialDims = (V) => {
      const out = [];
      for (let v = 0; v < V.dims.length; v++) {
        if (V.deaths[V.offsets[v]] === Infinity) out.push(V.dims[v]);
      }
      return out.sort((a, b) => a - b);
    };
    assert.deepStrictEqual(essentialDims(over2), [0, 1, 2]);
    assert.deepStrictEqual(essentialDims(over3), [0]);
    assert.deepStrictEqual(essentialDims(over5), [0]);
    assert.deepStrictEqual(essentialDims(overMax), [0]);

    for (const [coeff, V] of [[2, over2], [3, over3], [5, over5], [2147483647, overMax]]) {
      for (let m = 0; m < frames.length; m++) {
        const want = diagramPoints(persistence({ ...complex, filtrations: frames[m] }, { coeff }));
        assert.deepStrictEqual(vinePoints(V, m), want, `RP2 Z/${coeff} frame ${m}`);
      }
      for (const time of [0.25, 0.5, 0.75, 1.3, 1.7]) {
        const m = Math.floor(time);
        const s = time - m;
        const mid = frames[m].map((x, i) => (1 - s) * x + s * frames[m + 1][i]);
        const want = diagramPoints(persistence({ ...complex, filtrations: mid }, { coeff }));
        assertClose(vinePoints(V, time), want, 1e-9, `RP2 Z/${coeff} time ${time}`);
      }
    }
    assert.notDeepStrictEqual(vinePoints(over2, 0.5), vinePoints(over3, 0.5));
  });

  test('cubicalVineyard and ripsVineyard over Z/3, Z/5 and Z/2147483647', () => {
    const random = rng(314159);
    const shape = [2, 3, 2];
    const size = shape.reduce((a, b) => a * b, 1);
    const images = [0, 1, 2].map(() => ({
      shape,
      values: Float64Array.from({ length: size }, () => random())
    }));
    const clouds = walk(random, 8, 3, 3, 0.2);

    for (const coeff of [3, 5, 2147483647]) {
      const C = cubicalVineyard(images, { coeff });
      assert.equal(C.coeff, coeff);
      for (let m = 0; m < images.length; m++) {
        assert.deepStrictEqual(vinePoints(C, m), diagramPoints(cubicalPersistence(images[m], { coeff })), `cubical Z/${coeff} image ${m}`);
      }

      const R = ripsVineyard(clouds, { maxDim: 2, coeff });
      assert.equal(R.coeff, coeff);
      for (let m = 0; m < clouds.length; m++) {
        assert.deepStrictEqual(vinePoints(R, m), diagramPoints(ripsPersistence(clouds[m], { maxDim: 2, coeff })), `rips Z/${coeff} cloud ${m}`);
      }
    }
  });

  test('bad coeff values match persistence() errors', () => {
    const complex = { vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 0, 1] };
    const image = { shape: [2, 2], values: Float64Array.of(0, 1, 2, 3) };
    const cloud = { coords: Float64Array.of(0, 0, 1, 0), d: 2 };
    const fns = [
      ['vineyard', (coeff) => vineyard(complex, [[0, 0, 1]], { coeff })],
      ['cubicalVineyard', (coeff) => cubicalVineyard([image], { coeff })],
      ['ripsVineyard', (coeff) => ripsVineyard([cloud], { coeff })]
    ];
    for (const bad of [-2, 0, 1, 4, 2.5, NaN, Infinity, 2147483659, 2 ** 31, '3']) {
      let want;
      try {
        persistence(complex, { coeff: bad });
      } catch (e) {
        want = { name: e.name, message: e.message };
      }
      assert.ok(want, `persistence should reject ${String(bad)}`);
      for (const [name, fn] of fns) {
        assert.throws(() => fn(bad), want, `${name} with coeff=${String(bad)}`);
      }
    }
  });
});
