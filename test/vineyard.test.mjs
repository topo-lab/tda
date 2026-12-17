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

/** The vineyard's points at `time`, by linear interpolation between breakpoints. */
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
      // Every breakpoint names simplices of the vine's dimension.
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
        // Breakpoints at crossings such as 1/3 are rounded: compare to within rounding.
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
      // At every frame breakpoint the births and deaths are the values of the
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
          assert.equal(V.births[k], valueAt[t].get(V.birthCells[k]), `round ${round}, vine ${v}, breakpoint ${k}`);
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
      const breakpoints = V.offsets[vines];
      assert.deepStrictEqual(R.dims, V.dims.slice(0, vines));
      assert.deepStrictEqual(R.offsets, V.offsets.slice(0, vines + 1));
      for (const key of ['times', 'births', 'deaths', 'birthSimplices', 'deathSimplices']) {
        assert.deepStrictEqual(R[key], V[key].slice(0, breakpoints), `round ${round}: ${key}`);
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

// ---------------------------------------------------------------------------
// Representative cycles at chosen times
// ---------------------------------------------------------------------------

/** Modular normalization into [0, p) using BigInt for exact large-prime math. */
function modNorm(x, p) {
  const r = BigInt(x) % p;
  return r < 0n ? r + p : r;
}

function modInv(a, p) {
  let [t, newT] = [0n, 1n];
  let [r, newR] = [p, a];
  while (newR !== 0n) {
    const q = r / newR;
    [t, newT] = [newT, t - q * newT];
    [r, newR] = [newR, r - q * newR];
  }
  assert.equal(r, 1n);
  return t < 0n ? t + p : t;
}

/** Sparse column-echelon basis over Z/p (rows as integer keys, values in 1..p-1). */
class BasisZp {
  constructor(p) {
    this.p = BigInt(p);
    this.pivots = new Map();
  }
  reduce(col) {
    const cur = new Map(col);
    const p = this.p;
    while (cur.size > 0) {
      let low = -1;
      for (const k of cur.keys()) if (k > low) low = k;
      const piv = this.pivots.get(low);
      if (!piv) break;
      const factor = (p - cur.get(low)) % p;
      for (const [r, pv] of piv) {
        const next = ((cur.get(r) ?? 0n) + factor * pv) % p;
        if (next === 0n) cur.delete(r);
        else cur.set(r, next);
      }
    }
    return cur;
  }
  inSpan(col) {
    return this.reduce(col).size === 0;
  }
  insert(col) {
    const r = this.reduce(col);
    if (r.size === 0) return false;
    let low = -1;
    for (const k of r.keys()) if (k > low) low = k;
    const inv = modInv(r.get(low), this.p);
    for (const [k, v] of r) r.set(k, (v * inv) % this.p);
    this.pivots.set(low, r);
    return true;
  }
  get rank() {
    return this.pivots.size;
  }
}

/** Build a simplicial cellular oracle from flat vertices/offsets and per-frame values. */
function simplicialOracle(vertices, offsets, frames) {
  const n = offsets.length - 1;
  const byKey = new Map();
  const sorted = [];
  for (let i = 0; i < n; i++) {
    const s = Array.from(vertices.slice(offsets[i], offsets[i + 1])).sort((a, b) => a - b);
    byKey.set(s.join(','), i);
    sorted.push(s);
  }
  const dims = new Map();
  const boundaries = new Map();
  for (let i = 0; i < n; i++) {
    const s = sorted[i];
    dims.set(i, s.length - 1);
    const bd = [];
    if (s.length > 1) {
      for (let j = 0; j < s.length; j++) {
        const facet = s.filter((_, idx) => idx !== j).join(',');
        bd.push([byKey.get(facet), j % 2 === 0 ? 1 : -1]);
      }
    }
    boundaries.set(i, bd);
  }
  const valueAt = (cell, t) => {
    if (frames.length === 1) return frames[0][cell];
    const last = frames.length - 1;
    const m = Math.min(Math.floor(t), last - 1);
    const s = t - m;
    if (s === 0) return frames[m][cell];
    if (s === 1) return frames[m + 1][cell];
    return (1 - s) * frames[m][cell] + s * frames[m + 1][cell];
  };
  return { dims, boundaries, valueAt };
}

/** Build a T-construction cubical cellular oracle keyed by bitmap position. */
function cubicalOracle(images) {
  const shape = images[0].shape;
  // Core order: axis 0 fastest = shape reversed.
  const extents = [...shape].reverse();
  const mult = [];
  let total = 1;
  for (const s of extents) {
    mult.push(total);
    total *= 2 * s + 1;
  }
  const dims = new Map();
  const boundaries = new Map();
  for (let pos = 0; pos < total; pos++) {
    let rest = pos;
    const openAxes = [];
    for (let a = mult.length - 1; a >= 1; a--) {
      const c = Math.floor(rest / mult[a]);
      rest -= c * mult[a];
      if (c % 2 === 1) openAxes.push(a);
    }
    if (rest % 2 === 1) openAxes.push(0);
    openAxes.sort((a, b) => a - b);
    dims.set(pos, openAxes.length);
    const bd = [];
    for (let i = 0; i < openAxes.length; i++) {
      const stride = mult[openAxes[i]];
      const sgn = i % 2 === 0 ? 1 : -1;
      bd.push([pos + stride, sgn], [pos - stride, -sgn]);
    }
    boundaries.set(pos, bd);
  }
  const maps = images.map((img) => {
    const c = cubicalComplex(img);
    const m = new Map();
    for (let i = 0; i < c.cells.length; i++) m.set(c.cells[i], c.filtrations[i]);
    return m;
  });
  const valueAt = (cell, t) => {
    if (maps.length === 1) return maps[0].get(cell);
    const last = maps.length - 1;
    const m = Math.min(Math.floor(t), last - 1);
    const s = t - m;
    if (s === 0) return maps[m].get(cell);
    if (s === 1) return maps[m + 1].get(cell);
    return (1 - s) * maps[m].get(cell) + s * maps[m + 1].get(cell);
  };
  return { dims, boundaries, valueAt };
}

function boundaryCol(oracle, cell, p) {
  const col = new Map();
  for (const [f, sgn] of oracle.boundaries.get(cell)) {
    const next = ((col.get(f) ?? 0n) + modNorm(sgn, p)) % p;
    if (next === 0n) col.delete(f);
    else col.set(f, next);
  }
  return col;
}

/**
 * Verifies every mathematical and structural requirement of vineyard representatives:
 * types, ordering, completeness, coefficient range (-p/2, p/2], cycle (bd = 0 mod p),
 * birth bound & creator containment, finite bounding chain <= death, and homology
 * independence (rank mod p against boundaries at birth).
 */
function verifyRepresentatives(oracle, V, reqTimes, reqDims, coeff, ctx, isCubical = false) {
  const reps = V.representatives;
  assert.ok(reps, `${ctx}: representatives missing`);
  assert.ok(reps.times instanceof Float64Array, `${ctx}: times type`);
  assert.ok(reps.vines instanceof Uint32Array, `${ctx}: vines type`);
  assert.ok(reps.dims instanceof Uint8Array, `${ctx}: dims type`);
  assert.ok(reps.births instanceof Float64Array, `${ctx}: births type`);
  assert.ok(reps.deaths instanceof Float64Array, `${ctx}: deaths type`);
  assert.ok(reps.offsets instanceof Uint32Array, `${ctx}: offsets type`);
  assert.ok(reps.cells instanceof Uint32Array, `${ctx}: cells type`);
  assert.ok(reps.coefficients instanceof Int32Array, `${ctx}: coefficients type`);

  const count = reps.vines.length;
  assert.equal(reps.times.length, count);
  assert.equal(reps.dims.length, count);
  assert.equal(reps.births.length, count);
  assert.equal(reps.deaths.length, count);
  assert.equal(reps.offsets.length, count + 1);
  assert.equal(reps.offsets[0], 0);
  assert.equal(reps.offsets[count], reps.cells.length);
  assert.equal(reps.cells.length, reps.coefficients.length);

  const p = BigInt(coeff);
  const birthArr = isCubical ? V.birthCells : V.birthSimplices;
  const deathArr = isCubical ? V.deathCells : V.deathSimplices;
  const dimSet = reqDims === undefined ? null : new Set(reqDims);

  const activeBreakpoint = (v, t) => {
    let k = V.offsets[v];
    const end = V.offsets[v + 1];
    while (k + 1 < end && V.times[k + 1] <= t) k++;
    return k;
  };

  let cursor = 0;
  for (let ti = 0; ti < reqTimes.length; ti++) {
    const t = reqTimes[ti] + 0;
    const isFrame = Number.isInteger(t);
    const tolFor = (val) => (isFrame ? 0 : 1e-12 * (1 + Math.abs(val)));

    const expected = [];
    for (let v = 0; v < V.dims.length; v++) {
      const dim = V.dims[v];
      if (dimSet && !dimSet.has(dim)) continue;
      const k = activeBreakpoint(v, t);
      const bc = birthArr[k];
      const dc = deathArr[k];
      const birth = oracle.valueAt(bc, t);
      const death = dc < 0 ? Infinity : oracle.valueAt(dc, t);
      if (death > birth) expected.push({ v, dim, bc, dc, birth, death });
    }

    const byDim = new Map();
    for (let idx = 0; idx < expected.length; idx++) {
      const r = cursor + idx;
      const exp = expected[idx];
      assert.equal(reps.times[r], t, `${ctx}: time at rep ${r}`);
      assert.equal(reps.vines[r], exp.v, `${ctx}: vine at rep ${r}`);
      assert.equal(reps.dims[r], exp.dim, `${ctx}: dim at rep ${r}`);
      assert.ok(Math.abs(reps.births[r] - exp.birth) <= tolFor(exp.birth), `${ctx}: birth at rep ${r}`);
      if (exp.dc < 0) assert.equal(reps.deaths[r], Infinity);
      else assert.ok(Math.abs(reps.deaths[r] - exp.death) <= tolFor(exp.death), `${ctx}: death at rep ${r}`);

      const s = reps.offsets[r];
      const e = reps.offsets[r + 1];
      assert.ok(e > s, `${ctx}: empty cycle at rep ${r}`);

      const cycle = new Map();
      const bd = new Map();
      let hasCreator = false;
      const birthBound = reps.births[r] + tolFor(reps.births[r]);
      for (let j = s; j < e; j++) {
        const cell = reps.cells[j];
        const coef = reps.coefficients[j];
        if (j > s) assert.ok(reps.cells[j - 1] < cell, `${ctx}: unsorted cells at rep ${r}`);
        if (coeff === 2) {
          assert.equal(coef, 1, `${ctx}: Z/2 coefficient must be 1`);
        } else {
          const half = Math.floor(coeff / 2);
          assert.ok(coef !== 0 && coef >= -half && coef <= half, `${ctx}: coef ${coef} out of (-p/2, p/2]`);
        }
        assert.equal(oracle.dims.get(cell), exp.dim, `${ctx}: wrong cell dim`);
        const val = oracle.valueAt(cell, t);
        assert.ok(val <= birthBound, `${ctx}: cell ${cell} val ${val} > birth ${reps.births[r]} at t=${t}`);
        if (cell === exp.bc) hasCreator = true;

        const cm = modNorm(coef, p);
        cycle.set(cell, cm);
        for (const [f, sgn] of oracle.boundaries.get(cell)) {
          const term = (cm * modNorm(sgn, p)) % p;
          const next = ((bd.get(f) ?? 0n) + term) % p;
          if (next === 0n) bd.delete(f);
          else bd.set(f, next);
        }
      }
      assert.ok(hasCreator, `${ctx}: cycle lacks creator ${exp.bc} at t=${t}`);
      assert.equal(bd.size, 0, `${ctx}: non-zero boundary mod ${coeff} at t=${t}`);

      if (exp.dc >= 0) {
        const deathBound = reps.deaths[r] + tolFor(reps.deaths[r]);
        const bdBasis = new BasisZp(coeff);
        for (const [cell, d] of oracle.dims) {
          if (d === exp.dim + 1 && oracle.valueAt(cell, t) <= deathBound) {
            bdBasis.insert(boundaryCol(oracle, cell, p));
          }
        }
        assert.ok(bdBasis.inSpan(cycle), `${ctx}: finite rep ${r} not a boundary at death ${reps.deaths[r]}`);
      }

      if (!byDim.has(exp.dim)) byDim.set(exp.dim, []);
      byDim.get(exp.dim).push({ birth: reps.births[r], death: reps.deaths[r], cycle });
    }

    // Homology independence at every birth level w in each dimension.
    for (const [dim, list] of byDim) {
      const levels = [...new Set(list.map((x) => x.birth))].sort((a, b) => a - b);
      for (const w of levels) {
        const wtol = tolFor(w);
        const basis = new BasisZp(coeff);
        for (const [cell, d] of oracle.dims) {
          if (d === dim + 1 && oracle.valueAt(cell, t) <= w) {
            basis.insert(boundaryCol(oracle, cell, p));
          }
        }
        const baseRank = basis.rank;
        let alive = 0;
        for (const item of list) {
          if (item.birth <= w && item.death > w + wtol) {
            alive++;
            assert.ok(basis.insert(item.cycle), `${ctx}: dependent cycle at t=${t}, dim=${dim}, w=${w}`);
          }
        }
        assert.equal(basis.rank, baseRank + alive, `${ctx}: rank mismatch at t=${t}, dim=${dim}, w=${w}`);
      }
    }

    cursor += expected.length;
  }
  assert.equal(cursor, count, `${ctx}: trailing representatives`);
}

describe('vineyard representatives', () => {
  before(async () => {
    await load();
  });

  test('worked example: representatives present only when requested, exact cycles and structuredClone', () => {
    const complex = { vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 1, 2] };
    const without = vineyard(complex, [[1, 0, 2]]);
    assert.equal('representatives' in without, false);

    const V = vineyard(complex, [[1, 0, 2]], { representatives: { times: [0, 0.5, 1] } });
    assert.deepStrictEqual(structuredClone(V), V);
    const r = V.representatives;
    assert.deepStrictEqual(Array.from(r.times), [0, 0, 0.5, 0.5, 1, 1]);
    assert.deepStrictEqual(Array.from(r.vines), [0, 1, 0, 1, 0, 1]);
    assert.deepStrictEqual(Array.from(r.dims), [0, 0, 0, 0, 0, 0]);
    assert.deepStrictEqual(Array.from(r.births), [1, 0, 0.5, 0.5, 1, 0]);
    assert.deepStrictEqual(Array.from(r.deaths), [2, Infinity, 2, Infinity, 2, Infinity]);
    assert.deepStrictEqual(Array.from(r.offsets), [0, 2, 3, 5, 6, 8, 9]);
    // Finite H0 cycle is the boundary of edge [0, 1]; essential H0 is the older vertex (0 before 0.5, 1 at/after 0.5).
    assert.deepStrictEqual(Array.from(r.cells), [0, 1, 0, 0, 1, 1, 0, 1, 1]);
    assert.deepStrictEqual(Array.from(r.coefficients), [1, 1, 1, 1, 1, 1, 1, 1, 1]);

    const oracle = simplicialOracle(complex.vertices, complex.offsets, [complex.filtrations, [1, 0, 2]]);
    verifyRepresentatives(oracle, V, [0, 0.5, 1], undefined, 2, 'worked Z/2');

    // Over Z/3: finite H0 cycle carries opposite signs +1, -1 (in (-3/2, 3/2]).
    const V3 = vineyard(complex, [[1, 0, 2]], { coeff: 3, representatives: { times: [0, 0.5, 1] } });
    verifyRepresentatives(oracle, V3, [0, 0.5, 1], undefined, 3, 'worked Z/3');
  });

  test('simplicial vineyard: RP^2 torsion + hollow sphere & loops over Z/2, Z/3 and Z/2147483647 at frames, interior and switch times', () => {
    // 1. RP^2 triangulation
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
    const indexByKey = new Map(faces.map((f, i) => [f.join(','), i]));
    const random = rng(29299);
    const makeFrame = (faceList, idxMap) => {
      const vals = new Float64Array(faceList.length);
      for (let len = 1; len <= 3; len++) {
        for (let i = 0; i < faceList.length; i++) {
          const f = faceList[i];
          if (f.length !== len) continue;
          let base = 0;
          if (len > 1) {
            for (let drop = 0; drop < len; drop++) {
              const facet = f.filter((_, j) => j !== drop).join(',');
              base = Math.max(base, vals[idxMap.get(facet)]);
            }
          }
          vals[i] = base + 0.1 + random();
        }
      }
      return vals;
    };
    const frames = [makeFrame(faces, indexByKey), makeFrame(faces, indexByKey), makeFrame(faces, indexByKey)];
    const complex = { vertices: Int32Array.from(vertices), offsets: Uint32Array.from(offsets), filtrations: frames[0] };
    const oracle = simplicialOracle(complex.vertices, complex.offsets, frames);

    for (const coeff of [2, 3, 2147483647]) {
      const base = vineyard(complex, frames.slice(1), { coeff });
      const switches = [...new Set(Array.from(base.times).filter((t) => !Number.isInteger(t)))].sort((a, b) => a - b);
      const times = [0, 0.3, 1, 1.4, 2, ...switches.slice(0, 6)];
      const V = vineyard(complex, frames.slice(1), { coeff, representatives: { times } });
      verifyRepresentatives(oracle, V, times, undefined, coeff, `RP2 Z/${coeff}`);
    }

    // 2. Hollow 2-sphere + wedge of two loops: multiple simultaneous essential H1 + essential H2.
    const slFaces = [
      [0], [1], [2], [3], [4], [5], [6], [7],
      [0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3],
      [0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3],
      [0, 4], [0, 5], [4, 5],
      [0, 6], [0, 7], [6, 7]
    ];
    const slV = [];
    const slO = [0];
    for (const f of slFaces) {
      slV.push(...f);
      slO.push(slV.length);
    }
    const slIdx = new Map(slFaces.map((f, i) => [f.join(','), i]));
    const slFrames = [makeFrame(slFaces, slIdx), makeFrame(slFaces, slIdx)];
    const slComplex = { vertices: Int32Array.from(slV), offsets: Uint32Array.from(slO), filtrations: slFrames[0] };
    const slOracle = simplicialOracle(slComplex.vertices, slComplex.offsets, slFrames);

    for (const coeff of [2, 3]) {
      const base = vineyard(slComplex, slFrames.slice(1), { coeff });
      const switches = [...new Set(Array.from(base.times).filter((t) => !Number.isInteger(t)))].sort((a, b) => a - b);
      const times = [0, 0.5, 1, ...switches.slice(0, 5)];
      const V = vineyard(slComplex, slFrames.slice(1), { coeff, representatives: { times } });
      verifyRepresentatives(slOracle, V, times, undefined, coeff, `sphere+loops Z/${coeff}`);
    }
  });

  test('cubicalVineyard representatives over Z/2 and Z/3 at frames, interior and switch times', () => {
    const random = rng(888123);
    const ring0 = Float64Array.of(
      10, 10, 10, 10, 10,
      10,  0,  0,  0, 10,
      10,  0,  8,  0, 10,
      10,  0,  0,  0, 10,
      10, 10, 10, 10, 10
    );
    const ring1 = Float64Array.of(
      5, 5,  5, 5, 5,
      5, 1,  1, 1, 5,
      5, 1, 12, 1, 5,
      5, 1,  1, 1, 5,
      5, 5,  5, 5, 5
    );
    const gridImages = [
      [{ shape: [5, 5], values: ring0 }, { shape: [5, 5], values: ring1 }],
      [0, 1, 2].map(() => ({ shape: [3, 3], values: Float64Array.from({ length: 9 }, () => random()) })),
      [0, 1].map(() => ({ shape: [2, 2, 2], values: Float64Array.from({ length: 8 }, () => random()) }))
    ];

    for (const images of gridImages) {
      const oracle = cubicalOracle(images);
      for (const coeff of [2, 3]) {
        const base = cubicalVineyard(images, { coeff });
        assert.equal('representatives' in base, false);
        const switches = [...new Set(Array.from(base.times).filter((t) => !Number.isInteger(t)))].sort((a, b) => a - b);
        const times = [0, 0.5, images.length - 1, ...switches.slice(0, 4)];
        const V = cubicalVineyard(images, { coeff, representatives: { times } });
        verifyRepresentatives(oracle, V, times, undefined, coeff, `cubical ${images[0].shape.join('x')} Z/${coeff}`, true);
      }
    }
  });

  test('ripsVineyard representatives over Z/2 and Z/3 (finite and infinite maxEdgeLength, frames, interior and switch times)', () => {
    const random = rng(77742);
    const clouds = walk(random, 8, 2, 3, 0.2);

    for (const maxEdgeLength of [Infinity, 0.55]) {
      for (const coeff of [2, 3]) {
        const base = ripsVineyard(clouds, { maxDim: 1, maxEdgeLength, coeff });
        assert.equal('representatives' in base, false);
        const switches = [...new Set(Array.from(base.times).filter((t) => !Number.isInteger(t)))].sort((a, b) => a - b);
        const times = [0, 0.5, 1, 1.5, 2, ...switches.slice(0, 4)];
        const V = ripsVineyard(clouds, { maxDim: 1, maxEdgeLength, coeff, representatives: { times } });
        const frames = clouds.map((c) => ripsValues(V.complex, c.coords, c.d));
        const oracle = simplicialOracle(V.complex.vertices, V.complex.offsets, frames);
        verifyRepresentatives(oracle, V, times, undefined, coeff, `rips thr=${maxEdgeLength} Z/${coeff}`);
      }
    }
  });

  test('dims filter, duplicate/unsorted times, minPersistence and argument errors', () => {
    const square = { coords: Float64Array.of(0, 0, 1, 0, 1, 1, 0, 1), d: 2 };
    const wide = { coords: Float64Array.of(0, 0, 2, 0, 2, 1, 0, 1), d: 2 };

    // Only dim 1, unsorted + duplicate times as Float64Array.
    const times = Float64Array.of(1, 0, 0.5, 1);
    const R = ripsVineyard([square, wide], { coeff: 3, representatives: { times, dims: [1] } });
    assert.deepStrictEqual(Array.from(R.representatives.times), [1, 0, 0.5, 1]);
    assert.deepStrictEqual(Array.from(R.representatives.dims), [1, 1, 1, 1]);
    const frames = [square, wide].map((c) => ripsValues(R.complex, c.coords, 2));
    verifyRepresentatives(simplicialOracle(R.complex.vertices, R.complex.offsets, frames), R, times, [1], 3, 'rips dims=[1]');

    // Empty dims or empty times return empty representatives object.
    const emptyDims = ripsVineyard([square, wide], { representatives: { times: [0, 1], dims: [] } });
    assert.equal(emptyDims.representatives.vines.length, 0);
    assert.deepStrictEqual(Array.from(emptyDims.representatives.offsets), [0]);
    const emptyTimes = ripsVineyard([square, wide], { representatives: { times: [] } });
    assert.equal(emptyTimes.representatives.vines.length, 0);
    assert.deepStrictEqual(Array.from(emptyTimes.representatives.offsets), [0]);

    // minPersistence omits short vines from both vines and representatives.
    const filtered = ripsVineyard([square, wide], { minPersistence: 1.5, representatives: { times: [0, 1] } });
    assert.ok(filtered.dims.length < R.dims.length);
    verifyRepresentatives(simplicialOracle(filtered.complex.vertices, filtered.complex.offsets, frames), filtered, [0, 1], undefined, 2, 'rips minPersistence');

    // Out-of-range times and bad option types refused on all three functions.
    const complex = { vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 1, 2] };
    const img = { shape: [2, 2], values: Float64Array.of(0, 1, 1, 2) };
    const fns = [
      ['vineyard', (representatives) => vineyard(complex, [[1, 0, 2]], { representatives })],
      ['cubicalVineyard', (representatives) => cubicalVineyard([img, img], { representatives })],
      ['ripsVineyard', (representatives) => ripsVineyard([square, wide], { maxDim: 1, representatives })]
    ];
    for (const [name, fn] of fns) {
      assert.throws(() => fn(null), { name: 'TypeError', message: /representatives must be an object/ }, name);
      assert.throws(() => fn(true), { name: 'TypeError', message: /representatives must be an object/ }, name);
      assert.throws(() => fn({}), { name: 'TypeError', message: /representatives\.times/ }, name);
      assert.throws(() => fn({ times: '0' }), { name: 'TypeError', message: /representatives\.times/ }, name);
      assert.throws(() => fn({ times: [0], dims: 1 }), { name: 'TypeError', message: /representatives\.dims/ }, name);
      assert.throws(() => fn({ times: [0], dims: [-1] }), { name: 'RangeError', message: /representatives\.dims\[0\]/ }, name);
      assert.throws(() => fn({ times: [0], dims: [1.5] }), { name: 'RangeError', message: /representatives\.dims\[0\]/ }, name);
      for (const badT of [-0.01, 1.01, NaN, Infinity, -Infinity]) {
        assert.throws(() => fn({ times: [badT] }), {
          name: 'RangeError',
          message: `representatives.times[0] must be between 0 and 1, got ${badT}`
        }, `${name} t=${badT}`);
      }
    }
    // Single frame rejects t > 0; ripsVineyard rejects dim > maxDim.
    assert.throws(() => vineyard(complex, [], { representatives: { times: [0.1] } }), {
      name: 'RangeError',
      message: 'representatives.times[0] must be between 0 and 0, got 0.1'
    });
    assert.throws(() => ripsVineyard([square, wide], { maxDim: 1, representatives: { times: [0], dims: [2] } }), {
      name: 'RangeError',
      message: 'representatives.dims[0] must be an integer from 0 to 1, got 2'
    });
  });
});
