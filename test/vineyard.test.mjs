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
 */
import { describe, test, before } from 'node:test';
import assert from 'node:assert';
import { load, persistence, ripsComplex, vineyard } from '@topolab/tda';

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
