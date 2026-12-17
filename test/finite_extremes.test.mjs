import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as t from '@topolab/tda';

await t.load();

test('rips_separates_tiny_points and scaled_norm', () => {
  for (const gap of [1e-200, 1e-154, 1]) {
    const points = t.pointCloud([[0], [gap]]);
    const d = Math.hypot(gap);
    for (const maxEdgeLength of [0, gap, Infinity]) {
      const opts = maxEdgeLength === Infinity ? {} : { maxEdgeLength };
      const expected = [0, maxEdgeLength === 0 ? Infinity : d, 0, Infinity];
      assert.deepEqual([...t.ripsPersistence(points, opts).pairs[0]], expected);
      assert.deepEqual([...t.ripsPersistence({ distances: Float64Array.of(0,d,d,0) }, opts).pairs[0]], expected);
      if (maxEdgeLength === gap) assert.equal(t.materialize(t.ripsComplex(points, opts)).length, 3);
    }
  }
});

test('image_peak_for_tiny_sigma', () => {
  const bounds = { birthMin: -1, birthMax: 1, persMin: 0, persMax: 2 };
  for (const sigma of [1e-200, 1e-300]) {
    for (const [x, value] of [[0, 1], [0.5, 1], [sigma, 1], [2, 0]]) {
      const pixel = t.persistenceImage([x, x + 1], { resolution: 1, bounds, sigma });
      assert.deepEqual([...pixel.values], [value]);
    }
  }
});

test('a very wide Gaussian still integrates a thin row', () => {
  const bounds = { birthMin: 0, birthMax: 2e200, persMin: 0, persMax: 2 };
  const pixel = t.persistenceImage([0, 1], { resolution: 1, bounds, sigma: 1e200 });
  assert.ok(Math.abs(pixel.values[0] * 1e200 - 0.4772498680518208 * Math.sqrt(2 / Math.PI)) < 1e-15);
});

function neighbour(x, direction) {
  const value = Float64Array.of(x);
  new BigUint64Array(value.buffer)[0] += BigInt(direction);
  return value[0];
}

test('rips_threshold_neighbours', () => {
  for (const scale of [1, 2 ** -600]) {
    const rows = [[0,0], [3,0], [0,4]].map(row => row.map(x => x * scale));
    const data = rows.flatMap(([x,y]) => rows.map(([u,v]) => Math.hypot(x-u, y-v)));
    const points = t.pointCloud(rows);
    const matrix = { distances: Float64Array.from(data) };
    for (const d of new Set(data.filter(x => x > 0))) {
      for (const offset of [-1,0,1]) {
        const maxEdgeLength = neighbour(d, offset);
        const opts = { maxEdgeLength };
        const cut = t.materialize(t.ripsComplex(points, opts));
        assert.deepEqual(cut, t.materialize(t.ripsComplex(matrix, opts)));
        const edges = [3,4,5].map(x => x * scale).filter(x => x <= maxEdgeLength);
        assert.deepEqual(cut.filter(s => s.vertices.length === 2).map(s => s.filtration), edges);
        assert.equal(cut.length, 3 + edges.length + Number(edges.length === 3));
        const diagram = t.ripsPersistence(points, opts);
        assert.deepEqual(diagram, t.ripsPersistence(matrix, opts));
        assert.deepEqual([...diagram.pairs[0]], [0, edges[0] ?? Infinity, 0, edges[1] ?? Infinity, 0, Infinity]);
      }
    }
  }
});

const square = h => t.pointCloud([[0,0,0], [h,0,0], [h,h,0], [0,h,0]]);
test('scale_sweep', () => {
  for (const exponent of [-536,-530,-500,-256,0,256,500,511]) {
    const h = 2 ** exponent;
    for (const [diagram, unit, side, diagonal] of [
      [t.ripsPersistence(square(h)), h, 1, Math.SQRT2],
      [t.alphaPersistence(square(h)), h*h, 0.25, 0.5]
    ]) {
      const [h0,h1] = diagram.pairs;
      assert.equal(h0.length, 8);
      assert.equal(h1.length, 2);
      assert.deepEqual(Array.from(h0, x => x === 0 ? 0 : x/unit), [0,side,0,side,0,side,0,Infinity]);
      assert.deepEqual(Array.from(h1, x => x/unit), [side,diagonal]);
    }
  }
  assert.throws(() => t.ripsPersistence(t.pointCloud([[-Number.MAX_VALUE], [Number.MAX_VALUE]])), RangeError);
});

for (const exponent of [-600, 530]) {
  test(`scale_sweep: reject unrepresentable squared radii at 2^${exponent}`, () => {
    const s = 2 ** exponent;
    const message = exponent < 0
      ? 'a nonzero squared radius rounds to zero in double precision; rescale the points'
      : 'a squared radius overflows double precision; rescale the points';
    for (const build of [t.alphaPersistence, t.alphaComplex]) {
      assert.throws(() => build(square(s)), { name: 'RangeError', message });
    }
    assert.throws(() => t.coupledAlphaComplex(t.pointCloud([[0,0], [s,0]]), { colors: [0,1] }),
      { name: 'RangeError', message: `coupledAlphaComplex: ${message}` });
  });
}

test('weighted alpha distinguishes exact cancellation from underflow', () => {
  const u = Number.MIN_VALUE;
  const edge = (x, y, z) => t.pointCloud([[0,0,0], [x,y,z].map(v => v * 2 ** -537)]);
  const opts = { weights: [u,u] };
  assert.deepEqual([...t.alphaComplex(edge(2,0,0), opts).filtrations], [-u,-u,0]);
  for (const build of [t.alphaComplex, t.alphaPersistence]) {
    // In units of u the exact values are -1/4 and +1/4.
    for (const p of [edge(1,1,1), edge(2,1,0)]) {
      assert.throws(() => build(p, opts), { name: 'RangeError', message: /rounds to zero.*rescale the points/ });
    }
  }
});

test('Čech and unit balls distinguish a subnormal radius from zero', () => {
  const pair = x => t.pointCloud([[0,0], [x,0]]);
  const u = Number.MIN_VALUE;
  for (const [build, opts] of [
    [t.cechComplex, { maxRadius: Infinity }], [t.delaunayCechComplex, { maxRadius: Infinity }],
    [t.ellipsoidalCechComplex, { neighbors: 2, axes: 1 }]
  ]) {
    assert.equal(build(pair(2*u), opts).filtrations.at(-1), u);
    assert.throws(() => build(pair(u), opts), { name: 'RangeError', message: /rounds to zero.*rescale the points/ });
  }
});

test('a distant point does not turn a coupled edge into a coincidence', () => {
  const edge = x => t.coupledAlphaComplex(t.pointCloud([[0,0], [x,0], [1,0]]), { colors: [0,0,1] });
  assert.equal(edge(0).filtrations[3], 0);
  assert.equal(edge(2 ** -536).filtrations[3], Number.MIN_VALUE);
  assert.throws(() => edge(2 ** -600), { name: 'RangeError', message: /rounds to zero.*rescale the points/ });
});

test('the coupled midpoint tie at half a subnormal rounds to zero', () => {
  const s = 2 ** -537;
  const p = t.pointCloud([[0, 0], [s, s], [1e-140, 0]]);
  assert.throws(() => t.coupledAlphaComplex(p, { colors: [0, 1, 1] }),
    { name: 'RangeError', message: /rounds to zero.*rescale the points/ });
});

test('Adams et al. integrate the Gaussian over each pixel', () => {
  const bounds = { birthMin: -0.5, birthMax: 0.5, persMin: 0.5, persMax: 1.5 };
  const {values} = t.persistenceImage([0,1,0,0,0,Infinity], {resolution: 1, bounds, sigma: 1, weightPower: 0});
  assert.ok(Math.abs(values[0] - 0.1466314963084118) < 1e-15);
});
