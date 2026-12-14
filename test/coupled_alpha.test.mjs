/**
 * The planar coupled alpha complex through the built WASM module
 * (coupledAlphaComplex; rust/tda-core/src/coupled_alpha).
 * rust/tda-core/tests/coupled_alpha_properties.rs holds the independent
 * oracles: a disk/halfspace
 * arrangement feasibility oracle for every subset of four small clouds and F2
 * image ranks of the inclusion maps against the Čech backend. These tests
 * check the bridge: analytic values, the survivor subcomplex, the order and
 * labels, the input checks, and the ladder the two rows make.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';

import {
  load,
  unload,
  alphaComplex,
  coupledAlphaComplex,
  persistence,
  materialize,
  flatten
} from '@topolab/tda';
import { load as loadLadder, decomposeCL4 } from '@topolab/tda/ladder';

await load();
await loadLadder();

/**
 * The 0.2 argument list (flat [x, y, …] points, colours, cutoff, simplex
 * cap; an undefined cutoff or cap is the default) as a 0.3 call.
 */
function coupled(points, colors, maxSquaredRadius, maxSimplexDim) {
  const opts = { colors };
  if (maxSquaredRadius !== undefined) opts.maxSquaredRadius = maxSquaredRadius;
  if (maxSimplexDim !== undefined) opts.maxSimplexDim = maxSimplexDim;
  return coupledAlphaComplex({ coords: Float64Array.from(points), d: 2 }, opts);
}

/** The statistics the removed flatComplexStats() gave: distinct vertex ids, top dimension, counts per dimension. */
function stats(c) {
  const dimensionCounts = {};
  let dimension = -1;
  for (let i = 0; i + 1 < c.offsets.length; i++) {
    const d = c.offsets[i + 1] - c.offsets[i] - 1;
    dimensionCounts[d] = (dimensionCounts[d] ?? 0) + 1;
    dimension = Math.max(dimension, d);
  }
  return { vertices: new Set(c.vertices).size, dimension, dimensionCounts };
}

/** The pairs of H_k of a diagram as { birth, death } objects. */
const pairsOf = (diagram, k) => {
  const p = diagram.pairs[k] ?? new Float64Array(0);
  const out = [];
  for (let i = 0; i < p.length; i += 2) out.push({ birth: p[i], death: p[i + 1] });
  return out;
};

const key = (vertices) => [...vertices].sort((a, b) => a - b).join(',');
const indexed = (simplices) => new Map(simplices.map((s) => [key(s.vertices), s.filtration]));
const close = (a, b, tolerance = 1e-10) =>
  assert.ok(Math.abs(a - b) <= tolerance * (1 + Math.abs(a)), `${a} != ${b}`);
const xy = (points) => points.flat();

function assertClosedAndMonotone(simplices) {
  const m = indexed(simplices);
  for (const s of simplices) {
    if (s.vertices.length < 2) continue;
    for (let i = 0; i < s.vertices.length; i++) {
      const face = m.get(key(s.vertices.filter((_, j) => i !== j)));
      assert.notEqual(face, undefined, `a face of ${s.vertices} is missing`);
      assert.ok(face <= s.filtration, `a face of ${s.vertices} comes after it`);
    }
  }
}

/** Four survivors on a square around one deleted centre point. */
const ring = [[1, 0], [0, 1], [-1, 0], [0, -1], [0, 0]];
const ringColors = [0, 0, 0, 0, 1];

test('analytic births and the loop the deleted point fills', () => {
  const c = coupled(xy(ring), ringColors, undefined, 2);
  assert.equal(c.scale, 'squaredRadius');
  const simplices = materialize(c);
  const m = indexed(simplices);
  assert.deepEqual(stats(c).dimensionCounts, { 0: 5, 1: 10, 2: 10 });
  assertClosedAndMonotone(simplices);
  close(m.get('0,1'), 0.5);
  close(m.get('0,1,2'), 1);
  close(m.get('0,4'), 0.25);
  close(m.get('0,1,4'), 0.5);

  // The survivors' H1 class [0.5, 1) dies in the whole complex at once.
  const lower = flatten(simplices.filter((s) => s.vertices.every((v) => ringColors[v] === 0)));
  const before = pairsOf(persistence(lower, { coeff: 2 }), 1);
  assert.equal(before.length, 1);
  close(before[0].birth, 0.5);
  close(before[0].death, 1);
  assert.deepEqual(pairsOf(persistence(c, { coeff: 2 }), 1), []);

  // Uint8Array colours give the same complex as a plain array (the
  // coordinates are a Float64Array in both: 0.3 takes no other).
  const typed = coupledAlphaComplex(
    { coords: new Float64Array(xy(ring)), d: 2 }, { colors: Uint8Array.from(ringColors), maxSimplexDim: 2 }
  );
  assert.deepEqual(materialize(typed), simplices);
});

test('a true nerve: no flag completion, the open triangle keeps its H1', () => {
  const c = coupled(xy([[0, 0], [1, 0], [0.5, Math.sqrt(3) / 2]]), [0, 0, 0], 0.3, 2);
  assert.equal(c.filtrations.length, 6);
  assert.equal(stats(c).dimension, 1);
  assertClosedAndMonotone(materialize(c));
  const h1 = pairsOf(persistence(c, { coeff: 2 }), 1);
  assert.equal(h1.length, 1);
  close(h1[0].birth, 0.25);
  assert.equal(h1[0].death, Infinity);
});

test('the survivor subcomplex is the survivors\' own alpha complex, in input labels', () => {
  const points = [[-0.91, 0.13], [-0.41, -0.83], [0.37, -0.69], [1.07, 0.19], [0.21, 0.94], [-0.23, 0.22]];
  const colors = [0, 1, 0, 1, 0, 1];
  const ids = [0, 2, 4];
  const upper = materialize(coupled(xy(points), colors, undefined, 3));
  assertClosedAndMonotone(upper);
  const lower = indexed(upper.filter((s) => s.vertices.every((v) => colors[v] === 0)));

  const standalone = materialize(coupled(xy(ids.map((i) => points[i])), [0, 0, 0], undefined, 3));
  assert.equal(lower.size, standalone.length);
  for (const s of standalone) close(lower.get(key(s.vertices.map((v) => ids[v]))), s.filtration);

  // The same values as the alpha builder on the survivors (z = 0, unweighted).
  const alpha = materialize(alphaComplex(
    { coords: Float64Array.from(ids.flatMap((i) => [points[i][0], points[i][1], 0])), d: 3 }
  ));
  assert.equal(alpha.length, lower.size);
  for (const s of alpha) close(lower.get(key(s.vertices.map((v) => ids[v]))), s.filtration);

  // Swapping the two colours changes nothing: the construction is symmetric.
  const flipped = materialize(coupled(xy(points), colors.map((c) => 1 - c), undefined, 3));
  assert.deepEqual(flipped, upper);
});

test('coincident points, the zero cutoff and the skeleton cap', () => {
  const d = coupled(xy(Array.from({ length: 5 }, () => [0, 0])), [0, 0, 0, 0, 0], 0, 2);
  const ds = stats(d);
  assert.equal(ds.vertices, 5);
  assert.deepEqual(ds.dimensionCounts, { 0: 5, 1: 10, 2: 10 });
  assert.ok(d.filtrations.every((value) => value === 0));
  assertClosedAndMonotone(materialize(d));

  const square = xy(ring.slice(0, 4));
  const colors = [0, 1, 0, 1];
  const c2 = materialize(coupled(square, colors, undefined, 2));
  const c3 = materialize(coupled(square, colors, undefined, 3));
  assert.equal(c3.length, c2.length + 1);
  close(indexed(c3).get('0,1,2,3'), 1);
  assertClosedAndMonotone(c3);
  assert.deepEqual(stats(coupled(square, colors, 0, 3)).dimensionCounts, { 0: 4 });
  const cut = materialize(coupled(square, colors, 0.5, 3));
  assert.deepEqual(cut, c3.filter((s) => s.filtration <= 0.5));
  assertClosedAndMonotone(cut);

  // No point: 0.2 returned an empty complex; 0.3 refuses a point cloud
  // without a point, as every builder does.
  assert.throws(() => coupled([], [], 0, 2),
    { name: 'RangeError', message: 'points.coords must hold a positive whole number of points of 2 coordinates, got length 0' });
});

test('rigid motion, scale and relabelling carry through', () => {
  const p = [[-0.91, 0.13], [-0.41, -0.83], [0.37, -0.69], [1.07, 0.19], [0.21, 0.94], [-0.23, 0.22]];
  const colors = [0, 1, 0, 1, 0, 1];
  const c = materialize(coupled(xy(p), colors, undefined, 3));
  const m = indexed(c);
  const moved = materialize(coupled(xy(p.map(([x, y]) => [3 * y + 1234, -3 * x - 537])), colors, undefined, 3));
  assert.equal(moved.length, c.length);
  for (const s of moved) close(m.get(key(s.vertices)), s.filtration / 9);
  const perm = [5, 2, 0, 4, 1, 3];
  const reordered = materialize(coupled(xy(perm.map((i) => p[i])), perm.map((i) => colors[i]), undefined, 3));
  assert.equal(reordered.length, c.length);
  for (const s of reordered) close(m.get(key(s.vertices.map((v) => perm[v]))), s.filtration);
});

test('invalid input is refused before it reaches the module, and the module survives a C++ error', async () => {
  unload();
  assert.throws(() => coupled([0, 0], [0]), { name: 'Error', message: '@topolab/tda is not loaded: await load() first' });
  await load();
  const cases = [
    [[0, 0], [2], undefined, 2, 'RangeError', 'colors[0] must be 0 or 1, got 2'],
    [[0, 0], [0.5], undefined, 2, 'RangeError', 'colors[0] must be 0 or 1, got 0.5'],
    [[NaN, 0], [0], undefined, 2, 'RangeError', 'points.coords[0] must be finite, got NaN'],
    [[0, Infinity], [0], undefined, 2, 'RangeError', 'points.coords[1] must be finite, got Infinity'],
    [[0, 0, 0], [0], undefined, 2, 'RangeError', 'points.coords must hold a positive whole number of points of 2 coordinates, got length 3'],
    [[0, 0], [], undefined, 2, 'RangeError', 'colors must have one colour per point (1), got length 0'],
    [[0, 0], [0], -1, 2, 'RangeError', 'maxSquaredRadius must be non-negative, got -1'],
    [[0, 0], [0], NaN, 2, 'RangeError', 'maxSquaredRadius must be non-negative, got NaN'],
    [[0, 0], [0], null, 2, 'TypeError', 'maxSquaredRadius must be a number, got null'],
    [[0, 0], [0], undefined, 4, 'RangeError', 'maxSimplexDim must be an integer from 0 to 3, got 4'],
    [[0, 0], [0], undefined, 1.5, 'RangeError', 'maxSimplexDim must be an integer from 0 to 3, got 1.5'],
    [new Array(50).fill(0), new Array(25).fill(0), 0, 0, 'RangeError', 'points must hold at most 24 points, got 25']
  ];
  for (const [points, colors, cutoff, dimension, name, message] of cases) {
    assert.throws(
      () => coupled(points, colors, cutoff, dimension),
      { name, message },
      JSON.stringify([points, colors, cutoff, dimension])
    );
  }
  // coordinates that are not numbers: not a Float64Array, a TypeError
  assert.throws(
    () => coupledAlphaComplex({ coords: [{ x: 0, y: 0 }], d: 2 }, { colors: [0], maxSimplexDim: 2 }),
    { name: 'TypeError', message: 'points.coords must be a Float64Array, got an array; pointCloud(rows) builds a point cloud from one array of numbers per point' }
  );
  assert.throws(() => coupledAlphaComplex({ coords: Float64Array.of(0, 0), d: 2 }, {}),
    { name: 'TypeError', message: 'colors must be an array of 0s and 1s, got undefined' });
  // A colour that is not a number is a TypeError naming its index (a string
  // '1' must not read as "must be 0 or 1, got 1").
  const two = { coords: Float64Array.of(0, 0, 1, 0), d: 2 };
  const hole = [0, 1];
  delete hole[1];
  for (const [colors, got] of [[[0, '1'], 'string 1'], [[0, null], 'null'], [[0, undefined], 'undefined'], [[0, true], 'boolean true'], [[0, 1n], 'bigint 1'], [[0, {}], 'an object'], [hole, 'undefined']]) {
    assert.throws(() => coupledAlphaComplex(two, { colors }), { name: 'TypeError', message: `colors[1] must be a number, got ${got}` });
  }
  assert.throws(() => coupledAlphaComplex({ coords: Float64Array.of(0, 0, 0), d: 3 }, { colors: [0] }),
    { name: 'RangeError', message: 'points.d must be 2, got 3' });
  assert.equal(stats(coupled(new Array(48).fill(0), new Array(24).fill(0), 0, 0)).vertices, 24);
  // A span of 2e308 overflows a 64-bit long double (native arm64) at the
  // coordinate span and wasm's binary128 long double at the squared birth;
  // either way it is refused with the engine's message (an Error: the
  // arithmetic range, not the input's form), never returned as Infinity.
  for (let i = 0; i < 20; i++) {
    assert.throws(
      () => coupled([-1e308, 0, 1e308, 0], [0, 1], undefined, 2),
      { name: 'Error', message: /^coupledAlphaComplex: .* exceeds (arithmetic|double) range/ }
    );
    assert.equal(coupled([0, 0], [0], 0, 0).filtrations.length, 1);
  }
});

test('the two rows form a commutative ladder: the deleted point kills the survivors\' loop', () => {
  // Column c of CL(4) holds the simplices born at or below thresholds[c - 1];
  // the lower row keeps only all-survivor simplices (0 = never).
  const c = coupled(xy(ring), ringColors, undefined, 2);
  const thresholds = [0.25, 0.5, 0.75, 1];
  const n = c.filtrations.length;
  const upper = new Uint32Array(n);
  const lower = new Uint32Array(n);
  for (let i = 0; i < n; i++) {
    const column = thresholds.findIndex((t) => c.filtrations[i] <= t) + 1;
    upper[i] = column;
    let survivors = true;
    for (let j = c.offsets[i]; j < c.offsets[i + 1]; j++) survivors &&= ringColors[c.vertices[j]] === 0;
    lower[i] = survivors ? column : 0;
  }
  const d = decomposeCL4({ n: 4, offsets: c.offsets, vertices: c.vertices, lower, upper }, { dim: 1 });
  assert.equal(d.dim, 1);
  assert.equal(d.coeff, 2);
  assert.ok(d.isIntervalDecomposable);
  assert.deepEqual(d.summands.map((s) => [s.name, s.multiplicity]), [['[2,3]_1', 1]]);
});

test('coupled_cutoff_equals_sublevel', () => {
  const build = cap => coupled([0, 0, 1, 0, 5, 0], [0, 0, 1], cap);
  const full = materialize(build(Infinity));
  assert.deepEqual(full[3], { vertices: [0, 1], filtration: 0.25 });
  for (const [cap, components] of [[0.24999999999999997, 3], [0.25, 2], [0.25000000000000006, 2]]) {
    const cut = build(cap);
    assert.deepEqual(materialize(cut), full.filter(s => s.filtration <= cap));
    assert.equal(Array.from(persistence(cut).pairs[0]).filter(x => x === Infinity).length, components);
  }
});
