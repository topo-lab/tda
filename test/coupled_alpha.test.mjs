/**
 * The planar coupled alpha complex through the built WASM module
 * (computeCoupledAlphaComplex2D; src/geom/coupled_alpha_2d.hpp). The native
 * suite (test/native/test_coupled_alpha.cpp) holds the independent oracles:
 * a disk/halfspace arrangement feasibility oracle for every subset of four
 * small clouds and F2 image ranks of the inclusion maps against the Čech
 * backend. These tests check the bridge: analytic values, the survivor
 * subcomplex, the order and labels, the input checks, and the ladder the two
 * rows make.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';

import {
  GudhiPersistentCohomology,
  materialize,
  flatten,
  flatComplexStats
} from '../dist/persistent_cohomology.js';
import { initLadder, decomposeCL4 } from '../dist/ladder.js';

const api = new GudhiPersistentCohomology();
await api.initialize();
await initLadder();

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
  const c = api.computeCoupledAlphaComplex2D(xy(ring), ringColors, undefined, 2);
  const simplices = materialize(c);
  const m = indexed(simplices);
  assert.deepEqual(flatComplexStats(c).dimensionCounts, { 0: 5, 1: 10, 2: 10 });
  assertClosedAndMonotone(simplices);
  close(m.get('0,1'), 0.5);
  close(m.get('0,1,2'), 1);
  close(m.get('0,4'), 0.25);
  close(m.get('0,1,4'), 0.5);

  // The survivors' H1 class [0.5, 1) dies in the whole complex at once.
  const lower = flatten(simplices.filter((s) => s.vertices.every((v) => ringColors[v] === 0)));
  const before = materialize(api.computePersistence(lower, 2)).filter((p) => p.dimension === 1);
  assert.equal(before.length, 1);
  close(before[0].birth, 0.5);
  close(before[0].death, 1);
  assert.deepEqual(materialize(api.computePersistence(c, 2)).filter((p) => p.dimension === 1), []);

  // A Float64Array and a Uint8Array give the same complex as plain arrays.
  const typed = api.computeCoupledAlphaComplex2D(
    new Float64Array(xy(ring)), Uint8Array.from(ringColors), undefined, 2
  );
  assert.deepEqual(materialize(typed), simplices);
});

test('a true nerve: no flag completion, the open triangle keeps its H1', () => {
  const c = api.computeCoupledAlphaComplex2D(xy([[0, 0], [1, 0], [0.5, Math.sqrt(3) / 2]]), [0, 0, 0], 0.3, 2);
  assert.equal(c.filtrations.length, 6);
  assert.equal(flatComplexStats(c).dimension, 1);
  assertClosedAndMonotone(materialize(c));
  const h1 = materialize(api.computePersistence(c, 2)).filter((p) => p.dimension === 1);
  assert.equal(h1.length, 1);
  close(h1[0].birth, 0.25);
  assert.equal(h1[0].death, Infinity);
});

test('the survivor subcomplex is the survivors\' own alpha complex, in input labels', () => {
  const points = [[-0.91, 0.13], [-0.41, -0.83], [0.37, -0.69], [1.07, 0.19], [0.21, 0.94], [-0.23, 0.22]];
  const colors = [0, 1, 0, 1, 0, 1];
  const ids = [0, 2, 4];
  const upper = materialize(api.computeCoupledAlphaComplex2D(xy(points), colors, undefined, 3));
  assertClosedAndMonotone(upper);
  const lower = indexed(upper.filter((s) => s.vertices.every((v) => colors[v] === 0)));

  const standalone = materialize(api.computeCoupledAlphaComplex2D(xy(ids.map((i) => points[i])), [0, 0, 0], undefined, 3));
  assert.equal(lower.size, standalone.length);
  for (const s of standalone) close(lower.get(key(s.vertices.map((v) => ids[v]))), s.filtration);

  // The same values as the weighted alpha builder on the survivors (z = 0, weight 0).
  const alpha = materialize(api.computeWeightedAlphaComplex(
    Float64Array.from(ids.flatMap((i) => [points[i][0], points[i][1], 0, 0]))
  ));
  assert.equal(alpha.length, lower.size);
  for (const s of alpha) close(lower.get(key(s.vertices.map((v) => ids[v]))), s.filtration);

  // Swapping the two colours changes nothing: the construction is symmetric.
  const flipped = materialize(api.computeCoupledAlphaComplex2D(xy(points), colors.map((c) => 1 - c), undefined, 3));
  assert.deepEqual(flipped, upper);
});

test('coincident points, the zero cutoff and the skeleton cap', () => {
  const d = api.computeCoupledAlphaComplex2D(xy(Array.from({ length: 5 }, () => [0, 0])), [0, 0, 0, 0, 0], 0, 2);
  const ds = flatComplexStats(d);
  assert.equal(ds.vertices, 5);
  assert.deepEqual(ds.dimensionCounts, { 0: 5, 1: 10, 2: 10 });
  assert.ok(d.filtrations.every((value) => value === 0));
  assertClosedAndMonotone(materialize(d));

  const square = xy(ring.slice(0, 4));
  const colors = [0, 1, 0, 1];
  const c2 = materialize(api.computeCoupledAlphaComplex2D(square, colors, undefined, 2));
  const c3 = materialize(api.computeCoupledAlphaComplex2D(square, colors, undefined, 3));
  assert.equal(c3.length, c2.length + 1);
  close(indexed(c3).get('0,1,2,3'), 1);
  assertClosedAndMonotone(c3);
  assert.deepEqual(flatComplexStats(api.computeCoupledAlphaComplex2D(square, colors, 0, 3)).dimensionCounts, { 0: 4 });
  const cut = materialize(api.computeCoupledAlphaComplex2D(square, colors, 0.5, 3));
  assert.deepEqual(cut, c3.filter((s) => s.filtration <= 0.5));
  assertClosedAndMonotone(cut);

  const empty = api.computeCoupledAlphaComplex2D([], [], 0, 2);
  assert.equal(empty.filtrations.length, 0);
  assert.deepEqual(Array.from(empty.offsets), [0]);
});

test('rigid motion, scale and relabelling carry through', () => {
  const p = [[-0.91, 0.13], [-0.41, -0.83], [0.37, -0.69], [1.07, 0.19], [0.21, 0.94], [-0.23, 0.22]];
  const colors = [0, 1, 0, 1, 0, 1];
  const c = materialize(api.computeCoupledAlphaComplex2D(xy(p), colors, undefined, 3));
  const m = indexed(c);
  const moved = materialize(api.computeCoupledAlphaComplex2D(xy(p.map(([x, y]) => [3 * y + 1234, -3 * x - 537])), colors, undefined, 3));
  assert.equal(moved.length, c.length);
  for (const s of moved) close(m.get(key(s.vertices)), s.filtration / 9);
  const perm = [5, 2, 0, 4, 1, 3];
  const reordered = materialize(api.computeCoupledAlphaComplex2D(xy(perm.map((i) => p[i])), perm.map((i) => colors[i]), undefined, 3));
  assert.equal(reordered.length, c.length);
  for (const s of reordered) close(m.get(key(s.vertices.map((v) => perm[v]))), s.filtration);
});

test('invalid input is refused before it reaches the module, and the module survives a C++ error', () => {
  assert.throws(() => new GudhiPersistentCohomology().computeCoupledAlphaComplex2D([0, 0], [0]), /initialized/);
  const cases = [
    [[0, 0], [2], undefined, 2],
    [[0, 0], [0.5], undefined, 2],
    [[NaN, 0], [0], undefined, 2],
    [[0, Infinity], [0], undefined, 2],
    [[{ x: 0, y: 0 }], [0], undefined, 2],
    [[0, 0, 0], [0], undefined, 2],
    [[0, 0], [], undefined, 2],
    [[0, 0], [0], -1, 2],
    [[0, 0], [0], NaN, 2],
    [[0, 0], [0], null, 2],
    [[0, 0], [0], undefined, 4],
    [[0, 0], [0], undefined, 1.5],
    [new Array(50).fill(0), new Array(25).fill(0), 0, 0]
  ];
  for (const [points, colors, cutoff, dimension] of cases) {
    assert.throws(
      () => api.computeCoupledAlphaComplex2D(points, colors, cutoff, dimension),
      (error) => error.name === 'ValidationError',
      JSON.stringify([points, colors, cutoff, dimension])
    );
  }
  assert.equal(flatComplexStats(api.computeCoupledAlphaComplex2D(new Array(48).fill(0), new Array(24).fill(0), 0, 0)).vertices, 24);
  // A span of 2e308 overflows a 64-bit long double (native arm64) at the
  // coordinate span and wasm's binary128 long double at the squared birth;
  // either way it is refused with a message, never returned as Infinity.
  for (let i = 0; i < 20; i++) {
    assert.throws(
      () => api.computeCoupledAlphaComplex2D([-1e308, 0, 1e308, 0], [0, 1], undefined, 2),
      /Coupled alpha complex computation failed: coupled_alpha_complex_2d: .* exceeds (arithmetic|double) range/
    );
    assert.equal(api.computeCoupledAlphaComplex2D([0, 0], [0], 0, 0).filtrations.length, 1);
  }
});

test('the two rows form a commutative ladder: the deleted point kills the survivors\' loop', () => {
  // Column c of CL(4) holds the simplices born at or below thresholds[c - 1];
  // the lower row keeps only all-survivor simplices (0 = never).
  const c = api.computeCoupledAlphaComplex2D(xy(ring), ringColors, undefined, 2);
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
  const d = decomposeCL4({ n: 4, offsets: c.offsets, vertices: c.vertices, lower, upper }, { dimension: 1 });
  assert.ok(d.isIntervalDecomposable);
  assert.deepEqual(d.summands.map((s) => [s.name, s.multiplicity]), [['[2,3]_1', 1]]);
});
