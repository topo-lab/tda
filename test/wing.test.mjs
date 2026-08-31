/**
 * GUDHI WASM 2D wing complex (flag / Rips-type, never a nerve).
 *
 * First public implementation of Weng–Zhao, AIMS Mathematics 11(1):785–809,
 * 2026, doi:10.3934/math.2026034. Pair births are analytic; this file only
 * checks the JS wrapper + WASM export. Native ASan/UBSan oracles live in
 * test/native/test_wing.cpp.
 *
 * Eq. 4.3 closed form used here (PDF's "α" is θ):
 *   ε = r sin(φ/2) / (q sin(φ/2) + sin(θ + φ/2))
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

function circleClosedForm(r, phi, q, theta) {
  const s = Math.sin(0.5 * phi);
  return (r * s) / (q * s + Math.sin(theta + 0.5 * phi));
}

function unitCircle(n) {
  const points = [];
  const normals = [];
  for (let i = 0; i < n; i++) {
    const a = (2 * Math.PI * i) / n;
    points.push(Math.cos(a), Math.sin(a));
    normals.push(Math.cos(a), Math.sin(a));
  }
  return { points, normals };
}

function byKey(result) {
  const map = new Map();
  for (const s of result.simplices) {
    map.set([...s.vertices].sort((a, b) => a - b).join(','), s.filtration);
  }
  return map;
}

test('computeWingComplex - unit-circle adjacent edges match Eq. 4.3', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const n = 5;
  const { points, normals } = unitCircle(n);
  const q = 0;
  const theta = Math.PI / 2;
  const result = gudhi.computeWingComplex(points, q, theta, normals, 1);
  const map = byKey(result);

  const expected = circleClosedForm(1, (2 * Math.PI) / n, q, theta);
  for (let i = 0; i < n; i++) {
    const j = (i + 1) % n;
    const key = i < j ? `${i},${j}` : `${j},${i}`;
    assert.ok(map.has(key), `missing adjacent edge ${key}`);
    assert.ok(
      Math.abs(map.get(key) - expected) < 1e-9,
      `edge ${key}: ${map.get(key)} vs closed form ${expected}`
    );
  }

  gudhi.dispose();
});

test('computeWingComplex - flag filtration is max of pairwise births', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [1, 0, -0.5, Math.sqrt(3) / 2, -0.5, -Math.sqrt(3) / 2];
  const normals = [1, 0, -0.5, Math.sqrt(3) / 2, -0.5, -Math.sqrt(3) / 2];
  const result = gudhi.computeWingComplex(points, 0, Math.PI / 2, normals, 2);
  const map = byKey(result);

  const e01 = map.get('0,1');
  const e02 = map.get('0,2');
  const e12 = map.get('1,2');
  assert.ok(Number.isFinite(e01) && Number.isFinite(e02) && Number.isFinite(e12));
  assert.ok(map.has('0,1,2'), 'flag triangle must appear');
  assert.ok(
    Math.abs(map.get('0,1,2') - Math.max(e01, e02, e12)) < 1e-12,
    `triangle filtration ${map.get('0,1,2')} != max of edges`
  );

  gudhi.dispose();
});

test('computeWingComplex - estimated k and supplied-normal array both accepted', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const { points, normals } = unitCircle(8);
  const fromK = gudhi.computeWingComplex(points, 0, Math.PI / 2, 4, 1);
  const fromNormals = gudhi.computeWingComplex(points, 0, Math.PI / 2, normals, 1);
  assert.ok(fromK.simplices.length >= 8);
  assert.ok(fromNormals.simplices.length >= 8);

  gudhi.dispose();
});

test('computeWingComplex - input validation', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 1, 0];
  assert.throws(
    () => gudhi.computeWingComplex([0, 0, 1], 0, Math.PI / 2, 3),
    /2D only/
  );
  assert.throws(
    () => gudhi.computeWingComplex([0, 0], 0, Math.PI / 2, 3),
    /at least 2 points/
  );
  assert.throws(
    () => gudhi.computeWingComplex(points, -0.1, Math.PI / 2, 3),
    /q must lie in \[0, 1\]/
  );
  assert.throws(
    () => gudhi.computeWingComplex(points, 0, 0, 3),
    /theta must lie in \(0, pi\/2\]/
  );
  assert.throws(
    () => gudhi.computeWingComplex(points, 0, Math.PI / 2, 3, -1),
    /maxSimplexDimension must be non-negative/
  );
  assert.throws(
    () => gudhi.computeWingComplex(points, 0, Math.PI / 2, [1, 0]),
    /normalsOrK must be a scalar k/
  );
  assert.throws(
    () => gudhi.computeWingComplex([0, 0, NaN, 0], 0, Math.PI / 2, 3),
    /finite/
  );
  assert.throws(
    () => gudhi.computeWingComplex([0, 0, Infinity, 0], 0, Math.PI / 2, 3),
    /finite/
  );

  gudhi.dispose();
});
