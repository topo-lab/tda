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
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

const __dirname = dirname(fileURLToPath(import.meta.url));

async function dataset(name) {
  const raw = await readFile(join(__dirname, 'fixtures', 'datasets', `${name}.json`), 'utf-8');
  return JSON.parse(raw);
}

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
  for (const s of materialize(result)) {
    map.set([...s.vertices].sort((a, b) => a - b).join(','), s.filtration);
  }
  return map;
}

test('computeWingComplex - unit-circle adjacent edges match Eq. 4.3', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const n = 5;
  const { points, normals } = unitCircle(n);
  // q=0, θ=π/2 is the tangent-tangent case (ε = r tan(φ/2)). The other two
  // pin the q>0 closed form that native test_wing.cpp already checks: the
  // WASM wrapper must emit the same analytic births, not a re-intersection.
  const cases = [
    { q: 0, theta: Math.PI / 2 },
    { q: 0.2, theta: Math.PI / 3 },
    { q: 1 / 3, theta: (19 * Math.PI) / 40 }
  ];

  for (const { q, theta } of cases) {
    const result = gudhi.computeWingComplex(points, q, theta, normals, 1);
    const map = byKey(result);
    const expected = circleClosedForm(1, (2 * Math.PI) / n, q, theta);
    assert.ok(
      Number.isFinite(expected) && expected > 0,
      `Eq. 4.3 must be a positive finite birth at q=${q} theta=${theta}`
    );
    for (let i = 0; i < n; i++) {
      const j = (i + 1) % n;
      const key = i < j ? `${i},${j}` : `${j},${i}`;
      assert.ok(map.has(key), `missing adjacent edge ${key} at q=${q}`);
      assert.ok(
        Math.abs(map.get(key) - expected) < 1e-9,
        `edge ${key} q=${q} theta=${theta}: ${map.get(key)} vs closed form ${expected}`
      );
    }
  }

  gudhi.dispose();
});

test('computeWingComplex - flag filtration is max of pairwise births', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const clouds = [
    {
      name: 'equilateral',
      points: [1, 0, -0.5, Math.sqrt(3) / 2, -0.5, -Math.sqrt(3) / 2],
      normals: [1, 0, -0.5, Math.sqrt(3) / 2, -0.5, -Math.sqrt(3) / 2]
    },
    { name: 'unit_circle_8', ...unitCircle(8) }
  ];

  for (const cloud of clouds) {
    const result = gudhi.computeWingComplex(cloud.points, 0, Math.PI / 2, cloud.normals, 2);
    const map = byKey(result);
    let higher = 0;
    for (const [key, value] of map) {
      const vertices = key.split(',').map(Number);
      if (vertices.length < 3) continue;
      let worstEdge = -Infinity;
      for (let i = 0; i < vertices.length; i++) {
        for (let j = i + 1; j < vertices.length; j++) {
          const edge = map.get(`${vertices[i]},${vertices[j]}`);
          assert.ok(
            edge !== undefined,
            `${cloud.name}: simplex ${key} is missing edge ${vertices[i]},${vertices[j]}`
          );
          worstEdge = Math.max(worstEdge, edge);
        }
      }
      assert.ok(
        Math.abs(value - worstEdge) < 1e-12,
        `${cloud.name}: simplex ${key} born at ${value}, last edge at ${worstEdge}`
      );
      higher++;
    }
    assert.ok(higher > 0, `${cloud.name}: expected at least one flag triangle`);
  }

  gudhi.dispose();
});

test('computeWingComplex - scaling the cloud scales pair births linearly', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Homothety about each sample (header of wing_complex.hpp): every defining
  // vector scales with ε, so a global scale of the cloud must scale every
  // finite birth by the same factor. Normals stay unit; they are directions.
  const { points, normals } = unitCircle(10);
  const q = 0.2;
  const theta = Math.PI / 3;
  const scale = 2;

  const small = gudhi.computeWingComplex(points, q, theta, normals, 2);
  const large = gudhi.computeWingComplex(points.map((v) => v * scale), q, theta, normals, 2);
  const smallMap = byKey(small);
  const largeMap = byKey(large);

  assert.deepStrictEqual(
    [...smallMap.keys()].sort(),
    [...largeMap.keys()].sort(),
    'a uniform scale must emit the same simplices'
  );

  let compared = 0;
  for (const [key, value] of smallMap) {
    const largeValue = largeMap.get(key);
    if (key.split(',').length < 2) {
      assert.strictEqual(largeValue, value, `vertex ${key} filtration must be unchanged`);
      continue;
    }
    assert.ok(
      Math.abs(largeValue - scale * value) < 1e-9,
      `scaled simplex ${key}: ${largeValue} vs ${scale}*${value}`
    );
    compared++;
  }
  assert.ok(compared >= 10, `expected many pairwise births, compared ${compared}`);

  gudhi.dispose();
});

test('computeWingComplex - estimated k and supplied-normal array both accepted', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const { points, normals } = unitCircle(8);
  const fromK = gudhi.computeWingComplex(points, 0, Math.PI / 2, 4, 1);
  const fromNormals = gudhi.computeWingComplex(points, 0, Math.PI / 2, normals, 1);
  assert.ok(fromK.filtrations.length >= 8);
  assert.ok(fromNormals.filtrations.length >= 8);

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
  for (const maxEps of [0, -1, Number.NaN]) {
    assert.throws(
      () => gudhi.computeWingComplex(points, 0, Math.PI / 2, 3, 2, maxEps),
      /maxEps must be positive/
    );
  }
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

/* ------------------------------------------------------------------ *
 * Renderer readback: computeWingGeometry.
 *
 * The claim being tested is not "these numbers look like normals" but
 * "these ARE the builder's normals": passing them back in as the
 * supplied-normal array has to reproduce the k-mode complex bit for
 * bit. If it did not, a renderer drawing the returned wings would be
 * drawing a different wing than the one whose birth is on the barcode,
 * which is the honesty gap this entry point closes.
 * ------------------------------------------------------------------ */

/** Flat 2n array of the normals a geometry readback reports. */
const flatNormals = (geometry) => geometry.flatMap((w) => w.normal);

/** Bit-for-bit stream equality: same order, same vertices, same filtration doubles. */
function assertIdenticalComplexes(label, flatA, flatB) {
  const a = materialize(flatA);
  const b = materialize(flatB);
  assert.strictEqual(a.length, b.length, `${label}: simplex count`);
  for (let i = 0; i < a.length; i++) {
    assert.deepStrictEqual(
      a[i].vertices,
      b[i].vertices,
      `${label}: simplex ${i} vertices`
    );
    assert.strictEqual(
      a[i].filtration,
      b[i].filtration,
      `${label}: simplex ${i} filtration (${a[i].filtration} vs ${b[i].filtration})`
    );
  }
}

test('computeWingGeometry - returned normals rebuild the k-mode complex bit for bit', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const clouds = [
    { name: 'unit_circle', points: unitCircle(16).points, maxEps: Infinity },
    { name: 'noisy_circle_2d', points: (await dataset('noisy_circle_2d')).points, maxEps: 0.5 },
    { name: 'ellipse_2d', points: (await dataset('ellipse_2d')).points, maxEps: 0.5 },
    { name: 'dogbone_2d', points: (await dataset('dogbone_2d')).points, maxEps: 0.5 }
  ];
  const params = [
    { q: 0, theta: Math.PI / 2 },
    { q: 1 / 3, theta: (19 * Math.PI) / 40 },
    { q: 0.25, theta: Math.PI / 6 }
  ];

  let compared = 0;
  let simplicesCompared = 0;
  for (const cloud of clouds) {
    for (const k of [4, 8]) {
      // One readback, at parameters unrelated to the rebuilds below: the
      // normals do not depend on (q, theta), only on the cloud and k.
      const geometry = gudhi.computeWingGeometry(cloud.points, 0.2, Math.PI / 3, k);
      const normals = flatNormals(geometry);
      assert.strictEqual(normals.length, cloud.points.length, `${cloud.name}: 2n normals`);

      for (const { q, theta } of params) {
        const fromK = gudhi.computeWingComplex(cloud.points, q, theta, k, 2, cloud.maxEps);
        const fromReadback = gudhi.computeWingComplex(
          cloud.points, q, theta, normals, 2, cloud.maxEps
        );
        assertIdenticalComplexes(
          `${cloud.name} k=${k} q=${q} theta=${theta}`, fromK, fromReadback
        );
        assert.ok(
          fromK.filtrations.length > cloud.points.length / 2,
          `${cloud.name}: expected simplices above dimension 0`
        );
        compared++;
        simplicesCompared += fromK.filtrations.length;
      }
    }
  }
  assert.strictEqual(compared, clouds.length * 2 * params.length);
  console.log(
    `wing geometry readback: ${compared} bit-identical rebuilds, ` +
    `${simplicesCompared} simplices compared`
  );

  gudhi.dispose();
});

test('computeWingGeometry - one unit-normal record per point in both modes', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const { points } = await dataset('noisy_circle_2d');
  const n = points.length / 2;

  const estimated = gudhi.computeWingGeometry(points, 0.3, Math.PI / 3, 6);
  assert.strictEqual(estimated.length, n);
  assert.strictEqual(flatNormals(estimated).length, 2 * n);
  for (let i = 0; i < n; i++) {
    const wing = estimated[i];
    assert.deepStrictEqual(wing.point, [points[2 * i], points[2 * i + 1]]);
    const norm2 = wing.normal[0] ** 2 + wing.normal[1] ** 2;
    // Unit to within double rounding, not to a loose tolerance.
    assert.ok(Math.abs(norm2 - 1) < 4e-16, `normal ${i} has |n|^2 = ${norm2}`);
    assert.ok(['osculating', 'tangent'].includes(wing.normalSource));
    assert.ok(Number.isFinite(wing.neighborhoodScale) && wing.neighborhoodScale > 0);
    assert.strictEqual(wing.outline.length, 6);
  }

  // Supplied mode: returned normalised, and nothing is claimed about curvature.
  const { points: circle, normals } = unitCircle(12);
  const scaled = normals.map((c) => 1.5 * c);
  const supplied = gudhi.computeWingGeometry(circle, 0.3, Math.PI / 3, scaled);
  assert.strictEqual(supplied.length, 12);
  for (let i = 0; i < 12; i++) {
    assert.strictEqual(supplied[i].normalSource, 'supplied');
    assert.strictEqual(supplied[i].curvatureRadius, Infinity);
    assert.strictEqual(supplied[i].neighborhoodScale, Infinity);
    assert.ok(Math.abs(supplied[i].normal[0] - normals[2 * i]) < 1e-15);
    assert.ok(Math.abs(supplied[i].normal[1] - normals[2 * i + 1]) < 1e-15);
  }
  // And the readback still rebuilds its own run exactly.
  assertIdenticalComplexes(
    'supplied readback',
    gudhi.computeWingComplex(circle, 0.3, Math.PI / 3, scaled, 2),
    gudhi.computeWingComplex(circle, 0.3, Math.PI / 3, flatNormals(supplied), 2)
  );

  gudhi.dispose();
});

test('computeWingGeometry - outline is the concave hexagon of Eqs. 3.2-3.4', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const { points } = await dataset('ellipse_2d');
  for (const q of [0, 0.25, 1]) {
    for (const theta of [0.4, (19 * Math.PI) / 40, Math.PI / 2]) {
      const geometry = gudhi.computeWingGeometry(points, q, theta, 6);
      for (const eps of [0.2, 1, 3]) {
        for (const wing of geometry) {
          const [x, y] = wing.point;
          const [ax, ay] = wing.normal;
          // Spine direction is -alpha (the osculating-centre side); the wing
          // edges sit at +-theta from it.
          const rot = (vx, vy, ang) => [
            vx * Math.cos(ang) - vy * Math.sin(ang),
            vx * Math.sin(ang) + vy * Math.cos(ang)
          ];
          const [ux, uy] = rot(-ax, -ay, theta);
          const [px, py] = rot(-ax, -ay, -theta);
          const A = [x + q * eps * ax, y + q * eps * ay];
          const D = [x - q * eps * ax, y - q * eps * ay];
          const want = [
            A,
            [A[0] + eps * ux, A[1] + eps * uy],
            [D[0] + eps * ux, D[1] + eps * uy],
            D,
            [D[0] + eps * px, D[1] + eps * py],
            [A[0] + eps * px, A[1] + eps * py]
          ];
          for (let v = 0; v < 6; v++) {
            const gx = x + eps * wing.outline[v][0];
            const gy = y + eps * wing.outline[v][1];
            assert.ok(
              Math.abs(gx - want[v][0]) < 1e-13 && Math.abs(gy - want[v][1]) < 1e-13,
              `q=${q} theta=${theta} eps=${eps} vertex ${v}: ` +
              `(${gx},${gy}) vs (${want[v][0]},${want[v][1]})`
            );
          }
        }
      }
    }
  }

  gudhi.dispose();
});

test('computeWingGeometry - the documented degenerate normal paths are reported', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  // Exactly collinear: the circle fit's normal equations are singular, so no
  // radius exists at all and the PCA tangent takes over.
  const line = [];
  for (let i = 0; i < 10; i++) line.push(i, 0);
  for (const wing of gudhi.computeWingGeometry(line, 0.3, Math.PI / 3, 4)) {
    assert.strictEqual(wing.normalSource, 'tangent');
    assert.strictEqual(wing.curvatureRadius, Infinity);
    assert.ok(Number.isFinite(wing.neighborhoodScale));
    assert.ok(Math.abs(Math.abs(wing.normal[1]) - 1) < 1e-6, 'tangent normal is +-e_y');
  }

  // An arc of radius 1e7 sampled at spacing 1: the fit succeeds, but the radius
  // is over 1e6 times the kNN scale, so the |kappa| clamp fires and the
  // reported radius shows why.
  const arc = [];
  const radius = 1e7;
  for (let i = 0; i < 9; i++) {
    const a = (i - 4) / radius;
    arc.push(radius * Math.sin(a), radius * (Math.cos(a) - 1));
  }
  const clamped = gudhi.computeWingGeometry(arc, 0.3, Math.PI / 3, 4)[4];
  assert.strictEqual(clamped.normalSource, 'tangent');
  assert.ok(Number.isFinite(clamped.curvatureRadius));
  assert.ok(
    clamped.curvatureRadius > 1e6 * clamped.neighborhoodScale,
    `clamp should have fired: radius ${clamped.curvatureRadius}, ` +
    `scale ${clamped.neighborhoodScale}`
  );

  // A well-curved sample keeps its osculating normal, so the fallback is not
  // the only outcome on offer.
  const { points: circle } = unitCircle(16);
  for (const wing of gudhi.computeWingGeometry(circle, 0.3, Math.PI / 3, 4)) {
    assert.strictEqual(wing.normalSource, 'osculating');
    assert.ok(Math.abs(wing.curvatureRadius - 1) < 1e-9);
  }

  gudhi.dispose();
});

test('computeWingGeometry - input validation matches the builder', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();

  const points = [0, 0, 1, 0];
  assert.throws(() => gudhi.computeWingGeometry([0, 0, 1], 0, Math.PI / 2, 3), /2D only/);
  assert.throws(() => gudhi.computeWingGeometry([0, 0], 0, Math.PI / 2, 3), /at least 2 points/);
  assert.throws(
    () => gudhi.computeWingGeometry(points, -0.1, Math.PI / 2, 3),
    /q must lie in \[0, 1\]/
  );
  assert.throws(
    () => gudhi.computeWingGeometry(points, 0, 0, 3),
    /theta must lie in \(0, pi\/2\]/
  );
  assert.throws(
    () => gudhi.computeWingGeometry(points, 0, Math.PI / 2, [1, 0]),
    /normalsOrK must be a scalar k/
  );
  assert.throws(
    () => gudhi.computeWingGeometry([0, 0, NaN, 0], 0, Math.PI / 2, 3),
    /finite/
  );
  // k below 2, non-integer k and a zero normal are rejected inside
  // resolve_wing_normals, the builder's own call. The C++ message does not cross
  // the embind boundary in this build, so only the wrapper's context shows.
  assert.throws(
    () => gudhi.computeWingGeometry(points, 0, Math.PI / 2, 1),
    /Wing geometry computation failed/
  );
  assert.throws(
    () => gudhi.computeWingGeometry(points, 0, Math.PI / 2, 2.5),
    /Wing geometry computation failed/
  );
  assert.throws(
    () => gudhi.computeWingGeometry(points, 0, Math.PI / 2, [0, 0, 1, 0]),
    /Wing geometry computation failed/
  );
  // The builder rejects the same three, so the two entry points stay in step.
  assert.throws(
    () => gudhi.computeWingComplex(points, 0, Math.PI / 2, 1),
    /Wing complex computation failed/
  );
  assert.throws(
    () => gudhi.computeWingComplex(points, 0, Math.PI / 2, 2.5),
    /Wing complex computation failed/
  );
  assert.throws(
    () => gudhi.computeWingComplex(points, 0, Math.PI / 2, [0, 0, 1, 0]),
    /Wing complex computation failed/
  );

  gudhi.dispose();
});
