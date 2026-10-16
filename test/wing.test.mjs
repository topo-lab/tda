/**
 * 2D wing complex (flag / Rips-type, never a nerve) through the public API.
 *
 * Written from Weng–Zhao, AIMS Mathematics 11(1):785–809, 2026,
 * doi:10.3934/math.2026034. Pair births are analytic; this file only checks
 * the TypeScript functions + WASM export. The independent oracles of the C++
 * archive/cpp:test/native/test_wing.cpp (on the branch archive/cpp since
 * 2026-10-16) are ported in rust/tda-core/tests/wing_oracles_from_native.rs.
 *
 * Eq. 4.3 closed form used here (PDF's "α" is θ):
 *   ε = r sin(φ/2) / (q sin(φ/2) + sin(θ + φ/2))
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import * as tda from '@topolab/tda-wasm';

const __dirname = dirname(fileURLToPath(import.meta.url));

await tda.load();

/** A dataset fixture, its points as a planar point cloud `{ coords, d: 2 }`. */
async function dataset(name) {
  const raw = await readFile(join(__dirname, 'fixtures', 'datasets', `${name}.json`), 'utf-8');
  const { points, dimension } = JSON.parse(raw);
  assert.strictEqual(dimension, 2);
  return { points: { coords: Float64Array.from(points), d: 2 } };
}

/** A planar point cloud from a flat `[x0, y0, x1, y1, …]` array. */
const planar = (flat) => ({ coords: Float64Array.from(flat), d: 2 });

function circleClosedForm(r, phi, q, theta) {
  const s = Math.sin(0.5 * phi);
  return (r * s) / (q * s + Math.sin(theta + 0.5 * phi));
}

/** `n` points on the unit circle and their outward unit normals. */
function unitCircle(n) {
  const coords = new Float64Array(2 * n);
  const normals = new Float64Array(2 * n);
  for (let i = 0; i < n; i++) {
    const a = (2 * Math.PI * i) / n;
    coords[2 * i] = normals[2 * i] = Math.cos(a);
    coords[2 * i + 1] = normals[2 * i + 1] = Math.sin(a);
  }
  return { points: { coords, d: 2 }, normals };
}

function byKey(result) {
  const map = new Map();
  for (const s of tda.materialize(result)) {
    map.set([...s.vertices].sort((a, b) => a - b).join(','), s.filtration);
  }
  return map;
}

test('wingComplex - unit-circle adjacent edges match Eq. 4.3', () => {
  const n = 5;
  const { points, normals } = unitCircle(n);
  // q=0, θ=π/2 is the tangent-tangent case (ε = r tan(φ/2)). The other two
  // pin the q>0 closed form that native archive/cpp:test/native/test_wing.cpp
  // already checks: the WASM boundary must emit the same analytic births, not
  // a re-intersection.
  const cases = [
    { q: 0, theta: Math.PI / 2 },
    { q: 0.2, theta: Math.PI / 3 },
    { q: 1 / 3, theta: (19 * Math.PI) / 40 }
  ];

  for (const { q, theta } of cases) {
    const result = tda.wingComplex(points, { q, theta, normals, maxSimplexDim: 1 });
    assert.strictEqual(result.scale, 'epsilon');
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
});

test('wingComplex - flag filtration is max of pairwise births', () => {
  const clouds = [
    {
      name: 'equilateral',
      points: planar([1, 0, -0.5, Math.sqrt(3) / 2, -0.5, -Math.sqrt(3) / 2]),
      normals: [1, 0, -0.5, Math.sqrt(3) / 2, -0.5, -Math.sqrt(3) / 2]
    },
    { name: 'unit_circle_8', ...unitCircle(8) }
  ];

  for (const cloud of clouds) {
    const result = tda.wingComplex(cloud.points, { q: 0, theta: Math.PI / 2, normals: cloud.normals, maxSimplexDim: 2 });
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
});

test('wingComplex - scaling the cloud scales pair births linearly', () => {
  // Homothety about each sample (header of
  // archive/cpp:test/native/wing_complex.hpp): every defining vector scales
  // with ε, so a global scale of the cloud must scale every finite birth by
  // the same factor. Normals stay unit; they are directions.
  const { points, normals } = unitCircle(10);
  const q = 0.2;
  const theta = Math.PI / 3;
  const scale = 2;

  const small = tda.wingComplex(points, { q, theta, normals, maxSimplexDim: 2 });
  const large = tda.wingComplex(
    { coords: points.coords.map((v) => v * scale), d: 2 }, { q, theta, normals, maxSimplexDim: 2 });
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
});

test('wingComplex - estimated k and supplied-normal array both accepted', () => {
  const { points, normals } = unitCircle(8);
  const fromK = tda.wingComplex(points, { q: 0, theta: Math.PI / 2, normals: 4, maxSimplexDim: 1 });
  const fromNormals = tda.wingComplex(points, { q: 0, theta: Math.PI / 2, normals, maxSimplexDim: 1 });
  const fromArray = tda.wingComplex(points, { q: 0, theta: Math.PI / 2, normals: Array.from(normals), maxSimplexDim: 1 });
  assert.ok(fromK.filtrations.length >= 8);
  assert.ok(fromNormals.filtrations.length >= 8);
  // The normals may be a Float64Array or an array of numbers.
  assert.deepStrictEqual(fromArray, fromNormals);
});

test('wingComplex - input validation', () => {
  const points = planar([0, 0, 1, 0]);
  const range = (message) => ({ name: 'RangeError', message });
  const base = { q: 0, theta: Math.PI / 2, normals: 3 };

  // Planar only: d must be 2, and the coordinates a whole number of points.
  assert.throws(
    () => tda.wingComplex({ coords: Float64Array.of(0, 0, 1, 0, 0, 1), d: 3 }, base),
    range(/^points\.d must be 2, got 3$/)
  );
  assert.throws(
    () => tda.wingComplex({ coords: Float64Array.of(0, 0, 1), d: 2 }, base),
    range(/^points\.coords must hold a positive whole number of points of 2 coordinates, got length 3$/)
  );
  assert.throws(
    () => tda.wingComplex(planar([0, 0]), base),
    range(/^points must hold at least 2 points, got 1$/)
  );
  assert.throws(
    () => tda.wingComplex(points, { ...base, q: -0.1 }),
    range(/^q must lie in \[0, 1\], got -0\.1$/)
  );
  assert.throws(
    () => tda.wingComplex(points, { ...base, theta: 0 }),
    range(/^theta must lie in \(0, π\/2\], got 0$/)
  );
  assert.throws(
    () => tda.wingComplex(points, { ...base, maxSimplexDim: -1 }),
    range(/^maxSimplexDim must be an integer from 0 to 2147483647, got -1$/)
  );
  for (const maxEpsilon of [0, -1, Number.NaN]) {
    assert.throws(
      () => tda.wingComplex(points, { ...base, maxSimplexDim: 2, maxEpsilon }),
      range(new RegExp(`^maxEpsilon must be positive, got ${maxEpsilon}$`))
    );
  }
  // An array of normals must hold one unit normal per point.
  assert.throws(
    () => tda.wingComplex(points, { ...base, normals: [1, 0] }),
    range(/^normals must have two coordinates per point \(4\), got length 2$/)
  );
  assert.throws(
    () => tda.wingComplex(points, { q: 0, theta: Math.PI / 2 }),
    { name: 'TypeError', message: /^normals must be a neighbour count or the unit normals, got undefined$/ }
  );
  assert.throws(
    () => tda.wingComplex(planar([0, 0, NaN, 0]), base),
    range(/^points\.coords\[2\] must be finite, got NaN$/)
  );
  assert.throws(
    () => tda.wingComplex(planar([0, 0, Infinity, 0]), base),
    range(/^points\.coords\[2\] must be finite, got Infinity$/)
  );
});

/* ------------------------------------------------------------------ *
 * Renderer readback: wings().
 *
 * The claim being tested is not "these numbers look like normals" but
 * "these ARE the builder's normals": passing them back in as the
 * supplied-normal array has to reproduce the k-mode complex bit for
 * bit. If it did not, a renderer drawing the returned wings would be
 * drawing a different wing than the one whose birth is on the barcode,
 * which is the honesty gap this function closes.
 * ------------------------------------------------------------------ */

/** Flat 2n array of the normals a geometry readback reports. */
const flatNormals = (geometry) => geometry.flatMap((w) => w.normal);

/** Bit-for-bit stream equality: same order, same vertices, same filtration doubles. */
function assertIdenticalComplexes(label, flatA, flatB) {
  const a = tda.materialize(flatA);
  const b = tda.materialize(flatB);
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

test('wings - returned normals rebuild the k-mode complex bit for bit', async () => {
  const clouds = [
    { name: 'unit_circle', points: unitCircle(16).points, maxEpsilon: Infinity },
    { name: 'noisy_circle_2d', points: (await dataset('noisy_circle_2d')).points, maxEpsilon: 0.5 },
    { name: 'ellipse_2d', points: (await dataset('ellipse_2d')).points, maxEpsilon: 0.5 },
    { name: 'dogbone_2d', points: (await dataset('dogbone_2d')).points, maxEpsilon: 0.5 }
  ];
  const params = [
    { q: 0, theta: Math.PI / 2 },
    { q: 1 / 3, theta: (19 * Math.PI) / 40 },
    { q: 0.25, theta: Math.PI / 6 }
  ];

  let compared = 0;
  let simplicesCompared = 0;
  for (const cloud of clouds) {
    const n = cloud.points.coords.length / 2;
    for (const k of [4, 8]) {
      // One readback, at parameters unrelated to the rebuilds below: the
      // normals do not depend on (q, theta), only on the cloud and k.
      const geometry = tda.wings(cloud.points, { q: 0.2, theta: Math.PI / 3, normals: k });
      const normals = flatNormals(geometry);
      assert.strictEqual(normals.length, 2 * n, `${cloud.name}: 2n normals`);

      for (const { q, theta } of params) {
        const fromK = tda.wingComplex(cloud.points, { q, theta, normals: k, maxSimplexDim: 2, maxEpsilon: cloud.maxEpsilon });
        const fromReadback = tda.wingComplex(
          cloud.points, { q, theta, normals, maxSimplexDim: 2, maxEpsilon: cloud.maxEpsilon }
        );
        assertIdenticalComplexes(
          `${cloud.name} k=${k} q=${q} theta=${theta}`, fromK, fromReadback
        );
        assert.ok(
          fromK.filtrations.length > n,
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
});

test('wings - one unit-normal record per point in both modes', async () => {
  const { points } = await dataset('noisy_circle_2d');
  const n = points.coords.length / 2;

  const estimated = tda.wings(points, { q: 0.3, theta: Math.PI / 3, normals: 6 });
  assert.strictEqual(estimated.length, n);
  assert.strictEqual(flatNormals(estimated).length, 2 * n);
  for (let i = 0; i < n; i++) {
    const wing = estimated[i];
    assert.deepStrictEqual(wing.point, [points.coords[2 * i], points.coords[2 * i + 1]]);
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
  const supplied = tda.wings(circle, { q: 0.3, theta: Math.PI / 3, normals: scaled });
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
    tda.wingComplex(circle, { q: 0.3, theta: Math.PI / 3, normals: scaled, maxSimplexDim: 2 }),
    tda.wingComplex(circle, { q: 0.3, theta: Math.PI / 3, normals: flatNormals(supplied), maxSimplexDim: 2 })
  );
});

test('wings - outline is the concave hexagon of Eqs. 3.2-3.4', async () => {
  const { points } = await dataset('ellipse_2d');
  for (const q of [0, 0.25, 1]) {
    for (const theta of [0.4, (19 * Math.PI) / 40, Math.PI / 2]) {
      const geometry = tda.wings(points, { q, theta, normals: 6 });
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
});

test('wings - the documented degenerate normal paths are reported', () => {
  // Exactly collinear: the circle fit's normal equations are singular, so no
  // radius exists at all and the PCA tangent takes over.
  const line = [];
  for (let i = 0; i < 10; i++) line.push(i, 0);
  for (const wing of tda.wings(planar(line), { q: 0.3, theta: Math.PI / 3, normals: 4 })) {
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
  const clamped = tda.wings(planar(arc), { q: 0.3, theta: Math.PI / 3, normals: 4 })[4];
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
  for (const wing of tda.wings(circle, { q: 0.3, theta: Math.PI / 3, normals: 4 })) {
    assert.strictEqual(wing.normalSource, 'osculating');
    assert.ok(Math.abs(wing.curvatureRadius - 1) < 1e-9);
  }
});

test('wings - tied neighbour distances: the lowest indices are the neighbours', () => {
  // The 3 x 3 grid, point i * 3 + j at (i, j). The centre (point 4) has four
  // neighbours at distance 1 and point 5 three; with normals: 2 the two
  // nearest are the lowest indices among them, so point 4 fits the circle
  // through points 1 and 3 and point 5 the one through points 2 and 4, and
  // both normals are (1, 1) / sqrt(2). Since 2026-10-15; before, the C++
  // library's partition chose (and gave (1, -1) and (-1, 1) over sqrt(2)).
  const grid = [];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) grid.push(i, j);
  const wings = tda.wings(planar(grid), { q: 0.3, theta: Math.PI / 3, normals: 2 });
  const h = Math.sqrt(0.5);
  for (const i of [4, 5]) {
    assert.strictEqual(wings[i].normalSource, 'osculating');
    assert.ok(Math.abs(wings[i].normal[0] - h) < 1e-15, `${i}: ${wings[i].normal}`);
    assert.ok(Math.abs(wings[i].normal[1] - h) < 1e-15, `${i}: ${wings[i].normal}`);
  }
});

test('wings - input validation matches the builder', () => {
  const points = planar([0, 0, 1, 0]);
  const range = (message) => ({ name: 'RangeError', message });
  const base = { q: 0, theta: Math.PI / 2, normals: 3 };

  assert.throws(() => tda.wings({ coords: Float64Array.of(0, 0, 1, 0, 0, 1), d: 3 }, base),
    range(/^points\.d must be 2, got 3$/));
  assert.throws(() => tda.wings({ coords: Float64Array.of(0, 0, 1), d: 2 }, base),
    range(/^points\.coords must hold a positive whole number of points of 2 coordinates, got length 3$/));
  assert.throws(() => tda.wings(planar([0, 0]), base), range(/^points must hold at least 2 points, got 1$/));
  assert.throws(
    () => tda.wings(points, { ...base, q: -0.1 }),
    range(/^q must lie in \[0, 1\], got -0\.1$/)
  );
  assert.throws(
    () => tda.wings(points, { ...base, theta: 0 }),
    range(/^theta must lie in \(0, π\/2\], got 0$/)
  );
  assert.throws(
    () => tda.wings(points, { ...base, normals: [1, 0] }),
    range(/^normals must have two coordinates per point \(4\), got length 2$/)
  );
  assert.throws(
    () => tda.wings(planar([0, 0, NaN, 0]), base),
    range(/^points\.coords\[2\] must be finite, got NaN$/)
  );
  // k below 2 and a non-integer k are refused by the argument checks of both
  // functions; a zero normal is refused inside resolve_wing_normals, the
  // builder's own call, whose message now crosses the WASM boundary.
  const kMessage = (k) => range(new RegExp(`^normals must be an integer from 2 to 2147483647, got ${k}$`));
  const zeroNormal = range(/^resolve_wing_normals: normal must be a finite nonzero vector$/);
  assert.throws(() => tda.wings(points, { ...base, normals: 1 }), kMessage(1));
  assert.throws(() => tda.wings(points, { ...base, normals: 2.5 }), kMessage(2.5));
  assert.throws(() => tda.wings(points, { ...base, normals: [0, 0, 1, 0] }), zeroNormal);
  // The builder refuses the same three, so the two functions stay in step.
  assert.throws(() => tda.wingComplex(points, { ...base, normals: 1 }), kMessage(1));
  assert.throws(() => tda.wingComplex(points, { ...base, normals: 2.5 }), kMessage(2.5));
  assert.throws(() => tda.wingComplex(points, { ...base, normals: [0, 0, 1, 0] }), zeroNormal);
});
