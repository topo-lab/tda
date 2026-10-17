/**
 * The `flatTolerance` option of alphaComplex, alphaPersistence and
 * delaunayCechComplex (rust-port-2026-10, report 34): opt-in flattening of
 * nearly flat clouds.
 *
 * Without the option every cloud is built at its exact affine rank. With it,
 * a cloud of full exact rank whose least-squares line (then plane) leaves no
 * point farther than `flatTolerance × extent` is projected onto it, and the
 * result is the exact complex of the projected points, with `flattened:
 * { rank, maxDistance }`. Checked here:
 *  F1  the option's validation: a finite number >= 0, RangeError (TypeError
 *      for a non-number) naming it;
 *  F2  a decimal plane: 3D without the option, flattened to rank 2 with it
 *      (no tetrahedra, maxDistance within the tolerance), the same from
 *      alphaPersistence; a tolerance below the residual leaves it 3D;
 *  F3  exactly flat input is the same with and without the option, and
 *      reports nothing;
 *  F4  a decimal line flattens to rank 1;
 *  F5  the bound: for unweighted input every radius-scale diagram of the
 *      flattened complex is within bottleneck distance maxDistance of the
 *      input's (up to the values' stated accuracy);
 *  F6  delaunayCechComplex: a decimal plane in 3D (rank 2), a decimal line
 *      in 2D (rank 1);
 *  F7  weighted input flattens and keeps its weights (no bound claimed).
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { load, alphaComplex, alphaPersistence, delaunayCechComplex, diagramBottleneck } from '@topolab/tda-wasm';

await load();

/** xorshift in [0, 1). */
function rng(seed) {
  let s = BigInt(seed) | 1n;
  return () => {
    s ^= (s << 13n) & 0xffffffffffffffffn;
    s ^= s >> 7n;
    s ^= (s << 17n) & 0xffffffffffffffffn;
    return Number(s >> 11n) / 2 ** 53;
  };
}

/** o + s a + t b with orthonormal decimal a, b (rounded, so not exactly coplanar). */
function decimalPlane(n, seed = 7) {
  const r = rng(seed);
  const o = [0.3, -0.2, 0.5], a = [0.6, 0.48, 0.0], b = [-0.36, 0.48, 0.8];
  const c = new Float64Array(3 * n);
  for (let i = 0; i < n; i++) {
    const s = r(), t = r();
    for (let d = 0; d < 3; d++) c[3 * i + d] = o[d] + s * a[d] + t * b[d];
  }
  return { coords: c, d: 3 };
}

/** A plane of thickness h: z = 0.1 x + 0.2 y + h u, u uniform in [0, 1). */
function sheet(n, h, seed = 11) {
  const r = rng(seed);
  const c = new Float64Array(3 * n);
  for (let i = 0; i < n; i++) {
    const x = r(), y = r();
    c.set([x, y, 0.1 * x + 0.2 * y + h * r()], 3 * i);
  }
  return { coords: c, d: 3 };
}

/** o + s a with a decimal direction, in dimension d. */
function decimalLine(n, d, seed = 5) {
  const r = rng(seed);
  const o = [0.1, 0.7, -0.3].slice(0, d), a = [0.6, 0.8, 0.0].slice(0, d);
  const c = new Float64Array(d * n);
  for (let i = 0; i < n; i++) {
    const s = r();
    for (let k = 0; k < d; k++) c[d * i + k] = o[k] + s * a[k];
  }
  return { coords: c, d };
}

/** Exactly coplanar: z = 0.25 x - 0.5 y on dyadic x, y. */
function dyadicPlane(n, seed = 3) {
  const r = rng(seed);
  const c = new Float64Array(3 * n);
  for (let i = 0; i < n; i++) {
    const x = Math.floor(r() * 1024) / 1024, y = Math.floor(r() * 1024) / 1024;
    c.set([x, y, 0.25 * x - 0.5 * y], 3 * i);
  }
  return { coords: c, d: 3 };
}

/** Largest distance of a point from the centroid. */
function extent(cloud) {
  const { coords, d } = cloud;
  const n = coords.length / d;
  const c = new Array(d).fill(0);
  for (let i = 0; i < n; i++) for (let k = 0; k < d; k++) c[k] += coords[d * i + k] / n;
  let m = 0;
  for (let i = 0; i < n; i++) {
    let s = 0;
    for (let k = 0; k < d; k++) s += (coords[d * i + k] - c[k]) ** 2;
    m = Math.max(m, Math.sqrt(s));
  }
  return m;
}

function topDimension(complex) {
  let top = 0;
  for (let i = 0; i + 1 < complex.offsets.length; i++) top = Math.max(top, complex.offsets[i + 1] - complex.offsets[i] - 1);
  return top;
}

const TOL = 1e-12;

test('F1 flatTolerance must be a finite number >= 0', () => {
  const cloud = decimalPlane(20);
  const calls = [
    (t) => alphaComplex(cloud, { flatTolerance: t }),
    (t) => alphaPersistence(cloud, { flatTolerance: t }),
    (t) => delaunayCechComplex(cloud, { maxRadius: Infinity, flatTolerance: t }),
  ];
  for (const call of calls) {
    for (const bad of [-1, -0.5e-300, NaN, Infinity, -Infinity]) {
      assert.throws(() => call(bad), { name: 'RangeError', message: `flatTolerance must be a finite non-negative number, got ${bad}` });
    }
    for (const bad of ['1e-9', null, true, 1n]) {
      assert.throws(() => call(bad), { name: 'TypeError', message: /^flatTolerance must be a number, got / });
    }
    // 0 is valid: only a residual that rounds to 0 flattens.
    assert.doesNotThrow(() => call(0));
    assert.doesNotThrow(() => call(undefined));
  }
});

test('F2 a decimal plane is 3D without the option and flattened with it', () => {
  const cloud = decimalPlane(200);
  const plain = alphaComplex(cloud);
  assert.equal(topDimension(plain), 3);
  assert.equal('flattened' in plain, false);

  const flat = alphaComplex(cloud, { flatTolerance: TOL });
  assert.equal(topDimension(flat), 2);
  assert.equal(flat.flattened.rank, 2);
  assert.ok(flat.flattened.maxDistance > 0, `${flat.flattened.maxDistance}`);
  assert.ok(flat.flattened.maxDistance <= TOL * extent(cloud), `${flat.flattened.maxDistance}`);
  assert.deepEqual(Object.keys(flat.flattened).sort(), ['maxDistance', 'rank']);

  const p = alphaPersistence(cloud, { flatTolerance: TOL, complex: true });
  assert.deepEqual(p.flattened, flat.flattened);
  assert.deepEqual(p.complex.filtrations, flat.filtrations);
  assert.deepEqual(p.complex.flattened, flat.flattened);
  assert.equal('flattened' in alphaPersistence(cloud), false);

  // A tolerance below the residual leaves the cloud in 3D, untouched.
  const tight = alphaComplex(cloud, { flatTolerance: 1e-18 });
  assert.equal('flattened' in tight, false);
  assert.deepEqual(tight.filtrations, plain.filtrations);
  assert.deepEqual(tight.vertices, plain.vertices);
});

test('F3 exactly flat input is the same with and without the option', () => {
  for (const cloud of [dyadicPlane(300), { coords: Float64Array.from([0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0, 0.5, 0.25, 0]), d: 3 }]) {
    const plain = alphaComplex(cloud);
    for (const t of [0, 1e-12, 0.5]) {
      const flat = alphaComplex(cloud, { flatTolerance: t });
      assert.equal('flattened' in flat, false);
      assert.deepEqual(flat, plain);
      const dc = delaunayCechComplex(cloud, { maxRadius: Infinity, flatTolerance: t });
      assert.deepEqual(dc, delaunayCechComplex(cloud, { maxRadius: Infinity }));
    }
  }
});

test('F4 a decimal line flattens to rank 1', () => {
  const cloud = decimalLine(50, 3);
  assert.equal(topDimension(alphaComplex(cloud)) >= 2, true);
  const flat = alphaComplex(cloud, { flatTolerance: TOL });
  assert.equal(flat.flattened.rank, 1);
  assert.equal(topDimension(flat), 1);
  // 49 edges and 50 vertices: a path.
  assert.equal(flat.offsets.length - 1, 99);
});

/** The radius-scale pairs of dimension k (squared radii to radii for alpha). */
function radii(diagram, k) {
  const p = diagram.pairs[k] ?? new Float64Array(0);
  return diagram.scale === 'squaredRadius' ? p.map((v) => Math.sqrt(Math.max(v, 0))) : p;
}

test('F5 the diagrams move by at most maxDistance (unweighted)', () => {
  const clouds = [
    ['decimal plane', decimalPlane(150), TOL],
    ['sheet 1e-4', sheet(150, 1e-4), 1e-3],
    ['sheet 1e-2', sheet(120, 1e-2, 13), 0.05],
    ['decimal line', decimalLine(40, 3), TOL],
  ];
  for (const [name, cloud, tol] of clouds) {
    const flat = alphaPersistence(cloud, { flatTolerance: tol, complex: true });
    assert.ok(flat.flattened, `${name} flattened`);
    const delta = flat.flattened.maxDistance;
    const plain = alphaPersistence(cloud);
    const dc = delaunayCechComplex(cloud, { maxRadius: Infinity, flatTolerance: tol });
    assert.deepEqual(dc.flattened, flat.flattened, `${name} the same projection`);
    for (let k = 0; k < 3; k++) {
      const a = radii(plain, k), b = radii(flat, k);
      // Accuracy of the values: 2^-44 relative per value (report 33), on radii.
      const slack = 2 ** -40 * Math.max(1, ...a.filter(Number.isFinite), ...b.filter(Number.isFinite));
      const d = diagramBottleneck(a, b).distance;
      assert.ok(d <= delta + slack, `${name} H${k}: bottleneck ${d} > maxDistance ${delta}`);
    }
  }
});

test('F6 delaunayCechComplex flattens planes in 3D and lines in 2D', () => {
  const plane = delaunayCechComplex(decimalPlane(100), { maxRadius: Infinity, flatTolerance: TOL });
  assert.equal(plane.flattened.rank, 2);
  assert.equal(topDimension(plane), 2);
  const line2 = decimalLine(30, 2);
  assert.equal(topDimension(delaunayCechComplex(line2, { maxRadius: Infinity })), 2);
  const flat = delaunayCechComplex(line2, { maxRadius: Infinity, flatTolerance: TOL });
  assert.equal(flat.flattened.rank, 1);
  assert.equal(topDimension(flat), 1);
  // A 1D cloud is never flattened.
  const line1 = { coords: Float64Array.from([0, 0.1, 0.3, 0.7]), d: 1 };
  assert.equal('flattened' in delaunayCechComplex(line1, { maxRadius: Infinity, flatTolerance: 1 }), false);
});

test('F7 weighted input flattens with its weights', () => {
  const cloud = decimalPlane(80);
  const weights = Array.from({ length: 80 }, (_, i) => (i % 5) * 1e-3);
  const flat = alphaComplex(cloud, { weights, flatTolerance: TOL });
  assert.equal(flat.flattened.rank, 2);
  // A vertex enters at minus its weight.
  const vertexValues = [];
  for (let i = 0; i + 1 < flat.offsets.length; i++) {
    if (flat.offsets[i + 1] - flat.offsets[i] === 1) vertexValues[flat.vertices[flat.offsets[i]]] = flat.filtrations[i];
  }
  for (let i = 0; i < 80; i++) if (vertexValues[i] !== undefined) assert.equal(vertexValues[i], -weights[i]);
});
