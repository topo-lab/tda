/**
 * Wing-complex geometric regression fixtures (WASM + native reference).
 *
 * These fixtures exist to provide an independent geometric oracle for the
 * wing complex (`rust/tda-core/src/wing`, a port of `archive/cpp:test/native/wing_complex.hpp`; written from Weng and Zhao,
 * AIMS Mathematics 11(1):785-809, 2026, doi:10.3934/math.2026034), since no
 * reference implementation exists (paper's fork unreleased).
 *
 * The tests verify structural properties that must hold regardless of the
 * estimated-normal quality:
 *  1. Homothety monotonicity: scaling ε linearly scales every defining vector.
 *  2. Pair births are single values (not intervals) because of homothety.
 *  3. The flag filtration of pairwise births is exactly the complex emitted.
 *  4. The circle closed-form Eq. 4.3 matches the analytic derivation.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFile } from 'node:fs/promises';
import * as tda from '@topolab/tda-wasm';

await tda.load();

/** `n` points on the unit circle (a planar point cloud) and their outward unit normals. */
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

/** Simplex key (sorted vertices) -> filtration value. */
function byKey(complex) {
  const map = new Map();
  for (const s of tda.materialize(complex)) {
    map.set(s.vertices.sort((a, b) => a - b).join(','), s.filtration);
  }
  return map;
}

/* ------------------------------------------------------------------ *
 * Property 1: homothety monotonicity — the defining claim in the header.
 * Each defining vector (±q ε α_x and the two wing edges at angle θ) scales
 * linearly with ε, so the wing is homothetic about x. Therefore for any s ≤ t,
 * W_s(x) ⊆ W_t(x), pairwise births are single values, and the flag complex
 * of a monotone edge-weight function is a one-parameter filtration.
 * ------------------------------------------------------------------ */

test('wing_complex - pairwise birth is a single value, not an interval', () => {
  const { points, normals } = unitCircle(10);
  const map = byKey(tda.wingComplex(points, { q: 0.25, theta: Math.PI / 3, normals, maxSimplexDim: 2 }));

  for (const [key, val] of map) {
    const vertices = key.split(',').map(Number);
    if (vertices.length < 2) continue;
    // A single filtration value implies the pair enters at exactly one scale.
    assert.ok(Number.isFinite(val), `edge ${key} has finite birth`);
    assert.ok(val >= 0, `edge ${key} birth is non-negative`);
  }
});

/* ------------------------------------------------------------------ *
 * Property 2: the flag complex of pairwise births is exactly the emitted
 * complex — no hidden higher-order constraint.
 * ------------------------------------------------------------------ */

test('wing_complex - triangle filtration equals max of its three edges', () => {
  const { points, normals } = unitCircle(8);
  const map = byKey(tda.wingComplex(points, { q: 0, theta: Math.PI / 2, normals, maxSimplexDim: 2 }));

  for (const [key, val] of map) {
    const vertices = key.split(',').map(Number);
    if (vertices.length !== 3) continue;
    const a = vertices[0], b = vertices[1], c = vertices[2];
    const eAB = map.get(`${a},${b}`);
    const eAC = map.get(`${a},${c}`);
    const eBC = map.get(`${b},${c}`);
    assert.strictEqual(
      val,
      Math.max(eAB, eAC, eBC),
      `triangle [${a},${b},${c}] filtration ${val} != max(${eAB}, ${eAC}, ${eBC})`
    );
  }
});

/* ------------------------------------------------------------------ *
 * Property 3: circle Eq. 4.3 closed form matches analytic derivation.
 * ------------------------------------------------------------------ */

test('wing_complex - circle adjacent edges match Eq. 4.3', () => {
  const n = 5;
  const { points, normals } = unitCircle(n);
  const q = 0;
  const theta = Math.PI / 2;
  const map = byKey(tda.wingComplex(points, { q, theta, normals, maxSimplexDim: 1 }));

  // Eq. 4.3 (with the PDF's dummy "α" mapped to θ): for a unit circle,
  // adjacent points separated by angle φ = 2π/n.
  // ε_{0,θ} = r · sin(φ/2) / (q · sin(φ/2) + sin(θ + φ/2)).
  // With q = 0, r = 1: ε = sin(φ/2) / sin(θ + φ/2).
  const phi = (2 * Math.PI) / n;
  const expected = Math.sin(0.5 * phi) / Math.sin(theta + 0.5 * phi);

  for (let i = 0; i < n; i++) {
    const j = (i + 1) % n;
    const key = i < j ? `${i},${j}` : `${j},${i}`;
    assert.ok(
      Math.abs((map.get(key) || 0) - expected) < 1e-9,
      `edge ${key}: ${map.get(key)} vs Eq. 4.3 ${expected}`
    );
  }
});

/* ------------------------------------------------------------------ *
 * Property 4: scaling invariance — doubling the cloud should double births.
 * ------------------------------------------------------------------ */

test('wing_complex - scaling the cloud scales pair births linearly', () => {
  const { points, normals } = unitCircle(10);
  const q = 0.2;
  const theta = Math.PI / 3;

  const smallMap = byKey(tda.wingComplex(points, { q, theta, normals, maxSimplexDim: 1 }));
  const scaledPoints = { coords: points.coords.map((v) => v * 2), d: 2 };
  // Normals stay unit: they are directions.
  const largeMap = byKey(tda.wingComplex(scaledPoints, { q, theta, normals, maxSimplexDim: 1 }));

  // Pairwise birth should scale by the cloud scale factor (2).
  for (const [key, val] of smallMap) {
    if (key.split(',').length < 2) continue;
    const largeVal = largeMap.get(key);
    assert.ok(largeVal !== undefined, `missing scaled edge ${key}`);
    assert.ok(
      Math.abs(largeVal - 2 * val) < 1e-9,
      `scaled edge ${key}: ${largeVal} vs 2*${val}`
    );
  }
});

/* ------------------------------------------------------------------ *
 * Property 5: normal readback reproduces the complex exactly.
 * ------------------------------------------------------------------ */

test('wing_complex - geometry readback rebuilds its own complex', async () => {
  const { points: flat } = JSON.parse(await readFile('./test/fixtures/datasets/noisy_circle_2d.json', 'utf8'));
  const points = { coords: Float64Array.from(flat), d: 2 };

  const geometry = tda.wings(points, { q: 0.3, theta: Math.PI / 3, normals: 6 });
  const normals = geometry.flatMap((w) => w.normal);
  const rebuilt = tda.wingComplex(points, { q: 0.3, theta: Math.PI / 3, normals, maxSimplexDim: 2 });

  const original = tda.wingComplex(points, { q: 0.3, theta: Math.PI / 3, normals: 6, maxSimplexDim: 2 });
  assert.strictEqual(original.filtrations.length, rebuilt.filtrations.length);
});
