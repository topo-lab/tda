/**
 * Box filtration (2D/3D) — a genuine nerve, by the Helly property of boxes.
 *
 * Written from Alvarado, Gupta and Krishnamoorthy, arXiv:2404.05859; the
 * paper's own repository returned 404 (checked 2026-09-01). This file covers
 * the JS wrapper, the WASM export and the two properties a user has to be
 * able to rely on: the complex really is the nerve, and every filtration
 * value sits exactly on the multiples of π. The growth solver's oracles
 * (arrangement-vertex enumeration, an independent all-subset nerve simulator)
 * live in test/native/test_box.cpp, under ASan/UBSan.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { GudhiPersistentCohomology, materialize } from '../dist/persistent_cohomology.js';

const __dirname = dirname(fileURLToPath(import.meta.url));

let shared;
async function instance() {
  if (!shared) {
    shared = new GudhiPersistentCohomology();
    await shared.initialize();
  }
  return shared;
}

async function dataset(name) {
  const raw = await readFile(join(__dirname, 'fixtures', 'datasets', `${name}.json`), 'utf-8');
  return JSON.parse(raw);
}

/** Simplex key -> filtration value, vertices sorted. */
function byKey(result) {
  const map = new Map();
  for (const s of materialize(result)) {
    map.set([...s.vertices].sort((a, b) => a - b).join(','), s.filtration);
  }
  return map;
}

/** Finite bars of one homology dimension, longest-lived first (pairs: Float64Array). */
function bars(persistence, dim) {
  return materialize(persistence)
    .filter((pair) => pair.dimension === dim && Number.isFinite(pair.death))
    .map((pair) => ({ birth: pair.birth, death: pair.death, life: pair.death - pair.birth }))
    .sort((lhs, rhs) => rhs.life - lhs.life);
}

const spectrum = (list, howMany = 5) => list
  .slice(0, howMany)
  .map((bar) => `${bar.life.toFixed(4)}[${bar.birth.toFixed(3)},${bar.death.toFixed(3)}]`)
  .join(' ');

/** True when `value` is an integer multiple of `step` to within rounding. */
function onGrid(value, step) {
  if (!Number.isFinite(value)) return true;
  return Math.abs(value / step - Math.round(value / step)) < 1e-9;
}

/** l∞ distance between points `a` and `b` of a flat cloud. */
function linf(points, dimension, a, b) {
  let worst = 0;
  for (let d = 0; d < dimension; d++) {
    const gap = Math.abs(points[dimension * a + d] - points[dimension * b + d]);
    if (gap > worst) worst = gap;
  }
  return worst;
}

/* ------------------------------------------------------------------ *
 * The structural claim: flag = nerve.
 * ------------------------------------------------------------------ */

test('computeBoxFiltration - every emitted simplex is a nerve simplex at its own value', async () => {
  const gudhi = await instance();
  // A 3D cloud with no symmetry, so the boxes grow to different shapes.
  const points = [
    0, 0, 0, 0.9, 0.2, 0.1, 0.3, 1.1, 0.4, 1.2, 1.0, 0.8,
    0.2, 0.4, 1.3, 1.4, 0.1, 1.1
  ];
  const result = gudhi.computeBoxFiltration(points, 3, 0.2, 0.5, undefined, 3, true);
  assert.strictEqual(result.diagnostics.iterationCapHits, 0);

  for (const simplex of materialize(result)) {
    if (simplex.vertices.length < 2) continue;
    const step = Math.round(simplex.filtration / result.stepSize);
    const boxes = result.boxes[step];

    // Nerve side: the whole family shares a point at that step.
    for (let d = 0; d < 3; d++) {
      let lo = -Infinity;
      let hi = Infinity;
      for (const v of simplex.vertices) {
        lo = Math.max(lo, boxes[v].lower[d]);
        hi = Math.min(hi, boxes[v].upper[d]);
      }
      assert.ok(
        lo <= hi,
        `simplex ${simplex.vertices} has no common point in axis ${d} at step ${step}`
      );
    }

    // Flag side: it does so exactly when all its pairs already do, which is
    // the Helly property and the reason no higher-order test is needed.
    for (let i = 0; i < simplex.vertices.length; i++) {
      for (let j = i + 1; j < simplex.vertices.length; j++) {
        const a = boxes[simplex.vertices[i]];
        const b = boxes[simplex.vertices[j]];
        for (let d = 0; d < 3; d++) {
          assert.ok(
            Math.max(a.lower[d], b.lower[d]) <= Math.min(a.upper[d], b.upper[d]),
            `pair ${simplex.vertices[i]},${simplex.vertices[j]} misses in axis ${d}`
          );
        }
      }
    }
  }
});

test('computeBoxFiltration - a simplex is born exactly when its last edge is', async () => {
  const gudhi = await instance();
  const points = [0, 0, 1.3, 0.2, 0.4, 1.1, 1.6, 1.4];
  const result = gudhi.computeBoxFiltration(points, 2, 0.1, 0.5, undefined, 3);
  const map = byKey(result);

  for (const [key, value] of map) {
    const vertices = key.split(',').map(Number);
    if (vertices.length < 3) continue;
    let worstEdge = 0;
    for (let i = 0; i < vertices.length; i++) {
      for (let j = i + 1; j < vertices.length; j++) {
        const edge = map.get(`${vertices[i]},${vertices[j]}`);
        assert.ok(edge !== undefined, `simplex ${key} is missing edge ${vertices[i]},${vertices[j]}`);
        worstEdge = Math.max(worstEdge, edge);
      }
    }
    assert.ok(
      Math.abs(value - worstEdge) < 1e-12,
      `simplex ${key} born at ${value}, its last edge at ${worstEdge}`
    );
  }
});

/* ------------------------------------------------------------------ *
 * Quantization and determinism: the two things a user must know.
 * ------------------------------------------------------------------ */

test('computeBoxFiltration - filtration values and bar endpoints lie on the π grid', async () => {
  const gudhi = await instance();
  const { points } = await dataset('noisy_circle_2d');
  const step = 0.15;
  const result = gudhi.computeBoxFiltration(points, 2, step, 0.5, 6, 2);

  for (const simplex of materialize(result)) {
    assert.ok(
      onGrid(simplex.filtration, step),
      `simplex ${simplex.vertices} born off-grid at ${simplex.filtration} (π = ${step})`
    );
    assert.ok(simplex.filtration <= 6 * step + 1e-12, 'maxSteps was not honoured');
  }

  // The consequence users have to plan for: diagrams are grids, so a diagram
  // computed at one π cannot be compared bar-for-bar with one at another.
  const persistence = gudhi.computePersistence(result, 2);
  for (const pair of materialize(persistence)) {
    assert.ok(onGrid(pair.birth, step), `birth ${pair.birth} off-grid`);
    assert.ok(onGrid(pair.death, step), `death ${pair.death} off-grid`);
  }
});

test('computeBoxFiltration - two calls agree exactly, including the boxes', async () => {
  const gudhi = await instance();
  const { points } = await dataset('dogbone_2d');
  const first = gudhi.computeBoxFiltration(points, 2, 0.1, 0.5, 5, 2, true);
  const second = gudhi.computeBoxFiltration(points, 2, 0.1, 0.5, 5, 2, true);

  assert.strictEqual(first.filtrations.length, second.filtrations.length);
  assert.deepStrictEqual(first.offsets, second.offsets);
  assert.deepStrictEqual(first.vertices, second.vertices);
  for (let i = 0; i < first.filtrations.length; i++) {
    // Bit-identical, not close: the step logic is integer and the intersection
    // tests are exact interval comparisons with no epsilon anywhere.
    assert.strictEqual(first.filtrations[i], second.filtrations[i]);
  }
  assert.deepStrictEqual(first.boxes, second.boxes);
  assert.deepStrictEqual(first.diagnostics, second.diagnostics);
});

/* ------------------------------------------------------------------ *
 * Monotonicity, and the two closed-form ends of the α range.
 * ------------------------------------------------------------------ */

test('computeBoxFiltration - boxes only grow, so the complexes nest', async () => {
  const gudhi = await instance();
  const points = [0, 0, 1.1, 0.3, 0.5, 1.4, 1.7, 1.2, 0.2, 0.9];
  const result = gudhi.computeBoxFiltration(points, 2, 0.2, 0.6, undefined, 2, true);

  for (let step = 1; step <= result.numSteps; step++) {
    for (let box = 0; box < points.length / 2; box++) {
      const before = result.boxes[step - 1][box];
      const after = result.boxes[step][box];
      for (let d = 0; d < 2; d++) {
        assert.ok(after.lower[d] <= before.lower[d], `box ${box} shrank from below at step ${step}`);
        assert.ok(after.upper[d] >= before.upper[d], `box ${box} shrank from above at step ${step}`);
        // Nothing may leave the neighbourhood of its own pivot point.
        const reach = step * result.stepSize + 1e-12;
        assert.ok(after.lower[d] >= points[2 * box + d] - reach);
        assert.ok(after.upper[d] <= points[2 * box + d] + reach);
      }
    }
  }
});

test('computeBoxFiltration - α = 0 never grows, so the complex stays discrete', async () => {
  const gudhi = await instance();
  const points = [0, 0, 0.7, 0.2, 2, 1.5, 1, -1];
  const result = gudhi.computeBoxFiltration(points, 2, 0.25, 0, undefined, 2, true);

  assert.strictEqual(result.numEdges, 0);
  assert.strictEqual(result.filtrations.length, 4);
  for (let step = 0; step <= result.numSteps; step++) {
    for (const box of result.boxes[step]) {
      assert.deepStrictEqual(box.lower, box.upper, 'an α = 0 box grew');
    }
  }
});

test('computeBoxFiltration - α = 1 is the l∞ Rips filtration sampled on the grid', async () => {
  const gudhi = await instance();
  const points = [0, 0, 0.7, 0.2, 2, 1.5, 1, -1];
  const step = 0.25;
  const result = gudhi.computeBoxFiltration(points, 2, step, 1, undefined, 2);
  const map = byKey(result);

  // At α = 1 every box is the full l∞ ball of radius j·π about its point, so
  // two of them meet at the first j with 2jπ >= the l∞ distance.
  for (let a = 0; a < 4; a++) {
    for (let b = a + 1; b < 4; b++) {
      const expected = Math.ceil(linf(points, 2, a, b) / (2 * step)) * step;
      assert.ok(
        Math.abs(map.get(`${a},${b}`) - expected) < 1e-12,
        `edge ${a},${b} born at ${map.get(`${a},${b}`)}, l∞ rule says ${expected}`
      );
    }
  }
});

/* ------------------------------------------------------------------ *
 * Small π, and degenerate clouds.
 * ------------------------------------------------------------------ */

test('computeBoxFiltration - at a tiny π only near-coincident points connect', async () => {
  const gudhi = await instance();
  // Two points 0.0015 apart, the rest a unit apart. Two steps of π = 0.001
  // reach 0.002, which strictly contains the close pair — the paper's
  // neighbourhood is open, so a point at exactly 0.002 would not yet count.
  const points = [0, 0, 0.0015, 0, 1, 0, 0, 1];
  const result = gudhi.computeBoxFiltration(points, 2, 0.001, 0.5, 2, 2);
  const map = byKey(result);

  assert.strictEqual(result.numEdges, 1, 'only the near-coincident pair may connect');
  assert.ok(map.has('0,1'), 'the near-coincident pair must connect');
  assert.ok(map.get('0,1') <= 2 * 0.001 + 1e-12);
});

test('computeBoxFiltration - duplicate points are accepted and connect at 0', async () => {
  const gudhi = await instance();
  // Unlike computeKFoldCoverComplex, which rejects duplicates because they
  // break the order-k mosaic, a duplicate here is just two boxes that always
  // coincide — a well-defined, if uninformative, pair of cover elements.
  const points = [0, 0, 0, 0, 1, 1];
  const result = gudhi.computeBoxFiltration(points, 2, 0.25, 0.5, undefined, 2);
  const map = byKey(result);

  assert.strictEqual(map.get('0,1'), 0, 'coincident boxes must meet at filtration 0');

  // Three identical points: every pair (and the flag triangle) is born at 0.
  const triple = gudhi.computeBoxFiltration(
    [0, 0, 0, 0, 0, 0], 2, 0.2, 0.5, undefined, 2, true
  );
  assert.strictEqual(triple.diagnostics.iterationCapHits, 0);
  const tripleMap = byKey(triple);
  assert.strictEqual(tripleMap.get('0,1'), 0);
  assert.strictEqual(tripleMap.get('0,2'), 0);
  assert.strictEqual(tripleMap.get('1,2'), 0);
  assert.strictEqual(tripleMap.get('0,1,2'), 0);
  assert.ok(triple.numEdges >= 3, 'all pairs of coincident points connect');
});

test('computeBoxFiltration - collinear, single-point and empty clouds are accepted', async () => {
  const gudhi = await instance();

  const collinear = gudhi.computeBoxFiltration([0, 0, 1, 0, 2, 0, 3, 0], 2, 0.5, 0.5, undefined, 2);
  assert.ok(collinear.numEdges > 0, 'a collinear cloud still connects');
  assert.strictEqual(collinear.diagnostics.iterationCapHits, 0);

  const single = gudhi.computeBoxFiltration([1, 2, 3], 3, 0.5, 0.5, undefined, 2);
  assert.strictEqual(single.filtrations.length, 1);
  assert.strictEqual(single.numSteps, 0);
  assert.strictEqual(single.numEdges, 0);

  const empty = gudhi.computeBoxFiltration([], 2, 0.5, 0.5, undefined, 2);
  assert.strictEqual(empty.filtrations.length, 0);
});

test('computeBoxFiltration - the wrapper rejects bad arguments before the WASM call', async () => {
  const gudhi = await instance();
  const points = [0, 0, 1, 1];

  assert.throws(() => gudhi.computeBoxFiltration(points, 4, 0.1, 0.5), /dimension 2 and 3 only/);
  assert.throws(() => gudhi.computeBoxFiltration([0, 0, 1], 2, 0.1, 0.5), /multiple of/);
  assert.throws(() => gudhi.computeBoxFiltration([0, NaN], 2, 0.1, 0.5), /finite numbers/);
  assert.throws(() => gudhi.computeBoxFiltration(points, 2, 0, 0.5), /Step size/);
  assert.throws(() => gudhi.computeBoxFiltration(points, 2, -1, 0.5), /Step size/);
  assert.throws(() => gudhi.computeBoxFiltration(points, 2, Infinity, 0.5), /Step size/);
  assert.throws(() => gudhi.computeBoxFiltration(points, 2, 0.1, 1.5), /alpha must lie/);
  assert.throws(() => gudhi.computeBoxFiltration(points, 2, 0.1, -0.1), /alpha must lie/);
  assert.throws(() => gudhi.computeBoxFiltration(points, 2, 0.1, 0.5, 0), /maxSteps/);
  assert.throws(() => gudhi.computeBoxFiltration(points, 2, 0.1, 0.5, 1.5), /maxSteps/);
  assert.throws(() => gudhi.computeBoxFiltration(points, 2, 0.1, 0.5, undefined, -1), /maxSimplexDimension/);
});

/* ------------------------------------------------------------------ *
 * Canonical datasets, mirroring test/canonical_datasets.test.mjs.
 *
 * Prominence ratios are blunt instruments here: quantization collapses the
 * whole spectrum onto a handful of grid values, so "3x longer than the
 * runner-up" is not a property this builder can have. The pins below are on
 * step COUNTS instead, which is what the construction actually produces.
 * ------------------------------------------------------------------ */

test('noisy_circle_2d - box filtration finds exactly one H1 loop', async () => {
  const gudhi = await instance();
  const { points } = await dataset('noisy_circle_2d');
  const step = 0.1;
  const result = gudhi.computeBoxFiltration(points, 2, step, 0.5, undefined, 2);
  const h1 = bars(gudhi.computePersistence(result, 2), 1);

  // Measured (π = 0.1, α = 0.5): exactly one finite H1 bar, 0.5 [0.3, 0.8] —
  // born at step 3, dead at step 8, five steps long, and nothing else at all.
  assert.strictEqual(h1.length, 1, `expected a single finite H1 bar, got ${h1.length}: ${spectrum(h1)}`);
  const [loop] = h1;
  assert.ok(
    Math.round(loop.life / step) >= 4,
    `the loop should survive several steps, lasted ${Math.round(loop.life / step)} (${spectrum(h1)})`
  );
  assert.strictEqual(Math.round(loop.birth / step), 3, `loop birth step ${loop.birth / step}`);
  assert.strictEqual(Math.round(loop.death / step), 8, `loop death step ${loop.death / step}`);
});

test('dogbone_2d - box filtration finds the two lobes and the neck corridor', async () => {
  const gudhi = await instance();
  const { points } = await dataset('dogbone_2d');
  const step = 0.1;
  const result = gudhi.computeBoxFiltration(points, 2, step, 0.5, undefined, 2);
  const h1 = bars(gudhi.computePersistence(result, 2), 1);

  // Measured (π = 0.1, α = 0.5): 0.2 [0.3, 0.5], 0.2 [0.3, 0.5], 0.1 [0.2, 0.3].
  // The same three features Rips, ellipsoid-Rips and wing all report — two
  // equal lobes and the shorter neck corridor — but rendered in steps: the
  // lobes last 2 steps and the neck 1. The lobe/neck ratio is therefore
  // exactly 2, not Rips' 2.86: quantization decides it, not the geometry.
  assert.strictEqual(h1.length, 3, `expected 3 finite H1 bars, got ${h1.length}: ${spectrum(h1)}`);
  const steps = h1.map((bar) => Math.round(bar.life / step));
  assert.deepStrictEqual(steps, [2, 2, 1], `bar lengths in steps: ${steps} (${spectrum(h1)})`);
  assert.strictEqual(h1[0].birth, h1[1].birth, 'the two lobes are born together');
  assert.ok(h1[2].birth < h1[0].birth, 'the neck corridor closes before the lobes do');
});

test('dogbone_2d - a coarser π loses the neck, a finer one keeps all three', async () => {
  const gudhi = await instance();
  const { points } = await dataset('dogbone_2d');

  // This is the resolution trade-off users need to see: at π = 0.3 the neck
  // corridor is born and dies inside one step and vanishes from the diagram,
  // while at π = 0.05 all three features are back and twice as long in steps.
  const coarse = gudhi.computeBoxFiltration(points, 2, 0.3, 0.5, undefined, 2);
  const coarseH1 = bars(gudhi.computePersistence(coarse, 2), 1);
  assert.strictEqual(coarseH1.length, 2, `π = 0.3 should show only the lobes: ${spectrum(coarseH1)}`);

  const fine = gudhi.computeBoxFiltration(points, 2, 0.05, 0.5, undefined, 2);
  const fineH1 = bars(gudhi.computePersistence(fine, 2), 1);
  assert.strictEqual(fineH1.length, 3, `π = 0.05 should show all three: ${spectrum(fineH1)}`);
  assert.deepStrictEqual(
    fineH1.map((bar) => Math.round(bar.life / 0.05)), [4, 4, 2],
    `halving π should double every bar's length in steps: ${spectrum(fineH1)}`
  );
});
