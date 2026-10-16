/**
 * Box filtration (2D/3D) — a genuine nerve, by the Helly property of boxes.
 *
 * Written from Alvarado, Gupta and Krishnamoorthy, arXiv:2404.05859; the
 * paper's own repository returned 404 (checked 2026-09-01). This file covers
 * the TypeScript functions, the WASM export and the two properties a user has
 * to be able to rely on: the complex really is the nerve, and every
 * filtration value sits exactly on the multiples of π (`stepSize`). The
 * growth solver's oracles (arrangement-vertex enumeration, an independent
 * all-subset nerve simulator) are
 * rust/tda-core/tests/box_oracles_from_native.rs and
 * rust/tda-core/src/boxes/native_oracles.rs (ported from the C++
 * archive/cpp:test/native/test_box.cpp, on the branch archive/cpp since
 * 2026-10-16).
 *
 * Naming: the paper's growth parameter α is the `growth` option (and the
 * result's `growth`); π is `stepSize`.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import * as tda from '@topolab/tda-wasm';

const __dirname = dirname(fileURLToPath(import.meta.url));

await tda.load();

/** A dataset fixture, its points as a point cloud `{ coords, d }`. */
async function dataset(name) {
  const raw = await readFile(join(__dirname, 'fixtures', 'datasets', `${name}.json`), 'utf-8');
  const { points, dimension } = JSON.parse(raw);
  return { points: { coords: Float64Array.from(points), d: dimension } };
}

/** A point cloud from a flat coordinate array, `d` per point. */
const cloud = (flat, d) => ({ coords: Float64Array.from(flat), d });

/** Simplex key -> filtration value, vertices sorted. */
function byKey(result) {
  const map = new Map();
  for (const s of tda.materialize(result)) {
    map.set([...s.vertices].sort((a, b) => a - b).join(','), s.filtration);
  }
  return map;
}

/** Finite bars of one homology dimension of a diagram, longest-lived first. */
function bars(diagram, dim) {
  const pairs = diagram.pairs[dim] ?? new Float64Array(0);
  const out = [];
  for (let i = 0; i < pairs.length; i += 2) {
    if (Number.isFinite(pairs[i + 1])) out.push({ birth: pairs[i], death: pairs[i + 1], life: pairs[i + 1] - pairs[i] });
  }
  return out.sort((lhs, rhs) => rhs.life - lhs.life);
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

/** l∞ distance between points `a` and `b` of a point cloud. */
function linf(points, a, b) {
  const { coords, d } = points;
  let worst = 0;
  for (let c = 0; c < d; c++) {
    const gap = Math.abs(coords[d * a + c] - coords[d * b + c]);
    if (gap > worst) worst = gap;
  }
  return worst;
}

/* ------------------------------------------------------------------ *
 * The structural claim: flag = nerve.
 * ------------------------------------------------------------------ */

test('boxFiltration - every emitted simplex is a nerve simplex at its own value', () => {
  // A 3D cloud with no symmetry, so the boxes grow to different shapes.
  const points = cloud([
    0, 0, 0, 0.9, 0.2, 0.1, 0.3, 1.1, 0.4, 1.2, 1.0, 0.8,
    0.2, 0.4, 1.3, 1.4, 0.1, 1.1
  ], 3);
  const result = tda.boxFiltration(points, { stepSize: 0.2, growth: 0.5, maxSimplexDim: 3, boxes: true });
  assert.strictEqual(result.diagnostics.iterationCapHits, 0);
  assert.strictEqual(result.scale, 'growthRadius');
  assert.strictEqual(result.growth, 0.5);
  assert.strictEqual(result.boxes.length, result.numSteps + 1);

  for (const simplex of tda.materialize(result)) {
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

test('boxFiltration - a simplex is born exactly when its last edge is', () => {
  const points = cloud([0, 0, 1.3, 0.2, 0.4, 1.1, 1.6, 1.4], 2);
  const result = tda.boxFiltration(points, { stepSize: 0.1, growth: 0.5, maxSimplexDim: 3 });
  // The boxes are opt-in: without `boxes: true` the result has none.
  assert.strictEqual('boxes' in result, false);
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

test('boxFiltration - filtration values and bar endpoints lie on the π grid', async () => {
  const { points } = await dataset('noisy_circle_2d');
  const step = 0.15;
  const result = tda.boxFiltration(points, { stepSize: step, growth: 0.5, maxSteps: 6, maxSimplexDim: 2 });

  for (const simplex of tda.materialize(result)) {
    assert.ok(
      onGrid(simplex.filtration, step),
      `simplex ${simplex.vertices} born off-grid at ${simplex.filtration} (π = ${step})`
    );
    assert.ok(simplex.filtration <= 6 * step + 1e-12, 'maxSteps was not honoured');
  }

  // The consequence users have to plan for: diagrams are grids, so a diagram
  // computed at one π cannot be compared bar-for-bar with one at another.
  const diagram = tda.persistence(result, { coeff: 2 });
  assert.strictEqual(diagram.scale, 'growthRadius');
  for (const pairs of diagram.pairs) {
    for (let i = 0; i < pairs.length; i += 2) {
      assert.ok(onGrid(pairs[i], step), `birth ${pairs[i]} off-grid`);
      assert.ok(onGrid(pairs[i + 1], step), `death ${pairs[i + 1]} off-grid`);
    }
  }
});

test('boxFiltration - two calls agree exactly, including the boxes', async () => {
  const { points } = await dataset('dogbone_2d');
  const options = { stepSize: 0.1, growth: 0.5, maxSteps: 5, maxSimplexDim: 2, boxes: true };
  const first = tda.boxFiltration(points, options);
  const second = tda.boxFiltration(points, options);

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
 * Monotonicity, and the two closed-form ends of the growth range.
 * ------------------------------------------------------------------ */

test('boxFiltration - boxes only grow, so the complexes nest', () => {
  const flat = [0, 0, 1.1, 0.3, 0.5, 1.4, 1.7, 1.2, 0.2, 0.9];
  const result = tda.boxFiltration(cloud(flat, 2), { stepSize: 0.2, growth: 0.6, maxSimplexDim: 2, boxes: true });

  for (let step = 1; step <= result.numSteps; step++) {
    for (let box = 0; box < flat.length / 2; box++) {
      const before = result.boxes[step - 1][box];
      const after = result.boxes[step][box];
      for (let d = 0; d < 2; d++) {
        assert.ok(after.lower[d] <= before.lower[d], `box ${box} shrank from below at step ${step}`);
        assert.ok(after.upper[d] >= before.upper[d], `box ${box} shrank from above at step ${step}`);
        // Nothing may leave the neighbourhood of its own pivot point.
        const reach = step * result.stepSize + 1e-12;
        assert.ok(after.lower[d] >= flat[2 * box + d] - reach);
        assert.ok(after.upper[d] <= flat[2 * box + d] + reach);
      }
    }
  }
});

test('boxFiltration - growth 0 never grows, so the complex stays discrete', () => {
  const points = cloud([0, 0, 0.7, 0.2, 2, 1.5, 1, -1], 2);
  const result = tda.boxFiltration(points, { stepSize: 0.25, growth: 0, maxSimplexDim: 2, boxes: true });

  assert.strictEqual(result.numEdges, 0);
  assert.strictEqual(result.filtrations.length, 4);
  for (let step = 0; step <= result.numSteps; step++) {
    for (const box of result.boxes[step]) {
      assert.deepStrictEqual(box.lower, box.upper, 'a growth 0 box grew');
    }
  }
});

test('boxFiltration - growth 1 is the l∞ Rips filtration sampled on the grid', () => {
  const points = cloud([0, 0, 0.7, 0.2, 2, 1.5, 1, -1], 2);
  const step = 0.25;
  const result = tda.boxFiltration(points, { stepSize: step, growth: 1, maxSimplexDim: 2 });
  const map = byKey(result);

  // At growth 1 every box is the full l∞ ball of radius j·π about its point, so
  // two of them meet at the first j with 2jπ >= the l∞ distance.
  for (let a = 0; a < 4; a++) {
    for (let b = a + 1; b < 4; b++) {
      const expected = Math.ceil(linf(points, a, b) / (2 * step)) * step;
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

test('boxFiltration - at a tiny π only near-coincident points connect', () => {
  // Two points 0.0015 apart, the rest a unit apart. Two steps of π = 0.001
  // reach 0.002, which strictly contains the close pair — the paper's
  // neighbourhood is open, so a point at exactly 0.002 would not yet count.
  const points = cloud([0, 0, 0.0015, 0, 1, 0, 0, 1], 2);
  const result = tda.boxFiltration(points, { stepSize: 0.001, growth: 0.5, maxSteps: 2, maxSimplexDim: 2 });
  const map = byKey(result);

  assert.strictEqual(result.numEdges, 1, 'only the near-coincident pair may connect');
  assert.ok(map.has('0,1'), 'the near-coincident pair must connect');
  assert.ok(map.get('0,1') <= 2 * 0.001 + 1e-12);
});

test('boxFiltration - duplicate points are accepted and connect at 0', () => {
  // Unlike kFoldCoverComplex, which rejects duplicates because they break the
  // order-k mosaic, a duplicate here is just two boxes that always coincide —
  // a well-defined, if uninformative, pair of cover elements.
  const result = tda.boxFiltration(cloud([0, 0, 0, 0, 1, 1], 2), { stepSize: 0.25, growth: 0.5, maxSimplexDim: 2 });
  const map = byKey(result);

  assert.strictEqual(map.get('0,1'), 0, 'coincident boxes must meet at filtration 0');

  // Three identical points: every pair (and the flag triangle) is born at 0.
  const triple = tda.boxFiltration(
    cloud([0, 0, 0, 0, 0, 0], 2), { stepSize: 0.2, growth: 0.5, maxSimplexDim: 2, boxes: true }
  );
  assert.strictEqual(triple.diagnostics.iterationCapHits, 0);
  const tripleMap = byKey(triple);
  assert.strictEqual(tripleMap.get('0,1'), 0);
  assert.strictEqual(tripleMap.get('0,2'), 0);
  assert.strictEqual(tripleMap.get('1,2'), 0);
  assert.strictEqual(tripleMap.get('0,1,2'), 0);
  assert.ok(triple.numEdges >= 3, 'all pairs of coincident points connect');
});

test('boxFiltration - collinear and single-point clouds are accepted, an empty one is refused', () => {
  const collinear = tda.boxFiltration(cloud([0, 0, 1, 0, 2, 0, 3, 0], 2), { stepSize: 0.5, growth: 0.5, maxSimplexDim: 2 });
  assert.ok(collinear.numEdges > 0, 'a collinear cloud still connects');
  assert.strictEqual(collinear.diagnostics.iterationCapHits, 0);

  const single = tda.boxFiltration(cloud([1, 2, 3], 3), { stepSize: 0.5, growth: 0.5, maxSimplexDim: 2 });
  assert.strictEqual(single.filtrations.length, 1);
  assert.strictEqual(single.numSteps, 0);
  assert.strictEqual(single.numEdges, 0);

  // A point cloud holds at least one point (0.2 returned an empty complex).
  assert.throws(
    () => tda.boxFiltration({ coords: new Float64Array(0), d: 2 }, { stepSize: 0.5, growth: 0.5, maxSimplexDim: 2 }),
    { name: 'RangeError', message: /^points\.coords must hold a positive whole number of points of 2 coordinates, got length 0$/ }
  );
});

test('boxFiltration - bad arguments are refused before the WASM call', () => {
  const points = cloud([0, 0, 1, 1], 2);
  const range = (message) => ({ name: 'RangeError', message });
  const base = { stepSize: 0.1, growth: 0.5 };

  assert.throws(() => tda.boxFiltration(cloud([0, 0, 1, 1], 4), base), range(/^points\.d must be 2 or 3, got 4$/));
  assert.throws(() => tda.boxFiltration(cloud([0, 0, 1], 2), base),
    range(/^points\.coords must hold a positive whole number of points of 2 coordinates, got length 3$/));
  assert.throws(() => tda.boxFiltration(cloud([0, NaN], 2), base), range(/^points\.coords\[1\] must be finite, got NaN$/));
  assert.throws(() => tda.boxFiltration(points, { ...base, stepSize: 0 }), range(/^stepSize must be positive, got 0$/));
  assert.throws(() => tda.boxFiltration(points, { ...base, stepSize: -1 }), range(/^stepSize must be positive, got -1$/));
  assert.throws(() => tda.boxFiltration(points, { ...base, stepSize: Infinity }), range(/^stepSize must be finite, got Infinity$/));
  assert.throws(() => tda.boxFiltration(points, { ...base, growth: 1.5 }), range(/^growth must lie in \[0, 1\], got 1\.5$/));
  assert.throws(() => tda.boxFiltration(points, { ...base, growth: -0.1 }), range(/^growth must lie in \[0, 1\], got -0\.1$/));
  assert.throws(() => tda.boxFiltration(points, { ...base, maxSteps: 0 }),
    range(/^maxSteps must be an integer from 1 to 2147483647, got 0$/));
  assert.throws(() => tda.boxFiltration(points, { ...base, maxSteps: 1.5 }),
    range(/^maxSteps must be an integer from 1 to 2147483647, got 1\.5$/));
  assert.throws(() => tda.boxFiltration(points, { ...base, maxSimplexDim: -1 }),
    range(/^maxSimplexDim must be an integer from 0 to 2147483647, got -1$/));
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
  const { points } = await dataset('noisy_circle_2d');
  const step = 0.1;
  const options = { stepSize: step, growth: 0.5, maxSimplexDim: 2 };
  const result = tda.boxFiltration(points, options);
  const diagram = tda.persistence(result, { coeff: 2 });
  // The one-call form reduces the same complex: the same diagram, pair for pair.
  assert.deepStrictEqual(tda.boxFiltrationPersistence(points, { ...options, coeff: 2 }), diagram);
  const h1 = bars(diagram, 1);

  // Measured (π = 0.1, growth 0.5): exactly one finite H1 bar, 0.5 [0.3, 0.8] —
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
  const { points } = await dataset('dogbone_2d');
  const step = 0.1;
  const result = tda.boxFiltration(points, { stepSize: step, growth: 0.5, maxSimplexDim: 2 });
  const h1 = bars(tda.persistence(result, { coeff: 2 }), 1);

  // Measured (π = 0.1, growth 0.5): 0.2 [0.3, 0.5], 0.2 [0.3, 0.5], 0.1 [0.2, 0.3].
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
  const { points } = await dataset('dogbone_2d');

  // This is the resolution trade-off users need to see: at π = 0.3 the neck
  // corridor is born and dies inside one step and vanishes from the diagram,
  // while at π = 0.05 all three features are back and twice as long in steps.
  const coarse = tda.boxFiltration(points, { stepSize: 0.3, growth: 0.5, maxSimplexDim: 2 });
  const coarseH1 = bars(tda.persistence(coarse, { coeff: 2 }), 1);
  assert.strictEqual(coarseH1.length, 2, `π = 0.3 should show only the lobes: ${spectrum(coarseH1)}`);

  const fine = tda.boxFiltration(points, { stepSize: 0.05, growth: 0.5, maxSimplexDim: 2 });
  const fineH1 = bars(tda.persistence(fine, { coeff: 2 }), 1);
  assert.strictEqual(fineH1.length, 3, `π = 0.05 should show all three: ${spectrum(fineH1)}`);
  assert.deepStrictEqual(
    fineH1.map((bar) => Math.round(bar.life / 0.05)), [4, 4, 2],
    `halving π should double every bar's length in steps: ${spectrum(fineH1)}`
  );
});
