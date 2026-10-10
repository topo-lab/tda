/**
 * k-fold cover (multicover) complex tests.
 *
 * The order-k Delaunay mosaic filtered by the squared radius function is the
 * EXACT nerve of the k-fold cover of Euclidean balls (Edelsbrunner-Osang,
 * SoCG 2018, "Almost Nerve" lemma), so k = 1 must reproduce the alpha complex
 * exactly. The heavy correctness work — agreement with the CGAL-backed
 * reference implementation on ~90k cells per case, and the FCC-vs-HCP
 * discrimination at n = 512 — lives in test/native/test_kfold.cpp; these tests
 * cover the JS surface: shapes, the mosaic vertex labelling, thresholds,
 * diagnostics and error paths.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology, materialize, flatComplexStats } from '../dist/persistent_cohomology.js';

function cloud(n, seed) {
  let s = BigInt(seed);
  const rnd = () => {
    s = (s * 6364136223846793005n + 1442695040888963407n) & ((1n << 64n) - 1n);
    return Number(s >> 11n) / Number(1n << 53n);
  };
  const points = [];
  for (let i = 0; i < n * 3; i++) points.push(rnd() * 2 - 1);
  return points;
}

const key = (v) => v.slice().sort((a, b) => a - b).join(',');

test('computeKFoldCoverComplex - k=1 reproduces the alpha complex', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  try {
    const points = cloud(40, 12345);
    const weighted = [];
    for (let i = 0; i < 40; i++) {
      weighted.push({
        x: points[3 * i], y: points[3 * i + 1], z: points[3 * i + 2], weight: 0
      });
    }
    const alpha = { simplices: materialize(gudhi.computeWeightedAlphaComplex(weighted)) };
    const kfold = gudhi.computeKFoldCoverComplex(points, 1);
    const kf = { simplices: materialize(kfold), mosaicVertices: kfold.mosaicVertices, diagnostics: kfold.diagnostics };

    assert.strictEqual(kf.simplices.length, alpha.simplices.length);
    assert.strictEqual(kf.mosaicVertices.length, 40);
    // At k = 1 every mosaic vertex is a singleton: the point itself.
    for (const subset of kf.mosaicVertices) assert.strictEqual(subset.length, 1);

    const alphaByKey = new Map(alpha.simplices.map((s) => [key(s.vertices), s.filtration]));
    let compared = 0;
    for (const s of kf.simplices) {
      const k = key(s.vertices.map((i) => kf.mosaicVertices[i][0]));
      assert.ok(alphaByKey.has(k), `alpha complex is missing simplex ${k}`);
      const a = alphaByKey.get(k);
      // Cells past the degeneracy bound come back as +Infinity by design; the
      // alpha path keeps their (numerically meaningless) double value.
      if (!Number.isFinite(s.filtration)) continue;
      const scale = Math.max(Math.abs(a), Math.abs(s.filtration), 1e-12);
      assert.ok(Math.abs(a - s.filtration) / scale < 1e-9,
        `filtration mismatch on ${k}: ${a} vs ${s.filtration}`);
      compared++;
    }
    assert.ok(compared > alpha.simplices.length * 0.9,
      'expected almost every simplex to be comparable');
    assert.strictEqual(kf.diagnostics.intervalAnomalies, 0);
    assert.strictEqual(kf.diagnostics.octahedra, 0);
  } finally {
    gudhi.dispose();
  }
});

test('computeKFoldCoverComplex - mosaic vertices are k-subsets and the complex is closed', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  try {
    const points = cloud(40, 999);
    for (const k of [2, 3]) {
      const result = gudhi.computeKFoldCoverComplex(points, k);
      const r = { ...result, simplices: materialize(result), dimension: flatComplexStats(result).dimension };
      assert.ok(r.mosaicVertices.length > 0);
      const seen = new Set();
      for (const subset of r.mosaicVertices) {
        assert.strictEqual(subset.length, k);
        for (let i = 1; i < subset.length; i++) {
          assert.ok(subset[i - 1] < subset[i], 'subset must be sorted and distinct');
        }
        for (const p of subset) assert.ok(p >= 0 && p < 40);
        const s = subset.join(',');
        assert.ok(!seen.has(s), 'duplicate mosaic vertex');
        seen.add(s);
      }
      // Closed under faces, and the filtration is monotone.
      const byKey = new Map(r.simplices.map((s) => [key(s.vertices), s.filtration]));
      for (const s of r.simplices) {
        if (s.vertices.length < 2) continue;
        for (let skip = 0; skip < s.vertices.length; skip++) {
          const facet = s.vertices.filter((_, i) => i !== skip);
          const f = byKey.get(key(facet));
          assert.notStrictEqual(f, undefined, 'complex is not closed under faces');
          assert.ok(f <= s.filtration, 'filtration is not monotone');
        }
      }
      assert.strictEqual(r.diagnostics.intervalAnomalies, 0);
      // Non-simplicial cells are the whole reason this needs a split step.
      assert.ok(r.diagnostics.octahedra > 0, 'expected octahedral cells for k >= 2');
      assert.strictEqual(r.dimension, 3);
    }
  } finally {
    gudhi.dispose();
  }
});

test('computeKFoldCoverComplex - thresholds shrink the complex', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  try {
    const points = cloud(40, 777);
    const full = gudhi.computeKFoldCoverComplex(points, 2);
    const capped = gudhi.computeKFoldCoverComplex(points, 2, 0.25, 2);
    assert.ok(capped.filtrations.length < full.filtrations.length);
    for (const s of materialize(capped)) {
      assert.ok(s.filtration <= 0.25);
      assert.ok(s.vertices.length <= 3);
    }
    assert.strictEqual(flatComplexStats(capped).dimension, 2);
  } finally {
    gudhi.dispose();
  }
});

test('computeKFoldCoverComplex - feeds the persistence pipeline', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  try {
    const points = cloud(40, 4242);
    const r = gudhi.computeKFoldCoverComplex(points, 2);
    const flatPairs = gudhi.computePersistence(r, 3);
    assert.ok(flatPairs instanceof Float64Array);
    const ph = { pairs: materialize(flatPairs) };
    assert.ok(ph.pairs.length > 0);
    // One essential H0 class per connected component of the order-2 mosaic.
    const essentialH0 = ph.pairs.filter((p) => p.dimension === 0 && !Number.isFinite(p.death));
    assert.ok(essentialH0.length >= 1);
    for (const p of ph.pairs) {
      assert.ok(p.birth <= p.death || !Number.isFinite(p.death));
    }
  } finally {
    gudhi.dispose();
  }
});

test('computeKFoldCoverComplex - maxSquaredRadius: omitted means unbounded, 0 throws', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  try {
    const points = cloud(40, 20260901);
    // A non-positive cutoff is rejected, exactly as computeEllipsoidRipsComplex
    // rejects a non-positive maxFiltration. It must NOT be silently reinterpreted
    // as "unbounded" by the binding's sentinel: `0` on the C++ header keeps only
    // cells with filtration <= 0, so accepting it here would return the FULL
    // complex where the header returns almost nothing.
    for (const bad of [0, -1, -0.5, NaN]) {
      assert.throws(() => gudhi.computeKFoldCoverComplex(points, 2, bad),
        /Max squared radius must be positive/, `cutoff ${bad} must be rejected`);
    }
    // Omitted and Infinity both mean unbounded, and agree with a cutoff set
    // above every finite radius in the complex.
    const omitted = gudhi.computeKFoldCoverComplex(points, 2);
    const infinite = gudhi.computeKFoldCoverComplex(points, 2, Infinity);
    assert.strictEqual(infinite.filtrations.length, omitted.filtrations.length);
    const finiteMax = Array.from(omitted.filtrations)
      .filter(Number.isFinite)
      .reduce((m, f) => (f > m ? f : m), -Infinity);
    const bounded = gudhi.computeKFoldCoverComplex(points, 2, finiteMax);
    // The clamped (+Infinity) cells are the only ones a finite cutoff removes.
    const infCount = Array.from(omitted.filtrations).filter((f) => !Number.isFinite(f)).length;
    assert.ok(infCount > 0, 'expected some clamped cells on this cloud');
    assert.strictEqual(bounded.filtrations.length, omitted.filtrations.length - infCount);
    // A tiny positive cutoff is a real cutoff, not "everything".
    const tiny = gudhi.computeKFoldCoverComplex(points, 2, 1e-9);
    assert.ok(tiny.filtrations.length < omitted.filtrations.length / 2,
      'a 1e-9 squared-radius cutoff must not return the whole complex');
  } finally {
    gudhi.dispose();
  }
});

test('computeKFoldCoverComplex - output is reproducible bit for bit', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  try {
    // Two calls must agree exactly, values included. The mosaic path gives the
    // weighted Delaunay its own deterministic insertion order for this reason;
    // Geogram's default order is drawn from std::random_device.
    const points = cloud(60, 4711);
    const a = gudhi.computeKFoldCoverComplex(points, 2);
    const b = gudhi.computeKFoldCoverComplex(points, 2);
    assert.deepStrictEqual(b.mosaicVertices, a.mosaicVertices);
    assert.strictEqual(b.filtrations.length, a.filtrations.length);
    // every simplex, its vertex order and every value (SameValue: -0 and NaN too)
    assert.deepStrictEqual(Array.from(b.offsets), Array.from(a.offsets));
    assert.deepStrictEqual(Array.from(b.vertices), Array.from(a.vertices));
    assert.deepStrictEqual(Array.from(b.filtrations), Array.from(a.filtrations));
    assert.deepStrictEqual(b.diagnostics, a.diagnostics);
  } finally {
    gudhi.dispose();
  }
});

test('computeKFoldCoverComplex - clampedCells counts the cells that come out +Infinity', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  try {
    // At k = 1 every mosaic cell is a simplex (octahedra appear only for
    // k >= 2), so the diagnostic must equal the number of non-finite simplices.
    const points = cloud(50, 987654);
    const r = gudhi.computeKFoldCoverComplex(points, 1);
    const infinite = Array.from(r.filtrations).filter((f) => !Number.isFinite(f));
    assert.ok(infinite.length > 0, 'expected the degeneracy clamp to fire');
    assert.strictEqual(r.diagnostics.clampedCells, infinite.length);
    assert.ok(r.diagnostics.squaredRadiusBound > 0);
    assert.strictEqual(r.diagnostics.intervalAnomalies, 0);
  } finally {
    gudhi.dispose();
  }
});

test('computeKFoldCoverComplex - rejects bad input', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await gudhi.initialize();
  try {
    const points = cloud(20, 31337);
    // Weighted / wrong stride: the k-fold cover takes unweighted xyz only.
    assert.throws(() => gudhi.computeKFoldCoverComplex(points.concat([1]), 2),
      /multiple of 3/);
    assert.throws(() => gudhi.computeKFoldCoverComplex(points, 0),
      /positive integer/);
    assert.throws(() => gudhi.computeKFoldCoverComplex(points, 2.5),
      /positive integer/);
    assert.throws(() => gudhi.computeKFoldCoverComplex(points.slice(0, 12), 3),
      /at least k \+ 3 points/);
    // A repeated point. The mosaic construction needs distinct sites: a
    // duplicate has an empty order-1 power cell, so Geogram hides one copy and
    // the level sweep would label the mosaic with the survivor.
    const dup = points.slice();
    for (let d = 0; d < 3; d++) dup[3 * 19 + d] = dup[3 * 3 + d];
    assert.throws(() => gudhi.computeKFoldCoverComplex(dup, 2),
      /k-fold cover complex computation failed/);
    // An exact integer grid: fine at k = 1, degenerate from k = 2 on (two
    // order-2 sites coincide), which is why lattice input must be jittered.
    const grid = [];
    for (let i = 0; i < 4; i++) {
      for (let j = 0; j < 4; j++) {
        for (let l = 0; l < 4; l++) grid.push(i, j, l);
      }
    }
    assert.strictEqual(gudhi.computeKFoldCoverComplex(grid, 1).mosaicVertices.length, 64);
    assert.throws(() => gudhi.computeKFoldCoverComplex(grid, 2),
      /k-fold cover complex computation failed/);
    // Coplanar input: the order-k mosaic construction is 3D only. The
    // explanatory text lives on the C++ exception, and embind currently
    // surfaces C++ exception messages as `undefined` in this build (the same
    // is true of every other complex here), so only the throw is asserted.
    const flat = [];
    for (let i = 0; i < 5; i++) {
      for (let j = 0; j < 5; j++) flat.push(i, j, 0);
    }
    assert.throws(() => gudhi.computeKFoldCoverComplex(flat, 2),
      /k-fold cover complex computation failed/);
  } finally {
    gudhi.dispose();
  }
});
