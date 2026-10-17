/**
 * k-fold cover (multicover) complex tests.
 *
 * The order-k Delaunay mosaic filtered by the squared radius function is the
 * EXACT nerve of the k-fold cover of Euclidean balls (Edelsbrunner-Osang,
 * SoCG 2018, "Almost Nerve" lemma), so k = 1 must reproduce the alpha complex
 * exactly. The heavy correctness work — agreement with the CGAL-backed
 * reference implementation on ~90k cells per case, and the FCC-vs-HCP
 * discrimination at n = 512 — is rust/tda-core/tests/kfold_rhomboidtiling.rs
 * (from the C++ archive/cpp:test/native/test_kfold.cpp, on the branch
 * archive/cpp); these tests cover the JS surface: shapes, the mosaic vertex
 * labelling, thresholds, diagnostics and error paths.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { load, alphaComplex, kFoldCoverComplex, kFoldCoverPersistence, persistence, materialize } from '@topolab/tda-wasm';

await load();

/** A flat [x, y, z, …] list as a point cloud. */
const pc = (flat) => ({ coords: Float64Array.from(flat), d: 3 });
/** The top simplex dimension of a complex (what flatComplexStats().dimension gave). */
const topDimension = (c) => {
  let top = -1;
  for (let i = 0; i + 1 < c.offsets.length; i++) top = Math.max(top, c.offsets[i + 1] - c.offsets[i] - 1);
  return top;
};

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

test('kFoldCoverComplex - k=1 reproduces the alpha complex', () => {
  const points = cloud(40, 12345);
  // unweighted: no weights option
  const alpha = { simplices: materialize(alphaComplex(pc(points))) };
  const kfold = kFoldCoverComplex(pc(points), { k: 1 });
  assert.strictEqual(kfold.scale, 'squaredRadius');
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
});

test('kFoldCoverComplex - mosaic vertices are k-subsets and the complex is closed', () => {
  const points = cloud(40, 999);
  for (const k of [2, 3]) {
    const result = kFoldCoverComplex(pc(points), { k });
    const r = { ...result, simplices: materialize(result), dimension: topDimension(result) };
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
});

test('kFoldCoverComplex - thresholds shrink the complex', () => {
  const points = cloud(40, 777);
  const full = kFoldCoverComplex(pc(points), { k: 2 });
  const capped = kFoldCoverComplex(pc(points), { k: 2, maxSquaredRadius: 0.25, maxSimplexDim: 2 });
  assert.ok(capped.filtrations.length < full.filtrations.length);
  for (const s of materialize(capped)) {
    assert.ok(s.filtration <= 0.25);
    assert.ok(s.vertices.length <= 3);
  }
  assert.strictEqual(topDimension(capped), 2);
});

test('kFoldCoverComplex - feeds persistence(), and kFoldCoverPersistence is the same in one call', () => {
  const points = cloud(40, 4242);
  const r = kFoldCoverComplex(pc(points), { k: 2 });
  const diagram = persistence(r, { coeff: 3 });
  assert.ok(diagram.pairs.every((p) => p instanceof Float64Array));
  assert.strictEqual(diagram.scale, 'squaredRadius');
  assert.strictEqual(diagram.coeff, 3);
  const ph = { pairs: diagram.pairs.flatMap((p, dimension) => {
    const out = [];
    for (let i = 0; i < p.length; i += 2) out.push({ dimension, birth: p[i], death: p[i + 1] });
    return out;
  }) };
  assert.ok(ph.pairs.length > 0);
  // One essential H0 class per connected component of the order-2 mosaic.
  const essentialH0 = ph.pairs.filter((p) => p.dimension === 0 && !Number.isFinite(p.death));
  assert.ok(essentialH0.length >= 1);
  for (const p of ph.pairs) {
    assert.ok(p.birth <= p.death || !Number.isFinite(p.death));
  }
  // The fused call: the same complex (mosaic labels and diagnostics
  // included) and the same pairs, in the same order, bit for bit.
  const fused = kFoldCoverPersistence(pc(points), { k: 2, coeff: 3, complex: true });
  assert.deepStrictEqual(fused.complex, r);
  assert.deepStrictEqual(fused.pairs, diagram.pairs);
  assert.strictEqual('complex' in kFoldCoverPersistence(pc(points), { k: 2, coeff: 3 }), false);
});

test('kFoldCoverComplex - maxSquaredRadius: omitted means unbounded, 0 throws', () => {
  const points = cloud(40, 20260901);
  // A non-positive cutoff is rejected, exactly as ellipsoidRipsComplex
  // rejects a non-positive maxEdgeLength. It must NOT be silently reinterpreted
  // as "unbounded" by the binding's sentinel: `0` on the C++ header keeps only
  // cells with filtration <= 0, so accepting it here would return the FULL
  // complex where the header returns almost nothing.
  for (const bad of [0, -1, -0.5, NaN]) {
    assert.throws(() => kFoldCoverComplex(pc(points), { k: 2, maxSquaredRadius: bad }),
      { name: 'RangeError', message: `maxSquaredRadius must be positive, got ${bad}` }, `cutoff ${bad} must be rejected`);
  }
  // Omitted and Infinity both mean unbounded, and agree with a cutoff set
  // above every finite radius in the complex.
  const omitted = kFoldCoverComplex(pc(points), { k: 2 });
  const infinite = kFoldCoverComplex(pc(points), { k: 2, maxSquaredRadius: Infinity });
  assert.strictEqual(infinite.filtrations.length, omitted.filtrations.length);
  const finiteMax = Array.from(omitted.filtrations)
    .filter(Number.isFinite)
    .reduce((m, f) => (f > m ? f : m), -Infinity);
  const bounded = kFoldCoverComplex(pc(points), { k: 2, maxSquaredRadius: finiteMax });
  // Every radius on this cloud is finite, so its maximum retains all cells.
  const infCount = Array.from(omitted.filtrations).filter((f) => !Number.isFinite(f)).length;
  assert.strictEqual(infCount, 0);
  assert.strictEqual(bounded.filtrations.length, omitted.filtrations.length - infCount);
  // A tiny positive cutoff is a real cutoff, not "everything".
  const tiny = kFoldCoverComplex(pc(points), { k: 2, maxSquaredRadius: 1e-9 });
  assert.ok(tiny.filtrations.length < omitted.filtrations.length / 2,
    'a 1e-9 squared-radius cutoff must not return the whole complex');
});

test('kFoldCoverComplex - output is reproducible bit for bit', () => {
  // Two calls must agree exactly, values included. The weighted Delaunay of
  // each level breaks ties with a fixed priority (the Morton rank) for this
  // reason; Geogram's default order, which it once used, was drawn from
  // std::random_device.
  const points = cloud(60, 4711);
  const a = kFoldCoverComplex(pc(points), { k: 2 });
  const b = kFoldCoverComplex(pc(points), { k: 2 });
  assert.deepStrictEqual(b.mosaicVertices, a.mosaicVertices);
  assert.strictEqual(b.filtrations.length, a.filtrations.length);
  // every simplex, its vertex order and every value (SameValue: -0 and NaN too)
  assert.deepStrictEqual(Array.from(b.offsets), Array.from(a.offsets));
  assert.deepStrictEqual(Array.from(b.vertices), Array.from(a.vertices));
  assert.deepStrictEqual(Array.from(b.filtrations), Array.from(a.filtrations));
  assert.deepStrictEqual(b.diagnostics, a.diagnostics);
});

test('kFoldCoverComplex - finite radii above the historical bound are retained', () => {
  // At k = 1 every mosaic cell is a simplex (octahedra appear only for
  // k >= 2), so the diagnostic must equal the number of non-finite simplices.
  const points = cloud(50, 987654);
  const r = kFoldCoverComplex(pc(points), { k: 1 });
  const infinite = Array.from(r.filtrations).filter((f) => !Number.isFinite(f));
  assert.strictEqual(infinite.length, 0);
  assert.ok(Array.from(r.filtrations).some(f => f > r.diagnostics.squaredRadiusBound));
  assert.strictEqual(r.diagnostics.clampedCells, infinite.length);
  assert.ok(r.diagnostics.squaredRadiusBound > 0);
  assert.strictEqual(r.diagnostics.intervalAnomalies, 0);
});

test('kFoldCoverComplex - rejects bad input', () => {
  const points = cloud(20, 31337);
  // Weighted / wrong stride: the k-fold cover takes unweighted xyz only.
  assert.throws(() => kFoldCoverComplex(pc(points.concat([1])), { k: 2 }),
    { name: 'RangeError', message: 'points.coords must hold a positive whole number of points of 3 coordinates, got length 61' });
  assert.throws(() => kFoldCoverComplex({ coords: Float64Array.from(points.slice(0, 40)), d: 2 }, { k: 2 }),
    { name: 'RangeError', message: 'points.d must be 3, got 2' });
  assert.throws(() => kFoldCoverComplex(pc(points), { k: 0 }),
    { name: 'RangeError', message: 'k must be an integer from 1 to 2147483647, got 0' });
  assert.throws(() => kFoldCoverComplex(pc(points), { k: 2.5 }),
    { name: 'RangeError', message: 'k must be an integer from 1 to 2147483647, got 2.5' });
  assert.throws(() => kFoldCoverComplex(pc(points), {}),
    { name: 'TypeError', message: 'k must be a number, got undefined' });
  assert.throws(() => kFoldCoverComplex(pc(points.slice(0, 12)), { k: 3 }),
    { name: 'RangeError', message: 'points must hold at least k + 3 points (k = 3), got 4' });
  // A repeated point. The mosaic construction needs distinct sites: a
  // duplicate has an empty order-1 power cell, so the triangulation hides one
  // copy and the level sweep would label the mosaic with the survivor.
  const dup = points.slice();
  for (let d = 0; d < 3; d++) dup[3 * 19 + d] = dup[3 * 3 + d];
  assert.throws(() => kFoldCoverComplex(pc(dup), { k: 2 }),
    { name: 'RangeError', message: /^kfold_cover_complex_3d: input must not contain coincident points; points 3 and 19 are identical/ });
  // An exact integer grid: fine at k = 1, degenerate from k = 2 on (two
  // order-2 sites coincide), which is why lattice input must be jittered.
  const grid = [];
  for (let i = 0; i < 4; i++) {
    for (let j = 0; j < 4; j++) {
      for (let l = 0; l < 4; l++) grid.push(i, j, l);
    }
  }
  assert.strictEqual(kFoldCoverComplex(pc(grid), { k: 1 }).mosaicVertices.length, 64);
  // The engine refuses it with its own message. It comes through as an Error
  // (a std::runtime_error in archive/cpp:test/native/kfold_cover.hpp) where
  // the 0.3 contract makes a refused input a RangeError; only the message and
  // `instanceof Error` (true of both) are asserted here.
  assert.throws(() => kFoldCoverComplex(pc(grid), { k: 2 }),
    (e) => e instanceof RangeError && /^kfold_cover_complex_3d: degenerate input: .* exactly cospherical points/.test(e.message));
  // Coplanar input: the order-k mosaic construction is 3D only; the
  // engine's message names the rank.
  const flat = [];
  for (let i = 0; i < 5; i++) {
    for (let j = 0; j < 5; j++) flat.push(i, j, 0);
  }
  assert.throws(() => kFoldCoverComplex(pc(flat), { k: 2 }),
    { name: 'RangeError', message: /^kfold_cover_complex_3d: input must have full 3D affine rank \(got rank 2\)/ });
});

test('kFoldCoverComplex - three or more copies of a point: the refusal names the two smallest indices', () => {
  // Since 2026-10-15 (the Rust builder): the lexicographically first repeated
  // position, and its two smallest indices. The C++ builder named whichever
  // two copies its unstable sort put first; on these inputs it named
  // "points 60 and 61", "points 101 and 102" and "points 202 and 204".
  for (const [n, src, copies, want] of [[60, 5, 3, 'points 5 and 60'], [100, 7, 4, 'points 7 and 100'], [200, 17, 5, 'points 17 and 200']]) {
    const p = cloud(n, 2026 + n);
    for (let c = 0; c < copies; c++) p.push(...p.slice(3 * src, 3 * src + 3));
    assert.throws(() => kFoldCoverComplex(pc(p), { k: 1 }),
      { name: 'RangeError', message: new RegExp(`^kfold_cover_complex_3d: input must not contain coincident points; ${want} are identical`) });
  }
});
