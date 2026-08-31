/**
 * Canonical-dataset topology pins for the four complex builders added on this
 * branch (ellipsoid-Rips, wing, k-fold cover) plus the Rips/alpha baselines the
 * new builders are supposed to be compared against.
 *
 * The fixtures in test/fixtures/datasets/ are produced by
 * test/fixtures/datasets/gen_review_datasets.mjs (mulberry32, fixed seeds), so
 * every number below is reproducible. Nothing here pins a raw float: each
 * assertion is a *prominence* statement — how many bars clear a threshold, and
 * how far the shortest of those is above the longest bar underneath it. The
 * measured spectra are quoted in the comments and in the assertion messages so
 * a reviewer can see what the builder actually did, not just that it passed.
 *
 * Filtration conventions in play here:
 *   - Rips, ellipsoid-Rips, wing: edge-length / Rips-comparable scale.
 *     `computeEllipsoidRipsComplex` returns 2x the birth radius on purpose, so
 *     its values are directly comparable with Rips edge lengths.
 *   - alpha and k-fold cover: SQUARED radii. Lifetimes on those two are
 *     therefore not comparable with the Rips-scale ones.
 *
 * Whole file runs in a few seconds; no subsampling was needed (the most
 * expensive single call is the k=3 mosaic on 240 points, ~0.5 s).
 */

import { test } from 'node:test';
import assert from 'node:assert';
import { readFile } from 'node:fs/promises';
import { fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';

const __dirname = dirname(fileURLToPath(import.meta.url));

async function dataset(name) {
  const raw = await readFile(join(__dirname, 'fixtures', 'datasets', `${name}.json`), 'utf-8');
  return JSON.parse(raw);
}

let shared;
async function instance() {
  if (!shared) {
    shared = new GudhiPersistentCohomology();
    await shared.initialize();
  }
  return shared;
}

/** Finite bars of one homology dimension, longest-lived first. */
function bars(persistence, dim) {
  return persistence.pairs
    .filter((pair) => pair.dimension === dim && Number.isFinite(pair.death))
    .map((pair) => ({ birth: pair.birth, death: pair.death, life: pair.death - pair.birth }))
    .sort((lhs, rhs) => rhs.life - lhs.life);
}

/** Bars that never die (death = Infinity). */
function essential(persistence, dim) {
  return persistence.pairs.filter((pair) => pair.dimension === dim && !Number.isFinite(pair.death));
}

const spectrum = (list, howMany = 5) => list
  .slice(0, howMany)
  .map((bar) => `${bar.life.toFixed(4)}[${bar.birth.toFixed(3)},${bar.death.toFixed(3)}]`)
  .join(' ');

/**
 * Assert that exactly `count` bars live longer than `threshold`, and that the
 * shortest of those is at least `minGap` times the longest bar below the
 * threshold. `minGap` defaults to 3; the two places where the data does not
 * support 3x say so explicitly and pass a measured value instead.
 */
function assertProminent(label, list, { threshold, count, minGap = 3 }) {
  const above = list.filter((bar) => bar.life > threshold);
  const below = list.filter((bar) => bar.life <= threshold);
  assert.strictEqual(
    above.length, count,
    `${label}: expected ${count} bar(s) longer than ${threshold}, got ${above.length}. Spectrum: ${spectrum(list, count + 3)}`
  );
  const runnerUp = below.length > 0 ? below[0].life : 0;
  const gap = runnerUp > 0 ? above[above.length - 1].life / runnerUp : Infinity;
  assert.ok(
    gap >= minGap,
    `${label}: prominence gap ${gap.toFixed(2)}x is below the required ${minGap}x ` +
    `(shortest prominent bar ${above[above.length - 1].life.toFixed(4)}, next-longest ${runnerUp.toFixed(4)}). ` +
    `Spectrum: ${spectrum(list, count + 3)}`
  );
  return above;
}

const asWeighted = (points) => {
  const out = [];
  for (let i = 0; i < points.length / 3; i++) {
    out.push({ x: points[3 * i], y: points[3 * i + 1], z: points[3 * i + 2], weight: 0 });
  }
  return out;
};

/* ------------------------------------------------------------------ *
 * noisy_circle_2d: one loop, and every 2D builder must find exactly it.
 * ------------------------------------------------------------------ */

test('noisy_circle_2d - Rips finds exactly one H1 loop', async () => {
  const gudhi = await instance();
  const { points } = await dataset('noisy_circle_2d');
  // maxEdgeLength 2.5 is above the loop's death (1.641) so the bar is finite.
  const complex = gudhi.computeRipsComplex(points, 2, 2.5, 2);
  const h1 = bars(gudhi.computePersistence(complex.simplices, 2), 1);
  // Measured: the ONLY finite H1 bar is 1.3637 [0.278, 1.641]. Nothing else at all.
  assertProminent('noisy_circle_2d/rips H1', h1, { threshold: 0.5, count: 1 });
  assert.strictEqual(h1.length, 1, `expected a single finite H1 bar, got ${h1.length}: ${spectrum(h1)}`);
  assert.strictEqual(essential(gudhi.computePersistence(complex.simplices, 2), 1).length, 0);
  assert.ok(h1[0].life > 1.0 && h1[0].life < 1.8, `loop lifetime ${h1[0].life.toFixed(4)} left the measured band (1.3637)`);
});

test('noisy_circle_2d - ellipsoid-Rips finds exactly one H1 loop and holds it longer than Rips', async () => {
  const gudhi = await instance();
  const { points } = await dataset('noisy_circle_2d');
  const complex = gudhi.computeEllipsoidRipsComplex(points, 2, 8, 2, 2, 3.5);
  const h1 = bars(gudhi.computePersistence(complex.simplices, 2), 1);
  // Measured (k=8, q=2): 2.1810 [0.278, 2.459], then 0.0469 and 0.0118 -> 46.5x gap.
  const [loop] = assertProminent('noisy_circle_2d/ellipsoid H1', h1, { threshold: 0.5, count: 1 });
  // Same birth as Rips (0.278: the widest sampling gap is isotropic), but the
  // tangent-stretched ellipsoids keep the loop alive 1.6x longer (2.459 vs 1.641).
  assert.ok(loop.death > 2.0, `ellipsoid loop should outlive the Rips death of 1.641, died at ${loop.death.toFixed(3)}`);
});

test('noisy_circle_2d - wing complex finds exactly one H1 loop', async () => {
  const gudhi = await instance();
  const { points } = await dataset('noisy_circle_2d');
  // q = 1/3, theta = pi/2, k = 8 estimated normals.
  const complex = gudhi.computeWingComplex(points, 1 / 3, Math.PI / 2, 8, 2, 2.0);
  const h1 = bars(gudhi.computePersistence(complex.simplices, 2), 1);
  // Measured: 0.9687 [0.136, 1.105], then 0.0220 / 0.0065 / 0.0058 / 0.0005 -> 44x gap.
  const [loop] = assertProminent('noisy_circle_2d/wing H1', h1, { threshold: 0.3, count: 1 });
  // The wing pair-birth rule fires much earlier than a ball intersection, so the
  // loop is born at 0.136 rather than Rips' 0.278.
  assert.ok(loop.birth < 0.25, `wing loop birth ${loop.birth.toFixed(3)} should undercut the Rips birth of 0.278`);
});

/* ------------------------------------------------------------------ *
 * ellipse_2d: anisotropic sampling. Same single loop, but this is where
 * the ellipsoid builder is supposed to earn its keep.
 * ------------------------------------------------------------------ */

test('ellipse_2d - Rips and ellipsoid-Rips both find exactly one H1 loop', async () => {
  const gudhi = await instance();
  const { points } = await dataset('ellipse_2d');

  const rips = gudhi.computeRipsComplex(points, 2, 3.0, 2);
  const ripsH1 = bars(gudhi.computePersistence(rips.simplices, 2), 1);
  // Measured: 0.9853 [0.290, 1.276], then 0.0061 -> 161x gap.
  const [ripsLoop] = assertProminent('ellipse_2d/rips H1', ripsH1, { threshold: 0.3, count: 1 });

  const ell = gudhi.computeEllipsoidRipsComplex(points, 2, 8, 2, 2, 5.0);
  const ellH1 = bars(gudhi.computePersistence(ell.simplices, 2), 1);
  // Measured (k=8, q=2): 2.1171 [0.322, 2.439], then 0.0213 -> 99x gap.
  const [ellLoop] = assertProminent('ellipse_2d/ellipsoid H1', ellH1, { threshold: 0.5, count: 1 });

  // The point of the construction: on a 2:0.6 ellipse the ends are sparse, so
  // balls bridge across the short axis early while tangent-aligned ellipsoids do
  // not. Measured ratio 2.1171 / 0.9853 = 2.15x.
  assert.ok(
    ellLoop.life > 1.8 * ripsLoop.life,
    `ellipsoid should hold the ellipse loop far longer than Rips: ` +
    `ellipsoid ${ellLoop.life.toFixed(4)} vs rips ${ripsLoop.life.toFixed(4)} (measured 2.1171 vs 0.9853)`
  );
});

/* ------------------------------------------------------------------ *
 * dogbone_2d: the wing paper's motif. The brief expected H1 = 2, and the
 * two lobes are indeed the two longest bars under all three builders --
 * but every builder also reports a THIRD genuine bar, and it is only
 * ~2.5x shorter than the lobes, not the >=3x the prominence rule wants.
 *
 * That third bar is not noise. The fixture's neck is two rows of 7 points
 * at y = +-0.18, i.e. a ladder 0.36 tall, and the corridor it encloses is
 * a real 1-cycle: Rips reports it as 0.2597 [0.130, 0.390], which is
 * exactly "born when the ladder connects along x, dies when the 0.36
 * vertical gap triangulates". All three builders see it at the same place.
 * So the honest pin is THREE features, with the lobes as a near-equal pair
 * and a >=10x drop from the neck bar down to the noise floor.
 * ------------------------------------------------------------------ */

/**
 * Shared shape check for the dogbone: two near-equal lobe loops, one shorter
 * neck-corridor loop, and nothing else above the noise floor.
 */
function assertDogboneShape(label, h1, { lobeThreshold, neckThreshold, neckRatioRange }) {
  const lobes = assertProminent(`${label} lobes`, h1, {
    threshold: lobeThreshold,
    count: 2,
    // Measured lobe/neck ratios: rips 2.86x, ellipsoid 2.46x, wing 2.49x. The
    // neck corridor is a real feature of the cloud, so no 3x gap exists here
    // and demanding one would only be pinning a wish.
    minGap: 2.0
  });
  assert.ok(
    lobes[0].life < 1.1 * lobes[1].life,
    `${label}: the two lobes should be near-equal, got ${lobes[0].life.toFixed(4)} and ${lobes[1].life.toFixed(4)}`
  );
  // Exactly three genuine bars: the neck sits well clear of the noise floor.
  assertProminent(`${label} all real features`, h1, { threshold: neckThreshold, count: 3, minGap: 3 });
  const neck = h1[2];
  const ratio = lobes[1].life / neck.life;
  assert.ok(
    ratio >= neckRatioRange[0] && ratio <= neckRatioRange[1],
    `${label}: lobe/neck ratio ${ratio.toFixed(2)}x left the measured band ` +
    `[${neckRatioRange[0]}, ${neckRatioRange[1]}]. Spectrum: ${spectrum(h1)}`
  );
}

test('dogbone_2d - Rips: two lobe loops plus the real neck-corridor loop', async () => {
  const gudhi = await instance();
  const { points } = await dataset('dogbone_2d');
  const complex = gudhi.computeRipsComplex(points, 2, 2.0, 2);
  const h1 = bars(gudhi.computePersistence(complex.simplices, 2), 1);
  // Measured: 0.7745 [0.165, 0.940]  0.7432 [0.200, 0.943]  0.2597 [0.130, 0.390]  0.0239
  assertDogboneShape('dogbone_2d/rips H1', h1, {
    lobeThreshold: 0.5, neckThreshold: 0.1, neckRatioRange: [2.2, 3.6]
  });
});

test('dogbone_2d - ellipsoid-Rips: same three features, lobes stretched', async () => {
  const gudhi = await instance();
  const { points } = await dataset('dogbone_2d');
  const complex = gudhi.computeEllipsoidRipsComplex(points, 2, 8, 2, 2, 3.0);
  const h1 = bars(gudhi.computePersistence(complex.simplices, 2), 1);
  // Measured (k=8, q=2): 1.3071 [0.190, 1.497]  1.2672 [0.215, 1.483]  0.5159 [0.168, 0.684]
  // and nothing else at all (3 finite bars total).
  assertDogboneShape('dogbone_2d/ellipsoid H1', h1, {
    lobeThreshold: 0.9, neckThreshold: 0.2, neckRatioRange: [2.0, 3.2]
  });
  assert.strictEqual(h1.length, 3, `expected exactly 3 finite H1 bars, got ${h1.length}: ${spectrum(h1)}`);
});

test('dogbone_2d - wing complex: same three features', async () => {
  const gudhi = await instance();
  const { points } = await dataset('dogbone_2d');
  const complex = gudhi.computeWingComplex(points, 1 / 3, Math.PI / 2, 8, 2, 3.0);
  const h1 = bars(gudhi.computePersistence(complex.simplices, 2), 1);
  // Measured (q=1/3, theta=pi/2, k=8): 0.5557 [0.111, 0.667]  0.5297 [0.103, 0.633]
  // 0.2131 [0.080, 0.294], 3 finite bars total. The wing pins are stable here,
  // so the builder is included rather than skipped: it reproduces the same
  // 2-lobes-plus-neck structure, just on a compressed scale.
  assertDogboneShape('dogbone_2d/wing H1', h1, {
    lobeThreshold: 0.4, neckThreshold: 0.1, neckRatioRange: [2.0, 3.2]
  });
  assert.strictEqual(h1.length, 3, `expected exactly 3 finite H1 bars, got ${h1.length}: ${spectrum(h1)}`);
});

/* ------------------------------------------------------------------ *
 * sphere_3d: one void.
 * ------------------------------------------------------------------ */

test('sphere_3d - alpha complex finds exactly one H2 void', async () => {
  const gudhi = await instance();
  const { points } = await dataset('sphere_3d');
  const complex = gudhi.computeWeightedAlphaComplex(asWeighted(points));
  const persistence = gudhi.computePersistence(complex.simplices, 2);
  const h2 = bars(persistence, 2);
  const h1 = bars(persistence, 1);
  // Measured (squared radii): the only H2 bar is 0.8506 [0.054, 0.905], i.e. the
  // void dies at radius^2 ~ 0.9 as the unit ball fills. No other H2 bar exists,
  // and the longest H1 bar is 0.0326 -> 26x below it.
  assertProminent('sphere_3d/alpha H2', h2, { threshold: 0.1, count: 1 });
  assert.strictEqual(h2.length, 1, `expected exactly one finite H2 bar, got ${h2.length}: ${spectrum(h2)}`);
  assert.strictEqual(essential(persistence, 2).length, 0);
  assert.ok(
    h2[0].life > 20 * h1[0].life,
    `the void should dwarf the H1 noise floor: H2 ${h2[0].life.toFixed(4)} vs longest H1 ${h1[0].life.toFixed(4)}`
  );
});

test('sphere_3d - ellipsoid-Rips carries one H2 class and no spurious loop', async () => {
  const gudhi = await instance();
  const { points } = await dataset('sphere_3d');
  const complex = gudhi.computeEllipsoidRipsComplex(points, 3, 8, 2, 3, 1.0);
  const persistence = gudhi.computePersistence(complex.simplices, 2);
  const h2 = bars(persistence, 2);
  const h1 = bars(persistence, 1);
  // Measured (k=8, q=2, maxSimplexDimension 3, maxFiltration 1.0): H2 = zero
  // finite bars and exactly ONE essential class. That is the correct answer for
  // a flag complex capped at dimension 3: filling a 2-sphere's void needs
  // simplices above dimension 3, so the void cannot die inside this window.
  // Plain Rips on the same cloud behaves identically (1 essential H2, longest
  // H1 0.1512), so this is the flag-complex convention, not an ellipsoid bug.
  assert.strictEqual(h2.length, 0, `expected no finite H2 bar at maxSimplexDimension 3, got ${spectrum(h2)}`);
  assert.strictEqual(
    essential(persistence, 2).length, 1,
    'expected exactly one (essential) H2 class for the sphere void'
  );
  // No H1 feature: 103 bars, all short, longest 0.1534 [0.303, 0.456] -- the
  // usual lag between an edge appearing and its triangle appearing.
  assert.ok(
    h1[0].life < 0.25,
    `no prominent H1 expected on a sphere, longest was ${h1[0].life.toFixed(4)}: ${spectrum(h1)}`
  );
  assert.strictEqual(essential(persistence, 1).length, 0);
});

test('sphere_3d - k-fold cover at k=1 reproduces the alpha complex void exactly', async () => {
  const gudhi = await instance();
  const { points } = await dataset('sphere_3d');
  const alpha = gudhi.computeWeightedAlphaComplex(asWeighted(points));
  const kfold = gudhi.computeKFoldCoverComplex(points, 1, undefined, 3);

  // Order-1 mosaic vertices are singletons of the input, in input order.
  assert.strictEqual(kfold.mosaicVertices.length, points.length / 3);
  assert.ok(kfold.mosaicVertices.every((set, i) => set.length === 1 && set[0] === i));
  assert.deepStrictEqual(kfold.dimensionCounts, alpha.dimensionCounts);
  assert.strictEqual(kfold.diagnostics.octahedra, 0);
  assert.strictEqual(kfold.diagnostics.intervalAnomalies, 0);

  const alphaH2 = bars(gudhi.computePersistence(alpha.simplices, 2), 2);
  const kfoldH2 = bars(gudhi.computePersistence(kfold.simplices, 2), 2);
  assertProminent('sphere_3d/kfold(k=1) H2', kfoldH2, { threshold: 0.1, count: 1 });
  assert.strictEqual(kfoldH2.length, 1);
  // Both filtrations are squared radii, and k=1 is the alpha complex, so the
  // void bar must agree to the last bit: measured 0.8506 [0.054, 0.905] on both.
  assert.ok(Math.abs(kfoldH2[0].birth - alphaH2[0].birth) < 1e-12);
  assert.ok(Math.abs(kfoldH2[0].death - alphaH2[0].death) < 1e-12);
});

/* ------------------------------------------------------------------ *
 * dense_ring_sparse_ring_3d: the multicover density story.
 *
 * Fixture layout (from the generator): points 0..199 are the dense outer
 * ring (r = 1, n = 200), points 200..239 are the sparse inner ring
 * (r = 0.45, n = 40). Both are z-jittered by 0.04.
 *
 * Measured in isolation, k = 1 (squared radii):
 *   dense  ring alone: 0.8145 [0.0207, 0.8353], next bar 0.0018 -> 450x
 *   sparse ring alone: 0.1269 [0.0161, 0.1430], next bar 0.0019 ->  67x
 *
 * Measured on the joint cloud, k = 1:
 *   0.1269 [0.0161, 0.1430]   0.0653 [0.0207, 0.0860]   0.0379   0.0252 ...
 * The dense ring's 0.81-long bar does NOT survive the union: the annulus
 * between r = 0.45 and r = 1 is empty, so it triangulates at radius^2 ~
 * 0.086 and merges the two loop classes. By the elder rule the younger one
 * dies there, which truncates the dense ring's bar from 0.8145 to 0.0653.
 * That is a property of the fixture's nested geometry, and it is why the
 * "two prominent bars" here separate from the third by only 1.72x rather
 * than 3x -- see the explicit minGap below.
 * ------------------------------------------------------------------ */

const DENSE_RING = 200 * 3;

async function ringPoints() {
  const { points } = await dataset('dense_ring_sparse_ring_3d');
  return { joint: points, dense: points.slice(0, DENSE_RING), sparse: points.slice(DENSE_RING) };
}

const kfoldH1 = (gudhi, points, k) => bars(
  gudhi.computePersistence(gudhi.computeKFoldCoverComplex(points, k, undefined, 3).simplices, 2), 1
);

test('dense_ring_sparse_ring_3d - k=1 sees each ring as one clean loop in isolation', async () => {
  const gudhi = await instance();
  const { dense, sparse } = await ringPoints();
  // Measured: 0.8145 [0.0207, 0.8353] then 0.0018 -> 450x.
  const [denseLoop] = assertProminent('dense ring/kfold(k=1) H1', kfoldH1(gudhi, dense, 1), { threshold: 0.1, count: 1 });
  // Measured: 0.1269 [0.0161, 0.1430] then 0.0019 -> 67x.
  const [sparseLoop] = assertProminent('sparse ring/kfold(k=1) H1', kfoldH1(gudhi, sparse, 1), { threshold: 0.02, count: 1 });
  // Squared radii, so the r = 1 ring's loop dies ~ (1)^2 and the r = 0.45 ring's
  // ~ (0.45)^2 * 0.7: measured deaths 0.8353 and 0.1430.
  assert.ok(denseLoop.death > 5 * sparseLoop.death, `${denseLoop.death.toFixed(4)} vs ${sparseLoop.death.toFixed(4)}`);
});

test('dense_ring_sparse_ring_3d - k=1 on the joint cloud yields two loop bars', async () => {
  const gudhi = await instance();
  const { joint } = await ringPoints();
  const h1 = kfoldH1(gudhi, joint, 1);
  // Measured: 0.1269 [0.0161, 0.1430]  0.0653 [0.0207, 0.0860]  0.0379 [0.0442, 0.0821]
  // 0.0252  0.0169 ... (226 finite bars). The two loop bars are identifiable by
  // their births, which match the isolated runs exactly: 0.0161 = sparse ring,
  // 0.0207 = dense ring.
  const [first, second] = assertProminent('rings/kfold(k=1) H1', h1, {
    threshold: 0.05,
    count: 2,
    // 0.0653 / 0.0379 = 1.72x. Below the 3x standard used elsewhere in this
    // file, and pinned at the measured value rather than papered over: the
    // third bar is z-jitter noise, but the second bar is a truncated loop, so
    // the two are not well separated on this fixture.
    minGap: 1.5
  });
  assert.ok(Math.abs(first.birth - 0.0161) < 0.002, `sparse-ring loop birth drifted: ${first.birth.toFixed(4)}`);
  assert.ok(Math.abs(second.birth - 0.0207) < 0.002, `dense-ring loop birth drifted: ${second.birth.toFixed(4)}`);
});

test('dense_ring_sparse_ring_3d - raising k to 3 degrades the sparse ring and spares the dense one', async () => {
  const gudhi = await instance();
  const { joint, dense, sparse } = await ringPoints();

  const dense1 = kfoldH1(gudhi, dense, 1)[0];
  const dense3 = kfoldH1(gudhi, dense, 3)[0];
  const sparse1 = kfoldH1(gudhi, sparse, 1)[0];
  const sparse3 = kfoldH1(gudhi, sparse, 3)[0];

  // THE DISCRIMINATING FACT, measured on the isolated rings:
  //   dense  loop: 0.8145 [0.0207, 0.8353] (k=1) -> 0.8243 [0.0260, 0.8503] (k=3)
  //                lifetime +1.2%, birth x1.26
  //   sparse loop: 0.1269 [0.0161, 0.1430] (k=1) -> 0.1090 [0.0491, 0.1581] (k=3)
  //                lifetime -14%,  birth x3.05
  // Three-fold coverage is cheap where the sampling is dense and expensive
  // where it is sparse, so the sparse ring's cycle is pushed to a much larger
  // radius and shortens, while the dense ring's is essentially unmoved.
  assert.ok(
    dense3.life > 0.95 * dense1.life,
    `dense ring loop should survive k=3: ${dense1.life.toFixed(4)} -> ${dense3.life.toFixed(4)} (measured 0.8145 -> 0.8243)`
  );
  assert.ok(
    sparse3.life < 0.95 * sparse1.life,
    `sparse ring loop should shorten at k=3: ${sparse1.life.toFixed(4)} -> ${sparse3.life.toFixed(4)} (measured 0.1269 -> 0.1090)`
  );
  const denseShift = dense3.birth / dense1.birth;
  const sparseShift = sparse3.birth / sparse1.birth;
  assert.ok(
    sparseShift > 2.0 * denseShift,
    `the sparse ring's birth must shift far more than the dense ring's: ` +
    `sparse x${sparseShift.toFixed(2)} vs dense x${denseShift.toFixed(2)} (measured x3.05 vs x1.26)`
  );

  // On the joint cloud the same shift shows up as a role swap under the elder
  // rule. Measured joint bars:
  //   k=1: 0.1269 [0.0161, 0.1430] and 0.0653 [0.0207, 0.0860]
  //   k=3: 0.1321 [0.0260, 0.1581] and 0.0683 [0.0491, 0.1174]
  // At k=1 the sparse ring's cycle is the elder (born 0.0161 < 0.0207) and so it
  // is the surviving bar; at k=3 the dense ring's cycle is the elder (0.0260 <
  // 0.0491) and the sparse one becomes the bar that gets killed by the annulus
  // fill. The longest joint bar therefore changes which ring it belongs to.
  const joint1 = kfoldH1(gudhi, joint, 1);
  const joint3 = kfoldH1(gudhi, joint, 3);
  assert.ok(
    Math.abs(joint1[0].birth - sparse1.birth) < 1e-9,
    `at k=1 the longest joint bar should be born with the sparse ring: ${joint1[0].birth.toFixed(4)} vs ${sparse1.birth.toFixed(4)}`
  );
  assert.ok(
    Math.abs(joint3[0].birth - dense3.birth) < 1e-9,
    `at k=3 the longest joint bar should be born with the dense ring: ${joint3[0].birth.toFixed(4)} vs ${dense3.birth.toFixed(4)}`
  );
  // Both joint runs still report exactly two bars above the noise band.
  assertProminent('rings/kfold(k=3) H1', joint3, { threshold: 0.05, count: 2, minGap: 1.5 });
});
