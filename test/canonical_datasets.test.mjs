/**
 * Canonical-dataset topology pins for the complex builders added on this
 * branch (ellipsoid-Rips, ellipsoid-Čech, wing, k-fold cover) plus the
 * Rips/alpha baselines the new builders are supposed to be compared against.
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
 *   - Rips, ellipsoid-Rips, wing: edge-length / Rips-comparable scale
 *     (ellipsoid-Rips values are twice the birth radius, scale 'edgeLength').
 *   - ellipsoid-Čech returns the radius itself (scale 'radius', half the
 *     ellipsoid-Rips value of a shared simplex; its cutoff is maxRadius). The
 *     tests here double its values (exact) so that they compare with the
 *     ellipsoid-Rips ones and with the measured numbers quoted below, which
 *     were taken on that doubled scale.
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
import * as tda from '@topolab/tda-wasm';

const __dirname = dirname(fileURLToPath(import.meta.url));

await tda.load();

async function dataset(name) {
  const raw = await readFile(join(__dirname, 'fixtures', 'datasets', `${name}.json`), 'utf-8');
  return JSON.parse(raw);
}

/** Flat coordinates as a point cloud. */
const cloud = (points, d) => ({ coords: Float64Array.from(points), d });

/** The ellipsoid-Čech complex on the ellipsoid-Rips (edge-length) scale: every radius doubled, exactly. */
function ellipsoidCechDoubled(points, d, { neighbors, axes, maxSimplexDim, maxEdgeLength }) {
  const c = tda.ellipsoidCechComplex(cloud(points, d), { neighbors, axes, maxSimplexDim, maxRadius: maxEdgeLength / 2 });
  assert.strictEqual(c.scale, 'radius');
  return { ...c, filtrations: c.filtrations.map((r) => 2 * r), scale: 'edgeLength' };
}

/** Finite bars of one homology dimension, longest-lived first (from a diagram { pairs }). */
function bars(diagram, dim) {
  const p = diagram.pairs[dim] ?? new Float64Array(0);
  const out = [];
  for (let i = 0; i < p.length; i += 2) {
    if (Number.isFinite(p[i + 1])) out.push({ birth: p[i], death: p[i + 1], life: p[i + 1] - p[i] });
  }
  return out.sort((lhs, rhs) => rhs.life - lhs.life);
}

/** Bars that never die (death = Infinity). */
function essential(diagram, dim) {
  const p = diagram.pairs[dim] ?? new Float64Array(0);
  const out = [];
  for (let i = 0; i < p.length; i += 2) if (!Number.isFinite(p[i + 1])) out.push({ birth: p[i], death: p[i + 1] });
  return out;
}

/** Simplex count per dimension of a complex. */
function dimensionCounts(complex) {
  const counts = {};
  for (let i = 0; i + 1 < complex.offsets.length; i++) {
    const d = complex.offsets[i + 1] - complex.offsets[i] - 1;
    counts[d] = (counts[d] ?? 0) + 1;
  }
  return counts;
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

/* ------------------------------------------------------------------ *
 * noisy_circle_2d: one loop, and every 2D builder must find exactly it.
 * ------------------------------------------------------------------ */

test('noisy_circle_2d - Rips finds exactly one H1 loop', async () => {
  const { points } = await dataset('noisy_circle_2d');
  // maxEdgeLength 2.5 is above the loop's death (1.641) so the bar is finite.
  const complex = tda.ripsComplex(cloud(points, 2), { maxEdgeLength: 2.5, maxSimplexDim: 2 });
  const h1 = bars(tda.persistence(complex, { coeff: 2 }), 1);
  // Measured: the ONLY finite H1 bar is 1.3637 [0.278, 1.641]. Nothing else at all.
  assertProminent('noisy_circle_2d/rips H1', h1, { threshold: 0.5, count: 1 });
  assert.strictEqual(h1.length, 1, `expected a single finite H1 bar, got ${h1.length}: ${spectrum(h1)}`);
  assert.strictEqual(essential(tda.persistence(complex, { coeff: 2 }), 1).length, 0);
  assert.ok(h1[0].life > 1.0 && h1[0].life < 1.8, `loop lifetime ${h1[0].life.toFixed(4)} left the measured band (1.3637)`);
});

test('noisy_circle_2d - ellipsoid-Rips finds exactly one H1 loop and holds it longer than Rips', async () => {
  const { points } = await dataset('noisy_circle_2d');
  const complex = tda.ellipsoidRipsComplex(cloud(points, 2), { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 3.5 });
  const h1 = bars(tda.persistence(complex, { coeff: 2 }), 1);
  // Measured (k=8, q=2): 2.1810 [0.278, 2.459], then 0.0469 and 0.0118 -> 46.5x gap.
  const [loop] = assertProminent('noisy_circle_2d/ellipsoid H1', h1, { threshold: 0.5, count: 1 });
  // Same birth as Rips (0.278: the widest sampling gap is isotropic), but the
  // tangent-stretched ellipsoids keep the loop alive 1.6x longer (2.459 vs 1.641).
  assert.ok(loop.death > 2.0, `ellipsoid loop should outlive the Rips death of 1.641, died at ${loop.death.toFixed(3)}`);
});

test('noisy_circle_2d - ellipsoid-Cech (the nerve) finds one H1 loop and holds it much longer than the flag complex', async () => {
  const { points } = await dataset('noisy_circle_2d');
  // The cutoff has to clear the nerve's loop death (3.585 doubled, a radius
  // of 1.79), which is well past the flag complex's (2.459) — with a 3.5
  // cutoff (a radius of 1.75) the loop never dies and the bar comes out
  // essential.
  const nerve = ellipsoidCechDoubled(points, 2, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 4.5 });
  const h1 = bars(tda.persistence(nerve, { coeff: 2 }), 1);
  // Measured (k=8, q=2): 3.3067 [0.278, 3.585], then 0.0474 and 0.0256 -> 69.8x gap.
  const [loop] = assertProminent('noisy_circle_2d/ellipsoid-Cech H1', h1, { threshold: 0.5, count: 1 });
  assert.strictEqual(essential(tda.persistence(nerve, { coeff: 2 }), 1).length, 0);

  const flag = tda.ellipsoidRipsComplex(cloud(points, 2), { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 4.5 });
  const flagH1 = bars(tda.persistence(flag, { coeff: 2 }), 1);
  // Same birth, because the 1-skeletons are identical by construction: the
  // loop is born when an EDGE finally fails to appear across the widest gap,
  // and MIR of a pair is exactly the pairwise touch radius.
  assert.ok(Math.abs(loop.birth - flagH1[0].birth) < 1e-12,
    `loop births must agree exactly: nerve ${loop.birth} vs flag ${flagH1[0].birth}`);
  // The deaths do not. The flag complex fills the loop as soon as its triples
  // touch PAIRWISE; the nerve waits until they share a point. Measured deaths
  // 3.585 vs 2.459, so the nerve lifetime is 3.3067 against 2.1810 — a factor
  // 1.52. This is the whole practical difference between the two constructions.
  assert.ok(loop.death > 1.3 * flagH1[0].death,
    `the nerve must hold the loop longer: ${loop.death.toFixed(4)} vs flag ${flagH1[0].death.toFixed(4)} (measured 3.585 vs 2.459)`);
});

test('noisy_circle_2d - Cech vs flag triangle births: equal for most triples, up to 1.52x later for some', async () => {
  // The measurement behind the previous test, at the level of individual
  // simplices rather than of the barcode. Without a binding cutoff both
  // builders emit the SAME simplices (every pair of ellipsoids eventually
  // touches, and every family eventually shares a point), so the entire
  // difference is in the values.
  const { points } = await dataset('noisy_circle_2d');
  const nerve = ellipsoidCechDoubled(points, 2, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 4.5 });
  const flag = { simplices: tda.materialize(tda.ellipsoidRipsComplex(cloud(points, 2), { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 4.5 })) };
  assert.strictEqual(tda.materialize(nerve).length, flag.simplices.length,
    'with a non-binding cutoff the two complexes must have the same simplices');

  const flagValue = new Map(flag.simplices.map((s) => [s.vertices.join(','), s.filtration]));
  const ratios = [];
  for (const s of tda.materialize(nerve)) {
    if (s.vertices.length !== 3) continue;
    const want = flagValue.get(s.vertices.join(','));
    // The flag value is the max over the triangle's edges, and a common point
    // implies pairwise touching, so the nerve value can never be smaller.
    assert.ok(s.filtration >= want - 1e-12 * (1 + want),
      `${s.vertices}: nerve ${s.filtration} < flag ${want}`);
    ratios.push(s.filtration / want);
  }
  ratios.sort((a, b) => a - b);
  const at = (p) => ratios[Math.min(ratios.length - 1, Math.floor(p * ratios.length))];
  // Measured over all 34220 triangles: median 1.000000, p90 1.0788, p99 1.3428,
  // max 1.5219; 6830 triangles (20.0%) are born more than 1% later and 2860
  // (8.4%) more than 10% later. So the max-of-edges shortcut is exact for the
  // typical triple on this cloud and badly optimistic for a fifth of them —
  // which is precisely the regime the paper's Figures 1 and 2 contrast.
  assert.strictEqual(ratios.length, 34220);
  assert.ok(at(0.5) < 1.001, `median ratio ${at(0.5).toFixed(6)} left the measured band (1.000000)`);
  assert.ok(at(0.99) > 1.2 && at(0.99) < 1.5, `p99 ratio ${at(0.99).toFixed(4)} left the measured band (1.3428)`);
  const worst = ratios[ratios.length - 1];
  assert.ok(worst > 1.4 && worst < 1.7, `worst ratio ${worst.toFixed(4)} left the measured band (1.5219)`);
  const onePercent = ratios.filter((x) => x > 1.01).length;
  assert.ok(onePercent > 5000 && onePercent < 9000,
    `${onePercent} triangles more than 1% later left the measured band (6830)`);
});

test('noisy_circle_2d - wing complex finds exactly one H1 loop', async () => {
  const { points } = await dataset('noisy_circle_2d');
  // q = 1/3, theta = pi/2, k = 8 estimated normals.
  const complex = tda.wingComplex(cloud(points, 2), { q: 1 / 3, theta: Math.PI / 2, normals: 8, maxSimplexDim: 2, maxEpsilon: 2.0 });
  const h1 = bars(tda.persistence(complex, { coeff: 2 }), 1);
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
  const { points } = await dataset('ellipse_2d');

  const rips = tda.ripsComplex(cloud(points, 2), { maxEdgeLength: 3.0, maxSimplexDim: 2 });
  const ripsH1 = bars(tda.persistence(rips, { coeff: 2 }), 1);
  // Measured: 0.9853 [0.290, 1.276], then 0.0061 -> 161x gap.
  const [ripsLoop] = assertProminent('ellipse_2d/rips H1', ripsH1, { threshold: 0.3, count: 1 });

  const ell = tda.ellipsoidRipsComplex(cloud(points, 2), { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 5.0 });
  const ellH1 = bars(tda.persistence(ell, { coeff: 2 }), 1);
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

test('ellipse_2d - ellipsoid-Cech barely moves the loop, unlike on the circle', async () => {
  // The contrast worth recording: the Cech-vs-flag gap is a property of the
  // CLOUD, not a constant. On the ellipse the triple that finally fills the loop
  // is one whose pairwise and triple intersections nearly coincide (the paper's
  // Figure 2 situation), so the nerve buys almost nothing; on the noisy circle
  // the same comparison gains a factor 1.52. Anyone reaching for the nerve to
  // "get longer bars" should see both numbers.
  const { points } = await dataset('ellipse_2d');
  const nerve = ellipsoidCechDoubled(points, 2, { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 5.0 });
  const flag = tda.ellipsoidRipsComplex(cloud(points, 2), { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 5.0 });
  const nerveH1 = bars(tda.persistence(nerve, { coeff: 2 }), 1);
  const flagH1 = bars(tda.persistence(flag, { coeff: 2 }), 1);
  // Measured (k=8, q=2): nerve 2.1431 [0.322, 2.465], flag 2.1171 [0.322, 2.439].
  const [loop] = assertProminent('ellipse_2d/ellipsoid-Cech H1', nerveH1, { threshold: 0.5, count: 1 });
  assert.ok(loop.life >= flagH1[0].life,
    `the nerve can never shorten a bar it shares: ${loop.life.toFixed(4)} vs ${flagH1[0].life.toFixed(4)}`);
  const gain = loop.life / flagH1[0].life;
  assert.ok(gain > 1.0 && gain < 1.1,
    `ellipse gain ${gain.toFixed(4)} left the measured band (2.1431 / 2.1171 = 1.0123); ` +
    `the noisy circle gains 1.52x, and the point of this pin is that the two differ`);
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
  const { points } = await dataset('dogbone_2d');
  const complex = tda.ripsComplex(cloud(points, 2), { maxEdgeLength: 2.0, maxSimplexDim: 2 });
  const h1 = bars(tda.persistence(complex, { coeff: 2 }), 1);
  // Measured: 0.7745 [0.165, 0.940]  0.7432 [0.200, 0.943]  0.2597 [0.130, 0.390]  0.0239
  assertDogboneShape('dogbone_2d/rips H1', h1, {
    lobeThreshold: 0.5, neckThreshold: 0.1, neckRatioRange: [2.2, 3.6]
  });
});

test('dogbone_2d - ellipsoid-Rips: same three features, lobes stretched', async () => {
  const { points } = await dataset('dogbone_2d');
  const complex = tda.ellipsoidRipsComplex(cloud(points, 2), { neighbors: 8, axes: 2, maxSimplexDim: 2, maxEdgeLength: 3.0 });
  const h1 = bars(tda.persistence(complex, { coeff: 2 }), 1);
  // Measured (k=8, q=2): 1.3071 [0.190, 1.497]  1.2672 [0.215, 1.483]  0.5159 [0.168, 0.684]
  // and nothing else at all (3 finite bars total).
  assertDogboneShape('dogbone_2d/ellipsoid H1', h1, {
    lobeThreshold: 0.9, neckThreshold: 0.2, neckRatioRange: [2.0, 3.2]
  });
  assert.strictEqual(h1.length, 3, `expected exactly 3 finite H1 bars, got ${h1.length}: ${spectrum(h1)}`);
});

test('dogbone_2d - wing complex: same three features', async () => {
  const { points } = await dataset('dogbone_2d');
  const complex = tda.wingComplex(cloud(points, 2), { q: 1 / 3, theta: Math.PI / 2, normals: 8, maxSimplexDim: 2, maxEpsilon: 3.0 });
  const h1 = bars(tda.persistence(complex, { coeff: 2 }), 1);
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
  const { points } = await dataset('sphere_3d');
  const complex = tda.alphaComplex(cloud(points, 3));
  const persistence = tda.persistence(complex, { coeff: 2 });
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
  const { points } = await dataset('sphere_3d');
  const complex = tda.ellipsoidRipsComplex(cloud(points, 3), { neighbors: 8, axes: 2, maxSimplexDim: 3, maxEdgeLength: 1.0 });
  const persistence = tda.persistence(complex, { coeff: 2 });
  const h2 = bars(persistence, 2);
  const h1 = bars(persistence, 1);
  // Measured (k=8, q=2, maxSimplexDim 3, maxEdgeLength 1.0): H2 = zero
  // finite bars and exactly ONE essential class. That is the correct answer for
  // a flag complex capped at dimension 3: filling a 2-sphere's void needs
  // simplices above dimension 3, so the void cannot die inside this window.
  // Plain Rips on the same cloud behaves identically (1 essential H2, longest
  // H1 0.1512), so this is the flag-complex convention, not an ellipsoid bug.
  assert.strictEqual(h2.length, 0, `expected no finite H2 bar at maxSimplexDim 3, got ${spectrum(h2)}`);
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
  const { points } = await dataset('sphere_3d');
  const alpha = tda.alphaComplex(cloud(points, 3));
  const kfold = tda.kFoldCoverComplex(cloud(points, 3), { k: 1, maxSimplexDim: 3 });

  // Order-1 mosaic vertices are singletons of the input, in input order.
  assert.strictEqual(kfold.mosaicVertices.length, points.length / 3);
  assert.ok(kfold.mosaicVertices.every((set, i) => set.length === 1 && set[0] === i));
  assert.deepStrictEqual(dimensionCounts(kfold), dimensionCounts(alpha));
  assert.strictEqual(kfold.diagnostics.octahedra, 0);
  assert.strictEqual(kfold.diagnostics.intervalAnomalies, 0);

  const alphaH2 = bars(tda.persistence(alpha, { coeff: 2 }), 2);
  const kfoldH2 = bars(tda.persistence(kfold, { coeff: 2 }), 2);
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

const kfoldH1 = (points, k) => bars(
  tda.persistence(tda.kFoldCoverComplex(cloud(points, 3), { k, maxSimplexDim: 3 }), { coeff: 2 }), 1
);

test('dense_ring_sparse_ring_3d - k=1 sees each ring as one clean loop in isolation', async () => {
  const { dense, sparse } = await ringPoints();
  // Measured: 0.8145 [0.0207, 0.8353] then 0.0018 -> 450x.
  const [denseLoop] = assertProminent('dense ring/kfold(k=1) H1', kfoldH1(dense, 1), { threshold: 0.1, count: 1 });
  // Measured: 0.1269 [0.0161, 0.1430] then 0.0019 -> 67x.
  const [sparseLoop] = assertProminent('sparse ring/kfold(k=1) H1', kfoldH1(sparse, 1), { threshold: 0.02, count: 1 });
  // Squared radii, so the r = 1 ring's loop dies ~ (1)^2 and the r = 0.45 ring's
  // ~ (0.45)^2 * 0.7: measured deaths 0.8353 and 0.1430.
  assert.ok(denseLoop.death > 5 * sparseLoop.death, `${denseLoop.death.toFixed(4)} vs ${sparseLoop.death.toFixed(4)}`);
});

test('dense_ring_sparse_ring_3d - k=1 on the joint cloud yields two loop bars', async () => {
  const { joint } = await ringPoints();
  const h1 = kfoldH1(joint, 1);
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
  const { joint, dense, sparse } = await ringPoints();

  const dense1 = kfoldH1(dense, 1)[0];
  const dense3 = kfoldH1(dense, 3)[0];
  const sparse1 = kfoldH1(sparse, 1)[0];
  const sparse3 = kfoldH1(sparse, 3)[0];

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
  const joint1 = kfoldH1(joint, 1);
  const joint3 = kfoldH1(joint, 3);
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
