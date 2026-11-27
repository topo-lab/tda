/**
 * Integration test of the Vectorizations figure: builds the figure's exact inputs with
 * vectorizations-example.ts, runs persistenceLandscape, persistenceImage, and bettiCurve from
 * the vendored package, and checks every grid entry, pixel, and peak against independent
 * closed-form implementations.
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import { load, persistenceLandscape, persistenceImage, bettiCurve } from "@topolab/tda";
import {
  DEFAULT_RESOLUTION,
  DEFAULT_SIGMA,
  DOMAIN_MAX,
  DOMAIN_MIN,
  IMAGE_BOUNDS,
  INITIAL_POINTS,
  LANDSCAPE_LAYERS,
  MAX_RESOLUTION,
  MAX_SIGMA,
  MIN_RESOLUTION,
  MIN_SIGMA,
  arrayMax,
  clampPoint,
  clonePoints,
  evaluationGrid,
  flattenDiagram,
  formatFixed,
  type DiagramPoint,
} from "../../src/tda-docs/examples/vectorizations-example.ts";

await load();

const GRID = evaluationGrid();

/** Independent persistence landscape: k-th largest tent value max(0, min(t - b, d - t)). */
function expectedLandscape(
  points: readonly DiagramPoint[],
  grid: readonly number[],
  layers: number,
): number[][] {
  const out: number[][] = Array.from({ length: layers }, () => new Array<number>(grid.length).fill(0));
  for (let i = 0; i < grid.length; i++) {
    const t = grid[i]!;
    const tents = points.map((p) => Math.max(0, Math.min(t - p.birth, p.death - t))).sort((a, b) => b - a);
    for (let k = 0; k < layers; k++) out[k]![i] = tents[k] ?? 0;
  }
  return out;
}

/** Independent persistence image: unnormalized persistence-weighted Gaussians at pixel centres. */
function expectedPersistenceImage(
  points: readonly DiagramPoint[],
  resolution: number,
  sigma: number,
  bounds: typeof IMAGE_BOUNDS,
): number[] {
  const dx = (bounds.birthMax - bounds.birthMin) / resolution;
  const dy = (bounds.persMax - bounds.persMin) / resolution;
  const twoSigmaSq = 2 * sigma * sigma;
  const values = new Array<number>(resolution * resolution).fill(0);
  for (let r = 0; r < resolution; r++) {
    const y = bounds.persMin + (r + 0.5) * dy;
    for (let c = 0; c < resolution; c++) {
      const x = bounds.birthMin + (c + 0.5) * dx;
      let sum = 0;
      for (const p of points) {
        const pers = p.death - p.birth;
        if (pers <= 0) continue;
        const db = x - p.birth;
        const dp = y - pers;
        sum += pers * Math.exp(-(db * db + dp * dp) / twoSigmaSq);
      }
      values[r * resolution + c] = sum;
    }
  }
  return values;
}

/** Independent Betti curve: count of pairs with birth <= t < death at each grid point. */
function expectedBettiCurve(points: readonly DiagramPoint[], grid: readonly number[]): number[] {
  return grid.map((t) => points.filter((p) => p.birth <= t && t < p.death).length);
}

/** Run the exact package calls made by VectorizationsExample and check all outputs independently. */
function verifyState(label: string, points: readonly DiagramPoint[], sigma: number, resolution: number) {
  const flat = flattenDiagram(points);

  // 1. Persistence landscape.
  const land = persistenceLandscape(flat, { grid: GRID, layers: LANDSCAPE_LAYERS });
  const expLand = expectedLandscape(points, GRID, LANDSCAPE_LAYERS);
  assert.equal(land.length, LANDSCAPE_LAYERS, `${label}: layer count`);
  for (let k = 0; k < LANDSCAPE_LAYERS; k++) {
    assert.equal(land[k]!.length, GRID.length, `${label}: layer ${k + 1} length`);
    for (let i = 0; i < GRID.length; i++) {
      assert.ok(
        Math.abs(land[k]![i]! - expLand[k]![i]!) < 1e-12,
        `${label}: λ_${k + 1}(${GRID[i]}) got ${land[k]![i]} != ${expLand[k]![i]}`,
      );
      if (k > 0) assert.ok(land[k - 1]![i]! >= land[k]![i]! - 1e-12, `${label}: λ_${k} >= λ_${k + 1}`);
    }
  }

  // 2. Persistence image.
  const img = persistenceImage(flat, { resolution, sigma, bounds: IMAGE_BOUNDS });
  const expImg = expectedPersistenceImage(points, resolution, sigma, IMAGE_BOUNDS);
  assert.deepEqual(img.shape, [resolution, resolution], `${label}: image shape`);
  assert.deepEqual(img.bounds, IMAGE_BOUNDS, `${label}: image bounds`);
  assert.equal(img.values.length, resolution * resolution, `${label}: pixel count`);
  for (let i = 0; i < expImg.length; i++) {
    assert.ok(
      Math.abs(img.values[i]! - expImg[i]!) < 1e-12,
      `${label}: pixel ${i} got ${img.values[i]} != ${expImg[i]}`,
    );
  }

  // 3. Betti curve.
  const curves = bettiCurve({ pairs: [Float64Array.from(flat)], scale: "value", coeff: 2 }, GRID);
  const expBetti = expectedBettiCurve(points, GRID);
  assert.equal(curves.length, 1, `${label}: one Betti curve`);
  assert.deepEqual(Array.from(curves[0]!), expBetti, `${label}: Betti curve values`);

  return {
    landscapePeaks: land.map((l) => arrayMax(l)),
    imagePeak: arrayMax(img.values),
    imageValues: Array.from(img.values),
    bettiPeak: arrayMax(curves[0]!),
  };
}

test("default state: all three vectorizations match independent closed-form formulas and story holds", () => {
  const res = verifyState("default", INITIAL_POINTS, DEFAULT_SIGMA, DEFAULT_RESOLUTION);

  // Story: all three landscape layers are non-zero, β(t) reaches 4, and peaks match exact values.
  assert.equal(formatFixed(res.landscapePeaks[0]!), "1.700");
  assert.equal(formatFixed(res.landscapePeaks[1]!), "1.100");
  assert.equal(formatFixed(res.landscapePeaks[2]!), "0.600");
  assert.equal(formatFixed(res.imagePeak), "3.317");
  assert.equal(res.bettiPeak, 4);
});

test("sigma and resolution sliders: every position matches closed-form image and larger sigma merges blobs", () => {
  const peaksBySigma = new Map<number, number>();
  for (const sigma of [MIN_SIGMA, DEFAULT_SIGMA, 0.8, MAX_SIGMA]) {
    const r = verifyState(`sigma=${sigma}`, INITIAL_POINTS, sigma, DEFAULT_RESOLUTION);
    peaksBySigma.set(sigma, r.imagePeak);
  }

  // At resolution 16, P1=(0.3, pers=3.4) and P2=(0.9, pers=2.2) have midpoint (0.6, 2.8),
  // which lies in cell (r=11, c=2): x=0.625, y=2.875. At small sigma (0.10) this saddle is ~0;
  // at large sigma (0.80, 1.00) the Gaussians merge across the midpoint.
  const imgSharp = persistenceImage(flattenDiagram(INITIAL_POINTS), {
    resolution: DEFAULT_RESOLUTION,
    sigma: MIN_SIGMA,
    bounds: IMAGE_BOUNDS,
  });
  const imgWide = persistenceImage(flattenDiagram(INITIAL_POINTS), {
    resolution: DEFAULT_RESOLUTION,
    sigma: MAX_SIGMA,
    bounds: IMAGE_BOUNDS,
  });
  const saddleIdx = 11 * DEFAULT_RESOLUTION + 2;
  assert.ok(imgSharp.values[saddleIdx]! < 0.01, "at sigma=0.10 blobs P1 and P2 are separated");
  assert.ok(imgWide.values[saddleIdx]! > 4.0, "at sigma=1.00 blobs merge strongly across the midpoint");
  assert.ok(peaksBySigma.get(MAX_SIGMA)! > peaksBySigma.get(DEFAULT_SIGMA)!);
  assert.equal(formatFixed(peaksBySigma.get(MIN_SIGMA)!), "2.487");
  assert.equal(formatFixed(peaksBySigma.get(0.8)!), "4.135");

  // Resolution slider extremes and intermediate values.
  const peaksByRes = new Map<number, number>();
  for (const resolution of [MIN_RESOLUTION, 10, DEFAULT_RESOLUTION, MAX_RESOLUTION]) {
    const r = verifyState(`resolution=${resolution}`, INITIAL_POINTS, DEFAULT_SIGMA, resolution);
    peaksByRes.set(resolution, r.imagePeak);
  }
  assert.equal(formatFixed(peaksByRes.get(10)!), "3.265");
  assert.equal(formatFixed(peaksByRes.get(MAX_RESOLUTION)!), "3.363");
});

test("editing diagram points: slider extremes, diagonal collapse, and e2e cross-check states", () => {
  // Move P1 birth from 0.3 to 1.5 -> P1=(1.5, 3.7), persistence 2.2, max λ₁ drops from 1.700 to 1.100.
  const p1Birth = clonePoints(INITIAL_POINTS);
  p1Birth[0] = clampPoint(1.5, p1Birth[0]!.death);
  const rP1Birth = verifyState("P1 birth=1.5", p1Birth, DEFAULT_SIGMA, DEFAULT_RESOLUTION);
  assert.equal(formatFixed(rP1Birth.landscapePeaks[0]!), "1.100");
  assert.equal(formatFixed(rP1Birth.imagePeak), "2.982");
  assert.equal(rP1Birth.bettiPeak, 4);

  // Move P1 death from 3.7 to 2.0 -> P1=(0.3, 2.0) no longer overlaps P4=(2.2, 3.6), max β drops to 3.
  const p1Death = clonePoints(INITIAL_POINTS);
  p1Death[0] = clampPoint(p1Death[0]!.birth, 2.0);
  const rP1Death = verifyState("P1 death=2.0", p1Death, DEFAULT_SIGMA, DEFAULT_RESOLUTION);
  assert.equal(formatFixed(rP1Death.landscapePeaks[0]!), "1.100");
  assert.equal(rP1Death.bettiPeak, 3);

  // Move P4 onto the diagonal (birth = death = 3.6): zero persistence vanishes from all 3 vectorizations.
  const p4Diag = clonePoints(INITIAL_POINTS);
  p4Diag[3] = clampPoint(3.6, 3.6);
  const rP4Diag = verifyState("P4 on diagonal", p4Diag, DEFAULT_SIGMA, DEFAULT_RESOLUTION);
  assert.equal(rP4Diag.bettiPeak, 3);
  assert.equal(formatFixed(rP4Diag.landscapePeaks[0]!), "1.700");

  // Slider extremes: P1 stretched to full domain (0, 4) -> λ₁ peaks at 2.000.
  const p1Full = clonePoints(INITIAL_POINTS);
  p1Full[0] = clampPoint(DOMAIN_MIN, DOMAIN_MAX);
  const rP1Full = verifyState("P1=(0,4)", p1Full, DEFAULT_SIGMA, DEFAULT_RESOLUTION);
  assert.equal(formatFixed(rP1Full.landscapePeaks[0]!), "2.000");

  // All points collapsed onto the diagonal: all three vectorizations are identically zero.
  const allDiag = INITIAL_POINTS.map((p) => clampPoint(p.birth, p.birth));
  const rAllDiag = verifyState("all on diagonal", allDiag, DEFAULT_SIGMA, DEFAULT_RESOLUTION);
  assert.deepEqual(rAllDiag.landscapePeaks, [0, 0, 0]);
  assert.equal(rAllDiag.imagePeak, 0);
  assert.equal(rAllDiag.bettiPeak, 0);
});
