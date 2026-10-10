/**
 * Differential check of the representative path (ripsPersistence with
 * `representatives`, the Rust core on the uncollapsed filtration) against
 * the Rips complex + persistence (ripsComplex: the Rust core's flag builder,
 * whose simplices and value bits test/flat_api.test.mjs pins to GUDHI's
 * Rips_complex), on the committed fixtures rather than on a four-point
 * square. Until 2026-10-05 this file checked the vendored Ripser that served
 * representatives; the cases and conventions are the same. (ripsPersistence
 * without representatives, the Rust core's default path, is checked against
 * GUDHI in test/rust_core.test.mjs and test/engine_routing.test.mjs; the
 * representatives themselves in test/rips_representatives.test.mjs.)
 *
 * The conventions compared here are each a place the two paths could
 * silently disagree:
 *   - a finite `maxEdgeLength` is a DIAMETER cutoff on both sides;
 *   - `maxDim = k` reduces against (k+1)-cofacets, so the complex needs
 *     maxSimplexDim >= k + 1 to show the same H_k deaths;
 *   - both compute filtration values in double, so the values must be
 *     equal, not merely close;
 *   - only dimensions 0..maxDim are compared: at the (k+1)-cap GUDHI also
 *     reports H_(k+1) classes that cannot die for want of (k+2)-simplices,
 *     which are artifacts of the cap and not features;
 *   - a class that has not died by the threshold is essential on both sides.
 */
import { describe, test } from 'node:test';
import assert from 'node:assert';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const __dirname = dirname(fileURLToPath(import.meta.url));
const DIR = join(__dirname, 'fixtures', 'datasets');

const CASES = [
  { file: 'noisy_circle_2d.json', dim: 2, maxDim: 1, thresholds: [0.6, 1.0, 1.6] },
  { file: 'ellipse_2d.json', dim: 2, maxDim: 1, thresholds: [1.0, 2.0] },
  { file: 'dogbone_2d.json', dim: 2, maxDim: 1, thresholds: [0.5, 0.9] },
  // The fixture is a unit sphere, so its Rips diameter saturates near 2; a
  // large threshold at maxDim 2 is C(150,4) simplices on the GUDHI side.
  { file: 'sphere_3d.json', dim: 3, maxDim: 1, thresholds: [0.4, 0.7] },
  { file: 'sphere_3d.json', dim: 3, maxDim: 2, thresholds: [0.45], subsample: 50 },
];

const load = (file, subsample) => {
  const raw = JSON.parse(readFileSync(`${DIR}/${file}`, 'utf8'));
  const dim = raw.dimension ?? 2;
  let pts = raw.points ?? raw.coords;
  if (subsample) {
    const n = pts.length / dim;
    const step = n / subsample;
    const out = [];
    for (let i = 0; i < subsample; i++) {
      const j = Math.floor(i * step);
      for (let k = 0; k < dim; k++) out.push(pts[j * dim + k]);
    }
    pts = out;
  }
  return { pts, dim };
};

/** A diagram as `{ dimension, birth, death }` objects, dimension after dimension. */
const pairObjects = (D) =>
  D.pairs.flatMap((p, dimension) => {
    const out = [];
    for (let i = 0; i < p.length; i += 2) out.push({ dimension, birth: p[i], death: p[i + 1] });
    return out;
  });

const cloud = (pts, dim) => ({ coords: Float64Array.from(pts), d: dim });

const norm = (D, threshold, maxDim) =>
  pairObjects(D)
    .map((p) => ({
      d: p.dimension,
      b: p.birth,
      // Both paths must agree on what "does not die" means below the cutoff.
      x: p.death === null || !Number.isFinite(p.death) || p.death > threshold ? Infinity : p.death,
    }))
    // The Rust core computes dimensions 0..maxDim. GUDHI, given the (maxDim + 1)-cap
    // the docs require to see H_maxDim deaths, additionally reports H_(maxDim+1)
    // classes that can never die for want of (maxDim + 2)-simplices: artifacts
    // of the cap, not features. Compare the dimensions both paths claim.
    .filter((p) => p.d <= maxDim && p.x > p.b)
    .sort((a, b) => a.d - b.d || a.b - b.b || a.x - b.x);

const close = (a, b) => a === b;

const same = (a, b) =>
  a.length === b.length &&
  a.every((p, i) =>
    p.d === b[i].d &&
    close(p.b, b[i].b) &&
    ((p.x === Infinity && b[i].x === Infinity) || close(p.x, b[i].x))
  );

describe('The representative path agrees with the GUDHI Rips path on the fixtures', () => {
  for (const c of CASES) {
    for (const threshold of c.thresholds) {
      test(`${c.file} maxDim=${c.maxDim} threshold=${threshold}${c.subsample ? ` (${c.subsample} points)` : ''}`, () => {
        const { pts, dim } = load(c.file, c.subsample);
        const complex = tda.ripsComplex(cloud(pts, dim), { maxEdgeLength: threshold, maxSimplexDim: c.maxDim + 1 });
        const gudhi = norm(tda.persistence(complex, { coeff: 2 }), threshold, c.maxDim);
        const reps = norm(
          tda.ripsPersistence(cloud(pts, dim), {
            maxDim: c.maxDim, maxEdgeLength: threshold, coeff: 2, representatives: { dims: [] }
          }),
          threshold,
          c.maxDim
        );
        assert.strictEqual(reps.length, gudhi.length,
          `bar count: GUDHI ${gudhi.length}, representative path ${reps.length}`);
        assert.ok(gudhi.length > 0, 'the case should produce bars at all');
        assert.ok(same(gudhi, reps), 'diagrams differ');
      });
    }
  }

  test('the distance-matrix entry point agrees with the point-cloud one', () => {
    const { pts, dim } = load('noisy_circle_2d.json');
    const n = pts.length / dim;
    const D = new Float64Array(n * n);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        let s = 0;
        for (let k = 0; k < dim; k++) {
          const d = pts[i * dim + k] - pts[j * dim + k];
          s += d * d;
        }
        D[i * n + j] = Math.sqrt(s);
      }
    }
    const opts = { maxDim: 1, maxEdgeLength: 1.2, coeff: 2, representatives: { dims: [] } };
    const fromPoints = norm(tda.ripsPersistence(cloud(pts, dim), opts), 1.2, 1);
    const fromMatrix = norm(tda.ripsPersistence({ distances: D }, opts), 1.2, 1);
    assert.ok(fromPoints.length > 0);
    assert.ok(same(fromPoints, fromMatrix));
  });
});
