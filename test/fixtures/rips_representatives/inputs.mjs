// Inputs for the Rips representative oracle (record.mjs) and its test
// (test/rips_representatives.test.mjs).
//
// The oracle records, from a build whose representative methods still ran the
// vendored Ripser, the diagram of every case below and the result of checking
// every representative cycle that build returned (check.mjs). The test runs
// the same cases through the build under test.
//
// Deterministic on every platform: the generators of ../engine_routing
// (mulberry32 and correctly rounded arithmetic) and the committed point
// clouds in ../datasets. Changing a case changes its recorded diagram:
// re-record with record.mjs against the build the oracle describes.
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { uniform, cloud, distanceMatrix } from '../engine_routing/inputs.mjs';

export const GENERATOR_VERSION = 1;

/** Largest number of (k+1)-simplices for the linear-algebra checks of one bar. */
export const LA_LIMIT = 200000;

const here = dirname(fileURLToPath(import.meta.url));

/** A committed point cloud; `first` keeps the first points (as the old Ripser test did). */
export function dataset(name, first) {
  const raw = JSON.parse(readFileSync(join(here, '..', 'datasets', `${name}.json`), 'utf8'));
  const dim = raw.dimension ?? 2;
  let points = raw.points;
  if (first) points = points.slice(0, first * dim);
  return { points, dim };
}

function lattice(k, dim) {
  const out = [];
  const total = Math.pow(k, dim);
  for (let i = 0; i < total; i++) {
    let r = i;
    for (let d = 0; d < dim; d++) {
      out.push(r % k);
      r = Math.floor(r / k);
    }
  }
  return out;
}

/**
 * n points on the torus ((1 + 0.4 cos v) cos u, (1 + 0.4 cos v) sin u,
 * 0.4 sin v). The unit vectors (cos, sin) are rejection-sampled directions
 * (only +, *, / and sqrt, correctly rounded), not Math.cos/Math.sin.
 */
function torus(n, seed) {
  const u = uniform(seed);
  const direction = () => {
    for (;;) {
      const x = 2 * u() - 1;
      const y = 2 * u() - 1;
      const r2 = x * x + y * y;
      if (r2 <= 1 && r2 > 1e-6) {
        const r = Math.sqrt(r2);
        return [x / r, y / r];
      }
    }
  };
  const out = [];
  for (let i = 0; i < n; i++) {
    const [cu, su] = direction();
    const [cv, sv] = direction();
    const ring = 1 + 0.4 * cv;
    out.push(ring * cu, ring * su, 0.4 * sv);
  }
  return out;
}

/**
 * Every case: { id, input: { points, dim } | { matrix, n }, maxDim, threshold,
 * modulus }. Every bar gets the linear-algebra checks of Z3/Z4 unless its
 * value range holds more than LA_LIMIT (k+1)-simplices.
 */
export function cases() {
  const out = [];
  const add = (id, input, maxDim, threshold, modulus) =>
    out.push({ id, input, maxDim, threshold, modulus });

  // The fixtures of the former Ripser tests, same thresholds.
  const circle = dataset('noisy_circle_2d');
  add('noisy_circle_2d/inf', circle, 1, Infinity, 2);
  add('noisy_circle_2d/1.0', circle, 1, 1.0, 2);
  add('noisy_circle_2d/inf/p3', circle, 1, Infinity, 3);
  const ellipse = dataset('ellipse_2d');
  add('ellipse_2d/inf', ellipse, 1, Infinity, 2);
  add('ellipse_2d/2.0', ellipse, 1, 2.0, 2);
  const dogbone = dataset('dogbone_2d');
  add('dogbone_2d/inf', dogbone, 1, Infinity, 2);
  add('dogbone_2d/0.9', dogbone, 1, 0.9, 2);
  add('dogbone_2d/inf/p5', dogbone, 1, Infinity, 5);
  const sphere = dataset('sphere_3d');
  add('sphere_3d/0.7', sphere, 1, 0.7, 2);
  add('sphere_3d/maxdim2/inf', sphere, 2, Infinity, 2);
  const sphere50 = dataset('sphere_3d', 50);
  add('sphere_3d_first50/maxdim2/0.45', sphere50, 2, 0.45, 2);
  add('sphere_3d_first50/maxdim2/inf/p3', sphere50, 2, Infinity, 3);
  const rings = dataset('dense_ring_sparse_ring_3d');
  add('dense_ring_sparse_ring_3d/inf', rings, 1, Infinity, 2);
  add('dense_ring_sparse_ring_3d/maxdim2/0.6', rings, 2, 0.6, 2);

  // Small and degenerate inputs.
  const octagon = [];
  for (let i = 0; i < 8; i++) octagon.push(Math.cos((2 * Math.PI * i) / 8), Math.sin((2 * Math.PI * i) / 8));
  add('octagon/inf', { points: octagon, dim: 2 }, 1, Infinity, 2);
  add('octagon/inf/p3', { points: octagon, dim: 2 }, 1, Infinity, 3);
  add('one_point', { points: [0.5, -2], dim: 2 }, 1, Infinity, 2);
  add('two_points', { points: [0, 0, 3, 4], dim: 2 }, 1, Infinity, 2);
  add('two_points/below', { points: [0, 0, 3, 4], dim: 2 }, 1, 4.5, 2);
  add('three_collinear', { points: [0, 0, 1, 0, 2, 0], dim: 2 }, 2, Infinity, 2);
  add('all_duplicates', { points: [1, 1, 1, 1, 1, 1, 1, 1, 1, 1], dim: 2 }, 1, Infinity, 3);
  add('duplicates_and_square', { points: [0, 0, 0, 0, 1, 0, 1, 0, 0, 1, 1, 1], dim: 2 }, 1, Infinity, 2);
  add('maxdim0', { points: cloud(25, 2, 2501), dim: 2 }, 0, Infinity, 2);
  add('grid_4x4/inf', { points: lattice(4, 2), dim: 2 }, 1, Infinity, 2);
  add('grid_4x4/inf/p3', { points: lattice(4, 2), dim: 2 }, 1, Infinity, 3);
  add('grid_3x3x3/maxdim2/inf', { points: lattice(3, 3), dim: 3 }, 2, Infinity, 2);
  add('grid_3x3x3/maxdim2/1.5/p5', { points: lattice(3, 3), dim: 3 }, 2, 1.5, 5);

  // Seeded clouds: sizes, dimensions, fields, thresholds (one exactly an edge
  // length), ties.
  const fields = [2, 3, 5, 7, 251];
  for (let trial = 0; trial < 36; trial++) {
    const u = uniform(9000 + trial);
    const dim = 1 + (trial % 4);
    const n = 6 + Math.floor(u() * (trial % 3 === 2 ? 14 : 22));
    const maxDim = trial % 5 === 4 ? 3 : trial % 3 === 0 ? 2 : 1;
    const nCapped = maxDim === 3 ? Math.min(n, 13) : n;
    const quantized = trial % 4 === 1;
    const points = cloud(nCapped, dim, 9100 + trial).map((x) => (quantized ? Math.floor(x * 3) : x));
    const modulus = fields[trial % fields.length];
    let threshold = Infinity;
    if (trial % 3 === 1) threshold = quantized ? 1.5 : 0.6;
    if (trial % 6 === 2) {
      const m = distanceMatrix(points, dim);
      threshold = m[0 * nCapped + 1];
    }
    add(`cloud_${trial}/n${nCapped}/d${dim}/k${maxDim}/p${modulus}${quantized ? '/ties' : ''}`,
      { points, dim }, maxDim, threshold, modulus);
  }

  // Distance matrices: non-Euclidean, ties, zero and absent (+Infinity) entries.
  for (let trial = 0; trial < 14; trial++) {
    const u = uniform(7700 + trial);
    const n = 2 + Math.floor(u() * 14);
    const matrix = new Array(n * n).fill(0);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < i; j++) {
        const r = u();
        const x = r < 0.08 ? Infinity : r < 0.25 ? Math.floor(u() * 4) : 4 * u();
        matrix[i * n + j] = x;
        matrix[j * n + i] = x;
      }
    }
    const maxDim = trial % 4 === 3 ? 2 : 1;
    const modulus = fields[trial % fields.length];
    const threshold = trial % 3 === 0 ? 2.5 : Infinity;
    add(`matrix_${trial}/n${n}/k${maxDim}/p${modulus}`, { matrix, n }, maxDim, threshold, modulus);
  }
  // The lower triangle is what counts: an asymmetric matrix.
  {
    const n = 7;
    const u = uniform(7800);
    const matrix = new Array(n * n).fill(0).map((_x, i) => (i % (n + 1) === 0 ? 0 : 3 * u()));
    add('matrix_asymmetric/n7', { matrix, n }, 1, Infinity, 2);
  }
  // The Euclidean matrix of a cloud: same diagram and representatives as the cloud.
  add('noisy_circle_2d/matrix', { matrix: distanceMatrix(circle.points, 2), n: 60 }, 1, Infinity, 2);

  // Benchmark-sized.
  add('torus_200/inf', { points: torus(200, 4242), dim: 3 }, 1, Infinity, 2);
  return out;
}

/** Fields above the old Ripser limit (251): not in the oracle, checked against computeRipsPersistence. */
export function largeFieldCases() {
  const circle = dataset('noisy_circle_2d');
  const sphere50 = dataset('sphere_3d', 50);
  return [
    { id: 'noisy_circle_2d/inf/p257', input: circle, maxDim: 1, threshold: Infinity, modulus: 257 },
    { id: 'sphere_3d_first50/maxdim2/0.6/p46337', input: sphere50, maxDim: 2, threshold: 0.6, modulus: 46337 },
    { id: 'cloud/n18/d3/k2/p46337', input: { points: cloud(18, 3, 4633), dim: 3 }, maxDim: 2, threshold: Infinity, modulus: 46337 },
  ];
}
