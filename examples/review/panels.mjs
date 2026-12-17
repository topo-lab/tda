/**
 * Panel catalogue for the review page: which dataset meets which complex, with
 * which parameters, and the label for each construction.
 *
 * Every complex and its persistence are computed ONCE at load; slider moves
 * only re-filter the precomputed simplices (see main.mjs). maxSimplexDim is 2
 * for the 2D panels. The 3D panels compute tetrahedra as well (they are
 * cheap here — measured < 300 ms for the worst panel) because H2 classes can
 * only be destroyed on a tetrahedron insertion: capping 3D at dimension 2 would render
 * every H2 bar essential and make the H2 strip wrong. Tetrahedra are never
 * rendered.
 */

import { mosaicVertexPositions } from './lib/geometry.mjs';

/** Exact label chip wording, verified verbatim by the e2e suite. */
export const CHIP_TEXT = {
  rips: 'flag complex (Rips-type)',
  ellipsoid: 'flag complex (Rips-type)',
  wing: 'flag complex (Rips-type)',
  alpha: 'alpha complex (exact combinatorics)',
  kfold: 'exact (order-k Delaunay nerve)',
  cech: 'true nerve (Cech)',
  ellipsoidalCech: 'true nerve (ellipsoidal Čech)',
  box: 'nerve (= flag, by Helly for boxes); step-quantized',
};

const WING_Q = 1 / 3;
const WING_THETA = Math.PI / 2;
const WING_K = 8;
const ELL_K = 8;
const ELL_RATIO = 2;

// Rips-comparable filtration cutoffs per 2D dataset: just past the largest
// H1 death (measured), so every story finishes on-screen without paying for
// the complete complex.
const CUTOFF_2D = { noisy_circle_2d: 2.0, ellipse_2d: 2.0, dogbone_2d: 1.5 };
// Squared-radius bounds for k-fold (its own docs recommend bounding: cost
// grows quickly with k). Chosen per dataset so that NO persistence pair's
// death is lost (measured: sphere max pair death 0.905; rings max death
// < 0.55 at every k in 1..3) while the slider range stays on the part of the
// filtration where the topology actually changes.
const KFOLD_BOUND = { sphere_3d: 1.2, dense_ring_sparse_ring_3d: 0.6 };

const wingNote = 'The (q, θ)-wing at scale ε has a shared half-segment of length qε and wing edges of length ε at angle θ.';

/** A dataset's flat coordinates as the point cloud the builders take. */
function cloudOf(data) {
  return { coords: Float64Array.from(data.points), d: data.dimension };
}

function rips2d(dataset) {
  const cut = CUTOFF_2D[dataset];
  return {
    id: `${dataset}-rips`,
    dataset,
    complex: 'rips',
    title: 'Rips',
    params: `maxEdgeLength ${cut} | maxSimplexDim 2`,
    build: (tda, data) => ({
      result: tda.ripsComplex(cloudOf(data), { maxEdgeLength: cut, maxSimplexDim: 2 }),
      positions: data.points,
      dimension: 2,
    }),
  };
}

function ellipsoid2d(dataset, glyphsOn) {
  const cut = CUTOFF_2D[dataset];
  return {
    id: `${dataset}-ellipsoid`,
    dataset,
    complex: 'ellipsoid',
    title: 'Rips-type ellipsoid',
    params: `neighbors ${ELL_K} | axes ${ELL_RATIO} | maxFiltration ${cut} | maxSimplexDim 2`,
    glyphsOn,
    build: (tda, data) => ({
      result: tda.ripsTypeEllipsoidComplex(cloudOf(data), {
        neighbors: ELL_K,
        axes: ELL_RATIO,
        maxFiltration: cut,
        maxSimplexDim: 2,
      }),
      positions: data.points,
      dimension: 2,
      glyphs: tda.ellipsoids(cloudOf(data), { neighbors: ELL_K, axes: ELL_RATIO }),
    }),
  };
}

// Čech uses radii. Rips-type ellipsoid values are twice the birth
// radius ('twiceRadius'). Ordinary Rips uses 'edgeLength'. Halving
// the cutoff keeps the same geometric scale on screen.
function cech2d(dataset) {
  const cut = CUTOFF_2D[dataset];
  return {
    id: `${dataset}-cech`,
    dataset,
    complex: 'cech',
    title: 'Cech',
    params: `maxRadius ${cut / 2} | maxSimplexDim 2 | filtration = radius`,
    build: (tda, data) => ({
      result: tda.cechComplex(cloudOf(data), { maxRadius: cut / 2, maxSimplexDim: 2 }),
      positions: data.points,
      dimension: 2,
    }),
  };
}

function ellipsoidalCech2d(dataset, glyphsOn) {
  const cut = CUTOFF_2D[dataset];
  return {
    id: `${dataset}-ellipsoid-cech`,
    dataset,
    complex: 'ellipsoidalCech',
    title: 'Ellipsoidal Čech',
    params: `neighbors ${ELL_K} | axes ${ELL_RATIO} | maxRadius ${cut / 2} | maxSimplexDim 2 | filtration = radius`,
    glyphsOn,
    build: (tda, data) => ({
      result: tda.ellipsoidalCechComplex(cloudOf(data), {
        neighbors: ELL_K,
        axes: ELL_RATIO,
        maxRadius: cut / 2,
        maxSimplexDim: 2,
      }),
      positions: data.points,
      dimension: 2,
      glyphs: tda.ellipsoids(cloudOf(data), { neighbors: ELL_K, axes: ELL_RATIO }),
    }),
  };
}

// Step size chosen per dataset so the real features span several steps: the
// filtration is quantized to multiples of stepSize, so too coarse a step erases
// short bars entirely (measured on dogbone: the neck loop vanishes at a step of
// 0.3).
const BOX_STEP = { noisy_circle_2d: 0.1, ellipse_2d: 0.1, dogbone_2d: 0.1 };
const BOX_WEIGHT = 0.5;

function box2d(dataset) {
  const stepSize = BOX_STEP[dataset];
  return {
    id: `${dataset}-box`,
    dataset,
    complex: 'box',
    title: 'Box filtration',
    params: `stepSize ${stepSize} | weight ${BOX_WEIGHT} | maxSimplexDim 2 | filtration = step x stepSize`,
    note: 'bar endpoints are grid values: diagrams at different stepSize are not comparable',
    build: (tda, data) => ({
      result: tda.boxFiltration(cloudOf(data), {
        stepSize,
        weight: BOX_WEIGHT,
        maxSimplexDim: 2,
        boxes: true,
      }),
      positions: data.points,
      dimension: 2,
    }),
  };
}

function wing2d(dataset) {
  const cut = CUTOFF_2D[dataset];
  return {
    id: `${dataset}-wing`,
    dataset,
    complex: 'wing',
    title: '(q, θ)-wing complex',
    params: `q 1/3 | theta pi/2 | normals from ${WING_K} neighbours | maxEpsilon ${cut} | maxSimplexDim 2`,
    note: wingNote,
    build: (tda, data) => {
      const points = cloudOf(data);
      const geometry = tda.wings(points, { q: WING_Q, theta: WING_THETA, normals: WING_K });
      return {
        result: tda.wingComplex(points, {
          q: WING_Q,
          theta: WING_THETA,
          normals: WING_K,
          maxEpsilon: cut,
          maxSimplexDim: 2,
        }),
        positions: data.points,
        dimension: 2,
        wings: geometry,
        normals: geometry.flatMap((w) => w.normal),
      };
    },
  };
}

function kfold3d(dataset, k) {
  const bound = KFOLD_BOUND[dataset];
  return {
    id: `${dataset}-kfold${k}`,
    dataset,
    complex: 'kfold',
    title: `order-k Delaunay mosaic, k=${k}`,
    params: `k ${k} | maxSquaredRadius ${bound} | maxSimplexDim 3 | filtration = squared radius`,
    note: 'mosaic vertex i is a k-subset of input points, drawn at the barycenter of its subset',
    build: (tda, data) => {
      const result = tda.orderKDelaunayMosaic(cloudOf(data), { k, maxSquaredRadius: bound, maxSimplexDim: 3 });
      return {
        result,
        positions: mosaicVertexPositions(result.mosaicVertices, data.points, 3),
        dimension: 3,
      };
    },
  };
}

/** Panels in page order, grouped by dataset. */
export const PANELS = [
  rips2d('noisy_circle_2d'),
  cech2d('noisy_circle_2d'),
  ellipsoid2d('noisy_circle_2d', false),
  ellipsoidalCech2d('noisy_circle_2d', false),
  box2d('noisy_circle_2d'),
  wing2d('noisy_circle_2d'),

  rips2d('ellipse_2d'),
  ellipsoid2d('ellipse_2d', true), // ellipse glyph overlay on by default here
  ellipsoidalCech2d('ellipse_2d', true),
  wing2d('ellipse_2d'),

  rips2d('dogbone_2d'),
  ellipsoid2d('dogbone_2d', false),
  wing2d('dogbone_2d'),

  {
    id: 'sphere_3d-alpha',
    dataset: 'sphere_3d',
    complex: 'alpha',
    title: 'Alpha (weighted, w=0)',
    params: 'weights 0 | filtration = squared radius',
    build: (tda, data) => ({
      result: tda.alphaComplex(cloudOf(data), { weights: new Float64Array(data.points.length / 3) }),
      positions: data.points,
      dimension: 3,
    }),
  },
  {
    id: 'sphere_3d-ellipsoid',
    dataset: 'sphere_3d',
    complex: 'ellipsoid',
    title: 'Rips-type ellipsoid (dim 3)',
    params: `neighbors ${ELL_K} | axes ${ELL_RATIO} | maxFiltration 0.8 | maxSimplexDim 3`,
    glyphsOn: false,
    build: (tda, data) => ({
      result: tda.ripsTypeEllipsoidComplex(cloudOf(data), {
        neighbors: ELL_K,
        axes: ELL_RATIO,
        maxFiltration: 0.8,
        maxSimplexDim: 3,
      }),
      positions: data.points,
      dimension: 3,
      glyphs: tda.ellipsoids(cloudOf(data), { neighbors: ELL_K, axes: ELL_RATIO }),
    }),
  },
  kfold3d('sphere_3d', 1),

  kfold3d('dense_ring_sparse_ring_3d', 1),
  kfold3d('dense_ring_sparse_ring_3d', 2),
  kfold3d('dense_ring_sparse_ring_3d', 3),
];

export const DATASET_ORDER = [
  'noisy_circle_2d',
  'ellipse_2d',
  'dogbone_2d',
  'sphere_3d',
  'dense_ring_sparse_ring_3d',
];
