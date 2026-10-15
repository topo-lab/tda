// Drives the C++ of the module for LLVM source coverage (scripts/coverage_cpp.sh
// runs it against a BUILD_MODE=coverage build and passes the path of the raw
// profile to write). Through the public API first, with assertions where an
// independent oracle exists, then the raw module's error paths. Against a
// release build every check runs and the script stops at the end, where the
// coverage build alone has getCoverageProfile.
import { writeFile } from 'node:fs/promises';
import { resolve } from 'node:path';
import assert from 'node:assert/strict';

import * as tda from '@topolab/tda-wasm';
import { module as loadedModule } from '../dist/load.js';

const outputPath = resolve(process.argv[2] ?? 'coverage/cpp/tda.profraw');
await tda.load();

const cloud = (flat, d) => ({ coords: Float64Array.from(flat), d });
const simplexKey = (vertices) => [...vertices].sort((a, b) => a - b).join(',');
const simplexMap = (complex) => new Map(
  tda.materialize(complex).map((simplex) => [simplexKey(simplex.vertices), simplex.filtration])
);
const assertComplexClose = (actual, expected, scale = 1, tolerance = 1e-11) => {
  const actualByKey = simplexMap(actual);
  const expectedByKey = simplexMap(expected);
  assert.deepStrictEqual([...actualByKey.keys()].sort(), [...expectedByKey.keys()].sort());
  for (const [key, expectedFiltration] of expectedByKey) {
    const actualFiltration = actualByKey.get(key);
    assert.ok(
      Math.abs(actualFiltration - scale * expectedFiltration) <= tolerance,
      `filtration mismatch for simplex ${key}: ${actualFiltration} vs ${scale * expectedFiltration}`
    );
  }
};
/** Simplex counts per dimension, from the offsets. */
const dimensionCounts = (complex) => {
  const counts = [];
  for (let i = 0; i + 1 < complex.offsets.length; i++) {
    const d = complex.offsets[i + 1] - complex.offsets[i] - 1;
    while (counts.length <= d) counts.push(0);
    counts[d]++;
  }
  return counts;
};

const alphaPoints = tda.pointCloud([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]);
const alpha = tda.alphaComplex(alphaPoints);

// Intrinsic-dimension dispatch: exact 1D edge births and a planar alpha
// complex exercise different regular-triangulation paths than the tetrahedron.
const collinearAlpha = tda.alphaComplex(tda.pointCloud([[0, 0, 0], [1, 0, 0], [3, 0, 0], [6, 0, 0]]));
assert.deepStrictEqual(
  tda.materialize(collinearAlpha)
    .filter((simplex) => simplex.vertices.length === 2)
    .map((simplex) => simplex.filtration),
  [0.25, 1, 2.25]
);
const planarAlpha = tda.alphaComplex(tda.pointCloud([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0.2, 0.4, 0]]));
const planarCounts = dimensionCounts(planarAlpha);
assert.strictEqual(planarCounts.length - 1, 2);
assert.strictEqual(
  planarCounts[0] - planarCounts[1] + planarCounts[2],
  1,
  'the planar alpha complex must have disk Euler characteristic'
);
// Weights, a cutoff, and the fused call with its complex
const weightedAlpha = tda.alphaComplex(alphaPoints, { weights: [0.1, 0, 0.2, 0.05], maxSquaredRadius: 0.5 });
assert.deepStrictEqual(tda.alphaPersistence(alphaPoints, { weights: [0.1, 0, 0.2, 0.05], maxSquaredRadius: 0.5, complex: true }).complex, weightedAlpha);

const square = cloud([0, 0, 1, 0, 1, 1, 0, 1], 2);
const squareDistances = {
  distances: Float64Array.of(
    0, 1, Math.sqrt(2), 1,
    1, 0, 1, Math.sqrt(2),
    Math.sqrt(2), 1, 0, 1,
    1, Math.sqrt(2), 1, 0
  )
};
for (const maxDimension of [0, 1, 3]) {
  tda.ripsComplex(square, { maxEdgeLength: 1.5, maxSimplexDim: maxDimension });
  tda.ripsComplex(squareDistances, { maxEdgeLength: 1.5, maxSimplexDim: maxDimension });
  tda.ripsPersistence(square, { maxDim: maxDimension, maxEdgeLength: 1.5 });
  tda.ripsPersistence(squareDistances, { maxDim: maxDimension, maxEdgeLength: 1.5 });
}
// Representatives (cycles and cocycles) of both input forms, over Z/2 and Z/3
for (const representatives of [true, { kind: 'cocycles' }]) {
  for (const coeff of [2, 3]) {
    const withReps = tda.ripsPersistence(square, { maxDim: 1, coeff, representatives });
    assert.strictEqual(tda.materialize(withReps.representatives).length, withReps.representatives.pairIndex.length);
    tda.ripsPersistence(squareDistances, { maxDim: 1, coeff, representatives });
  }
}

tda.cechComplex(square, { maxRadius: 1.0, maxSimplexDim: 2 });
const tetrahedron = cloud([
  0, 0, 0,
  1, 0, 0,
  0.5, Math.sqrt(3) / 2, 0,
  0.5, Math.sqrt(3) / 6, Math.sqrt(2 / 3)
], 3);
const tetraCech = tda.cechComplex(tetrahedron, { maxRadius: 1.0, maxSimplexDim: 3 });
const tetraBirth = simplexMap(tetraCech).get('0,1,2,3');
assert.ok(Math.abs(tetraBirth - Math.sqrt(6) / 4) < 1e-12);
tda.cechPersistence(tetrahedron, { maxRadius: 1.0, maxSimplexDim: 3, complex: true });
tda.delaunayCechComplex(tetrahedron, { maxRadius: Infinity });

// Independent-builder checks for the high-cost geometry paths.  These are
// assertions, not coverage-only calls: k=1 is the alpha complex, isotropic
// ellipsoids are Euclidean Rips/Cech, and the ellipsoid nerve is a subcomplex
// of the corresponding flag complex.
let randomState = 12345n;
const random = () => {
  randomState = (
    randomState * 6364136223846793005n + 1442695040888963407n
  ) & ((1n << 64n) - 1n);
  return Number(randomState >> 11n) / Number(1n << 53n);
};
const generic3d = cloud(Array.from({ length: 36 }, () => random() * 2 - 1), 3);
const genericAlpha = tda.alphaComplex(generic3d);
const kOne = tda.kFoldCoverComplex(generic3d, { k: 1 });
const alphaByKey = simplexMap(genericAlpha);
let comparableKOne = 0;
for (const simplex of tda.materialize(kOne)) {
  const inputKey = simplexKey(
    simplex.vertices.map((vertex) => kOne.mosaicVertices[vertex][0])
  );
  assert.ok(alphaByKey.has(inputKey), `k=1 emitted non-alpha simplex ${inputKey}`);
  if (!Number.isFinite(simplex.filtration)) continue;
  const expected = alphaByKey.get(inputKey);
  const scale = Math.max(Math.abs(expected), Math.abs(simplex.filtration), 1e-12);
  assert.ok(Math.abs(expected - simplex.filtration) / scale < 1e-9);
  comparableKOne++;
}
assert.ok(comparableKOne > genericAlpha.filtrations.length * 0.9);
const kTwo = tda.kFoldCoverComplex(generic3d, { k: 2, maxSimplexDim: 3 });
assert.ok(kTwo.diagnostics.octahedra > 0);
assert.strictEqual(kTwo.diagnostics.intervalAnomalies, 0);
tda.kFoldCoverPersistence(generic3d, { k: 2, maxSquaredRadius: 1, complex: true });

const ellipsoidPoints2d = cloud([0, 0, 1, 0, 1, 1, 0, 1, 0.5, 0.2], 2);
const isotropicRips = tda.ellipsoidRipsComplex(ellipsoidPoints2d, { neighbors: 3, axes: 1, maxSimplexDim: 2, maxEdgeLength: 2 });
const euclideanRips = tda.ripsComplex(ellipsoidPoints2d, { maxEdgeLength: 2, maxSimplexDim: 2 });
assertComplexClose(isotropicRips, euclideanRips);
// The ellipsoidal Čech values are the radius: axes 1 is the Čech complex itself.
const isotropicCech = tda.ellipsoidCechComplex(ellipsoidPoints2d, { neighbors: 3, axes: 1, maxSimplexDim: 2, maxRadius: 1 });
const euclideanCech = tda.cechComplex(ellipsoidPoints2d, { maxRadius: 1, maxSimplexDim: 2 });
assertComplexClose(isotropicCech, euclideanCech);

const anisotropicRips = tda.ellipsoidRipsComplex(generic3d, { neighbors: 4, axes: 'pca', maxSimplexDim: 2, maxEdgeLength: 2 });
const anisotropicCech = tda.ellipsoidCechComplex(generic3d, { neighbors: 4, axes: 'pca', maxSimplexDim: 2, maxRadius: 1 });
const anisotropicRipsByKey = simplexMap(anisotropicRips);
for (const simplex of tda.materialize(anisotropicCech)) {
  const key = simplexKey(simplex.vertices);
  assert.ok(anisotropicRipsByKey.has(key), `ellipsoid nerve escaped flag complex at ${key}`);
  // radius against the Rips scale (twice a radius)
  assert.ok(2 * simplex.filtration + 1e-11 >= anisotropicRipsByKey.get(key));
}
tda.ellipsoidRipsPersistence(generic3d, { neighbors: 4, axes: 2, maxEdgeLength: 2, complex: true });
tda.ellipsoidCechPersistence(generic3d, { neighbors: 4, axes: 2, maxRadius: 1, complex: true });
const ellipsoidGeometry = tda.ellipsoids(generic3d, { neighbors: 4, axes: 'pca' });
assert.strictEqual(ellipsoidGeometry.length, generic3d.coords.length / 3);
for (const geometry of ellipsoidGeometry) {
  for (const axis of geometry.frame) {
    assert.ok(Math.abs(axis.reduce((sum, value) => sum + value * value, 0) - 1) < 1e-10);
  }
}

// At growth 1 the box filtration is exactly the l-infinity Rips filtration on
// the chosen step grid.  Check every simplex birth against that oracle.
const boxStep = 0.25;
const boxGrowthOne = tda.boxFiltration(ellipsoidPoints2d, { stepSize: boxStep, growth: 1, maxSimplexDim: 2, boxes: true });
const p2 = ellipsoidPoints2d.coords;
for (const simplex of tda.materialize(boxGrowthOne)) {
  let expectedBirth = 0;
  for (let i = 0; i < simplex.vertices.length; i++) {
    for (let j = i + 1; j < simplex.vertices.length; j++) {
      const a = simplex.vertices[i] * 2;
      const b = simplex.vertices[j] * 2;
      const distance = Math.max(
        Math.abs(p2[a] - p2[b]),
        Math.abs(p2[a + 1] - p2[b + 1])
      );
      expectedBirth = Math.max(
        expectedBirth,
        Math.ceil(distance / (2 * boxStep)) * boxStep
      );
    }
  }
  assert.strictEqual(simplex.filtration, expectedBirth);
}
assert.strictEqual(boxGrowthOne.boxes.length, boxGrowthOne.numSteps + 1);
const boxGrowthZero = tda.boxFiltration(ellipsoidPoints2d, { stepSize: boxStep, growth: 0, maxSimplexDim: 2 });
assert.ok(tda.materialize(boxGrowthZero).every((simplex) => simplex.vertices.length === 1));
const box3d = tda.boxFiltration(cloud(generic3d.coords.slice(0, 18), 3), { stepSize: 0.5, growth: 0.5, maxSteps: 3, maxSimplexDim: 2 });
assert.ok(tda.materialize(box3d).every((simplex) =>
  Math.abs(simplex.filtration / 0.5 - Math.round(simplex.filtration / 0.5)) < 1e-12
));
tda.boxFiltrationPersistence(ellipsoidPoints2d, { stepSize: boxStep, growth: 0.5, boxes: true, complex: true });
const squareNormals = [0, 1, 1, 0, 0, -1, -1, 0];
tda.wingComplex(square, { q: 0, theta: Math.PI / 2, normals: squareNormals, maxSimplexDim: 2 });
tda.wingComplex(square, { q: 0.3, theta: Math.PI / 4, normals: 3, maxSimplexDim: 2 });
tda.wingPersistence(square, { q: 0.3, theta: Math.PI / 4, normals: 3, maxSimplexDim: 2, complex: true });
tda.wings(square, { q: 0, theta: Math.PI / 2, normals: squareNormals });
tda.wings(square, { q: 0.3, theta: Math.PI / 4, normals: 3 });
tda.witnessComplex(cloud([0, 0, 3, 0, 0, 4], 2), { landmarks: 3, maxSquaredRelaxation: 9.0, maxSimplexDim: 2 });
// Witness rows on the kd-tree (2D, more than 64 landmarks) and grown on demand.
const witnessCloud = [];
for (let i = 0; i < 160; i++) witnessCloud.push((i * 37) % 101 / 101, (i * 53) % 97 / 97);
tda.witnessComplex(cloud(witnessCloud, 2), { landmarks: 80, maxSquaredRelaxation: 0.01, maxSimplexDim: 3 });
tda.coupledAlphaComplex(cloud([0, 0, 1, 0, 0, 1, 1, 1, 0.5, 0.4], 2), { colors: [0, 0, 1, 0, 1] });
tda.volumeOptimalCycles(tda.alphaComplex(alphaPoints), { dim: 2 });
tda.volumeOptimalCycles(alpha, { dim: 2, pair: [0, 1] });

const persistence = tda.persistence(alpha);
tda.bettiNumbers(persistence, 0.5);
tda.persistence(alpha, { coeff: 2147483647 });

// One homology dimension per distance call
const diagramA = { 0: [0.0, 1.0], 1: [0.5, 2.0, 1.0, 1.5], 2: [0.0, Infinity] };
const diagramB = { 0: [0.0, 1.1], 1: [0.6, 2.1, 0.9, 1.4], 2: [0.0, Infinity] };
for (const k of [0, 1, 2]) {
  tda.diagramBottleneck(diagramA[k], diagramB[k]);
  tda.diagramWasserstein(diagramA[k], diagramB[k], { order: 1 });
  tda.diagramWasserstein(diagramA[k], diagramB[k], { order: 2 });
  tda.diagramWasserstein(diagramA[k], diagramB[k], { order: 2, internalP: 2 });
}
assert.throws(() => tda.diagramWasserstein(diagramA[1], diagramB[1], { order: Infinity }), RangeError);

tda.bettiCurve(persistence, [-1, 0, 0.5, 2]);
const pairsA = [...diagramA[0], ...diagramA[1], ...diagramA[2]];
tda.persistenceLandscape(pairsA, { grid: [0, 0.5, 1, 1.5, 2] });
tda.persistenceLandscape([0, Infinity], { grid: [0, 1], layers: 2 });
tda.persistenceImage(pairsA, { resolution: 8, bounds: 'auto', sigma: 0.2, weightPower: 1 });
tda.persistenceImage(pairsA, {
  resolution: [4, 6],
  bounds: { birthMin: -1, birthMax: 2, persMin: 0, persMax: 3 },
  sigma: 0.3,
  weightPower: 2
});

const zigzagOperations = [
  tda.insertOp(0, [], 0, 0.0),
  tda.insertOp(1, [], 0, 0.1),
  tda.insertOp(2, [0, 1], 1, 0.2),
  tda.removeOp(2, 0.3)
];
tda.zigzagPersistence(zigzagOperations);
tda.zigzagPersistence(zigzagOperations.map(({ value, ...op }) => op));

const image2D = Float64Array.of(0, 1, 1, 0);
tda.cubicalComplex({ values: image2D, shape: [2, 2] });
tda.cubicalComplex({ values: Float64Array.of(0, 1, 1, 0, 1, 0, 0, 1), shape: [2, 2, 2] });
tda.cubicalPersistence({ values: image2D, shape: [2, 2] });
tda.cubicalPersistence({ values: Float64Array.of(0, 1, 1, 0, 1, 0, 0, 1), shape: [2, 2, 2] }, { coeff: 3 });
tda.cubicalPersistence({ values: Float64Array.of(3, 1, 2, 0, 5), shape: [5] });
tda.cubicalPersistence({
  values: Float64Array.of(
    0, 0, 0,
    0, 5, 0,
    0, 0, 0
  ),
  shape: [3, 3]
}, { construction: 'V' });

// ---- The raw module: entry points and error paths the API's checks never reach ----
const module = loadedModule();
const makeDoubleVector = (values = []) => {
  const vector = new module.VectorDouble();
  for (const value of values) vector.push_back(value);
  return vector;
};
/** `{ vertices, filtration }[]` as the embind VectorSimplexData getPersistentPairs takes (the caller deletes it). */
const makeSimplexVector = (simplices) => {
  const out = new module.VectorSimplexData();
  for (const simplex of simplices) {
    const data = new module.SimplexData();
    const vertices = new module.VectorInt();
    for (const v of simplex.vertices) vertices.push_back(v);
    data.vertices = vertices;
    vertices.delete();
    data.filtration = simplex.filtration;
    out.push_back(data);
    data.delete();
  }
  return out;
};

const vectorSimplices = makeSimplexVector(tda.materialize(alpha));
const persistentPairs = module.getPersistentPairs(vectorSimplices, 2);
assert.strictEqual(persistentPairs.size(), persistence.pairs.reduce((n, p) => n + p.length / 2, 0));
persistentPairs.delete();
module.getPersistentPairs(vectorSimplices, 3).delete();
vectorSimplices.delete();

/** A C++ exception from the module (not a JavaScript error), freed once seen. */
const expectNativeError = (callback) => {
  try {
    callback();
  } catch (error) {
    if (!(error instanceof WebAssembly.Exception)) throw new Error(`Expected a native validation error, got ${error}`);
    module.decrementExceptionRefcount(error);
    return;
  }
  throw new Error('Expected native validation error');
};

expectNativeError(() => module.weightedAlphaComplexFlat(new Float64Array(0), 0));
expectNativeError(() => module.weightedAlphaComplexFlat(Float64Array.of(0, 0, 0), 0));
expectNativeError(() => module.weightedAlphaComplexFlat(Float64Array.of(0, 0, 0, -1), 0));

const malformedPoints = makeDoubleVector([0, 0, 1]);
const onePoint = makeDoubleVector([0, 0]);
expectNativeError(() => module.ripsComplexFlat(new Float64Array(0), 0, 1, 2));
expectNativeError(() => module.ripsComplexFlat(new Float64Array(0), 2, 1, 2));
expectNativeError(() => module.ripsComplexFlat(Float64Array.of(0, 0, 1), 2, 1, 2));
expectNativeError(() => module.ripsComplexFromMatrixFlat(new Float64Array(0), 1, 1, 2));
expectNativeError(() => module.ripsComplexFromMatrixFlat(new Float64Array(0), 2, 1, 2));
expectNativeError(() => module.ripsComplexFromMatrixFlat(squareDistances.distances, 4, 1, -1));
expectNativeError(() => module.cechComplexFlat(new Float64Array(0), 0, 1, 2));
expectNativeError(() => module.cechComplexFlat(new Float64Array(0), 2, 1, 2));
expectNativeError(() => module.cechComplexFlat(Float64Array.of(0, 0, 1), 2, 1, 2));
const kVec = makeDoubleVector([3]);
const kFlat = Float64Array.of(3);
expectNativeError(() => module.wingComplexFlat(new Float64Array(0), 0, Math.PI / 2, kFlat, 2, Infinity));
expectNativeError(() => module.wingComplexFlat(Float64Array.of(0, 0, 1), 0, Math.PI / 2, kFlat, 2, Infinity));
expectNativeError(() => module.wingComplexFlat(Float64Array.of(0, 0), 0, Math.PI / 2, kFlat, 2, Infinity));
expectNativeError(() => module.wingComplexFlat(Float64Array.of(0, 0), 0, Math.PI / 2, kFlat, -1, Infinity));
const nanPoints = makeDoubleVector([0, 0, Number.NaN, 0]);
expectNativeError(() => module.wingComplexFlat(Float64Array.of(0, 0, Number.NaN, 0), 0, Math.PI / 2, kFlat, 2, Infinity));
expectNativeError(() => module.wingComplexFlat(Float64Array.of(0, 0, Infinity, 0), 0, Math.PI / 2, kFlat, 2, Infinity));
expectNativeError(() => module.computeWingGeometry(malformedPoints, 0, Math.PI / 2, kVec));
expectNativeError(() => module.computeWingGeometry(onePoint, 0, Math.PI / 2, kVec));
expectNativeError(() => module.computeWingGeometry(nanPoints, 0, Math.PI / 2, kVec));
expectNativeError(() => module.euclideanWitnessComplexFlat([], 0, 1, 1, 2));
expectNativeError(() => module.euclideanWitnessComplexFlat([], 2, 1, 1, 2));
expectNativeError(() => module.euclideanWitnessComplexFlat([0, 0, 1], 2, 1, 1, 2));
expectNativeError(() => module.euclideanWitnessComplexFlat([0, 0], 2, 0, 1, 2));
expectNativeError(() => module.euclideanWitnessComplexFlat([0, 0], 2, 1, -1, 2));
expectNativeError(() => module.euclideanWitnessComplexFlat([0, 0], 2, 1, 1, -1));
expectNativeError(() => module.volumeOptimalCyclesFlat([0, 1], [0, 1], [0, 0], 1));
expectNativeError(() => module.volumeOptimalCyclesFlat([0, 1], [0, 2, 1, 2], [0, 0, 0], 1));
expectNativeError(() => module.volumeOptimalCycleFlat([], [0], [], 1, 0, 1));

expectNativeError(() => module.cubicalComplexFlat([], Float64Array.of(0)));
expectNativeError(() => module.cubicalComplexFlat([1], new Float64Array(0)));
expectNativeError(() => module.cubicalComplexFlat([0], Float64Array.of(0)));
expectNativeError(() => module.cubicalComplexFlat([2, 2], Float64Array.of(0)));
// cubicalPersistenceFlat: 2D/3D go to the Rust core, other ranks to the reducer.
expectNativeError(() => module.cubicalPersistenceFlat([], [0], 2));
expectNativeError(() => module.cubicalPersistenceFlat([1], [], 2));
expectNativeError(() => module.cubicalPersistenceFlat([0], [0], 2));
expectNativeError(() => module.cubicalPersistenceFlat([2, 2], [0], 2));
expectNativeError(() => module.cubicalPersistenceFlat([2, 2, 2], [0], 2));
expectNativeError(() => module.cubicalVertexPersistenceFlat([0], 2, 2));

const noVertices = new Int32Array(0);
expectNativeError(() => module.persistenceFlat(Int32Array.of(0), Uint32Array.of(0, 1), Float64Array.of(Number.NaN), 2));
expectNativeError(() => module.persistenceFlat(Int32Array.of(0, 1), Uint32Array.of(0, 2), Float64Array.of(0), 2));
expectNativeError(() => module.persistenceFlat(Int32Array.of(0), Uint32Array.of(0, 1), Float64Array.of(0), 4));
const emptySimplices = new module.VectorSimplexData();
module.getPersistentPairs(emptySimplices, 2).delete();
try {
  module.persistenceFlat(noVertices, Uint32Array.of(0), new Float64Array(0), 2);
} catch (error) {
  // the API answers the empty complex itself; the engine may refuse it
  if (!(error instanceof WebAssembly.Exception)) throw error;
  module.decrementExceptionRefcount(error);
}

const tentPair = Float64Array.of(0, 2);
module.persistenceLandscapeFlat(Float64Array.of(0, 1, 0.5, 1.5), 1, 1, new Float64Array(0));
expectNativeError(() => module.persistenceLandscapeFlat(tentPair, 0, 1, Float64Array.of(0, 0.5, 2)));
expectNativeError(() => module.persistenceLandscapeFlat(tentPair, -1, 1, Float64Array.of(0)));
expectNativeError(() => module.persistenceLandscapeFlat(Float64Array.of(0, 1, 2), 1, 1, Float64Array.of(0)));
module.persistenceLandscapeFlat(tentPair, 1, 1, Float64Array.of(-10));
module.persistenceLandscapeFlat(tentPair, 2, 2, Float64Array.of(1));
module.persistenceImageFlat(new Float64Array(0), 2, 2, false, 0, 1, 0, 1, 1, 1);
module.persistenceImageFlat(tentPair, 2, 2, true, 0, 0, 0, 0, 1, 1);
expectNativeError(() => module.persistenceImageFlat(tentPair, 0, 2, false, 0, 1, 0, 1, 1, 1));
expectNativeError(() => module.persistenceImageFlat(tentPair, -1, 2, false, 0, 1, 0, 1, 1, 1));
expectNativeError(() => module.persistenceImageFlat(tentPair, 2, 2, false, 1, 0, 0, 1, 1, 1));
module.persistenceImageFlat(Float64Array.of(1, 1, 0, Infinity), 2, 2, false, 0, 1, 0, 1, 1, 1);
module.bettiCurveFlat(Float64Array.of(2, 4, 0, 0, 1, 0, Infinity), Float64Array.of(0.5, -1));
module.bettiNumbersFlat(Float64Array.of(2, 2, 2, 0, 1, 0, Infinity), 0.5);
expectNativeError(() => module.bettiCurveFlat(Float64Array.of(1, 2, 1, 0), Float64Array.of(0)));
expectNativeError(() => module.bettiNumbersFlat(Float64Array.of(1, 4, 0, 1), 0));

module.diagramWassersteinFlat(Float64Array.of(0, 0.2), Float64Array.of(10, 12), 2, Infinity);
module.diagramBottleneckFlat(Float64Array.of(0, 0.2, 0, Infinity), Float64Array.of(10, 12, 1, Infinity));
expectNativeError(() => module.diagramWassersteinFlat(Float64Array.of(0, 0.2), Float64Array.of(10, 12), 0, Infinity));
expectNativeError(() => module.diagramBottleneckFlat(Float64Array.of(1, 0), Float64Array.of(0, 1)));

// The flat zigzag entry point takes the records as an array or Float64Array
// and refuses a record cut short.
module.zigzagPersistenceFlat([], false);
module.zigzagPersistenceFlat(new Float64Array(0), true);
expectNativeError(() => module.zigzagPersistenceFlat([0, 1, 0], false));
expectNativeError(() => module.zigzagPersistenceFlat(Float64Array.of(0, 1, 0, 0), true));
assert.strictEqual(typeof module.version(), 'string');

for (const handle of [
  malformedPoints,
  onePoint,
  kVec,
  nanPoints,
  emptySimplices
]) {
  handle.delete();
}

if (typeof module.getCoverageProfile !== 'function') {
  console.error('every check passed; this module has no getCoverageProfile (build it with BUILD_MODE=coverage scripts/build_ph.sh), so no profile was written');
  process.exitCode = 1;
} else {
  const profile = module.getCoverageProfile();
  const profileBytes = new Uint8Array(profile.size());
  for (let index = 0; index < profile.size(); index += 1) {
    profileBytes[index] = profile.get(index);
  }
  profile.delete();
  await writeFile(outputPath, profileBytes);
}
tda.unload();
