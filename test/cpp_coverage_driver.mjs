import { writeFile } from 'node:fs/promises';
import { resolve } from 'node:path';
import assert from 'node:assert/strict';

import {
  GudhiPersistentCohomology,
  createInsertOp,
  createRemoveOp,
  flatComplexStats,
  materialize
} from '../dist/persistent_cohomology.js';

const outputPath = resolve(process.argv[2] ?? 'coverage/cpp/persistent_cohomology.profraw');
const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

const simplexKey = (vertices) => [...vertices].sort((a, b) => a - b).join(',');
// Builders return typed arrays; the Čech and witness builders still return
// { simplices }.
const simplicesOf = (result) => result.simplices ?? materialize(result);
const simplexMap = (result) => new Map(
  simplicesOf(result).map((simplex) => [simplexKey(simplex.vertices), simplex.filtration])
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

const alphaPoints = [
  { x: 0, y: 0, z: 0, weight: 0 },
  { x: 1, y: 0, z: 0, weight: 0 },
  { x: 0, y: 1, z: 0, weight: 0 },
  { x: 0, y: 0, z: 1, weight: 0 }
];
const alpha = gudhi.computeWeightedAlphaComplex(alphaPoints);

// Intrinsic-dimension dispatch: exact 1D edge births and a planar alpha
// complex exercise different regular-triangulation paths than the tetrahedron.
const collinearAlpha = gudhi.computeWeightedAlphaComplex([
  { x: 0, y: 0, z: 0, weight: 0 },
  { x: 1, y: 0, z: 0, weight: 0 },
  { x: 3, y: 0, z: 0, weight: 0 },
  { x: 6, y: 0, z: 0, weight: 0 }
]);
assert.deepStrictEqual(
  simplicesOf(collinearAlpha)
    .filter((simplex) => simplex.vertices.length === 2)
    .map((simplex) => simplex.filtration),
  [0.25, 1, 2.25]
);
const planarAlpha = gudhi.computeWeightedAlphaComplex([
  { x: 0, y: 0, z: 0, weight: 0 },
  { x: 1, y: 0, z: 0, weight: 0 },
  { x: 1, y: 1, z: 0, weight: 0 },
  { x: 0, y: 1, z: 0, weight: 0 },
  { x: 0.2, y: 0.4, z: 0, weight: 0 }
]);
const planarStats = flatComplexStats(planarAlpha);
assert.strictEqual(planarStats.dimension, 2);
assert.strictEqual(
  planarStats.dimensionCounts[0] - planarStats.dimensionCounts[1] + planarStats.dimensionCounts[2],
  1,
  'the planar alpha complex must have disk Euler characteristic'
);

const square = [0, 0, 1, 0, 1, 1, 0, 1];
const squareDistances = [
  0, 1, Math.sqrt(2), 1,
  1, 0, 1, Math.sqrt(2),
  Math.sqrt(2), 1, 0, 1,
  1, Math.sqrt(2), 1, 0
];
for (const maxDimension of [0, 1, 3]) {
  gudhi.computeRipsComplex(square, 2, 1.5, maxDimension);
  gudhi.computeRipsComplexFromDistanceMatrix(squareDistances, 4, 1.5, maxDimension);
  gudhi.computeRipsPersistence(square, 2, maxDimension, 1.5);
  gudhi.computeRipsPersistenceFromDistanceMatrix(squareDistances, 4, maxDimension, 1.5);
}

gudhi.computeCechComplex(square, 2, 1.0, 2);
const tetrahedron = [
  0, 0, 0,
  1, 0, 0,
  0.5, Math.sqrt(3) / 2, 0,
  0.5, Math.sqrt(3) / 6, Math.sqrt(2 / 3)
];
const tetraCech = gudhi.computeCechComplex(tetrahedron, 3, 1.0, 3);
const tetraBirth = simplexMap(tetraCech).get('0,1,2,3');
assert.ok(Math.abs(tetraBirth - Math.sqrt(6) / 4) < 1e-12);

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
const generic3d = Array.from({ length: 36 }, () => random() * 2 - 1);
const genericWeighted = [];
for (let i = 0; i < generic3d.length; i += 3) {
  genericWeighted.push({
    x: generic3d[i], y: generic3d[i + 1], z: generic3d[i + 2], weight: 0
  });
}
const genericAlpha = gudhi.computeWeightedAlphaComplex(genericWeighted);
const kOne = gudhi.computeKFoldCoverComplex(generic3d, 1);
const alphaByKey = simplexMap(genericAlpha);
let comparableKOne = 0;
for (const simplex of simplicesOf(kOne)) {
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
const kTwo = gudhi.computeKFoldCoverComplex(generic3d, 2, undefined, 3);
assert.ok(kTwo.diagnostics.octahedra > 0);
assert.strictEqual(kTwo.diagnostics.intervalAnomalies, 0);

const ellipsoidPoints2d = [0, 0, 1, 0, 1, 1, 0, 1, 0.5, 0.2];
const isotropicRips = gudhi.computeEllipsoidRipsComplex(
  ellipsoidPoints2d, 2, 3, 1, 2, 2
);
const euclideanRips = gudhi.computeRipsComplex(ellipsoidPoints2d, 2, 2, 2);
assertComplexClose(isotropicRips, euclideanRips);
const isotropicCech = gudhi.computeEllipsoidCechComplex(
  ellipsoidPoints2d, 2, 3, 1, 2, 2
);
const euclideanCech = gudhi.computeCechComplex(ellipsoidPoints2d, 2, 1, 2);
assertComplexClose(isotropicCech, euclideanCech, 2);

const anisotropicRips = gudhi.computeEllipsoidRipsComplex(
  generic3d, 3, 4, 'pca', 2, 2
);
const anisotropicCech = gudhi.computeEllipsoidCechComplex(
  generic3d, 3, 4, 'pca', 2, 2
);
const anisotropicRipsByKey = simplexMap(anisotropicRips);
for (const simplex of simplicesOf(anisotropicCech)) {
  const key = simplexKey(simplex.vertices);
  assert.ok(anisotropicRipsByKey.has(key), `ellipsoid nerve escaped flag complex at ${key}`);
  assert.ok(simplex.filtration + 1e-11 >= anisotropicRipsByKey.get(key));
}
const ellipsoidGeometry = gudhi.computeEllipsoidGeometry(generic3d, 3, 4, 'pca');
assert.strictEqual(ellipsoidGeometry.length, generic3d.length / 3);
for (const geometry of ellipsoidGeometry) {
  for (const axis of geometry.frame) {
    assert.ok(Math.abs(axis.reduce((sum, value) => sum + value * value, 0) - 1) < 1e-10);
  }
}

// At alpha=1 the box filtration is exactly the l-infinity Rips filtration on
// the chosen step grid.  Check every simplex birth against that oracle.
const boxStep = 0.25;
const boxAlphaOne = gudhi.computeBoxFiltration(
  ellipsoidPoints2d, 2, boxStep, 1, undefined, 2, true
);
for (const simplex of simplicesOf(boxAlphaOne)) {
  let expectedBirth = 0;
  for (let i = 0; i < simplex.vertices.length; i++) {
    for (let j = i + 1; j < simplex.vertices.length; j++) {
      const a = simplex.vertices[i] * 2;
      const b = simplex.vertices[j] * 2;
      const distance = Math.max(
        Math.abs(ellipsoidPoints2d[a] - ellipsoidPoints2d[b]),
        Math.abs(ellipsoidPoints2d[a + 1] - ellipsoidPoints2d[b + 1])
      );
      expectedBirth = Math.max(
        expectedBirth,
        Math.ceil(distance / (2 * boxStep)) * boxStep
      );
    }
  }
  assert.strictEqual(simplex.filtration, expectedBirth);
}
assert.strictEqual(boxAlphaOne.boxes.length, boxAlphaOne.numSteps + 1);
const boxAlphaZero = gudhi.computeBoxFiltration(
  ellipsoidPoints2d, 2, boxStep, 0, undefined, 2
);
assert.ok(simplicesOf(boxAlphaZero).every((simplex) => simplex.vertices.length === 1));
const box3d = gudhi.computeBoxFiltration(generic3d.slice(0, 18), 3, 0.5, 0.5, 3, 2);
assert.ok(simplicesOf(box3d).every((simplex) =>
  Math.abs(simplex.filtration / 0.5 - Math.round(simplex.filtration / 0.5)) < 1e-12
));
const squareNormals = [0, 1, 1, 0, 0, -1, -1, 0];
gudhi.computeWingComplex(square, 0, Math.PI / 2, squareNormals, 2);
gudhi.computeWingComplex(square, 0.3, Math.PI / 4, 3, 2);
gudhi.computeWingGeometry(square, 0, Math.PI / 2, squareNormals);
gudhi.computeWingGeometry(square, 0.3, Math.PI / 4, 3);
gudhi.computeEuclideanWitnessComplex([0, 0, 3, 0, 0, 4], 2, 3, 9.0, 2);
// Witness rows on the kd-tree (2D, more than 64 landmarks) and grown on demand.
const witnessCloud = [];
for (let i = 0; i < 160; i++) witnessCloud.push((i * 37) % 101 / 101, (i * 53) % 97 / 97);
gudhi.computeEuclideanWitnessComplex(witnessCloud, 2, 80, 0.01, 3);
gudhi.computeVolumeOptimalCyclesMergeTree(gudhi.computeWeightedAlphaComplex(alphaPoints), 3);
gudhi.computeVolumeOptimalCycle(alpha, 3, 0, 1);

const persistence = gudhi.computePersistence(alpha);
gudhi.computeBettiNumbers(alpha, 0.5);
gudhi.computeWeightedAlphaPipeline(alphaPoints, undefined, 2, { withSimplices: true });
gudhi.computeRipsPipeline(square, 2, 1.5, 2, 2, { withSimplices: true });

const diagramA = [
  { dimension: 0, birth: 0.0, death: 1.0 },
  { dimension: 1, birth: 0.5, death: 2.0 },
  { dimension: 1, birth: 1.0, death: 1.5 },
  { dimension: 2, birth: 0.0, death: Infinity }
];
const diagramB = [
  { dimension: 0, birth: 0.0, death: 1.1 },
  { dimension: 1, birth: 0.6, death: 2.1 },
  { dimension: 1, birth: 0.9, death: 1.4 },
  { dimension: 2, birth: 0.0, death: Infinity }
];
gudhi.computeBottleneckDistance(diagramA, diagramB);
gudhi.computeBottleneckDistanceForDimension(diagramA, diagramB, 1);
gudhi.computeWassersteinDistance(diagramA, diagramB, 1);
gudhi.computeWassersteinDistance(diagramA, diagramB, 2);
gudhi.computeWassersteinDistance(diagramA, diagramB, Infinity);
gudhi.computeWassersteinDistanceForDimension(diagramA, diagramB, 1, 2);
gudhi.computeWassersteinDistanceGreedy(diagramA, diagramB, 1);
gudhi.computeWassersteinDistanceGreedy(diagramA, diagramB, Infinity);
gudhi.computeWassersteinDistanceForDimensionGreedy(diagramA, diagramB, 1, 2);

gudhi.computeBettiCurve(alpha, [-1, 0, 0.5, 2]);
gudhi.computePersistenceLandscape(diagramA, 1, [0, 0.5, 1, 1.5, 2]);
gudhi.computePersistenceLandscape([{ dimension: 0, birth: 0, death: Infinity }], 2, [0, 1]);
gudhi.computePersistenceImage(diagramA, 8, 'auto', 0.2, 1);
gudhi.computePersistenceImage(diagramA, [6, 4], {
  birthMin: -1,
  birthMax: 2,
  persMin: 0,
  persMax: 3
}, 0.3, 2);

const zigzagOperations = [
  createInsertOp(0, [], 0, 0.0),
  createInsertOp(1, [], 0, 0.1),
  createInsertOp(2, [0, 1], 1, 0.2),
  createRemoveOp(2, 0.3)
];
gudhi.computeZigzagPersistence(zigzagOperations);
gudhi.computeFilteredZigzagPersistence(zigzagOperations);

const image2D = [0, 1, 1, 0];
gudhi.computeCubicalComplex([2, 2], image2D);
gudhi.computeCubicalComplex2D(image2D, 2, 2);
gudhi.computeCubicalComplex3D([0, 1, 1, 0, 1, 0, 0, 1], 2, 2, 2);
gudhi.computeCubicalPersistence([2, 2], image2D);
gudhi.computeCubicalPersistence2D(image2D, 2, 2);
gudhi.computeCubicalPersistenceFromVertices2D([
  0, 0, 0,
  0, 5, 0,
  0, 0, 0,
], 3, 3);

const module = gudhi.module;
const makeDoubleVector = (values = []) => {
  const vector = new module.VectorDouble();
  for (const value of values) vector.push_back(value);
  return vector;
};
const vectorSimplices = gudhi.buildVectorSimplexData(materialize(alpha));
const vectorPairs = new module.VectorPersistencePair();
for (const pair of materialize(persistence)) {
  vectorPairs.push_back(pair);
}

const temporaryHandles = [
  module.filterByLifetime(vectorPairs, 0),
  module.getPersistencePairsByDimension(vectorPairs, -1),
  module.getPersistencePairsByDimension(vectorPairs, 0),
  module.getEssentialPairs(vectorPairs),
  module.computePersistentBettiNumbers(vectorSimplices, 0, 1, 2),
  module.getPersistentPairs(vectorSimplices, 2)
];
module.computePersistentBettiNumber(vectorSimplices, 0, 0, 1, 2);
module.computePersistentBettiNumber(vectorSimplices, -1, 0, 1, 2);
module.outputDiagram(vectorPairs);

for (const handle of temporaryHandles) {
  handle.delete();
}
vectorSimplices.delete();

const expectNativeError = (callback) => {
  try {
    callback();
  } catch {
    return;
  }
  throw new Error('Expected native validation error');
};

const emptyDoubles = makeDoubleVector();
const malformedAlpha = makeDoubleVector([0, 0, 0]);
const negativeAlphaWeight = makeDoubleVector([0, 0, 0, -1]);
expectNativeError(() => module.computeWeightedAlphaComplex3D(emptyDoubles));
expectNativeError(() => module.computeWeightedAlphaComplex3D(malformedAlpha));
expectNativeError(() => module.computeWeightedAlphaComplex3D(negativeAlphaWeight));

const malformedPoints = makeDoubleVector([0, 0, 1]);
const onePoint = makeDoubleVector([0, 0]);
const validDistanceMatrix = makeDoubleVector(squareDistances);
expectNativeError(() => module.ripsComplexFlat(new Float64Array(0), 0, 1, 2));
expectNativeError(() => module.ripsComplexFlat(new Float64Array(0), 2, 1, 2));
expectNativeError(() => module.ripsComplexFlat(Float64Array.of(0, 0, 1), 2, 1, 2));
expectNativeError(() => module.ripsComplexFromMatrixFlat(new Float64Array(0), 1, 1, 2));
expectNativeError(() => module.ripsComplexFromMatrixFlat(new Float64Array(0), 2, 1, 2));
expectNativeError(() => module.ripsComplexFromMatrixFlat(Float64Array.from(squareDistances), 4, 1, -1));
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
// cubicalPersistenceFlat: 2D/3D go to the Rust core, other ranks to GUDHI.
expectNativeError(() => module.cubicalPersistenceFlat([], [0], 2));
expectNativeError(() => module.cubicalPersistenceFlat([1], [], 2));
expectNativeError(() => module.cubicalPersistenceFlat([0], [0], 2));
expectNativeError(() => module.cubicalPersistenceFlat([2, 2], [0], 2));
expectNativeError(() => module.cubicalPersistenceFlat([2, 2, 2], [0], 2));
expectNativeError(() => module.cubicalVertexPersistenceFlat([0], 2, 2));

const emptySimplices = new module.VectorSimplexData();
const noVertices = new Int32Array(0);
expectNativeError(() => module.persistenceFlat(noVertices, Uint32Array.of(0), new Float64Array(0), 2));
expectNativeError(() => module.persistenceFlat(Int32Array.of(0), Uint32Array.of(0, 1), Float64Array.of(Number.NaN), 2));
expectNativeError(() => module.persistenceFlat(Int32Array.of(0, 1), Uint32Array.of(0, 2), Float64Array.of(0), 2));
module.bettiNumbersFlat(noVertices, Uint32Array.of(0), new Float64Array(0), 0, 2);
const emptyPersistentBetti = module.computePersistentBettiNumbers(emptySimplices, 0, 1, 2);
const emptyPersistentPairs = module.getPersistentPairs(emptySimplices, 2);
emptyPersistentBetti.delete();
emptyPersistentPairs.delete();

const evaluationPoints = makeDoubleVector([0, 0.5, 2]);
const emptyEvaluationPoints = makeDoubleVector();
expectNativeError(() => module.bettiCurveFlat(noVertices, Uint32Array.of(0), new Float64Array(0), Float64Array.of(0, 0.5, 2), 2));
const secondVectorSimplices = gudhi.buildVectorSimplexData(materialize(alpha));
module.bettiCurveFlat(alpha.vertices, alpha.offsets, alpha.filtrations, new Float64Array(0), 2);
const emptyLandscape = module.computePersistenceLandscape(vectorPairs, 1, emptyEvaluationPoints);
const invalidLevelLandscape = module.computePersistenceLandscape(vectorPairs, 0, evaluationPoints);
const outsideEvaluationPoint = makeDoubleVector([-10]);
const outsideLandscape = module.computePersistenceLandscape(vectorPairs, 1, outsideEvaluationPoint);
emptyLandscape.delete();
invalidLevelLandscape.delete();
outsideLandscape.delete();

const rawEmptyPairs = new module.VectorPersistencePair();
const nonPositivePair = new module.VectorPersistencePair();
nonPositivePair.push_back({ dimension: 0, birth: 1, death: 1 });
const singleFinitePair = new module.VectorPersistencePair();
singleFinitePair.push_back({ dimension: 0, birth: 0, death: 2 });
const midpoint = makeDoubleVector([1]);
const unavailableLandscapeLevel = module.computePersistenceLandscape(singleFinitePair, 2, midpoint);
unavailableLandscapeLevel.delete();
module.computePersistenceImage(rawEmptyPairs, 2, 2, 0, 1, 0, 1, 1, 1);
module.computePersistenceImage(vectorPairs, 0, 2, 0, 1, 0, 1, 1, 1);
module.computePersistenceImage(vectorPairs, 2, 2, 1, 0, 0, 1, 1, 1);
module.computePersistenceImage(nonPositivePair, 2, 2, 0, 1, 0, 1, 1, 1);

const greedyDiagram1 = new module.VectorPersistencePair();
const greedyDiagram2 = new module.VectorPersistencePair();
greedyDiagram1.push_back({ dimension: 0, birth: 0, death: 0.2 });
greedyDiagram2.push_back({ dimension: 0, birth: 10, death: 12 });
module.wassersteinDistanceFlat(Float64Array.of(0, 0.2), Float64Array.of(10, 12), 2);
module.computeWassersteinDistanceGreedy(greedyDiagram1, greedyDiagram2, 2);
module.computeWassersteinDistanceGreedy(greedyDiagram1, greedyDiagram2, Infinity);
expectNativeError(() => module.wassersteinDistanceFlat(Float64Array.of(0, 0.2), Float64Array.of(10, 12), 0));
expectNativeError(() => module.bottleneckDistanceFlat(Float64Array.of(1, 0), Float64Array.of(0, 1)));
expectNativeError(() => module.computeWassersteinDistanceGreedy(greedyDiagram1, greedyDiagram2, 0));

const emptyOperations = new module.VectorZigzagOperation();
const emptyZigzag = module.computeZigzagPersistence(emptyOperations);
const emptyFilteredZigzag = module.computeFilteredZigzagPersistence(emptyOperations);
emptyZigzag.delete();
emptyFilteredZigzag.delete();
const emptyBoundary = new module.VectorInt();
module.createInsertOperation(100, emptyBoundary, 0, 1);
module.createRemoveOperation(100, 2);
// The flat zigzag entry points take the records as an array or Float64Array
// and refuse a record cut short (2026-10-05).
module.computeZigzagPersistenceFromFlat([]);
module.computeFilteredZigzagPersistenceFromFlat(new Float64Array(0));
expectNativeError(() => module.computeZigzagPersistenceFromFlat([0, 1, 0]));
expectNativeError(() => module.computeFilteredZigzagPersistenceFromFlat(Float64Array.of(0, 1, 0, 0)));

for (const handle of [
  emptyDoubles,
  malformedAlpha,
  negativeAlphaWeight,
  malformedPoints,
  onePoint,
  validDistanceMatrix,
  emptySimplices,
  secondVectorSimplices,
  evaluationPoints,
  emptyEvaluationPoints,
  outsideEvaluationPoint,
  vectorPairs,
  rawEmptyPairs,
  nonPositivePair,
  singleFinitePair,
  midpoint,
  greedyDiagram1,
  greedyDiagram2,
  emptyOperations,
  emptyBoundary,
  truncatedFlat,
  missingBoundarySizeFlat
]) {
  handle.delete();
}

const profile = module.getCoverageProfile();
const profileBytes = new Uint8Array(profile.size());
for (let index = 0; index < profile.size(); index += 1) {
  profileBytes[index] = profile.get(index);
}
profile.delete();
await writeFile(outputPath, profileBytes);
gudhi.dispose();
