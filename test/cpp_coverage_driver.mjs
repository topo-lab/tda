import { writeFile } from 'node:fs/promises';
import { resolve } from 'node:path';

import {
  GudhiPersistentCohomology,
  createInsertOp,
  createRemoveOp
} from '../dist/persistent_cohomology.js';

const outputPath = resolve(process.argv[2] ?? 'coverage/cpp/persistent_cohomology.profraw');
const gudhi = new GudhiPersistentCohomology();
await gudhi.initialize();

const alphaPoints = [
  { x: 0, y: 0, z: 0, weight: 0 },
  { x: 1, y: 0, z: 0, weight: 0 },
  { x: 0, y: 1, z: 0, weight: 0 },
  { x: 0, y: 0, z: 1, weight: 0 }
];
const alpha = gudhi.computeWeightedAlphaComplex(alphaPoints);

const square = [0, 0, 1, 0, 1, 1, 0, 1];
const squareDistances = [
  0, 1, Math.sqrt(2), 1,
  1, 0, 1, Math.sqrt(2),
  Math.sqrt(2), 1, 0, 1,
  1, Math.sqrt(2), 1, 0
];
for (const maxDimension of [0, 1, 3]) {
  gudhi.computeRipsComplex(square, 2, 1.5, maxDimension);
  gudhi.computeRipsComplexManual(square, 2, 1.5, maxDimension);
  gudhi.computeRipsComplexFromDistanceMatrix(squareDistances, 4, 1.5, maxDimension);
  gudhi.computeRipsComplexFromDistanceMatrixManual(squareDistances, 4, 1.5, maxDimension);
}

gudhi.computeCechComplex(square, 2, 1.0, 2);
const squareNormals = [0, 1, 1, 0, 0, -1, -1, 0];
gudhi.computeWingComplex(square, 0, Math.PI / 2, squareNormals, 2);
gudhi.computeWingComplex(square, 0.3, Math.PI / 4, 3, 2);
gudhi.computeWingGeometry(square, 0, Math.PI / 2, squareNormals);
gudhi.computeWingGeometry(square, 0.3, Math.PI / 4, 3);
gudhi.computeEuclideanWitnessComplex([0, 0, 3, 0, 0, 4], 2, 3, 9.0, 2);

const persistence = gudhi.computePersistence(alpha.simplices);
gudhi.computeBettiNumbers(alpha.simplices, 0.5);
gudhi.computeAlphaComplexPersistence(alphaPoints);
gudhi.computeRipsComplexPersistence(square, 2, 1.5, 2);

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

gudhi.computeBettiCurve(alpha.simplices, [-1, 0, 0.5, 2]);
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
const makeUnsignedVector = (values = []) => {
  const vector = new module.VectorUnsigned();
  for (const value of values) vector.push_back(value);
  return vector;
};
const vectorSimplices = gudhi.buildVectorSimplexData(alpha.simplices);
const vectorPairs = new module.VectorPersistencePair();
for (const pair of persistence.pairs) {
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
expectNativeError(() => module.computeRipsComplex(emptyDoubles, 0, 1, 2));
expectNativeError(() => module.computeRipsComplex(emptyDoubles, 2, 1, 2));
expectNativeError(() => module.computeRipsComplex(malformedPoints, 2, 1, 2));
expectNativeError(() => module.computeRipsComplexFromDistanceMatrix(emptyDoubles, 1, 1, 2));
expectNativeError(() => module.computeRipsComplexFromDistanceMatrix(emptyDoubles, 2, 1, 2));
expectNativeError(() => module.computeRipsComplexFromDistanceMatrix(validDistanceMatrix, 4, 1, -1));
expectNativeError(() => module.computeCechComplex(emptyDoubles, 0, 1, 2));
expectNativeError(() => module.computeCechComplex(emptyDoubles, 2, 1, 2));
expectNativeError(() => module.computeCechComplex(malformedPoints, 2, 1, 2));
const kVec = makeDoubleVector([3]);
expectNativeError(() => module.computeWingComplex(emptyDoubles, 0, Math.PI / 2, kVec, 2, Infinity));
expectNativeError(() => module.computeWingComplex(malformedPoints, 0, Math.PI / 2, kVec, 2, Infinity));
expectNativeError(() => module.computeWingComplex(onePoint, 0, Math.PI / 2, kVec, 2, Infinity));
expectNativeError(() => module.computeWingComplex(onePoint, 0, Math.PI / 2, kVec, -1, Infinity));
const nanPoints = makeDoubleVector([0, 0, Number.NaN, 0]);
const infPoints = makeDoubleVector([0, 0, Infinity, 0]);
expectNativeError(() => module.computeWingComplex(nanPoints, 0, Math.PI / 2, kVec, 2, Infinity));
expectNativeError(() => module.computeWingComplex(infPoints, 0, Math.PI / 2, kVec, 2, Infinity));
expectNativeError(() => module.computeWingGeometry(malformedPoints, 0, Math.PI / 2, kVec));
expectNativeError(() => module.computeWingGeometry(onePoint, 0, Math.PI / 2, kVec));
expectNativeError(() => module.computeWingGeometry(nanPoints, 0, Math.PI / 2, kVec));
expectNativeError(() => module.computeEuclideanWitnessComplex(emptyDoubles, 0, 1, 1, 2));
expectNativeError(() => module.computeEuclideanWitnessComplex(emptyDoubles, 2, 1, 1, 2));
expectNativeError(() => module.computeEuclideanWitnessComplex(malformedPoints, 2, 1, 1, 2));
expectNativeError(() => module.computeEuclideanWitnessComplex(onePoint, 2, 0, 1, 2));
expectNativeError(() => module.computeEuclideanWitnessComplex(onePoint, 2, 1, -1, 2));
expectNativeError(() => module.computeEuclideanWitnessComplex(onePoint, 2, 1, 1, -1));

const emptyDimensions = makeUnsignedVector();
const oneDimension = makeUnsignedVector([1]);
const zeroDimension = makeUnsignedVector([0]);
const squareDimensions = makeUnsignedVector([2, 2]);
const oneValue = makeDoubleVector([0]);
expectNativeError(() => module.computeCubicalComplex(emptyDimensions, oneValue));
expectNativeError(() => module.computeCubicalComplex(oneDimension, emptyDoubles));
expectNativeError(() => module.computeCubicalComplex(zeroDimension, oneValue));
expectNativeError(() => module.computeCubicalComplex(squareDimensions, oneValue));
expectNativeError(() => module.computeCubicalPersistence(emptyDimensions, oneValue, 2));
expectNativeError(() => module.computeCubicalPersistence(oneDimension, emptyDoubles, 2));
expectNativeError(() => module.computeCubicalPersistence(zeroDimension, oneValue, 2));
expectNativeError(() => module.computeCubicalPersistence(squareDimensions, oneValue, 2));

const emptySimplices = new module.VectorSimplexData();
expectNativeError(() => module.computePersistence(emptySimplices, 2));
const emptyBetti = module.computeBettiNumbers(emptySimplices, 0, 2);
const emptyPersistentBetti = module.computePersistentBettiNumbers(emptySimplices, 0, 1, 2);
const emptyPersistentPairs = module.getPersistentPairs(emptySimplices, 2);
emptyBetti.delete();
emptyPersistentBetti.delete();
emptyPersistentPairs.delete();

const evaluationPoints = makeDoubleVector([0, 0.5, 2]);
const emptyEvaluationPoints = makeDoubleVector();
module.computeBettiCurve(emptySimplices, evaluationPoints, 2);
const secondVectorSimplices = gudhi.buildVectorSimplexData(alpha.simplices);
module.computeBettiCurve(secondVectorSimplices, emptyEvaluationPoints, 2);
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
module.computeWassersteinDistance(greedyDiagram1, greedyDiagram2, 2);
module.computeWassersteinDistanceGreedy(greedyDiagram1, greedyDiagram2, 2);
expectNativeError(() => module.computeWassersteinDistance(greedyDiagram1, greedyDiagram2, 0));
expectNativeError(() => module.computeWassersteinDistanceGreedy(greedyDiagram1, greedyDiagram2, 0));

const emptyOperations = new module.VectorZigzagOperation();
const emptyZigzag = module.computeZigzagPersistence(emptyOperations);
const emptyFilteredZigzag = module.computeFilteredZigzagPersistence(emptyOperations);
emptyZigzag.delete();
emptyFilteredZigzag.delete();
const emptyBoundary = new module.VectorInt();
module.createInsertOperation(100, emptyBoundary, 0, 1);
module.createRemoveOperation(100, 2);
const truncatedFlat = makeDoubleVector([0, 1, 0]);
const missingBoundarySizeFlat = makeDoubleVector([0, 1, 0, 0]);
module.computeZigzagPersistenceFromFlat(emptyDoubles);
module.computeFilteredZigzagPersistenceFromFlat(emptyDoubles);
module.computeZigzagPersistenceFromFlat(truncatedFlat);
module.computeFilteredZigzagPersistenceFromFlat(missingBoundarySizeFlat);

for (const handle of [
  emptyDoubles,
  malformedAlpha,
  negativeAlphaWeight,
  malformedPoints,
  onePoint,
  validDistanceMatrix,
  emptyDimensions,
  oneDimension,
  zeroDimension,
  squareDimensions,
  oneValue,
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
