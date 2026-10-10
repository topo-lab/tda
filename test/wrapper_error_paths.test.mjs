import { test } from 'node:test';
import assert from 'node:assert';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';
import { createInsertOp } from '../dist/types.js';

const point = { x: 0, y: 0, z: 0, weight: 0 };
const simplex = { vertices: [0], filtration: 0 };
// The functions that take a complex take it as typed arrays.
const complex = { vertices: Int32Array.of(0), offsets: Uint32Array.of(0, 1), filtrations: Float64Array.of(0) };
const pair = { dimension: 0, birth: 0, death: 1 };

test('all direct WASM-backed methods reject use before initialization', () => {
  const gudhi = new GudhiPersistentCohomology();
  const calls = [
    () => gudhi.computeWeightedAlphaComplex([point]),
    () => gudhi.computeRipsComplex([0, 0, 1, 0], 2, 1),
    () => gudhi.computeRipsComplexFromDistanceMatrix([0, 1, 1, 0], 2, 1),
    () => gudhi.computeRipsPersistence([0, 0, 1, 0], 2, 1),
    () => gudhi.computeRipsPersistenceFromDistanceMatrix([0, 1, 1, 0], 2, 1),
    () => gudhi.computeCechComplex([0, 0, 1, 0], 2, 1),
    () => gudhi.computeKFoldCoverComplex([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1], 1),
    () => gudhi.computeEllipsoidRipsComplex([0, 0, 1, 0], 2, 2, 1),
    () => gudhi.computeEllipsoidCechComplex([0, 0, 1, 0], 2, 2, 1),
    () => gudhi.computeEllipsoidGeometry([0, 0, 1, 0], 2, 2, 1),
    () => gudhi.computeWingComplex([0, 0, 1, 0], 0, Math.PI / 2, 3),
    () => gudhi.computeWingGeometry([0, 0, 1, 0], 0, Math.PI / 2, 3),
    () => gudhi.computeBoxFiltration([0, 0, 1, 0], 2, 0.5, 0.5),
    () => gudhi.computeEuclideanWitnessComplex([0, 0], 2, 1, 0),
    () => gudhi.computeVolumeOptimalCycle(complex, 1, 0, 1),
    () => gudhi.computeVolumeOptimalCyclesMergeTree(complex, 1),
    () => gudhi.computePersistence(complex),
    () => gudhi.computeBettiNumbers(complex, 0),
    () => gudhi.computeBottleneckDistance([], []),
    () => gudhi.computeBottleneckDistanceForDimension([], [], 0),
    () => gudhi.computeWassersteinDistance([], []),
    () => gudhi.computeWassersteinDistanceForDimension([], [], 0),
    () => gudhi.computeWassersteinDistanceGreedy([], []),
    () => gudhi.computeWassersteinDistanceForDimensionGreedy([], [], 0),
    () => gudhi.computeBettiCurve(complex, [0]),
    () => gudhi.computePersistenceLandscape([pair], 1, [0]),
    () => gudhi.computePersistenceImage([pair], 1, 'auto'),
    () => gudhi.computeZigzagPersistence([createInsertOp(0, [], 0)]),
    () => gudhi.computeFilteredZigzagPersistence([createInsertOp(0, [], 0)]),
    () => gudhi.computeCubicalComplex([1, 1], [0]),
    () => gudhi.computeCubicalComplex2D([0], 1, 1),
    () => gudhi.computeCubicalComplex3D([0], 1, 1, 1),
    () => gudhi.computeCubicalPersistence([1, 1], [0]),
    () => gudhi.computeCubicalPersistence2D([0], 1, 1),
    () => gudhi.computeCubicalPersistenceFromVertices2D([0], 1, 1),
  ];

  for (const call of calls) {
    assert.throws(call, /Module not initialized/);
  }
});

class FakeVector {
  static instances = [];

  constructor() {
    this.values = [];
    this.deleted = false;
    FakeVector.instances.push(this);
  }

  push_back(value) {
    this.values.push(value);
  }

  size() {
    return this.values.length;
  }

  get(index) {
    return this.values[index];
  }

  delete() {
    this.deleted = true;
  }
}

class FakeSimplexData {
  constructor() {
    this.vertices = null;
    this.filtration = 0;
    this.deleted = false;
  }

  delete() {
    this.deleted = true;
  }
}

function throwingModule() {
  const fail = () => {
    throw new Error('backend failed');
  };

  return {
    VectorDouble: FakeVector,
    VectorInt: FakeVector,
    VectorUnsigned: FakeVector,
    VectorSimplexData: FakeVector,
    VectorPersistencePair: FakeVector,
    SimplexData: FakeSimplexData,
    weightedAlphaComplexFlat: fail,
    ripsComplexFlat: fail,
    ripsComplexFromMatrixFlat: fail,
    ripsPersistenceFlat: fail,
    ripsPersistenceFromDistanceMatrixFlat: fail,
    cechComplexFlat: fail,
    kFoldCoverComplexFlat: fail,
    ellipsoidRipsComplexFlat: fail,
    ellipsoidCechComplexFlat: fail,
    computeEllipsoidGeometry: fail,
    wingComplexFlat: fail,
    computeWingGeometry: fail,
    boxFiltrationFlat: fail,
    euclideanWitnessComplexFlat: fail,
    volumeOptimalCycleFlat: fail,
    volumeOptimalCyclesFlat: fail,
    persistenceFlat: fail,
    bettiNumbersFlat: fail,
    bettiCurveFlat: fail,
    bottleneckDistanceFlat: fail,
    wassersteinDistanceFlat: fail,
    computeWassersteinDistanceGreedy: fail,
    computeWassersteinDistanceForDimensionGreedy: fail,
    computePersistenceLandscape: fail,
    persistenceLandscapeFlat: fail,
    computePersistenceImage: fail,
    computeZigzagPersistenceFromFlat: fail,
    computeFilteredZigzagPersistenceFromFlat: fail,
    cubicalComplexFlat: fail,
    cubicalPersistenceFlat: fail,
    cubicalVertexPersistenceFlat: fail,
  };
}

test('wrapper catch paths add context and release temporary vectors', () => {
  const gudhi = new GudhiPersistentCohomology();
  gudhi.module = throwingModule();
  gudhi.initialized = true;
  FakeVector.instances = [];

  const cases = [
    [() => gudhi.computeWeightedAlphaComplex([point]), /Alpha complex computation failed: backend failed/],
    [() => gudhi.computeRipsComplex([0, 0, 1, 0], 2, 1), /Rips complex computation failed: backend failed/],
    [() => gudhi.computeRipsComplexFromDistanceMatrix([0, 1, 1, 0], 2, 1), /Rips complex from distance matrix computation failed: backend failed/],
    [() => gudhi.computeRipsPersistence([0, 0, 1, 0], 2, 1), /Rips persistence failed: backend failed/],
    [() => gudhi.computeRipsPersistenceFromDistanceMatrix([0, 1, 1, 0], 2, 1), /Rips persistence from distance matrix failed: backend failed/],
    [() => gudhi.computeCechComplex([0, 0, 1, 0], 2, 1), /Čech complex computation failed: backend failed/],
    [() => gudhi.computeKFoldCoverComplex([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1], 1), /k-fold cover complex computation failed: backend failed/],
    [() => gudhi.computeEllipsoidRipsComplex([0, 0, 1, 0], 2, 2, 1), /Ellipsoid complex computation failed: backend failed/],
    [() => gudhi.computeEllipsoidCechComplex([0, 0, 1, 0], 2, 2, 1), /Ellipsoidal Čech complex computation failed: backend failed/],
    [() => gudhi.computeEllipsoidGeometry([0, 0, 1, 0], 2, 2, 1), /Ellipsoid geometry computation failed: backend failed/],
    [() => gudhi.computeWingComplex([0, 0, 1, 0], 0, Math.PI / 2, 3), /Wing complex computation failed: backend failed/],
    [() => gudhi.computeWingGeometry([0, 0, 1, 0], 0, Math.PI / 2, 3), /Wing geometry computation failed: backend failed/],
    [() => gudhi.computeBoxFiltration([0, 0, 1, 0], 2, 0.5, 0.5), /Box filtration computation failed: backend failed/],
    [() => gudhi.computeEuclideanWitnessComplex([0, 0], 2, 1, 0), /Euclidean witness complex computation failed: backend failed/],
    [() => gudhi.computeVolumeOptimalCycle(complex, 1, 0, 1), /Volume-optimal cycle computation failed: backend failed/],
    [() => gudhi.computeVolumeOptimalCyclesMergeTree(complex, 1), /Volume-optimal cycles \(merge-tree\) failed: backend failed/],
    [() => gudhi.computePersistence(complex), /Persistence computation failed: backend failed/],
    [() => gudhi.computeBettiNumbers(complex, 0), /Betti numbers computation failed: backend failed/],
    [() => gudhi.computeBottleneckDistance([], []), /Bottleneck distance computation failed: backend failed/],
    [() => gudhi.computeBottleneckDistanceForDimension([], [], 0), /Bottleneck distance computation failed: backend failed/],
    [() => gudhi.computeWassersteinDistance([], []), /Wasserstein distance computation failed: backend failed/],
    [() => gudhi.computeWassersteinDistanceForDimension([], [], 0), /Wasserstein distance computation failed: backend failed/],
    [() => gudhi.computeWassersteinDistanceGreedy([], []), /Greedy Wasserstein distance computation failed: backend failed/],
    [() => gudhi.computeWassersteinDistanceForDimensionGreedy([], [], 0), /Greedy Wasserstein distance computation failed: backend failed/],
    [() => gudhi.computeBettiCurve(complex, [0]), /Betti curve computation failed: backend failed/],
    [() => gudhi.computePersistenceLandscape([pair], 1, [0]), /Persistence landscape computation failed: backend failed/],
    [() => gudhi.computePersistenceImage([pair], 1, { birthMin: 0, birthMax: 1, persMin: 0, persMax: 1 }), /Persistence image computation failed: backend failed/],
    [() => gudhi.computeZigzagPersistence([createInsertOp(0, [], 0)]), /Zigzag persistence computation failed: backend failed/],
    [() => gudhi.computeFilteredZigzagPersistence([createInsertOp(0, [], 0)]), /Filtered zigzag persistence computation failed: backend failed/],
  ];

  for (const [call, expected] of cases) {
    assert.throws(call, expected);
  }

  assert.ok(FakeVector.instances.length > 0);
  assert.ok(FakeVector.instances.every(vector => vector.deleted), 'all allocated vectors should be deleted');
});

test('cubical wrappers pass typed arrays (no embind vector to leak) and keep the backend error', () => {
  const gudhi = new GudhiPersistentCohomology();
  gudhi.module = throwingModule();
  gudhi.initialized = true;
  FakeVector.instances = [];

  const calls = [
    [() => gudhi.computeCubicalComplex([1, 1], [0]), /Cubical complex computation failed: backend failed/],
    [() => gudhi.computeCubicalComplex2D([0], 1, 1), /Cubical complex computation failed: backend failed/],
    [() => gudhi.computeCubicalComplex3D([0], 1, 1, 1), /Cubical complex computation failed: backend failed/],
    [() => gudhi.computeCubicalPersistence([1, 1], [0]), /backend failed/],
    [() => gudhi.computeCubicalPersistence2D([0], 1, 1), /backend failed/],
    [() => gudhi.computeCubicalPersistenceFromVertices2D([0], 1, 1), /backend failed/],
  ];

  for (const [call, expected] of calls) {
    assert.throws(call, expected);
  }

  assert.strictEqual(FakeVector.instances.length, 0, 'the cubical wrappers allocate no embind vector');
});

test('WASM allocation failures keep method context and do not mask the original error', () => {
  class AllocationFailure {
    constructor() {
      throw new Error('WASM allocation failed');
    }
  }

  const gudhi = new GudhiPersistentCohomology();
  const module = throwingModule();
  module.VectorDouble = AllocationFailure;
  module.VectorInt = AllocationFailure;
  module.VectorUnsigned = AllocationFailure;
  module.VectorSimplexData = AllocationFailure;
  module.VectorPersistencePair = AllocationFailure;
  module.SimplexData = AllocationFailure;
  gudhi.module = module;
  gudhi.initialized = true;

  const cases = [
    // The typed-array builders and the persistence of a complex allocate no
    // embind vector: their failure is the backend's, with the same context.
    [() => gudhi.computeWeightedAlphaComplex([point]), /Alpha complex computation failed: backend failed/],
    [() => gudhi.computeRipsComplex([0, 0, 1, 0], 2, 1), /Rips complex computation failed: backend failed/],
    [() => gudhi.computeRipsComplexFromDistanceMatrix([0, 1, 1, 0], 2, 1), /Rips complex from distance matrix computation failed: backend failed/],
    [() => gudhi.computeCechComplex([0, 0, 1, 0], 2, 1), /Čech complex computation failed: backend failed/],
    [() => gudhi.computeKFoldCoverComplex([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1], 1), /k-fold cover complex computation failed: backend failed/],
    [() => gudhi.computeEllipsoidRipsComplex([0, 0, 1, 0], 2, 2, 1), /Ellipsoid complex computation failed: backend failed/],
    [() => gudhi.computeEllipsoidCechComplex([0, 0, 1, 0], 2, 2, 1), /Ellipsoidal Čech complex computation failed: backend failed/],
    [() => gudhi.computeEllipsoidGeometry([0, 0, 1, 0], 2, 2, 1), /Ellipsoid geometry computation failed: WASM allocation failed/],
    [() => gudhi.computeWingComplex([0, 0, 1, 0], 0, Math.PI / 2, 3), /Wing complex computation failed: backend failed/],
    [() => gudhi.computeWingGeometry([0, 0, 1, 0], 0, Math.PI / 2, 3), /Wing geometry computation failed: WASM allocation failed/],
    [() => gudhi.computeBoxFiltration([0, 0, 1, 0], 2, 0.5, 0.5), /Box filtration computation failed: backend failed/],
    // The witness complex and the volume-optimal cycles pass typed arrays and
    // allocate no embind vector: their failure is the backend's, with the same
    // context.
    [() => gudhi.computeEuclideanWitnessComplex([0, 0], 2, 1, 0), /Euclidean witness complex computation failed: backend failed/],
    [() => gudhi.computeVolumeOptimalCycle(complex, 1, 0, 1), /Volume-optimal cycle computation failed: backend failed/],
    [() => gudhi.computeVolumeOptimalCyclesMergeTree(complex, 1), /Volume-optimal cycles \(merge-tree\) failed: backend failed/],
    [() => gudhi.computePersistence(complex), /Persistence computation failed: backend failed/],
    [() => gudhi.computeBettiNumbers(complex, 0), /Betti numbers computation failed: backend failed/],
    // The exact distances pass typed arrays and allocate no embind vector:
    // their failure is the backend's, with the same context.
    [() => gudhi.computeBottleneckDistance([], []), /Bottleneck distance computation failed: backend failed/],
    [() => gudhi.computeBottleneckDistanceForDimension([], [], 0), /Bottleneck distance computation failed: backend failed/],
    [() => gudhi.computeWassersteinDistance([], []), /Wasserstein distance computation failed: backend failed/],
    [() => gudhi.computeWassersteinDistanceForDimension([], [], 0), /Wasserstein distance computation failed: backend failed/],
    [() => gudhi.computeWassersteinDistanceGreedy([], []), /Greedy Wasserstein distance computation failed: WASM allocation failed/],
    [() => gudhi.computeWassersteinDistanceForDimensionGreedy([], [], 0), /Greedy Wasserstein distance computation failed: WASM allocation failed/],
    [() => gudhi.computeBettiCurve(complex, [0]), /Betti curve computation failed: backend failed/],
    // The landscape passes one Float64Array of pairs since 2026-10-05
    // (persistenceLandscapeFlat): no embind vector, the backend's failure.
    [() => gudhi.computePersistenceLandscape([pair], 1, [0]), /Persistence landscape computation failed: backend failed/],
    [() => gudhi.computePersistenceImage([pair], 1, { birthMin: 0, birthMax: 1, persMin: 0, persMax: 1 }), /Persistence image computation failed: WASM allocation failed/],
    // Zigzag passes one Float64Array of records since the zigzag methods were
    // folded (2026-10-05): no embind vector, the backend's failure.
    [() => gudhi.computeZigzagPersistence([createInsertOp(0, [], 0)]), /Zigzag persistence computation failed: backend failed/],
    [() => gudhi.computeFilteredZigzagPersistence([createInsertOp(0, [], 0)]), /Filtered zigzag persistence computation failed: backend failed/],
  ];

  for (const [call, expected] of cases) {
    assert.throws(call, expected);
  }
});

test('simplex-vector construction failure releases the partially built vector', () => {
  class ThrowingVectorInt extends FakeVector {
    push_back() {
      throw new Error('vector fill failed');
    }
  }

  const gudhi = new GudhiPersistentCohomology();
  const module = throwingModule();
  module.VectorInt = ThrowingVectorInt;
  gudhi.module = module;
  gudhi.initialized = true;
  FakeVector.instances = [];

  // No public method fills an embind simplex vector any more: computePersistence
  // (flat API) and the volume-optimal cycles (feat/witness-voc) pass typed
  // arrays, so their failure is the backend's and they allocate nothing. The
  // helper remains for the raw exports the tests drive (getPersistentPairs,
  // computePersistentBettiNumbers); its cleanup is checked directly.
  assert.throws(() => gudhi.buildVectorSimplexData([simplex]), /vector fill failed/);
  assert.ok(FakeVector.instances.length > 0);
  assert.ok(FakeVector.instances.every(vector => vector.deleted));

  FakeVector.instances = [];
  assert.throws(() => gudhi.computePersistence(complex), /Persistence computation failed: backend failed/);
  assert.throws(() => gudhi.computeVolumeOptimalCycle(complex, 1, 0, 1), /Volume-optimal cycle computation failed: backend failed/);
  assert.strictEqual(FakeVector.instances.length, 0, 'no embind vector allocated');
});

test('initialize wraps malformed WASM binary failures', async () => {
  const gudhi = new GudhiPersistentCohomology();
  await assert.rejects(
    gudhi.initialize({ wasmBinary: new Uint8Array([0]) }),
    /Failed to initialize the tda-wasm module/
  );
});

test('initialize invokes the runtime callback supplied by the caller', async () => {
  const gudhi = new GudhiPersistentCohomology();
  let callbackCount = 0;
  await gudhi.initialize({
    onRuntimeInitialized() {
      callbackCount++;
    },
  });

  assert.strictEqual(callbackCount, 1);
  gudhi.dispose();
});
