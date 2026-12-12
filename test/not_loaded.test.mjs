/**
 * Before load(): every function that needs the module throws
 * Error('@topolab/tda is not loaded: await load() first'), and the
 * functions that need none work. Load state is process-global, so this file
 * never loads (scripts/run_test_files.mjs runs each file in a process of its own); the
 * error contract once loaded is test/wrapper_error_paths.test.mjs.
 *
 * Fails when: a function that needs the module answers, or throws anything
 * else, before load(); a pure function (pointCloud, materialize, flatten,
 * insertOp, removeOp) needs the module; an export
 * is added without being classified here.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as tda from '@topolab/tda';

const NOT_LOADED = { name: 'Error', message: '@topolab/tda is not loaded: await load() first' };

const P2 = tda.pointCloud([[0, 0], [1, 0], [0, 1], [1, 1.2]]);
const P3 = tda.pointCloud([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1.2]]);
const C = tda.flatten([{ vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0 }, { vertices: [1, 0], filtration: 1 }]);
const H = Float64Array.of(0, 1, 0.5, 2);
const img = { values: Float64Array.of(0, 1, 1, 2), shape: [2, 2] };

const PRES = { xs: Float64Array.of(0), ys: Float64Array.of(0), generators: Uint32Array.of(0, 0), relations: new Uint32Array(0), offsets: Uint32Array.of(0), rows: new Uint32Array(0), degree: 0 };

/** Every function that needs the module, called with valid arguments. */
const NEEDS_MODULE = {
  version: () => tda.version(),
  ripsComplex: () => tda.ripsComplex(P2, { maxEdgeLength: 2 }),
  cechComplex: () => tda.cechComplex(P2, { maxRadius: 1 }),
  cechPersistence: () => tda.cechPersistence(P2, { maxRadius: 1 }),
  delaunayCechComplex: () => tda.delaunayCechComplex(P2, { maxRadius: 1 }),
  alphaComplex: () => tda.alphaComplex(P3),
  alphaPersistence: () => tda.alphaPersistence(P3),
  chromaticAlphaComplex: () => tda.chromaticAlphaComplex(P2, { colors: [0, 1, 2, 1] }),
  nestedAlphaComplex: () => tda.nestedAlphaComplex(P2, { colors: [0, 1, 2, 1], layerCount: 3 }),
  coupledAlphaComplex: () => tda.coupledAlphaComplex(P2, { colors: [0, 1, 0, 1] }),
  witnessComplex: () => tda.witnessComplex(P2, { landmarks: 2, maxSquaredRelaxation: 1 }),
  kFoldCoverComplex: () => tda.kFoldCoverComplex(P3, { k: 1 }),
  kFoldCoverPersistence: () => tda.kFoldCoverPersistence(P3, { k: 1 }),
  ellipsoids: () => tda.ellipsoids(P2, { neighbors: 3, axes: 2 }),
  ellipsoidRipsComplex: () => tda.ellipsoidRipsComplex(P2, { neighbors: 3, axes: 2 }),
  ellipsoidRipsPersistence: () => tda.ellipsoidRipsPersistence(P2, { neighbors: 3, axes: 2 }),
  ellipsoidCechComplex: () => tda.ellipsoidCechComplex(P2, { neighbors: 3, axes: 2, maxRadius: 1 }),
  ellipsoidCechPersistence: () => tda.ellipsoidCechPersistence(P2, { neighbors: 3, axes: 2, maxRadius: 1 }),
  wings: () => tda.wings(P2, { q: 0.5, theta: 1, normals: 2 }),
  wingComplex: () => tda.wingComplex(P2, { q: 0.5, theta: 1, normals: 2 }),
  wingPersistence: () => tda.wingPersistence(P2, { q: 0.5, theta: 1, normals: 2 }),
  boxFiltration: () => tda.boxFiltration(P2, { stepSize: 0.25, growth: 0.5 }),
  boxFiltrationPersistence: () => tda.boxFiltrationPersistence(P2, { stepSize: 0.25, growth: 0.5 }),
  cubicalComplex: () => tda.cubicalComplex(img),
  functionRipsPresentation: () => tda.functionRipsPresentation(P2, [0, 1, 2, 3]),
  degreeRipsPresentation: () => tda.degreeRipsPresentation(P2),
  bifiltrationPresentation: () => tda.bifiltrationPresentation({ dims: Uint8Array.of(0), grades: Float64Array.of(0, 0), offsets: Uint32Array.of(0, 0), facets: new Uint32Array(0) }, { degree: 0 }),
  bigradedBetti: () => tda.bigradedBetti(PRES),
  fiberedBarcode: () => tda.fiberedBarcode(PRES, { point: [0, 0], angle: 45 }),
  coarsenPresentation: () => tda.coarsenPresentation(PRES, { xbins: 2 }),
  firepPresentation: () => tda.firepPresentation({ high: { grades: new Float64Array(0), offsets: Uint32Array.of(0), rows: new Uint32Array(0) }, low: { grades: Float64Array.of(0, 0), offsets: Uint32Array.of(0, 0), rows: new Uint32Array(0) }, lowRank: 0 }),
  parseRivetInput: () => tda.parseRivetInput('--datatype metric\n0 1\n1 0\n'),
  rivetPresentation: () => tda.rivetPresentation('--datatype metric\n0 1\n1 0\n'),
  persistence: () => tda.persistence(C),
  ripsPersistence: () => tda.ripsPersistence(P2),
  cubicalPersistence: () => tda.cubicalPersistence(img),
  zigzagPersistence: () => tda.zigzagPersistence([tda.insertOp(0, [], 0)]),
  vineyard: () => tda.vineyard(C, [[0, 0, 2]]),
  cubicalVineyard: () => tda.cubicalVineyard([img]),
  ripsVineyard: () => tda.ripsVineyard([P2]),
  volumeOptimalCycles: () => tda.volumeOptimalCycles(C, { dim: 0 }),
  // The Rust core computes them, so they need the module.
  bettiNumbers: () => tda.bettiNumbers({ pairs: [Float64Array.of(0, 1, 0, Infinity), Float64Array.of(0.5, 2)], scale: 'value', coeff: 2 }, 0.75),
  bettiCurve: () => tda.bettiCurve({ pairs: [Float64Array.of(0, 1, 0, Infinity)], scale: 'value', coeff: 2 }, [-1, 0, 1]),
  persistenceLandscape: () => tda.persistenceLandscape(H, { grid: [0, 0.5, 1] }),
  persistenceImage: () => tda.persistenceImage(H, { resolution: 4 }),
  diagramWasserstein: () => tda.diagramWasserstein(H, H, { order: 2 }),
  diagramBottleneck: () => tda.diagramBottleneck(H, H),
};

/** The functions that need no module, each with what it must return. */
const PURE = {
  colorSubcomplex: () => assert.deepEqual(tda.colorSubcomplex(C, [0, 1], [0]), Uint32Array.of(0)),
  pointCloud: () => assert.deepEqual(tda.pointCloud([[1, 2], [3, 4]]), { coords: Float64Array.of(1, 2, 3, 4), d: 2 }),
  // flatten sorts each simplex's vertices: [1, 0] is listed [0, 1].
  flatten: () => assert.deepEqual(C, { vertices: Int32Array.of(0, 1, 0, 1), offsets: Uint32Array.of(0, 1, 2, 4), filtrations: Float64Array.of(0, 0, 1), scale: 'value' }),
  materialize: () => {
    assert.deepEqual(tda.materialize(C), [{ vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0 }, { vertices: [0, 1], filtration: 1 }]);
    const reps = {
      kind: 'cycles', dims: Uint8Array.of(1), pairIndex: Uint32Array.of(0), births: Float64Array.of(1), deaths: Float64Array.of(2),
      simplexOffsets: Uint32Array.of(0, 3), vertexOffsets: Uint32Array.of(0, 6), vertices: Int32Array.of(0, 1, 1, 2, 0, 2), coefficients: Int32Array.of(1, 1, 1),
    };
    assert.deepEqual(tda.materialize(reps), [{ dim: 1, pairIndex: 0, birth: 1, death: 2, simplices: [[0, 1], [1, 2], [0, 2]], coefficients: [1, 1, 1], vertices: [0, 1, 2] }]);
  },
  insertOp: () => assert.deepEqual(tda.insertOp(2, [0, 1], 1, 0.5), { type: 'insert', cell: 2, boundary: [0, 1], dim: 1, value: 0.5 }),
  removeOp: () => assert.deepEqual(tda.removeOp(2), { type: 'remove', cell: 2 }),
};

/** The load state itself. */
const LIFECYCLE = ['load', 'unload', 'isLoaded'];

test('every export is classified', () => {
  assert.deepEqual(Object.keys(tda).sort(), [...Object.keys(NEEDS_MODULE), ...Object.keys(PURE), ...LIFECYCLE].sort());
});

test('nothing is loaded, and unload() before any load is harmless', () => {
  assert.equal(tda.isLoaded(), false);
  tda.unload();
  assert.equal(tda.isLoaded(), false);
});

for (const [name, call] of Object.entries(NEEDS_MODULE)) {
  test(`${name} before load(): the not-loaded Error`, () => {
    assert.throws(call, (e) => e.constructor === Error && e.name === NOT_LOADED.name && e.message === NOT_LOADED.message);
    // The load state is checked before the arguments.
    if (name !== 'version') assert.throws(() => tda[name](), NOT_LOADED);
  });
}

for (const [name, check] of Object.entries(PURE)) {
  test(`${name} works without load()`, () => {
    check();
    assert.equal(tda.isLoaded(), false);
  });
}
