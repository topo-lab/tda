/**
 * The argument contract every public function shares:
 *
 *  A1  an options object (and an options object nested in one) with a key
 *      the function does not take is a TypeError naming the function and
 *      the key, with the known key it differs from only in case when there
 *      is one; a known key set to undefined is allowed
 *  A2  every entry of an array of numbers is a number: a string, null,
 *      undefined, a boolean or a hole is a TypeError naming the parameter and
 *      the index (plain arrays are converted, never coerced)
 *  A3  typed arrays made in another realm (a vm context, as in an iframe or
 *      a test runner's sandbox) are accepted, and the same values give the
 *      same result
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import vm from 'node:vm';
import * as tda from '@topolab/tda';
import * as ladder from '@topolab/tda/ladder';
import { prepareComplex } from '@topolab/tda/experimental';

await tda.load();
await ladder.load();

const P2 = tda.pointCloud([[0, 0], [1, 0], [0, 1], [1, 1.2]]);
const P3 = tda.pointCloud([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1.2]]);
const C = tda.flatten([{ vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0 }, { vertices: [1, 0], filtration: 1 }]);
const img = { values: Float64Array.of(0, 1, 1, 2), shape: [2, 2] };
const lf = { n: 2, simplices: [[0], [1], [0, 1]], lower: [1, 2, 2], upper: [1, 1, 2] };
const typeError = (message) => ({ name: 'TypeError', message });

/**
 * [function name, a call with the given options, valid options, a known key
 * that is optional]: every function of the API that takes an options
 * object, the experimental and ladder entry points included.
 */
const CALLS = [
  ['ripsComplex', (o) => tda.ripsComplex(P2, o), { maxEdgeLength: 2 }, 'maxSimplexDim'],
  ['cechComplex', (o) => tda.cechComplex(P2, o), { maxRadius: 1 }, 'maxSimplexDim'],
  ['cechPersistence', (o) => tda.cechPersistence(P2, o), { maxRadius: 1 }, 'minPersistence'],
  ['delaunayCechComplex', (o) => tda.delaunayCechComplex(P2, o), { maxRadius: 1 }, 'relativeProjectionTolerance'],
  ['alphaComplex', (o) => tda.alphaComplex(P3, o), {}, 'weights'],
  ['alphaPersistence', (o) => tda.alphaPersistence(P3, o), {}, 'complex'],
  ['coupledAlphaComplex', (o) => tda.coupledAlphaComplex(P2, o), { colors: [0, 1, 0, 1] }, 'maxSquaredRadius'],
  ['witnessComplex', (o) => tda.witnessComplex(P2, o), { numLandmarks: 2, maxAlphaSquare: 1 }, 'maxSimplexDim'],
  ['orderKDelaunayMosaic', (o) => tda.orderKDelaunayMosaic(P3, o), { k: 1 }, 'maxSquaredRadius'],
  ['orderKDelaunayMosaicPersistence', (o) => tda.orderKDelaunayMosaicPersistence(P3, o), { k: 1 }, 'coeff'],
  ['ellipsoids', (o) => tda.ellipsoids(P2, o), { neighbors: 3, axes: 2 }, null],
  ['ripsTypeEllipsoidComplex', (o) => tda.ripsTypeEllipsoidComplex(P2, o), { neighbors: 3, axes: 2 }, 'maxFiltration'],
  ['ripsTypeEllipsoidPersistence', (o) => tda.ripsTypeEllipsoidPersistence(P2, o), { neighbors: 3, axes: 2 }, 'complex'],
  ['ellipsoidalCechComplex', (o) => tda.ellipsoidalCechComplex(P2, o), { neighbors: 3, axes: 2, maxRadius: 1 }, 'maxSimplexDim'],
  ['ellipsoidalCechPersistence', (o) => tda.ellipsoidalCechPersistence(P2, o), { neighbors: 3, axes: 2, maxRadius: 1 }, 'coeff'],
  ['wings', (o) => tda.wings(P2, o), { q: 0.5, theta: 1, normals: 2 }, null],
  ['wingComplex', (o) => tda.wingComplex(P2, o), { q: 0.5, theta: 1, normals: 2 }, 'maxEpsilon'],
  ['wingPersistence', (o) => tda.wingPersistence(P2, o), { q: 0.5, theta: 1, normals: 2 }, 'minPersistence'],
  ['boxFiltration', (o) => tda.boxFiltration(P2, o), { stepSize: 0.25, weight: 0.5 }, 'boxes'],
  ['boxFiltrationPersistence', (o) => tda.boxFiltrationPersistence(P2, o), { stepSize: 0.25, weight: 0.5 }, 'maxSteps'],
  ['persistence', (o) => tda.persistence(C, o), {}, 'coeff'],
  ['ripsPersistence', (o) => tda.ripsPersistence(P2, o), {}, 'maxDim'],
  ['cubicalPersistence', (o) => tda.cubicalPersistence(img, o), {}, 'construction'],
  ['zigzagPersistence', (o) => tda.zigzagPersistence([tda.insertOp(0, [], 0)], o), {}, 'minPersistence'],
  ['volumeOptimalCycles', (o) => tda.volumeOptimalCycles(C, o), { dim: 1 }, 'pair'],
  ['vineyard', (o) => tda.vineyard(C, [[0, 0, 2]], o), {}, 'minPersistence'],
  ['cubicalVineyard', (o) => tda.cubicalVineyard([img, img], o), {}, 'minPersistence'],
  ['ripsVineyard', (o) => tda.ripsVineyard([P2, P2], o), {}, 'maxEdgeLength'],
  ['persistenceLandscape', (o) => tda.persistenceLandscape([0, 1], o), { grid: [0.5] }, 'layers'],
  ['persistenceImage', (o) => tda.persistenceImage([0, 1], o), { resolution: 2 }, 'sigma'],
  ['diagramWasserstein', (o) => tda.diagramWasserstein([0, 1], [0, 2], o), { order: 1 }, 'internalP'],
  ['PreparedComplex.persistence', (o) => { const h = prepareComplex(C); try { return h.persistence(o); } finally { h.dispose(); } }, {}, 'minPersistence'],
  ['intervalApproximation', (o) => ladder.intervalApproximation(lf, o), { dim: 0 }, 'coeff'],
  ['decomposeCL4', (o) => ladder.decomposeCL4(lf, o), { dim: 0 }, 'coeff'],
  ['courseRank', (o) => ladder.courseRank(lf, [[1, 1], [1, 2]], o), { dim: 0 }, 'coeff'],
  ['ripsThinningModel', (o) => ladder.ripsThinningModel(P2, o), { keep: [true, true, false, true], edgeLengths: [1, 2] }, 'maxSimplexDim'],
];

/** `key` with its first letter's case swapped: a key that differs from a known one only in case. */
const swapped = (key) => (key[0] === key[0].toUpperCase() ? key[0].toLowerCase() : key[0].toUpperCase()) + key.slice(1);

test('A1: an unknown option key is a TypeError naming the function and the key, on every function', () => {
  for (const [fn, call, valid, optional] of CALLS) {
    assert.doesNotThrow(() => call(valid), fn);
    assert.throws(() => call({ ...valid, bogus: 1 }), typeError(`${fn}: unknown option "bogus"`), fn);
    const known = Object.keys(valid)[0] ?? optional;
    if (known) {
      assert.throws(() => call({ ...valid, [swapped(known)]: valid[known] ?? 1 }),
        typeError(`${fn}: unknown option "${swapped(known)}" (did you mean "${known}"?)`), `${fn}: case`);
    }
    if (optional) assert.doesNotThrow(() => call({ ...valid, [optional]: undefined }), `${fn}: ${optional}: undefined`);
  }
});

test('A1: the Rips option names given to Čech, and the nested options objects', () => {
  // cechPersistence takes maxSimplexDim; maxDim was silently ignored before.
  assert.throws(() => tda.cechPersistence(P2, { maxRadius: 1, maxDim: 0 }), typeError('cechPersistence: unknown option "maxDim"'));
  assert.deepEqual(tda.cechPersistence(P2, { maxRadius: 1, maxSimplexDim: 0 }).pairs.length, 1);
  assert.throws(() => tda.ripsPersistence(P2, { maxdim: 0 }), typeError('ripsPersistence: unknown option "maxdim" (did you mean "maxDim"?)'));
  assert.throws(() => tda.ripsPersistence(P2, { maxEdgeLenght: 1 }), typeError('ripsPersistence: unknown option "maxEdgeLenght"'));
  assert.throws(() => tda.ripsPersistence(P2, { representatives: { kinds: 'cycles' } }), typeError('ripsPersistence: unknown option "representatives.kinds"'));
  assert.throws(() => tda.ripsPersistence(P2, { representatives: { Dims: [1] } }),
    typeError('ripsPersistence: unknown option "representatives.Dims" (did you mean "representatives.dims"?)'));
  assert.throws(() => tda.vineyard(C, [[0, 0, 2]], { representatives: { Times: [0] } }),
    typeError('vineyard: unknown option "representatives.Times" (did you mean "representatives.times"?)'));
  assert.throws(() => tda.cubicalVineyard([img, img], { representatives: { bogus: 1 } }),
    typeError('cubicalVineyard: unknown option "representatives.bogus"'));
  assert.throws(() => tda.ripsVineyard([P2, P2], { representatives: { Dims: [1], times: [0] } }),
    typeError('ripsVineyard: unknown option "representatives.Dims" (did you mean "representatives.dims"?)'));
  const bounds = { birthMin: 0, birthMax: 1, persMin: 0, persMax: 1 };
  assert.equal(tda.persistenceImage([0, 1], { resolution: 2, bounds }).values.length, 4);
  assert.throws(() => tda.persistenceImage([0, 1], { resolution: 2, bounds: { ...bounds, birthmax: 2 } }),
    typeError('persistenceImage: unknown option "bounds.birthmax" (did you mean "bounds.birthMax"?)'));
  // Inherited keys are not the caller's: only own keys are checked, and read as before.
  assert.equal(tda.ripsPersistence(P2, Object.create({ maxDim: 0 })).pairs.length, 1);
});

test('A2: every entry of an array of numbers must be a number', () => {
  const bad = [['0.5', 'string 0.5'], [null, 'null'], [undefined, 'undefined'], [true, 'boolean true']];
  for (const [x, what] of bad) {
    assert.throws(() => tda.pointCloud([[0, 0], [x, 1]]), typeError(`rows[1][0] must be a number, got ${what}`));
    assert.throws(() => tda.diagramBottleneck([0, x], [0, 2]), typeError(`D[1] must be a number, got ${what}`));
    assert.throws(() => tda.diagramWasserstein([0, 1], [x, 2], { order: 1 }), typeError(`E[0] must be a number, got ${what}`));
    assert.throws(() => tda.persistenceLandscape([0, x], { grid: [0.5] }), typeError(`pairs[1] must be a number, got ${what}`));
    assert.throws(() => tda.persistenceLandscape([0, 1], { grid: [x] }), typeError(`grid[0] must be a number, got ${what}`));
    assert.throws(() => tda.bettiCurve({ pairs: [[0, x]] }, [0]), typeError(`diagram.pairs[0][1] must be a number, got ${what}`));
    assert.throws(() => tda.alphaComplex(P3, { weights: [0, x, 0, 0, 0] }), typeError(`weights[1] must be a number, got ${what}`));
    assert.throws(() => tda.vineyard(C, [[0, x, 2]]), typeError(`frames[0][1] must be a number, got ${what}`));
    assert.throws(() => tda.vineyard(C, [[0, 0, 2]], { representatives: { times: [x] } }), typeError(`representatives.times[0] must be a number, got ${what}`));
    assert.throws(() => ladder.ripsThinningModel(P2, { keep: [true, true, true, true], edgeLengths: [x] }), typeError(`edgeLengths[0] must be a number, got ${what}`));
    // The integer arrays of a complex: a non-number is a TypeError, a number out of range a RangeError.
    assert.throws(() => tda.persistence({ vertices: [0, x, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 0, 1] }), typeError(`complex.vertices[1] must be a number, got ${what}`));
    assert.throws(() => tda.persistence({ vertices: [0, 1, 0, 1], offsets: [0, x, 2, 4], filtrations: [0, 0, 1] }), typeError(`complex.offsets[1] must be a number, got ${what}`));
    assert.throws(() => tda.flatten([{ vertices: [x], filtration: 0 }]), typeError(`simplices[0].vertices[0] must be a number, got ${what}`));
  }
  assert.throws(() => tda.persistence({ vertices: [0, 1.5, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, 0, 1] }),
    { name: 'RangeError', message: 'complex.vertices[1] must be an integer from -2147483648 to 2147483647, got 1.5' });
  // A hole reads as undefined.
  // eslint-disable-next-line no-sparse-arrays
  assert.throws(() => tda.diagramBottleneck([0, , 1, 2], [0, 2]), typeError('D[1] must be a number, got undefined'));
  // Non-finite numbers keep their documented rules.
  assert.equal(tda.diagramBottleneck([0, Infinity], [0, Infinity]).distance, 0);
});

test('A3: typed arrays from another realm are accepted, with the same results', () => {
  const ctx = vm.createContext({});
  const foreign = (expr) => vm.runInContext(expr, ctx);
  const coords = foreign('new Float64Array([0, 0, 1, 0, 0, 1, 1, 1.2])');
  assert.equal(coords instanceof Float64Array, false);
  assert.deepEqual(tda.ripsPersistence({ coords, d: 2 }), tda.ripsPersistence(P2));
  assert.deepEqual(tda.ripsComplex({ coords, d: 2 }, { maxEdgeLength: 2 }), tda.ripsComplex(P2, { maxEdgeLength: 2 }));
  const D = Float64Array.of(0, 1, 2, 1, 0, 1.5, 2, 1.5, 0);
  assert.deepEqual(tda.ripsPersistence({ distances: foreign('new Float64Array([0, 1, 2, 1, 0, 1.5, 2, 1.5, 0])') }), tda.ripsPersistence({ distances: D }));
  assert.deepEqual(tda.cubicalPersistence({ values: foreign('new Float64Array([0, 1, 1, 2])'), shape: [2, 2] }), tda.cubicalPersistence(img));
  const fc = foreign('({ vertices: new Int32Array([0, 1, 1, 0]), offsets: new Uint32Array([0, 1, 2, 4]), filtrations: new Float64Array([0, 0, 1]) })');
  assert.deepEqual(tda.persistence(fc), tda.persistence(C));
  assert.deepEqual(tda.alphaComplex(P3, { weights: foreign('new Float64Array(5)') }), tda.alphaComplex(P3));
  assert.deepEqual(tda.persistenceLandscape(foreign('new Float64Array([0, 1])'), { grid: foreign('new Float64Array([0.5])') }), tda.persistenceLandscape([0, 1], { grid: [0.5] }));
  assert.deepEqual(tda.bettiNumbers({ pairs: [foreign('new Float64Array([0, 1])')] }, 0.5), tda.bettiNumbers({ pairs: [Float64Array.of(0, 1)] }, 0.5));
  assert.deepEqual(tda.diagramBottleneck(foreign('new Float64Array([0, 1])'), [0, 2]), tda.diagramBottleneck([0, 1], [0, 2]));
  assert.deepEqual(
    tda.vineyard(C, [[0, 0, 2]], { representatives: { times: foreign('new Float64Array([0, 1])') } }),
    tda.vineyard(C, [[0, 0, 2]], { representatives: { times: [0, 1] } })
  );
  const records = foreign('new Float64Array([0, 0, 0, 0, 0])');
  assert.deepEqual(tda.zigzagPersistence({ records }), tda.zigzagPersistence([tda.insertOp(0, [], 0)]));
  // A typed array of the right kind passes through as it is, uncopied.
  const offsets = foreign('new Uint32Array([0, 1])');
  assert.strictEqual(ladder.flattenLadderFiltration({ n: 1, offsets, vertices: [0], lower: [1], upper: [1] }).offsets, offsets);
  // A typed array of another kind is still refused, named by its own kind.
  assert.throws(() => tda.cubicalPersistence({ values: foreign('new Float32Array(4)'), shape: [2, 2] }), typeError('image.values must be a Float64Array, got a Float32Array'));
  assert.throws(() => tda.ripsPersistence({ coords: new Float32Array(4), d: 2 }), typeError('points.coords must be a Float64Array, got a Float32Array'));
});

test('points and distances together are refused; a negative distance anywhere in the matrix is refused', () => {
  assert.throws(() => tda.ripsPersistence({ coords: P2.coords, d: 2, distances: Float64Array.of(0, 1, 1, 0) }),
    typeError('points must be a point cloud { coords, d } or a distance matrix { distances }, not both'));
  assert.throws(() => tda.ripsComplex({ coords: P2.coords, d: 2, distances: Float64Array.of(0, 1, 1, 0) }, { maxEdgeLength: 1 }),
    typeError('points must be a point cloud { coords, d } or a distance matrix { distances }, not both'));
  // A key set to undefined is absent: the other form is what was given.
  const D = Float64Array.of(0, 1, 1, 0);
  assert.deepEqual(tda.ripsPersistence({ coords: undefined, distances: D }), tda.ripsPersistence({ distances: D }));
  assert.deepEqual(tda.ripsComplex({ coords: undefined, distances: D }, { maxEdgeLength: 2 }), tda.ripsComplex({ distances: D }, { maxEdgeLength: 2 }));
  assert.deepEqual(tda.ripsPersistence({ coords: P2.coords, d: 2, distances: undefined }), tda.ripsPersistence({ coords: P2.coords, d: 2 }));
  assert.throws(() => tda.ripsPersistence({ coords: undefined, distances: undefined }),
    typeError('points must be a point cloud { coords: Float64Array, d: number } or a distance matrix { distances: Float64Array }, got an object'));
  // The upper entry alone negative: it is not read, but it is not a distance.
  assert.throws(() => tda.ripsPersistence({ distances: Float64Array.of(0, -1, 2, 1, 0, 3, 2, 3, 0) }),
    { name: 'RangeError', message: 'points.distances[1] (row 0, column 1) must be non-negative or Infinity, got -1' });
  assert.throws(() => tda.ripsPersistence({ distances: Float64Array.of(-1, 1, 1, 0) }),
    { name: 'RangeError', message: 'points.distances[0] (row 0, column 0) must be non-negative or Infinity, got -1' });
});

test('a cloud with a pair whose squared distance overflows is refused, saying to rescale; no other cloud is', () => {
  const huge = tda.pointCloud([[0, 0], [1e200, 0], [0, 1e200]]);
  const message = 'points.coords: the squared distance between points 0 and 1 overflows double precision; rescale the points';
  for (const run of [() => tda.ripsPersistence(huge), () => tda.ripsComplex(huge, { maxEdgeLength: Infinity }),
    () => tda.witnessComplex(huge, { numLandmarks: 3, maxAlphaSquare: Infinity }),
    () => tda.ripsTypeEllipsoidComplex(huge, { neighbors: 2, axes: 1 }), () => tda.ellipsoidalCechComplex(huge, { neighbors: 2, axes: 1 }),
    () => ladder.ripsThinningModel(huge, { keep: [true, true, false], edgeLengths: [1] })]) {
    assert.throws(run, { name: 'RangeError', message });
  }
  assert.throws(() => tda.ripsVineyard([huge, huge]), { name: 'RangeError', message: message.replace('points.coords', 'clouds[0].coords') });
  // 1e154 apart along two axes: each square fits, their sum does not.
  assert.throws(() => tda.ripsPersistence(tda.pointCloud([[0, 0], [5, 5], [1e154, 1e154]])),
    { name: 'RangeError', message: 'points.coords: the squared distance between points 0 and 2 overflows double precision; rescale the points' });
  // Bounding boxes whose squared diagonal overflows, though no pair's squared
  // distance does (2 · 0.8e154² = 1.28e308; 1.25e308 at most): accepted, with
  // the distances the engine computes.
  const diagonal3 = tda.pointCloud([[0.8e154, 0, 0], [0, 0.8e154, 0], [0, 0, 0.8e154]]);
  const diagonal2 = tda.pointCloud([[0, 0.5e154], [1e154, 0], [1e154, 1e154]]);
  for (const c of [diagonal3, diagonal2]) {
    const complex = tda.ripsComplex(c, { maxEdgeLength: Infinity, maxSimplexDim: 1 });
    assert.ok(complex.filtrations.every(Number.isFinite), 'every edge length is finite');
    assert.equal(tda.ripsPersistence(c).pairs[0].length, 6);
    assert.equal(tda.witnessComplex(c, { numLandmarks: 3, maxAlphaSquare: 0, maxSimplexDim: 1 }).filtrations.length > 0, true);
  }
  assert.equal(tda.ripsComplex(diagonal3, { maxEdgeLength: Infinity, maxSimplexDim: 1 }).filtrations[3], Math.sqrt(2 * 0.8e154 * 0.8e154));
  // Rescaled, the same shape: one H0 class per point merges at 1 and sqrt 2.
  const unit = tda.ripsPersistence(tda.pointCloud([[0, 0], [1, 0], [0, 1]]));
  assert.deepEqual(Array.from(unit.pairs[0]), [0, 1, 0, 1, 0, Infinity]);
  // The radius builders compute with scaled arithmetic and keep accepting such clouds.
  assert.equal(tda.cechComplex(huge, { maxRadius: Infinity, maxSimplexDim: 1 }).filtrations[3], 5e199);
});

test('a complex with no values but another CSR shape is refused; the empty complex has an empty diagram', () => {
  const malformed = { vertices: [0, 1, 2], offsets: [0, 3], filtrations: [] };
  assert.throws(() => tda.persistence(malformed), {
    name: 'RangeError',
    message: 'invalid input: offsets must have length n + 1 = 1 (one per value, plus one), start at 0 and end at vertices.length = 3'
  });
  assert.throws(() => tda.volumeOptimalCycles(malformed, { dim: 1 }), {
    name: 'RangeError',
    message: 'flat simplices: offsets must have length n + 1, start at 0 and end at vertices.length'
  });
  assert.throws(() => tda.persistence({ vertices: [], offsets: [], filtrations: [] }), { name: 'RangeError', message: /^invalid input: offsets must have length n \+ 1 = 1/ });
  const empty = { vertices: [], offsets: [0], filtrations: [] };
  assert.deepEqual(tda.persistence(empty).pairs, []);
  assert.deepEqual(Array.from(tda.volumeOptimalCycles(empty, { dim: 1 }).births), []);
});

test('a witness relaxation that witnesses every set is refused at once when the whole skeleton is over 2^25 simplices', () => {
  let x = 7;
  const r = () => ((x = (x * 1103515245 + 12345) >>> 0) / 2 ** 32);
  const pts = { coords: Float64Array.from({ length: 2 * 2000 }, r), d: 2 };
  // C(300, 1) + ... + C(300, 4) = 335,291,425 simplices at the default maxSimplexDim 3.
  assert.throws(() => tda.witnessComplex(pts, { numLandmarks: 300, maxAlphaSquare: Infinity }), {
    name: 'RangeError',
    message: 'input too large: the witness complex would have more than 33554432 simplices (335291425 or more); lower the threshold or the simplex dimension'
  });
  // Under the limit the same relaxation gives the whole skeleton.
  assert.equal(tda.witnessComplex(pts, { numLandmarks: 20, maxAlphaSquare: Infinity, maxSimplexDim: 2 }).filtrations.length, 20 + 190 + 1140);
});
