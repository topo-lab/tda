/**
 * The error contract through dist/tda.wasm; memory failures are covered in
 * test/memory.test.mjs.
 *
 * FAILURE LIST
 *  E1  an input the engine refuses does not reach the caller as a RangeError carrying the engine's own message, exactly
 *      (no prefix), on xComplex and on xPersistence
 *  E2  an engine size limit (a Rust "input too large: ...") is not a
 *      RangeError, carries a code, or does not say what to make smaller
 *  E3  call() changes the error the module threw (the module throws the
 *      final RangeError or Error itself), or many failing calls in a row grow the
 *      module's memory or break it, so that a later valid call fails or
 *      answers wrongly
 *  E4  a public function lets a wrong type or an out-of-range value through,
 *      or refuses it with another class, or with a message that does not
 *      name the parameter (one case of each per function, table-driven)
 *  E5  load(): a bad source not a TypeError, bad bytes not refused, a failed
 *      load kept (a later load() must still work)
 * Before load() (the not-loaded Error, and the functions that need no
 * module): test/not_loaded.test.mjs, a process that never loads.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as tda from '@topolab/tda';
import { call } from '../dist/load.js';

// The module's WebAssembly.Memory, read from each instance load() creates (E3).
let wasmMemory;
const instantiate = WebAssembly.instantiate;
WebAssembly.instantiate = async (...args) => {
  const result = await instantiate.apply(WebAssembly, args);
  const instance = result instanceof WebAssembly.Instance ? result : result.instance;
  wasmMemory = Object.values(instance.exports).find((e) => e instanceof WebAssembly.Memory);
  return result;
};

await tda.load();

const cloud = (flat, d) => ({ coords: Float64Array.from(flat), d });
const coplanar = (() => {
  const flat = [];
  for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) flat.push(i, j, 0);
  return cloud(flat, 3);
})();
const sixPoints = cloud([0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 1, 1, 1, 0.3, 0.6, 0.2], 3);
const hugeWeights = [1.7e308, 0, 1.7e308, 0, 1.7e308, 0];
const notClosed = { vertices: Int32Array.of(1, 0), offsets: Uint32Array.of(0, 2), filtrations: Float64Array.of(1) };
const removesUnknown = () => [tda.insertOp(0, [], 0), tda.removeOp(3)];
/** 170 points in the unit disk: every clique of 4 is a simplex, 34.4 million in all. */
const crowd = cloud(Array.from({ length: 340 }, (_, i) => (i % 2 === 0 ? Math.cos(i) : Math.sin(i))), 2);
const TOO_LARGE = 'input too large: the flag complex would have more than 33554432 simplices (33554433 or more); lower the threshold or the simplex dimension';

/** E1: refusals by the engine, with the engine's own text. */
const REFUSED = [
  ['Rust "invalid input": persistence of a complex that is not closed', () => tda.persistence(notClosed),
    'invalid input: the complex is not closed: simplex 0 [0, 1] has the vertex 1, which is not a simplex of the complex'],
  ['C++ std::invalid_argument: a k-fold cover of coplanar points', () => tda.kFoldCoverComplex(coplanar, { k: 1 }),
    'kFoldCoverComplex: input must have full 3D affine rank (got rank 2); the order-k Delaunay mosaic is implemented for 3D only'],
  ['C++ std::invalid_argument, through xPersistence', () => tda.kFoldCoverPersistence(coplanar, { k: 1 }),
    'kFoldCoverPersistence: input must have full 3D affine rank (got rank 2); the order-k Delaunay mosaic is implemented for 3D only'],
  ['C++ std::invalid_argument: a zigzag that removes a cell not in the complex', () => tda.zigzagPersistence(removesUnknown()),
    'zigzag: operation 1 removes cell 3, which is not in the complex'],
];

// The weighted alpha builder computes weights beyond the double range
// (+-Infinity beyond the range), checked as results here.
test('E1: huge alpha weights are computed, not refused', () => {
  const values = tda.alphaComplex(sixPoints, { weights: hugeWeights }).filtrations;
  assert.ok(values.length > 0 && values.every((v) => !Number.isNaN(v)));
  assert.ok(values.includes(Infinity));
  assert.ok(tda.alphaPersistence(sixPoints, { weights: hugeWeights }).pairs.length > 0);
});

test('E1: an input the engine refuses is a RangeError with the engine\'s own message, no prefix', () => {
  for (const [what, run, message] of REFUSED) {
    assert.throws(run, (e) => {
      assert.equal(e.constructor, RangeError, `${what}: ${e.constructor.name} ${e.message}`);
      assert.equal(e.message, message, what);
      return true;
    });
  }
});

// Exactly cospherical input to the k-fold cover is refused with a RangeError.
test('E1: a k-fold cover of exactly cospherical input is refused with a RangeError', () => {
  const grid = [];
  for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) for (let l = 0; l < 5; l++) grid.push(i, j, l);
  assert.throws(() => tda.kFoldCoverComplex(cloud(grid, 3), { k: 2 }), (e) => {
    assert.match(e.message, /^kFoldCoverComplex: degenerate input: .*exactly cospherical points/);
    assert.equal(e.constructor, RangeError, `${e.constructor.name}: ${e.message}`);
    return true;
  });
});

test('E2: an engine size limit is a RangeError that says what to make smaller, without a code', () => {
  const line = (n) => cloud(Array.from({ length: n }, (_, i) => i), 1);
  const LIMITS = [
    [() => tda.ripsComplex(crowd, { maxEdgeLength: 10, maxSimplexDim: 3 }), TOO_LARGE],
    // A Rips simplex key holds the colex index of the vertices off the
    // longest edge in 32 bits: C(3000, 3) values do not fit.
    [() => tda.ripsPersistence(line(3000), { maxDim: 3, maxEdgeLength: 1.5 }),
      'input too large: 3000 points at maxDim 3: a simplex of dimension maxDim + 1 is keyed by the index of its vertices ' +
        'off its longest edge, one of C(3000, 3) values, and they do not fit in 32 bits; use fewer points or a smaller maxDim'],
    [() => tda.ripsPersistence(line(3000), { maxDim: 3, maxEdgeLength: 1.5, representatives: true }),
      'input too large: 3000 points at maxDim 3: a simplex of dimension maxDim + 1 is keyed by the index of its vertices ' +
        'off its longest edge, one of C(3000, 3) values, and they do not fit in 32 bits; use fewer points or a smaller maxDim'],
    // 16 axes of 2 pixels: 5^16 cells, past 32-bit cell positions.
    [() => tda.cubicalPersistence({ values: new Float64Array(1 << 16), shape: new Array(16).fill(2) }),
      'input too large: the cubical complex has 152587890625 cells, and cell positions are 32-bit; use a smaller image or volume'],
    [() => tda.cubicalComplex({ values: new Float64Array(1 << 16), shape: new Array(16).fill(2) }),
      'input too large: the cubical complex has 152587890625 cells, and cell positions are 32-bit; use a smaller image or volume'],
  ];
  for (const [run, message] of LIMITS) {
    assert.throws(run, (e) => {
      assert.equal(e.constructor, RangeError, `${e.constructor.name}: ${e.message}`);
      assert.equal(e.code, undefined);
      assert.equal(e.message, message);
      return true;
    });
  }
  // Under the colex limit the same points are computed.
  assert.equal(tda.ripsPersistence(line(3000), { maxDim: 2, maxEdgeLength: 1.5 }).pairs.length, 3);
  // The same input under the limit is computed.
  assert.equal(tda.ripsComplex(crowd, { maxEdgeLength: 10, maxSimplexDim: 2 }).filtrations.length, 170 + 14365 + 804440);
});

/** E3: failing calls, one of each kind, with their class and message. */
const FAILING = [
  [() => tda.persistence(notClosed), { name: 'RangeError', message: REFUSED[0][2] }],
  [() => tda.kFoldCoverComplex(coplanar, { k: 1 }), { name: 'RangeError', message: REFUSED[1][2] }],
  [() => tda.zigzagPersistence(removesUnknown()), { name: 'RangeError', message: REFUSED[3][2] }],
];

test('E3: call() hands on the very error the module threw', () => {
  let thrown = 0;
  for (const [run, want] of FAILING) {
    for (let i = 0; i < 20; i++, thrown++) assert.throws(run, want);
  }
  assert.throws(() => tda.ripsComplex(crowd, { maxEdgeLength: 10, maxSimplexDim: 3 }), { name: 'RangeError', message: TOO_LARGE });
  // A raw refusal through call(): the same object, not a copy or a wrapper.
  let inner;
  assert.throws(() => call((m) => {
    try {
      return m.persistenceFlat(notClosed.vertices, notClosed.offsets, notClosed.filtrations, 2);
    } catch (e) {
      inner = e;
      throw e;
    }
  }), (outer) => {
    assert.strictEqual(outer, inner);
    assert.equal(outer.constructor, RangeError);
    assert.equal(outer.message, REFUSED[0][2]);
    return true;
  });
  assert.ok(thrown > 0);
});

const P2 = tda.pointCloud([[0, 0], [1, 0], [0, 1], [1, 1.2]]);
const P3 = tda.pointCloud([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1.2]]);
const C = tda.flatten([{ vertices: [0], filtration: 0 }, { vertices: [1], filtration: 0 }, { vertices: [1, 0], filtration: 1 }]);
const D = { pairs: [Float64Array.of(0, 1, 0, Infinity)], scale: 'value', coeff: 2 };
const H = Float64Array.of(0, 1, 0.5, 2);
const img = { values: Float64Array.of(0, 1, 1, 2), shape: [2, 2] };
const ell = { neighbors: 3, axes: 2 };
const wing = { q: 0.5, theta: 1, normals: 2 };
const box = { stepSize: 0.25, growth: 0.5 };

/**
 * E4: per function, [the wrong type, its TypeError message] and [a value
 * out of range, its RangeError message] (null: the function has no range
 * to check). insertOp and removeOp build the operation as given; the
 * operation is checked by zigzagPersistence, which their rows call.
 */
const PRES = { xs: Float64Array.of(0), ys: Float64Array.of(0), generators: Uint32Array.of(0, 0), relations: new Uint32Array(0), offsets: Uint32Array.of(0), rows: new Uint32Array(0), degree: 0 };
const ARGUMENT_CHECKS = {
  functionRipsPresentation: [[() => tda.functionRipsPresentation(P2, 'f'), 'values must be a Float64Array or an array of numbers, got string f'],
    [() => tda.functionRipsPresentation(P2, [0, 1, 2]), 'values must have one function value per point (4), got length 3']],
  degreeRipsPresentation: [[() => tda.degreeRipsPresentation(P2, { degree: '1' }), 'degree must be a number, got string 1'],
    [() => tda.degreeRipsPresentation(P2, { maxEdgeLength: -1 }), 'maxEdgeLength must be non-negative, got -1']],
  bifiltrationPresentation: [[() => tda.bifiltrationPresentation({ dims: [0], grades: Float64Array.of(0, 0), offsets: Uint32Array.of(0, 0), facets: new Uint32Array(0) }), 'bifiltration.dims must be a Uint8Array, got an array'],
    [() => tda.bifiltrationPresentation({ dims: Uint8Array.of(0), grades: Float64Array.of(0, 0), offsets: Uint32Array.of(0, 0), facets: new Uint32Array(0) }, { degree: -1 }), 'degree must be an integer from 0 to 254, got -1']],
  bigradedBetti: [[() => tda.bigradedBetti({ ...PRES, xs: [0] }), 'presentation.xs must be a Float64Array, got an array'],
    [() => tda.bigradedBetti({ ...PRES, offsets: Uint32Array.of(1) }), 'presentation: offsets must start at 0, not decrease and end at the number of rows']],
  fiberedBarcode: [[() => tda.fiberedBarcode(PRES, { point: 3, angle: 45 }), 'line.point must be [x, y], got number 3'],
    [() => tda.fiberedBarcode(PRES, { point: [0, 0], angle: 91 }), 'line.angle must be between 0 and 90 degrees, got 91']],
  coarsenPresentation: [[() => tda.coarsenPresentation(PRES, { xbins: '2' }), 'xbins must be a number, got string 2'],
    [() => tda.coarsenPresentation(PRES, { xRange: [2, 1] }), 'xRange must have lo <= hi, got [2, 1]']],
  firepPresentation: [[() => tda.firepPresentation({ high: { grades: [0, 0], offsets: Uint32Array.of(0, 0), rows: new Uint32Array(0) }, low: { grades: Float64Array.of(0, 0), offsets: Uint32Array.of(0, 0), rows: new Uint32Array(0) }, lowRank: 0 }), 'firep.high.grades must be a Float64Array, got an array'],
    [() => tda.firepPresentation({ high: { grades: new Float64Array(0), offsets: Uint32Array.of(0), rows: new Uint32Array(0) }, low: { grades: Float64Array.of(0, 0), offsets: Uint32Array.of(0, 0), rows: new Uint32Array(0) }, lowRank: -1 }), 'firep.lowRank must be an integer from 0 to 2147483647, got -1']],
  parseRivetInput: [[() => tda.parseRivetInput(3), 'text must be a string, got number 3'],
    [() => tda.parseRivetInput('--datatype graph\n0\n'), 'line 1: --datatype must be one of "points", "points_fn", "metric", "metric_fn", "bifiltration" or "firep", got "graph"']],
  rivetPresentation: [[() => tda.rivetPresentation('--datatype metric\n0 x\nx 0\n'), 'line 2: distance must be a decimal number, got "x"'],
    [() => tda.rivetPresentation('--datatype metric\n0 1\n1 0\n', { degree: -1 }), 'degree must be an integer from 0 to 254, got -1']],
  ripsComplex: [[() => tda.ripsComplex(P2, { maxEdgeLength: '1' }), 'maxEdgeLength must be a number, got string 1'],
    [() => tda.ripsComplex(P2, { maxEdgeLength: 0 }), 'maxEdgeLength must be positive, got 0']],
  cechComplex: [[() => tda.cechComplex(P2, { maxRadius: '1' }), 'maxRadius must be a number, got string 1'],
    [() => tda.cechComplex(P2, { maxRadius: 1, maxSimplexDim: -1 }), 'maxSimplexDim must be an integer from 0 to 2147483647, got -1']],
  cechPersistence: [[() => tda.cechPersistence(P2, { maxRadius: 1, coeff: '3' }), 'coeff must be a number, got string 3'],
    [() => tda.cechPersistence(P2, { maxRadius: 1, coeff: 4 }), 'coeff must be a prime from 2 to 2147483647, got 4']],
  delaunayCechComplex: [[() => tda.delaunayCechComplex({ coords: [0, 0, 1, 1], d: 2 }, { maxRadius: 1 }), 'points.coords must be a Float64Array, got an array; pointCloud(rows) builds a point cloud from one array of numbers per point'],
    [() => tda.delaunayCechComplex(tda.pointCloud([[0, 0, 0, 0], [1, 0, 0, 0]]), { maxRadius: 1 }), 'points.d must be 1 or 2 or 3, got 4']],
  alphaComplex: [[() => tda.alphaComplex(P3, { weights: 'heavy' }), 'weights must be a Float64Array or an array of numbers, got string heavy'],
    [() => tda.alphaComplex(P3, { weights: [-1, 0, 0, 0, 0] }), 'weights[0] must be finite and non-negative, got -1']],
  alphaPersistence: [[() => tda.alphaPersistence(P3, { complex: 'yes' }), 'complex must be a boolean, got string yes'],
    [() => tda.alphaPersistence(P3, { maxSquaredRadius: -1 }), 'maxSquaredRadius must be positive, got -1']],
  chromaticAlphaComplex: [[() => tda.chromaticAlphaComplex(P2, { colors: 3 }), 'colors must be an array of unsigned integers, got number 3'],
    [() => tda.chromaticAlphaComplex(P2, { colors: [-1, 1, 0, 1] }), 'colors[0] must be an integer from 0 to 4294967295, got -1']],
  nestedAlphaComplex: [[() => tda.nestedAlphaComplex(P2, { colors: [0, 1, 2, 0], layerCount: '3' }), 'layerCount must be a number, got string 3'],
    [() => tda.nestedAlphaComplex(P2, { colors: [0, 1, 2, 0], layerCount: 2 }), 'layer index outside layer count']],
  colorSubcomplex: [[() => tda.colorSubcomplex(notClosed, [], ['red']), 'subset colour must be a number, got string red'],
    [() => tda.colorSubcomplex(notClosed, [], [0]), 'missing vertex colour']],
  coupledAlphaComplex: [[() => tda.coupledAlphaComplex(P2, { colors: 3 }), 'colors must be an array of 0s and 1s, got number 3'],
    [() => tda.coupledAlphaComplex(P2, { colors: [0, 1, 2, 0] }), 'colors[2] must be 0 or 1, got 2']],
  witnessComplex: [[() => tda.witnessComplex(P2, { landmarks: '2', maxSquaredRelaxation: 1 }), 'landmarks must be a number, got string 2'],
    [() => tda.witnessComplex(P2, { landmarks: 0, maxSquaredRelaxation: 1 }), 'landmarks must be an integer from 1 to 2147483647, got 0']],
  kFoldCoverComplex: [[() => tda.kFoldCoverComplex(P3, { k: '1' }), 'k must be a number, got string 1'],
    [() => tda.kFoldCoverComplex(P3, { k: 0 }), 'k must be an integer from 1 to 2147483647, got 0']],
  kFoldCoverPersistence: [[() => tda.kFoldCoverPersistence(P3, { k: 1, maxSquaredRadius: 'all' }), 'maxSquaredRadius must be a number, got string all'],
    [() => tda.kFoldCoverPersistence(P3, { k: 1, maxSimplexDim: 1.5 }), 'maxSimplexDim must be an integer from 0 to 2147483647, got 1.5']],
  ellipsoids: [[() => tda.ellipsoids(P2, { neighbors: 3, axes: 'round' }), "axes must be a number or 'pca', got string round"],
    [() => tda.ellipsoids(P2, { neighbors: 1, axes: 2 }), 'neighbors must be an integer from 2 to 2147483647, got 1']],
  ellipsoidRipsComplex: [[() => tda.ellipsoidRipsComplex(P2, { ...ell, maxEdgeLength: '1' }), 'maxEdgeLength must be a number, got string 1'],
    [() => tda.ellipsoidRipsComplex(P2, { neighbors: 3, axes: 0.5 }), "axes must be a finite ratio >= 1 or 'pca', got 0.5"]],
  ellipsoidRipsPersistence: [[() => tda.ellipsoidRipsPersistence(P2, { neighbors: '3', axes: 2 }), 'neighbors must be a number, got string 3'],
    [() => tda.ellipsoidRipsPersistence(P2, { ...ell, coeff: 1 }), 'coeff must be a prime from 2 to 2147483647, got 1']],
  ellipsoidCechComplex: [[() => tda.ellipsoidCechComplex(P2, { ...ell, maxRadius: '1' }), 'maxRadius must be a number, got string 1'],
    [() => tda.ellipsoidCechComplex(P2, { ...ell, maxRadius: -1 }), 'maxRadius must be positive, got -1']],
  ellipsoidCechPersistence: [[() => tda.ellipsoidCechPersistence(P2, { ...ell, maxSimplexDim: '2' }), 'maxSimplexDim must be a number, got string 2'],
    [() => tda.ellipsoidCechPersistence(P2, { ...ell, maxSimplexDim: -1 }), 'maxSimplexDim must be an integer from 0 to 2147483647, got -1']],
  wings: [[() => tda.wings(P2, { ...wing, q: '0.5' }), 'q must be a number, got string 0.5'],
    [() => tda.wings(P2, { ...wing, theta: 2 }), 'theta must lie in (0, π/2], got 2']],
  wingComplex: [[() => tda.wingComplex(P2, { ...wing, normals: 'six' }), 'normals must be a Float64Array or an array of numbers, got string six'],
    [() => tda.wingComplex(P2, { ...wing, normals: 1 }), 'normals must be an integer from 2 to 2147483647, got 1']],
  wingPersistence: [[() => tda.wingPersistence(P2, { ...wing, maxEpsilon: '1' }), 'maxEpsilon must be a number, got string 1'],
    [() => tda.wingPersistence(P2, { ...wing, maxEpsilon: 0 }), 'maxEpsilon must be positive, got 0']],
  boxFiltration: [[() => tda.boxFiltration(P2, { ...box, boxes: 1 }), 'boxes must be a boolean, got number 1'],
    [() => tda.boxFiltration(P2, { ...box, growth: 2 }), 'growth must lie in [0, 1], got 2']],
  boxFiltrationPersistence: [[() => tda.boxFiltrationPersistence(P2, { ...box, stepSize: '0.25' }), 'stepSize must be a number, got string 0.25'],
    [() => tda.boxFiltrationPersistence(P2, { ...box, stepSize: Infinity }), 'stepSize must be finite, got Infinity']],
  cubicalComplex: [[() => tda.cubicalComplex({ values: [0, 1, 1, 2], shape: [2, 2] }), 'image.values must be a Float64Array, got an array'],
    [() => tda.cubicalComplex({ values: img.values, shape: [2, 3] }), 'image.values must have one value per cell of the shape (6), got length 4']],
  persistence: [[() => tda.persistence('x'), 'complex must be a complex { vertices, offsets, filtrations } (Int32Array, Uint32Array, Float64Array or arrays of numbers), got string x'],
    [() => tda.persistence({ vertices: [0.5], offsets: [0, 1], filtrations: [0] }), 'complex.vertices[0] must be an integer from -2147483648 to 2147483647, got 0.5']],
  ripsPersistence: [[() => tda.ripsPersistence([0, 1]), 'points must be a point cloud { coords: Float64Array, d: number } or a distance matrix { distances: Float64Array }, got an array'],
    [() => tda.ripsPersistence(P2, { maxDim: 10 }), 'maxDim must be an integer from 0 to 9, got 10']],
  cubicalPersistence: [[() => tda.cubicalPersistence(img, { construction: 1 }), 'construction must be a string, got number 1'],
    [() => tda.cubicalPersistence(img, { construction: 'X' }), 'construction must be "T" or "V", got "X"']],
  zigzagPersistence: [[() => tda.zigzagPersistence('x'), 'ops must be an array of operations, got string x'],
    [() => tda.zigzagPersistence([]), 'ops must hold at least one operation']],
  insertOp: [[() => tda.zigzagPersistence([tda.insertOp('a', [], 0)]), 'ops[0].cell must be a number, got string a'],
    [() => tda.zigzagPersistence([tda.insertOp(0, [], -1)]), 'ops[0].dim must be an integer from 0 to 2147483647, got -1']],
  removeOp: [[() => tda.zigzagPersistence([tda.insertOp(0, [], 0), tda.removeOp('a')]), 'ops[1].cell must be a number, got string a'],
    [() => tda.zigzagPersistence([tda.insertOp(0, [], 0), tda.removeOp(0.5)]), 'ops[1].cell must be an integer from -2147483648 to 2147483647, got 0.5']],
  vineyard: [[() => tda.vineyard(C, 3), 'frames must be an array of value arrays (Float64Array or arrays of numbers), got number 3'],
    [() => tda.vineyard(C, [[0]]), `frames[0] must have one value per simplex (${C.filtrations.length}), got 1`]],
  cubicalVineyard: [[() => tda.cubicalVineyard([{ values: [0], shape: [1] }]), 'images[0].values must be a Float64Array, got an array'],
    [() => tda.cubicalVineyard([]), 'images must hold at least one image, got none']],
  ripsVineyard: [[() => tda.ripsVineyard([P2], { maxDim: '1' }), 'maxDim must be a number, got string 1'],
    [() => tda.ripsVineyard([P2], { maxDim: 10 }), 'maxDim must be an integer from 0 to 9, got 10']],
  volumeOptimalCycles: [[() => tda.volumeOptimalCycles(C, { dim: '0' }), 'dim must be a number, got string 0'],
    [() => tda.volumeOptimalCycles(C, { dim: 0, pair: [0, Infinity] }), 'pair[1] must be finite, got Infinity']],
  bettiNumbers: [[() => tda.bettiNumbers(D, '1'), 't must be a number, got string 1'],
    [() => tda.bettiNumbers(D, NaN), 't must not be NaN']],
  bettiCurve: [[() => tda.bettiCurve(D, 'x'), 'grid must be a Float64Array or an array of numbers, got string x'],
    [() => tda.bettiCurve(D, [0, NaN]), 'grid[1] must not be NaN']],
  persistenceLandscape: [[() => tda.persistenceLandscape(H, { grid: 'x' }), 'grid must be a Float64Array or an array of numbers, got string x'],
    [() => tda.persistenceLandscape(H, { grid: [0, 1], layers: 0 }), 'layers must be an integer from 1 to 2147483647, got 0']],
  persistenceImage: [[() => tda.persistenceImage(H, { resolution: 'big' }), 'resolution must be a positive integer or [rows, columns], got string big'],
    [() => tda.persistenceImage(H, { resolution: 4, sigma: 0 }), 'sigma must be positive, got 0']],
  diagramWasserstein: [[() => tda.diagramWasserstein(H, H, { order: '2' }), 'order must be a number, got string 2'],
    [() => tda.diagramWasserstein(H, H, { order: 0.5 }), 'order must be finite and ≥ 1, got 0.5']],
  diagramBottleneck: [[() => tda.diagramBottleneck('x', H), 'D must be a Float64Array or an array of numbers, got string x'],
    [() => tda.diagramBottleneck(Float64Array.of(2, 1), H), 'D: diagram points need birth <= death, no NaN, birth < +inf and death > -inf']],
  pointCloud: [[() => tda.pointCloud(3), 'rows must be an array of rows, got number 3'],
    [() => tda.pointCloud([]), 'rows must hold at least one point']],
  materialize: [[() => tda.materialize(3), 'materialize takes a complex, volume-optimal cycles or Rips representatives, got number 3'], null],
  flatten: [[() => tda.flatten('x'), 'simplices must be an array of { vertices, filtration }, got string x'],
    [() => tda.flatten([{ vertices: [0.5], filtration: 0 }]), 'simplices[0].vertices[0] must be an integer from -2147483648 to 2147483647, got 0.5']],
};

test('E4 (table) covers every function of the package root', () => {
  // load, unload, isLoaded and version: load's argument is E5; the others take none.
  assert.deepEqual(Object.keys(ARGUMENT_CHECKS).sort(), Object.keys(tda).filter((k) => !['load', 'unload', 'isLoaded', 'version'].includes(k)).sort());
});

for (const [name, [wrongType, outOfRange]] of Object.entries(ARGUMENT_CHECKS)) {
  test(`E4: ${name} checks its arguments`, () => {
    const [run, message] = wrongType;
    assert.throws(run, (e) => {
      assert.equal(e.constructor, TypeError, `${name}: ${e.constructor.name} ${e.message}`);
      assert.equal(e.message, message);
      return true;
    });
    if (outOfRange === null) return;
    const [runRange, rangeMessage] = outOfRange;
    assert.throws(runRange, (e) => {
      assert.equal(e.constructor, RangeError, `${name}: ${e.constructor.name} ${e.message}`);
      assert.equal(e.message, rangeMessage);
      return true;
    });
  });
}

test('E5: load() refuses a bad source with a TypeError and bad bytes, and keeps no failed load', async () => {
  // While loaded, load() returns the load already done and ignores its argument.
  await tda.load(42);
  assert.equal(tda.isLoaded(), true);
  tda.unload();
  assert.equal(tda.isLoaded(), false);
  await assert.rejects(tda.load(42), { name: 'TypeError', message: 'source must be a URL, a Request, a Response, the bytes or a WebAssembly.Module' });
  assert.equal(tda.isLoaded(), false);
  await assert.rejects(tda.load(new Uint8Array([0])), (e) => e instanceof WebAssembly.CompileError);
  assert.equal(tda.isLoaded(), false);
  assert.throws(() => tda.persistence(C), { name: 'Error', message: '@topolab/tda is not loaded: await load() first' });
  await tda.load();
  assert.equal(tda.isLoaded(), true);
  assert.deepEqual(Array.from(tda.persistence(C).pairs[0]), [0, 1, 0, Infinity]);
});

// Last: on a fresh module, and reloaded after. Repeated refusals must not
// grow memory or break the module.
test('E3: many failing calls in a row neither grow the memory nor break the module', async () => {
  tda.unload();
  await tda.load();
  try {
    const memory = wasmMemory;
    // One round first: the module starts with little memory (18 pages) and grows once for the first k-fold build;
    // what must not happen is growth per call.
    for (const [run] of FAILING) assert.throws(run);
    const before = memory.buffer.byteLength;
    const rounds = 2500;
    for (let i = 0; i < rounds; i++) {
      for (const [run, want] of FAILING) {
        let error;
        try {
          run();
        } catch (e) {
          error = e;
        }
        assert.ok(error?.name === want.name && error.message === want.message,
          `after ${i * FAILING.length} failing calls, a refused call threw ${error?.constructor.name}: ${error?.message} instead of its ${want.name}`);
      }
    }
    assert.equal(memory.buffer.byteLength, before, `the module's memory grew over ${rounds * FAILING.length} failing calls`);
    // A later valid call still works and gives the right answer.
    assert.deepEqual(Array.from(tda.persistence(C).pairs[0]), [0, 1, 0, Infinity]);
    // The loop of the four sides is born at 1.2 and filled by the shorter
    // diagonal, (1, 0)-(0, 1), at sqrt(2).
    assert.deepEqual(Array.from(tda.ripsPersistence(P2).pairs[1]), [1.2, Math.SQRT2]);
  } finally {
    tda.unload();
    await tda.load();
  }
});
