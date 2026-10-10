/**
 * Every result is plain data (row g9): typed arrays, numbers, strings,
 * booleans and arrays or objects of them, with no methods and no getters,
 * so it survives postMessage and structuredClone whole.
 *
 * FAILURE LIST, written before the tests:
 *  P1 a result with a method, a getter or a class instance (0.2's
 *     ComplexHandle): structuredClone drops or refuses it
 *  P2 a typed array that is a view of wasm memory: a later call or unload
 *     would change or detach it
 *  P3 a result field the clone loses (a non-enumerable or inherited one)
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as tda from '@topolab/tda-wasm';
import * as ladder from '@topolab/tda-wasm/ladder';
import { mapper } from '@topolab/tda-wasm/mapper';

await tda.load();
await ladder.load();

/** Every value reachable from `v` is plain data: no functions, no accessors, only plain prototypes. */
function assertPlain(v, path) {
  if (v === null || ['number', 'string', 'boolean', 'undefined'].includes(typeof v)) return;
  assert.notEqual(typeof v, 'function', `${path} is a function`);
  if (ArrayBuffer.isView(v)) {
    // P2: not a view of the module's memory (the wasm heap is far larger than any result here)
    assert.equal(v.buffer.byteLength < 1 << 24, true, `${path} may be a view of wasm memory`);
    return;
  }
  const proto = Object.getPrototypeOf(v);
  assert.ok(proto === Object.prototype || proto === Array.prototype, `${path} has prototype ${proto?.constructor?.name}`);
  for (const key of Reflect.ownKeys(v)) {
    const d = Object.getOwnPropertyDescriptor(v, key);
    assert.ok(!d.get && !d.set, `${path}.${String(key)} is an accessor`);
    if (Array.isArray(v) && key === 'length') continue;
    assert.ok(d.enumerable, `${path}.${String(key)} is not enumerable`);
    assertPlain(d.value, `${path}.${String(key)}`);
  }
}

function roundTrip(name, result) {
  assertPlain(result, name);
  assert.deepStrictEqual(structuredClone(result), result, `${name} does not survive structuredClone`);
}

const circle = (n, r = 1) => tda.pointCloud(Array.from({ length: n }, (_, i) => [r * Math.cos((2 * Math.PI * i) / n), r * Math.sin((2 * Math.PI * i) / n)]));
const cloud3 = (n, seed = 7) => {
  let s = seed;
  const next = () => ((s = (s * 1103515245 + 12345) % 2147483648) / 2147483648);
  return { coords: Float64Array.from({ length: 3 * n }, next), d: 3 };
};

test('complexes, diagrams and every builder result are plain data (P1, P3)', () => {
  const pts = circle(12);
  const p3 = cloud3(20);
  roundTrip('ripsComplex', tda.ripsComplex(pts, { maxEdgeLength: 1, maxSimplexDim: 2 }));
  roundTrip('ripsPersistence', tda.ripsPersistence(pts));
  roundTrip('ripsPersistence representatives', tda.ripsPersistence(pts, { representatives: { kind: 'cocycles' } }));
  roundTrip('cechComplex', tda.cechComplex(pts, { maxRadius: 0.6, maxSimplexDim: 2 }));
  roundTrip('cechPersistence', tda.cechPersistence(pts, { maxRadius: 2, complex: true }));
  roundTrip('delaunayCechComplex', tda.delaunayCechComplex(pts, { maxRadius: Infinity }));
  roundTrip('alphaPersistence', tda.alphaPersistence(p3, { complex: true }));
  roundTrip('coupledAlphaComplex', tda.coupledAlphaComplex(circle(6), { colors: [0, 1, 0, 1, 0, 1] }));
  roundTrip('witnessComplex', tda.witnessComplex(p3, { landmarks: 6, maxSquaredRelaxation: 0.1 }));
  roundTrip('kFoldCoverPersistence', tda.kFoldCoverPersistence(p3, { k: 2, complex: true }));
  roundTrip('ellipsoidRipsPersistence', tda.ellipsoidRipsPersistence(pts, { neighbors: 3, axes: 2, complex: true }));
  roundTrip('ellipsoidCechComplex', tda.ellipsoidCechComplex(pts, { neighbors: 3, axes: 2, maxRadius: 0.5 }));
  roundTrip('ellipsoids', tda.ellipsoids(pts, { neighbors: 3, axes: 2 }));
  roundTrip('wingPersistence', tda.wingPersistence(pts, { q: 0.5, theta: 1, normals: 3, complex: true }));
  roundTrip('wings', tda.wings(pts, { q: 0.5, theta: 1, normals: 3 }));
  roundTrip('boxFiltrationPersistence', tda.boxFiltrationPersistence(pts, { stepSize: 0.25, growth: 0.5, boxes: true, complex: true }));
  const image = { values: Float64Array.from({ length: 12 }, (_, i) => (i * 7) % 5), shape: [3, 4] };
  roundTrip('cubicalComplex', tda.cubicalComplex(image));
  roundTrip('cubicalPersistence', tda.cubicalPersistence(image));
  roundTrip('zigzagPersistence', tda.zigzagPersistence([tda.insertOp(0, [], 0, 0), tda.insertOp(1, [], 0, 1), tda.removeOp(1, 2)]));
  const A = tda.alphaPersistence(p3, { complex: true });
  roundTrip('volumeOptimalCycles', tda.volumeOptimalCycles(A.complex, { dim: 2 }));
  roundTrip('materialize', tda.materialize(A.complex));
  roundTrip('bettiCurve', tda.bettiCurve(A, [0, 0.01, 0.1]));
  roundTrip('persistenceLandscape', tda.persistenceLandscape(A.pairs[1], { grid: [0, 0.01], layers: 2 }));
  roundTrip('persistenceImage', tda.persistenceImage(A.pairs[1], { resolution: [3, 4] }));
  roundTrip('diagramWasserstein', tda.diagramWasserstein(A.pairs[1], A.pairs[1], { order: 1 }));
  roundTrip('diagramBottleneck', tda.diagramBottleneck(A.pairs[0], A.pairs[0]));
});

test('ladder and Mapper results are plain data', () => {
  const hollow = { n: 2, simplices: [[0], [1], [2], [0, 1], [1, 2], [0, 2], [0, 1, 2]], lower: [1, 1, 1, 1, 1, 1, 0], upper: [1, 1, 1, 1, 1, 1, 2] };
  const approx = ladder.intervalApproximation(hollow, { dim: 1 });
  roundTrip('intervalApproximation', approx);
  roundTrip('connectedPersistenceDiagram', ladder.connectedPersistenceDiagram(approx, { title: 't', provenance: 'p' }));
  roundTrip('decomposeCL4', ladder.decomposeCL4(hollow, { dim: 1 }));
  roundTrip('ripsThinningLadder', ladder.ripsThinningLadder(circle(6), { keep: [1, 0, 1, 0, 1, 0], edgeLengths: [0.6, 1.2] }));
  roundTrip(
    'mapper',
    mapper(circle(12), { filter: { method: 'coordinate', axis: 0 }, cover: { intervals: 3, overlap: 0.3 }, cluster: { method: 'threshold_components', epsilon: 0.6 } })
  );
});

test('results are copies: unload() leaves them intact (P2)', async () => {
  const D = tda.ripsPersistence(circle(8));
  const C = tda.alphaComplex(cloud3(10));
  const before = [Array.from(D.pairs[1]), Array.from(C.filtrations)];
  tda.unload();
  assert.deepEqual([Array.from(D.pairs[1]), Array.from(C.filtrations)], before);
  await tda.load();
});
