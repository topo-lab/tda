import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { test } from 'node:test';
import * as tda from '../dist/index.js';
import * as ladder from '../dist/ladder.js';
import { notNaN } from '../dist/check.js';
import { diagramOf } from '../dist/diagram_of.js';

test('pointCloud identifies malformed rows before copying coordinates', () => {
  assert.throws(() => tda.pointCloud([1]), /rows\[0\] must be an array/);
  assert.throws(() => tda.pointCloud([[]]), /at least one coordinate/);
  assert.throws(() => tda.pointCloud([[0], null]), /rows\[1\] must be an array/);
  assert.throws(() => tda.pointCloud([[0], [1, 2]]), /2 coordinates/);
});

test('a scalar cutoff may be infinite but not NaN', () => {
  assert.equal(notNaN(Infinity, 'cutoff'), Infinity);
  assert.throws(() => notNaN(NaN, 'cutoff'), /cutoff/);
  assert.throws(() => notNaN('3', 'cutoff'), TypeError);
});

test('the diagram preserves empty degrees below the highest pair', () => {
  const d = diagramOf(Float64Array.of(2, 1, 3, 0, 0, Infinity, 2, 2, 4), 0, 'value', 2);
  assert.deepEqual(d.pairs.map(p => [...p]), [[0, Infinity], [], [1, 3, 2, 4]]);
});

test('loads from file without getBuiltinModule and from a Request after unload', async () => {
  const file = new URL('../dist/tda.wasm', import.meta.url);
  const get = process.getBuiltinModule;
  try {
    process.getBuiltinModule = undefined;
    await tda.load(file);
    assert.ok(tda.isLoaded());
  } finally {
    process.getBuiltinModule = get;
    tda.unload();
  }
  const url = URL.createObjectURL(new Blob([await readFile(file)], { type: 'application/wasm' }));
  try {
    await tda.load(new Request(url));
    const d = tda.ripsPersistence(tda.pointCloud([[0], [2]]));
    assert.deepEqual([...d.pairs[0]], [0, 2, 0, Infinity]);
  } finally {
    URL.revokeObjectURL(url);
    tda.unload();
  }
});

for (const [name, api] of [['root', tda], ['ladder', ladder]]) {
  test(name + ' unload between a successful load and its queued consumer cancels only the consumer', async () => {
    const first = api.load();
    const done = first.then(() => api.unload());
    const waiting = api.load(Uint8Array.of(0));
    await assert.rejects(waiting, /unload/);
    await done;
    assert.equal(api.isLoaded(), false);
  });
}

test('invalid grid, cloud, offsets and volume pair do not reach the engine', async () => {
  await tda.load();
  try {
    assert.throws(() => tda.alphaComplex(null), /point cloud/);
    assert.throws(() => tda.cubicalComplex(null), /image/);
    assert.throws(() => tda.cubicalComplex({ values: Float64Array.of(1), shape: 1 }), /shape/);
    const simplex = { vertices: [0], offsets: [0, 1], filtrations: [0] };
    for (const offset of [-1, 2 ** 32, 0.5]) {
      assert.throws(() => tda.persistence({ ...simplex, offsets: [0, offset] }), /offsets\[1\]/);
    }
    assert.throws(() => tda.volumeOptimalCycles(simplex, { dim: 0, pair: [0] }), /pair/);
  } finally {
    tda.unload();
  }
});

test('degree Rips agrees for coordinates and distances, including a cutoff tie', async () => {
  await tda.load();
  try {
    const points = tda.pointCloud([[0], [1], [3]]);
    const matrix = { distances: Float64Array.of(0, 1, 3, 1, 0, 2, 3, 2, 0) };
    const opts = { degree: 0, maxEdgeLength: 2 };
    const p = tda.degreeRipsPresentation(matrix, opts);
    assert.deepEqual(p, tda.degreeRipsPresentation(points, opts));
    assert.ok(p.generators.length > 0);
    const { degree, ...ungraded } = p;
    assert.equal(tda.coarsenPresentation(ungraded).degree, 0);
    assert.throws(() => tda.fiberedBarcode(p, { point: [0, 0], direction: [1] }), /direction/);
    assert.throws(() => tda.firepPresentation(null), /firep/);
  } finally {
    tda.unload();
  }
});

test('FIRep with one unpaired generator preserves requested degree', async () => {
  await tda.load();
  try {
    const high = { grades: new Float64Array(), offsets: Uint32Array.of(0), rows: new Uint32Array() };
    const low = { grades: Float64Array.of(0, 0), offsets: Uint32Array.of(0, 0), rows: new Uint32Array() };
    const input = { high, low, lowRank: 0 };
    for (const [options, degree] of [[undefined, 1], [{ degree: 3 }, 3]]) {
      const p = tda.firepPresentation(input, options);
      assert.equal(p.degree, degree);
      assert.deepEqual([...p.generators], [0, 0]);
    }
  } finally {
    tda.unload();
  }
});

test('connected diagrams preserve line segments with negative multiplicity and validate row metadata', async () => {
  await ladder.load();
  try {
    const a = { n: 2, dim: 0, coeff: 2, intervals: [{ upper: [1, 2], lower: [1, 2] }],
      deltaTilde: Int32Array.of(-1) };
    const meta = { title: 'Signed line segment', provenance: 'Interval input' };
    const cpd = ladder.connectedPersistenceDiagram(a, meta);
    assert.equal(cpd.lineSegments[0].multiplicity, -1);
    assert.match(cpd.lineSegments[0].note, /negative/);
    assert.throws(() => ladder.connectedPersistenceDiagram(null, meta), /approximation/);
    assert.throws(() => ladder.connectedPersistenceDiagram({ ...a, intervals: null }, meta), /intervals/);
    assert.throws(() => ladder.connectedPersistenceDiagram(a, { ...meta, rows: [] }), /meta.rows/);
  } finally {
    ladder.unload();
  }
});

test('a trapping instance retires its arrangement even if an earlier cleanup throws', async () => {
  const { augmentedArrangement } = await import('../dist/experimental.js');
  const { onUnload } = await import('../dist/load.js');
  const { trappingExport } = await import('./trapping-export.mjs');
  const bytes = await readFile(new URL('../dist/tda.wasm', import.meta.url));
  await tda.load(trappingExport(bytes, 'ripsPersistenceFlat'));
  try {
    let trapped;
    onUnload(flag => {
      trapped = flag;
      throw new Error('cleanup failed');
    });
    const points = tda.pointCloud([[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0.5]]);
    const p = tda.functionRipsPresentation(points, [0, 0, 0, 0, 1]);
    const handle = augmentedArrangement(p);
    assert.equal(handle.disposed, false);
    assert.throws(() => tda.ripsPersistence(points), /internal WebAssembly trap/);
    assert.equal(trapped, true);
    assert.equal(handle.disposed, true);
    assert.throws(() => handle.fiberedBarcode([]), /disposed/);
    handle.dispose();
    assert.equal(tda.cubicalPersistence({ values: Float64Array.of(0), shape: [1] }).pairs[0][1], Infinity);
  } finally {
    tda.unload();
  }
});
