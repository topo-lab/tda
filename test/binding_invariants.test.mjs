// Exercise the adapter's alternate wire formats and defensive checks at
// the Wasm boundary. Node restores each mock when its test finishes.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as tda from '../dist/index.js';
import * as ladder from '../dist/ladder.js';
import { module as engine } from '../dist/load.js';
import { Cl4Decomposition, ClnCatalogue } from '../dist/ladder/tda_ladder.js';

test('a pipeline without simplex buffers still returns valid empty CSR', async t => {
  await tda.load();
  t.after(tda.unload);
  t.mock.method(engine(), 'cechPipeline', () => ({ empty: true }));
  const d = tda.cechPersistence(tda.pointCloud([[0], [1]]), { maxRadius: 1, complex: true });
  assert.ok(d.pairs.every(p => p.length === 0));
  assert.deepEqual(d.complex.offsets, Uint32Array.of(0));
  assert.deepEqual(tda.materialize(d.complex), []);
});

test('k-fold mosaic offsets take precedence over the fixed width', async t => {
  await tda.load();
  t.after(tda.unload);
  const points = tda.pointCloud([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]);
  const reference = tda.orderKDelaunayMosaic(points, { k: 1 });
  const build = engine().orderKDelaunayMosaicFlat;
  t.mock.method(engine(), 'orderKDelaunayMosaicFlat', (...args) => {
    const raw = build(...args);
    const offsets = Uint32Array.from({ length: raw.mosaicCount + 1 }, (_, i) => i * raw.mosaicWidth);
    return { ...raw, mosaicOffsets: offsets, mosaicWidth: undefined };
  });
  assert.deepEqual(tda.orderKDelaunayMosaic(points, { k: 1 }), reference);
});

test('wing geometry refuses a provenance code outside the protocol', async t => {
  await tda.load();
  t.after(tda.unload);
  const fit = engine().computeWingGeometry;
  t.mock.method(engine(), 'computeWingGeometry', (...args) => {
    const data = fit(...args);
    data[4] = 4;
    return data;
  });
  const points = tda.pointCloud([[0, 0], [1, 0], [0, 1]]);
  assert.throws(() => tda.wings(points, { q: 0.5, theta: 1, normals: 2 }), /unknown normal provenance code 4/);
});

test('a decomposition cannot discard multiplicity in a padded column', async t => {
  await ladder.load();
  t.after(ladder.unload);
  const valid = new Set(ladder.clnCatalogue(2).map(x => x.cl4Index));
  const proto = Cl4Decomposition.prototype;
  const read = Object.getOwnPropertyDescriptor(proto, 'multiplicities').get;
  t.mock.getter(proto, 'multiplicities', function () {
    const counts = read.call(this);
    counts[counts.findIndex((_, i) => !valid.has(i))]++;
    return counts;
  });
  const f = { n: 2, simplices: [[0]], lower: [1], upper: [1] };
  assert.throws(() => ladder.decomposeCL4(f, { dim: 0 }), /padded columns/);
});

for (const ErrorClass of [WebAssembly.RuntimeError, RangeError]) {
  test('ladder ownership after a catalogue read throws ' + ErrorClass.name, async t => {
    await ladder.load();
    t.after(ladder.unload);
    const proto = ClnCatalogue.prototype;
    const free = t.mock.method(proto, 'free');
    const disarm = t.mock.method(proto, '__destroy_into_raw');
    const problem = new ErrorClass('catalogue read failed');
    const getter = t.mock.getter(proto, 'names', () => { throw problem; });
    assert.throws(() => ladder.clnCatalogue(2), error => error === problem);
    // Even an ordinary free disarms the finalizer. A trap must only
    // disarm it, since calling back into the damaged instance is unsafe.
    assert.equal(disarm.mock.callCount(), 1);
    assert.equal(free.mock.callCount(), ErrorClass === WebAssembly.RuntimeError ? 0 : 1);
    getter.mock.restore();
    assert.equal(ladder.clnCatalogue(2).length, 11);
  });
}
