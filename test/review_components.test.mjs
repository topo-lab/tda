/**
 * Component tests for the review page's pure logic modules
 * (examples/review/lib/*.mjs). These are DOM-free by contract: importing the
 * page itself or anything DOM-touching here is a bug.
 *
 * The page computes diagrams with @topolab/tda 0.3 ({ pairs:
 * Float64Array[] }, pairs[k] = [birth, death, …], death = Infinity for an
 * essential class) and hands the barcode and the slider range the
 * { dimension, birth, death } objects diagramPairs builds from them; the
 * fixtures below are diagrams in that form.
 */

import { test } from 'node:test';
import assert from 'node:assert';

import {
  sortedFiniteSimplices,
  splitByDimension,
  visibleCount,
  bucketize,
  displayMaxFiltration,
} from '../examples/review/lib/filtration.mjs';
import {
  dataBounds,
  fitTransform,
  kSubsetBarycenter,
  mosaicVertexPositions,
  estimateNormals2D,
} from '../examples/review/lib/geometry.mjs';
import { barcodeLayout, cursorX, diagramPairs } from '../examples/review/lib/barcode.mjs';
import {
  IDENTITY3,
  matMul3,
  applyMat3,
  rotationX,
  rotationY,
  dragRotate,
  orthoProject,
  fitView,
} from '../examples/review/lib/project3d.mjs';

const S = (filtration, ...vertices) => ({ vertices, filtration });
/** A diagram as persistence() returns it, from one [birth, death, …] list per dimension. */
const D = (...perDimension) => ({ pairs: perDimension.map((p) => Float64Array.from(p)), scale: 'value', coeff: 2 });

// ---------------------------------------------------------------- filtration

test('sortedFiniteSimplices drops non-finite filtrations and sorts by (filtration, dim)', () => {
  const input = [S(0.5, 0, 1), S(Infinity, 2, 3), S(0.1, 0), S(0.5, 0), S(NaN, 4), S(0, 1)];
  const out = sortedFiniteSimplices(input);
  assert.deepStrictEqual(out.map((s) => s.filtration), [0, 0.1, 0.5, 0.5]);
  // Equal filtration: lower dimension first (the vertex before the edge).
  assert.deepStrictEqual(out[2].vertices, [0]);
  assert.deepStrictEqual(out[3].vertices, [0, 1]);
  assert.strictEqual(input.length, 6, 'input must not be mutated');
});

test('splitByDimension groups by simplex dimension and drops above maxDim', () => {
  const out = splitByDimension([S(0, 0), S(0.2, 0, 1), S(0.3, 0, 1, 2), S(0.4, 0, 1, 2, 3)], 2);
  assert.strictEqual(out[0].length, 1);
  assert.strictEqual(out[1].length, 1);
  assert.strictEqual(out[2].length, 1);
  assert.strictEqual(out[3], undefined, 'tetrahedra must be dropped from render layers');
});

test('visibleCount is an exact upper-bound binary search', () => {
  const arr = [S(0, 0), S(0.1, 1), S(0.1, 2), S(0.5, 3), S(1, 4)];
  assert.strictEqual(visibleCount(arr, -1), 0);
  assert.strictEqual(visibleCount(arr, 0), 1);
  assert.strictEqual(visibleCount(arr, 0.1), 3, 'ties are all included');
  assert.strictEqual(visibleCount(arr, 0.4999), 3);
  assert.strictEqual(visibleCount(arr, 2), 5);
  assert.strictEqual(visibleCount([], 1), 0);
});

test('bucketize covers every simplex once and never splits equal filtrations', () => {
  const arr = [];
  for (let i = 0; i < 100; i++) arr.push(S(Math.floor(i / 10), i)); // runs of 10 equal values
  const buckets = bucketize(arr, 15); // target size 7 < run length 10 forces extension
  assert.ok(buckets.length > 0);
  assert.strictEqual(buckets[0].start, 0);
  assert.strictEqual(buckets[buckets.length - 1].end, 100);
  for (let i = 1; i < buckets.length; i++) {
    assert.strictEqual(buckets[i].start, buckets[i - 1].end, 'buckets must be contiguous');
    assert.notStrictEqual(
      arr[buckets[i].start].filtration,
      arr[buckets[i].start - 1].filtration,
      'a bucket boundary must not split an equal-filtration run',
    );
  }
  for (const b of buckets) {
    assert.strictEqual(b.maxFiltration, arr[b.end - 1].filtration);
  }
  assert.deepStrictEqual(bucketize([], 10), []);
});

test('bucket visibility rule agrees with visibleCount at every bucket edge', () => {
  const arr = [];
  for (let i = 0; i < 57; i++) arr.push(S(i * 0.01, i));
  const buckets = bucketize(arr, 9);
  for (const b of buckets) {
    const vis = visibleCount(arr, b.maxFiltration);
    assert.ok(vis >= b.end, 'bucket fully visible exactly when maxFiltration <= t');
  }
});

test('displayMaxFiltration returns the max finite filtration in the normal case', () => {
  const arr = sortedFiniteSimplices([S(0, 0), S(0.5, 0, 1), S(2, 0, 1, 2)]);
  assert.strictEqual(displayMaxFiltration(arr, []), 2);
});

test('displayMaxFiltration guards against the alpha near-degenerate tail', () => {
  // 200 simplices under 1.0, one absurd finite outlier (as sphere_3d alpha
  // really produces: max 7e7 vs p90 0.88). The guard must fall back to the
  // persistence range, not hand the slider a 7e7 axis.
  const arr = [];
  for (let i = 0; i < 200; i++) arr.push(S(i / 200, i));
  arr.push(S(7e7, 0, 1, 2, 3));
  const sorted = sortedFiniteSimplices(arr);
  const pairs = diagramPairs(D(
    [0, Infinity], // essential: must not poison the max
    [0.1, 0.6],
    [0.05, 0.9],
  ));
  const dm = displayMaxFiltration(sorted, pairs);
  assert.ok(Math.abs(dm - 1.15 * 0.9) < 1e-12, `expected 1.035, got ${dm}`);
  // 0.2's essential death (null) is still read the same way.
  assert.strictEqual(displayMaxFiltration(sorted, pairs.map((p) => (p.death === Infinity ? { ...p, death: null } : p))), dm);
});

test('displayMaxFiltration handles empty and degenerate inputs', () => {
  assert.strictEqual(displayMaxFiltration([], []), 1);
  assert.strictEqual(displayMaxFiltration([S(0, 0)], []), 1);
});

// ------------------------------------------------------------------ geometry

test('dataBounds finds per-axis extrema of a flat array', () => {
  const b = dataBounds([0, 10, -1, 3, 4, -2], 2);
  assert.deepStrictEqual(b.min, [-1, -2]);
  assert.deepStrictEqual(b.max, [4, 10]);
});

test('fitTransform preserves aspect ratio, centers, and flips y', () => {
  const b = { min: [-2, -1], max: [2, 1] };
  const tf = fitTransform(b, 200, 200, 10);
  // Wider than tall: x span (4) limits the scale.
  assert.ok(Math.abs(tf.scale - 180 / 4) < 1e-12);
  // Data center lands on the pixel center.
  assert.ok(Math.abs(tf.ox + tf.scale * 0 - 100) < 1e-9);
  assert.ok(Math.abs(tf.oy - tf.scale * 0 - 100) < 1e-9);
  // y flip: larger data y means smaller pixel y.
  const topPy = tf.oy - tf.scale * b.max[1];
  const botPy = tf.oy - tf.scale * b.min[1];
  assert.ok(topPy < botPy);
});

test('kSubsetBarycenter averages the subset coordinates', () => {
  const pts = [0, 0, 0, 6, 0, 0, 0, 3, 0]; // three 3D points
  assert.deepStrictEqual(kSubsetBarycenter([0, 1], pts, 3), [3, 0, 0]);
  assert.deepStrictEqual(kSubsetBarycenter([0, 1, 2], pts, 3), [2, 1, 0]);
  assert.deepStrictEqual(kSubsetBarycenter([2], pts, 3), [0, 3, 0]);
});

test('mosaicVertexPositions maps every k-subset to its barycenter', () => {
  const pts = [0, 0, 0, 2, 0, 0, 0, 4, 0];
  const flat = mosaicVertexPositions([[0, 1], [1, 2]], pts, 3);
  assert.deepStrictEqual(flat, [1, 0, 0, 1, 2, 0]);
});

test('estimateNormals2D: collinear cloud gets the perpendicular normal', () => {
  const pts = [];
  for (let i = 0; i < 10; i++) pts.push(i, 0); // points along the x axis
  const n = estimateNormals2D(pts, 4);
  for (let i = 0; i < 10; i++) {
    assert.ok(Math.abs(n[2 * i]) < 1e-9, 'normal x must vanish on a horizontal line');
    assert.ok(Math.abs(Math.abs(n[2 * i + 1]) - 1) < 1e-9, 'normal must be unit');
  }
});

test('estimateNormals2D: circle sample gets near-radial normals', () => {
  const pts = [];
  const N = 40;
  for (let i = 0; i < N; i++) {
    const a = (2 * Math.PI * i) / N;
    pts.push(Math.cos(a), Math.sin(a));
  }
  const n = estimateNormals2D(pts, 6);
  for (let i = 0; i < N; i++) {
    const dot = Math.abs(n[2 * i] * pts[2 * i] + n[2 * i + 1] * pts[2 * i + 1]);
    assert.ok(dot > 0.98, `normal ${i} should be near radial, |dot|=${dot}`);
    const len = Math.hypot(n[2 * i], n[2 * i + 1]);
    assert.ok(Math.abs(len - 1) < 1e-9);
  }
});

// ------------------------------------------------------------------- barcode

test('diagramPairs lists a diagram as { dimension, birth, death }, dimension by dimension, in order', () => {
  const pairs = diagramPairs(D([0, Infinity, 0, 1], [0.25, 0.75, 0.5, Infinity], []));
  assert.deepStrictEqual(pairs, [
    { dimension: 0, birth: 0, death: Infinity },
    { dimension: 0, birth: 0, death: 1 },
    { dimension: 1, birth: 0.25, death: 0.75 },
    { dimension: 1, birth: 0.5, death: Infinity },
  ]);
  assert.deepStrictEqual(diagramPairs(D()), []);
});

test('barcodeLayout maps births/deaths to pixels and flags essentials', () => {
  const pairs = diagramPairs(D(
    [0, 1],
    [0.5, Infinity, 0.25, 0.75], // the first is essential
  ));
  const { bars, dimRows, hidden } = barcodeLayout(pairs, [0, 1], 1, 100, 60, 22);
  assert.strictEqual(bars.length, 3);
  const h0 = bars.filter((b) => b.dim === 0);
  assert.strictEqual(h0.length, 1);
  assert.strictEqual(h0[0].x1, 0);
  assert.strictEqual(h0[0].x2, 100);
  const ess = bars.find((b) => b.essential);
  assert.ok(ess, 'an infinite death must become an essential bar');
  assert.strictEqual(ess.x2, 100, 'essential bars run to the right edge');
  assert.strictEqual(ess.death, null);
  const finiteH1 = bars.find((b) => b.dim === 1 && !b.essential);
  assert.ok(Math.abs(finiteH1.x1 - 25) < 1e-9);
  assert.ok(Math.abs(finiteH1.x2 - 75) < 1e-9);
  // Rows: strictly increasing y, dim blocks in requested order.
  for (let i = 1; i < bars.length; i++) assert.ok(bars[i].y > bars[i - 1].y);
  assert.deepStrictEqual(dimRows.map((r) => r.dim), [0, 1]);
  assert.deepStrictEqual(hidden, { 0: 0, 1: 0 });
  // 0.2's essential death (null) lays out the same.
  const legacy = pairs.map((p) => (p.death === Infinity ? { ...p, death: null } : p));
  assert.deepStrictEqual(barcodeLayout(legacy, [0, 1], 1, 100, 60, 22).bars, bars);
});

test('barcodeLayout keeps the longest bars and counts the hidden rest', () => {
  const h0 = [];
  for (let i = 0; i < 50; i++) h0.push(0, 0.01 + i * 0.001);
  h0.push(0, 0.9); // the star of the show
  const { bars, hidden } = barcodeLayout(diagramPairs(D(h0)), [0], 1, 100, 40, 10);
  assert.strictEqual(bars.length, 10);
  assert.strictEqual(hidden[0], 41);
  assert.ok(bars.some((b) => Math.abs(b.x2 - 90) < 1e-9), 'the longest bar must survive the cap');
});

test('barcodeLayout drops zero-length pairs and clamps beyond displayMax', () => {
  const pairs = diagramPairs(D(
    [],
    [
      0.3, 0.3, // zero-length noise
      0.2, 5, // dies past the display range
    ],
  ));
  const { bars, hidden } = barcodeLayout(pairs, [1], 1, 100, 40, 22);
  assert.strictEqual(bars.length, 1);
  assert.strictEqual(hidden[1], 1);
  assert.strictEqual(bars[0].x2, 100, 'deaths past displayMax clamp to the edge');
  assert.strictEqual(bars[0].essential, false);
});

test('cursorX maps and clamps the cursor position', () => {
  assert.strictEqual(cursorX(0.5, 2, 100), 25);
  assert.strictEqual(cursorX(-1, 2, 100), 0);
  assert.strictEqual(cursorX(5, 2, 100), 100);
  assert.strictEqual(cursorX(1, 0, 100), 0);
});

// ----------------------------------------------------------------- project3d

test('matMul3 with the identity is a no-op', () => {
  const m = rotationX(0.7);
  assert.deepStrictEqual(matMul3(IDENTITY3, m), m);
  assert.deepStrictEqual(matMul3(m, [...IDENTITY3]), m);
});

test('rotationY(pi/2) sends +x to -z and rotationX(pi/2) sends +y to +z', () => {
  const [x1, y1, z1] = applyMat3(rotationY(Math.PI / 2), 1, 0, 0);
  assert.ok(Math.abs(x1) < 1e-12 && Math.abs(y1) < 1e-12 && Math.abs(z1 + 1) < 1e-12);
  const [x2, y2, z2] = applyMat3(rotationX(Math.PI / 2), 0, 1, 0);
  assert.ok(Math.abs(x2) < 1e-12 && Math.abs(y2) < 1e-12 && Math.abs(z2 - 1) < 1e-12);
});

test('dragRotate keeps the rotation orthonormal over many drags', () => {
  let rot = IDENTITY3;
  for (let i = 0; i < 500; i++) rot = dragRotate(rot, (i % 7) - 3, (i % 5) - 2);
  // R * R^T must be the identity.
  const rt = [rot[0], rot[3], rot[6], rot[1], rot[4], rot[7], rot[2], rot[5], rot[8]];
  const prod = matMul3(rot, rt);
  for (let i = 0; i < 9; i++) {
    assert.ok(Math.abs(prod[i] - IDENTITY3[i]) < 1e-9, `R*R^T drifted at ${i}: ${prod[i]}`);
  }
});

test('orthoProject centers the view center and flips screen y', () => {
  const view = { center: [1, 2, 3], scale: 10, cx: 50, cy: 40 };
  const c = orthoProject(1, 2, 3, IDENTITY3, view);
  assert.strictEqual(c.x, 50);
  assert.strictEqual(c.y, 40);
  const up = orthoProject(1, 3, 3, IDENTITY3, view); // +1 in data y
  assert.strictEqual(up.y, 30, 'larger data y must be higher on screen (smaller y)');
  assert.strictEqual(up.x, 50);
});

test('fitView keeps every corner inside the canvas under any rotation', () => {
  const bounds = { min: [-1, -2, -0.5], max: [3, 1, 0.5] };
  const view = fitView(bounds, 300, 200, 10);
  // The half-diagonal is the largest possible rotated extent from the center.
  let halfDiag = 0;
  for (let a = 0; a < 3; a++) {
    const h = (bounds.max[a] - bounds.min[a]) / 2;
    halfDiag += h * h;
  }
  halfDiag = Math.sqrt(halfDiag);
  assert.ok(view.scale * halfDiag <= 100 - 10 + 1e-9);
  // A corner, rotated arbitrarily, stays inside the canvas.
  let rot = dragRotate(dragRotate(IDENTITY3, 123, 45), -67, 89);
  const p = orthoProject(bounds.max[0], bounds.max[1], bounds.max[2], rot, view);
  assert.ok(p.x >= 0 && p.x <= 300 && p.y >= 0 && p.y <= 200);
});

test('vertical samples have horizontal normals, even at the end of the line', () => {
  assert.deepEqual([...estimateNormals2D([2,0, 2,1, 2,2], 3)], [1,0,1,0,1,0]);
});

test('a single point and zero-length bars leave finite, empty plotting rows', () => {
  const p = fitView({ min: [2,3,4], max: [2,3,4] }, 100, 80);
  assert.deepEqual(p.center, [2,3,4]);
  assert.ok(Number.isFinite(p.scale) && p.scale > 0);
  const row = barcodeLayout([{ dimension: 0, birth: 0, death: 0 }], [0], 0, 40, 12);
  assert.deepEqual(row.bars, []);
  assert.equal(row.hidden[0], 1);
  assert.equal(row.rowH, 12);
  const essential = barcodeLayout([{ dimension: 0, birth: -1, death: Infinity }], [0], 0, 40, 12);
  assert.equal(essential.bars[0].x1, 0);
  assert.equal(essential.bars[0].x2, 40);
  const values = Array.from({length: 101}, () => ({filtration: 1}));
  values.push({filtration: 1000});
  assert.equal(displayMaxFiltration(values, []), 1000);
});

test('nearest-neighbour PCA normals survive overflow of the unscaled covariance determinant',()=>{
  for(const scale of [1e90,1e200]){
    const points=[-scale,-scale,0,0,scale,scale];
    const normals=estimateNormals2D(points,3);
    for(let i=0;i<normals.length;i+=2){
      assert.ok(Math.abs(normals[i]-Math.SQRT1_2)<1e-12);
      assert.ok(Math.abs(normals[i+1]+Math.SQRT1_2)<1e-12);
    }
  }
});
