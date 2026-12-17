/**
 * The `minPersistence` option of every function that returns a persistence
 * diagram (GUDHI's `min_persistence`): a finite pair is kept only when
 * `death - birth > minPersistence`, essential pairs always; the default 0
 * changes nothing; representatives and volume-optimal cycles lose exactly
 * the entries of the pairs left out.
 */
import { test } from 'node:test';
import assert from 'node:assert';
import * as tda from '@topolab/tda';

await tda.load();

const { pointCloud, insertOp, removeOp } = tda;

/** A triangular lattice, 4 × 4: equal edges in exact geometry, one ulp apart in doubles. */
const TRIANGULAR = [];
for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) TRIANGULAR.push([i + j / 2, (j * Math.sqrt(3)) / 2]);

/** A face-centred cubic crystal, 2 × 2 × 2 cells of side 0.37 (32 points). */
const FCC = [];
for (let x = 0; x < 2; x++)
  for (let y = 0; y < 2; y++)
    for (let z = 0; z < 2; z++)
      for (const o of [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])
        FCC.push([0.37 * (x + o[0]), 0.37 * (y + o[1]), 0.37 * (z + o[2])]);

let seed = 20261012n;
const random = () => {
  seed = (seed * 6364136223846793005n + 1442695040888963407n) & ((1n << 64n) - 1n);
  return Number(seed >> 11n) / 2 ** 53;
};
const RANDOM3 = pointCloud(Array.from({ length: 24 }, () => [random(), random(), random()]));
const RANDOM2 = pointCloud(Array.from({ length: 12 }, () => [random(), random()]));
const SQUARE2 = pointCloud([[0, 0], [1, 0], [1, 1], [0, 1]]);
const IMAGE = Float64Array.from({ length: 64 }, () => random());

/** The pairs of a diagram as `[k, birth, death]` triples. */
const triples = (pairs) => pairs.flatMap((p, k) => Array.from({ length: p.length / 2 }, (_, i) => [k, p[2 * i], p[2 * i + 1]]));
const lengths = (p) => Array.from({ length: p.length / 2 }, (_, i) => p[2 * i + 1] - p[2 * i]);
/** `pairs` without the finite pairs of length `<= m`, in the same order. */
const expectedPairs = (pairs, m) =>
  pairs.map((p) => {
    const out = [];
    for (let i = 0; i < p.length; i += 2) if (p[i + 1] === Infinity || p[i + 1] - p[i] > m) out.push(p[i], p[i + 1]);
    return Float64Array.from(out);
  });
/** Byte-for-byte equality of two results of typed arrays (NaN and -0 included). */
function assertSameBytes(a, b, path = 'result') {
  if (ArrayBuffer.isView(a)) {
    assert.ok(ArrayBuffer.isView(b) && a.constructor === b.constructor, `${path}: ${a.constructor.name}`);
    assert.deepStrictEqual(
      Buffer.from(a.buffer, a.byteOffset, a.byteLength),
      Buffer.from(b.buffer, b.byteOffset, b.byteLength),
      `${path} differs`
    );
  } else if (a !== null && typeof a === 'object') {
    assert.deepStrictEqual(Object.keys(a).sort(), Object.keys(b).sort(), `${path}: keys`);
    for (const key of Object.keys(a)) assertSameBytes(a[key], b[key], `${path}.${key}`);
  } else {
    assert.ok(Object.is(a, b), `${path}: ${a} !== ${b}`);
  }
}

/** A complex of two vertices (0 and `b`) joined by an edge at `d`: one H0 pair [b, d]. */
const twoVertices = (b, d) => ({ vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [0, b, d] });

/** Every function that returns a diagram, as `(minPersistence options) => result`. */
const CALLS = {
  persistence: (o) => tda.persistence(tda.alphaComplex(RANDOM3), o),
  ripsPersistence: (o) => tda.ripsPersistence(RANDOM3, { maxDim: 2, ...o }),
  'ripsPersistence (distances)': (o) => {
    const n = 12;
    const distances = new Float64Array(n * n);
    for (let i = 0; i < n; i++)
      for (let j = 0; j < n; j++)
        distances[i * n + j] = Math.hypot(RANDOM2.coords[2 * i] - RANDOM2.coords[2 * j], RANDOM2.coords[2 * i + 1] - RANDOM2.coords[2 * j + 1]);
    return tda.ripsPersistence({ distances }, o);
  },
  'ripsPersistence (cycles)': (o) => tda.ripsPersistence(RANDOM3, { maxDim: 2, representatives: true, ...o }),
  'ripsPersistence (cocycles)': (o) => tda.ripsPersistence(RANDOM3, { representatives: { kind: 'cocycles' }, ...o }),
  alphaPersistence: (o) => tda.alphaPersistence(RANDOM3, { complex: true, ...o }),
  cechPersistence: (o) => tda.cechPersistence(RANDOM2, { maxRadius: 0.5, ...o }),
  orderKDelaunayMosaicPersistence: (o) => tda.orderKDelaunayMosaicPersistence(RANDOM3, { k: 2, maxSquaredRadius: 1, ...o }),
  ripsTypeEllipsoidPersistence: (o) => tda.ripsTypeEllipsoidPersistence(RANDOM3, { neighbors: 4, axes: 2, maxFiltration: 2, ...o }),
  ellipsoidalCechPersistence: (o) => tda.ellipsoidalCechPersistence(RANDOM3, { neighbors: 4, axes: 2, maxRadius: 1, ...o }),
  wingPersistence: (o) => tda.wingPersistence(SQUARE2, { q: 0.3, theta: Math.PI / 4, normals: 3, maxSimplexDim: 2, ...o }),
  boxFiltrationPersistence: (o) => tda.boxFiltrationPersistence(RANDOM2, { stepSize: 0.05, weight: 0.5, boxes: true, complex: true, ...o }),
  cubicalPersistence: (o) =>
    tda.cubicalPersistence({ values: IMAGE, shape: [8, 8] }, o),
  'cubicalPersistence (V)': (o) =>
    tda.cubicalPersistence({ values: Float64Array.from({ length: 64 }, (_, i) => Math.sin(i * 1.7)), shape: [8, 8] }, { construction: 'V', ...o }),
  'cubicalPersistence (4 axes)': (o) =>
    tda.cubicalPersistence({ values: Float64Array.from({ length: 81 }, (_, i) => Math.cos(i * 2.3)), shape: [3, 3, 3, 3] }, o)
};

test('every …Persistence export is covered here', () => {
  const exported = Object.keys(tda).filter((name) => name.endsWith('Persistence'));
  const covered = new Set([...Object.keys(CALLS).map((name) => name.split(' ')[0]), 'zigzagPersistence']);
  assert.deepStrictEqual(exported.filter((name) => !covered.has(name)), []);
});

test('the default is minPersistence 0, and 0 leaves every result byte-identical', () => {
  for (const [name, call] of Object.entries(CALLS)) {
    const before = call({});
    assertSameBytes(call({ minPersistence: 0 }), before, name);
    assertSameBytes(call({ minPersistence: undefined }), before, name);
    assertSameBytes(call({ minPersistence: -0 }), before, name);
  }
  const ops = [insertOp(0, [], 0, 0), insertOp(1, [], 0, 1), insertOp(2, [0, 1], 1, 2), removeOp(2, 3)];
  assertSameBytes(tda.zigzagPersistence(ops, { minPersistence: 0 }), tda.zigzagPersistence(ops), 'zigzagPersistence');
  const alpha = tda.alphaComplex(RANDOM3);
  assertSameBytes(tda.volumeOptimalCycles(alpha, { dim: 2, minPersistence: 0 }), tda.volumeOptimalCycles(alpha, { dim: 2 }), 'volumeOptimalCycles');
});

test('each function drops exactly the finite pairs of length <= minPersistence, in order', () => {
  for (const [name, call] of Object.entries(CALLS)) {
    const before = call({});
    const all = before.pairs.flatMap(lengths).filter((l) => l !== Infinity).sort((a, b) => a - b);
    assert.ok(all.length >= 2, `${name}: a test input with finite pairs`);
    for (const m of [all[0], all[Math.floor(all.length / 2)], all[all.length - 1], Number.MAX_VALUE]) {
      const after = call({ minPersistence: m });
      assert.deepStrictEqual(after.pairs, expectedPairs(before.pairs, m), `${name} at ${m}`);
      assert.strictEqual(after.scale, before.scale);
      assert.strictEqual(after.coeff, before.coeff);
      if (before.complex) assertSameBytes(after.complex, before.complex, `${name}.complex`);
    }
  }
});

test('the comparison is strict: a pair exactly minPersistence long is left out', () => {
  const D = (m) => tda.persistence(twoVertices(0.25, 0.75), m === undefined ? {} : { minPersistence: m }).pairs[0];
  assert.deepStrictEqual(Array.from(D()), [0.25, 0.75, 0, Infinity]);
  assert.deepStrictEqual(Array.from(D(0.4999999999)), [0.25, 0.75, 0, Infinity]);
  assert.deepStrictEqual(Array.from(D(0.5)), [0, Infinity]);
});

test('essential pairs survive any threshold', () => {
  for (const [name, call] of Object.entries(CALLS)) {
    const before = call({});
    const after = call({ minPersistence: Number.MAX_VALUE });
    const essential = (pairs) => triples(pairs).filter(([, , d]) => d === Infinity);
    assert.deepStrictEqual(essential(after.pairs), essential(before.pairs), name);
    assert.deepStrictEqual(triples(after.pairs).filter(([, , d]) => d !== Infinity), [], name);
  }
  // A class born at -Infinity and dying at a finite value is infinitely long, so kept.
  const both = { vertices: [0, 1, 0, 1], offsets: [0, 1, 2, 4], filtrations: [-Infinity, -Infinity, 1] };
  const D = tda.persistence(both, { minPersistence: Number.MAX_VALUE });
  assert.deepStrictEqual(Array.from(D.pairs[0]), [-Infinity, 1, -Infinity, Infinity]);
});

test('a triangular lattice has ulp-length Rips bars by default and none with minPersistence 1e-12', () => {
  const before = tda.ripsPersistence(pointCloud(TRIANGULAR), { maxDim: 1 });
  const h1 = lengths(before.pairs[1]);
  assert.strictEqual(h1.length, 3);
  for (const l of h1) assert.ok(l > 0 && l <= 2 * Number.EPSILON, `H1 bar of length ${l}`);
  const after = tda.ripsPersistence(pointCloud(TRIANGULAR), { maxDim: 1, minPersistence: 1e-12 });
  assert.strictEqual(after.pairs[1].length, 0);
  assert.deepStrictEqual(after.pairs[0], before.pairs[0]);
});

test('an FCC crystal has twelve ulp-length H1 Rips bars by default and none with minPersistence 1e-12', () => {
  const before = tda.ripsPersistence(pointCloud(FCC), { maxDim: 2 });
  const h1 = lengths(before.pairs[1]);
  assert.strictEqual(h1.length, 12);
  for (const l of h1) assert.ok(l > 0 && l < 1e-15, `H1 bar of length ${l}`);
  const after = tda.ripsPersistence(pointCloud(FCC), { maxDim: 2, minPersistence: 1e-12 });
  assert.strictEqual(after.pairs[1].length, 0);
  assert.deepStrictEqual(after.pairs[0], before.pairs[0]);
  assert.deepStrictEqual(after.pairs[2], before.pairs[2]);
  assert.strictEqual(after.pairs[2].length / 2, 4);
});

test('a rounding tie gives an ulp-length bar in persistence and cubicalPersistence, gone at 1e-12', () => {
  const tie = 0.1 + 0.2; // 0.30000000000000004, one ulp above 0.3
  assert.deepStrictEqual(Array.from(tda.persistence(twoVertices(0.3, tie)).pairs[0]), [0.3, tie, 0, Infinity]);
  assert.deepStrictEqual(Array.from(tda.persistence(twoVertices(0.3, tie), { minPersistence: 1e-12 }).pairs[0]), [0, Infinity]);
  const image = { values: Float64Array.of(0, tie, 0.3), shape: [1, 3] };
  assert.deepStrictEqual(Array.from(tda.cubicalPersistence(image).pairs[0]).sort(), [0, 0.3, tie, Infinity].sort());
  assert.deepStrictEqual(Array.from(tda.cubicalPersistence(image, { minPersistence: 1e-12 }).pairs[0]), [0, Infinity]);
});

/** Representative `i` of `reps` as plain data (its pair and its simplices). */
function representative(reps, pairs, i) {
  const s0 = reps.simplexOffsets[i];
  const s1 = reps.simplexOffsets[i + 1];
  const p = pairs[reps.dims[i]];
  return {
    dim: reps.dims[i],
    birth: reps.births[i],
    death: reps.deaths[i],
    pair: [p[2 * reps.pairIndex[i]], p[2 * reps.pairIndex[i] + 1]],
    coefficients: Array.from(reps.coefficients.subarray(s0, s1)),
    vertices: Array.from(reps.vertices.subarray(reps.vertexOffsets[i], reps.vertexOffsets[i + 1]))
  };
}

test('Rips representatives stay aligned with the pairs that are kept', () => {
  for (const [input, base] of [
    [pointCloud(TRIANGULAR), { maxDim: 1 }],
    [pointCloud(FCC), { maxDim: 2 }],
    [RANDOM3, { maxDim: 2 }]
  ]) {
    for (const kind of ['cycles', 'cocycles']) {
      const before = tda.ripsPersistence(input, { ...base, representatives: { kind } });
      const finite = before.pairs.flatMap(lengths).filter((l) => l !== Infinity).sort((a, b) => a - b);
      for (const m of [1e-12, finite[Math.floor(finite.length / 2)], Number.MAX_VALUE]) {
        const after = tda.ripsPersistence(input, { ...base, representatives: { kind }, minPersistence: m });
        const reps = after.representatives;
        assert.deepStrictEqual(after.pairs, expectedPairs(before.pairs, m));
        const count = reps.dims.length;
        for (const key of ['pairIndex', 'births', 'deaths']) assert.strictEqual(reps[key].length, count);
        assert.strictEqual(reps.simplexOffsets.length, count + 1);
        assert.strictEqual(reps.vertexOffsets.length, count + 1);
        assert.strictEqual(reps.simplexOffsets[count], reps.coefficients.length);
        assert.strictEqual(reps.vertexOffsets[count], reps.vertices.length);
        const kept = [];
        for (let i = 0; i < before.representatives.dims.length; i++) {
          const r = representative(before.representatives, before.pairs, i);
          if (r.death === Infinity || r.death - r.birth > m) kept.push(r);
        }
        const got = Array.from({ length: count }, (_, i) => representative(reps, after.pairs, i));
        for (const r of got) assert.deepStrictEqual(r.pair, [r.birth, r.death], 'pairIndex points at its own pair');
        const strip = ({ pair, ...rest }) => rest;
        assert.deepStrictEqual(got.map(strip), kept.map(strip), `${kind} at ${m}`);
      }
    }
  }
});

test('the triangular lattice keeps its 15 H0 cycles and loses its 3 ulp H1 cycles at 1e-12', () => {
  const before = tda.ripsPersistence(pointCloud(TRIANGULAR), { maxDim: 1, representatives: true });
  const after = tda.ripsPersistence(pointCloud(TRIANGULAR), { maxDim: 1, representatives: true, minPersistence: 1e-12 });
  assert.deepStrictEqual(Array.from(before.representatives.dims).filter((d) => d === 1).length, 3);
  assert.deepStrictEqual(Array.from(after.representatives.dims), new Array(15).fill(0));
});

test('volume-optimal cycles drop the results of the pairs left out, and keep the rest aligned', () => {
  const alpha = tda.alphaComplex(RANDOM3);
  {
    const dim = 2;
    const before = tda.volumeOptimalCycles(alpha, { dim });
    const all = Array.from(before.births, (b, r) => before.deaths[r] - b).sort((a, b) => a - b);
    assert.ok(all.length >= 2);
    for (const m of [all[0], all[Math.floor(all.length / 2)], Number.MAX_VALUE]) {
      const after = tda.volumeOptimalCycles(alpha, { dim, minPersistence: m });
      const rows = (c, r) => ({
        birth: c.births[r],
        death: c.deaths[r],
        found: c.found[r],
        volume: Array.from(c.volumeVertices.subarray(c.volumeOffsets[r] * (dim + 2), c.volumeOffsets[r + 1] * (dim + 2))),
        boundary: Array.from(c.boundaryVertices.subarray(c.boundaryOffsets[r] * (dim + 1), c.boundaryOffsets[r + 1] * (dim + 1))),
        cycle: Array.from(c.cycleVertices.subarray(c.cycleVertexOffsets[r], c.cycleVertexOffsets[r + 1]))
      });
      const expected = Array.from(before.births, (_, r) => rows(before, r)).filter((r) => r.death - r.birth > m);
      const count = after.births.length;
      assert.strictEqual(after.dim, dim);
      for (const key of ['deaths', 'found']) assert.strictEqual(after[key].length, count);
      for (const key of ['volumeOffsets', 'boundaryOffsets', 'cycleVertexOffsets']) assert.strictEqual(after[key].length, count + 1);
      assert.strictEqual(after.volumeOffsets[count] * (dim + 2), after.volumeVertices.length);
      assert.strictEqual(after.boundaryOffsets[count] * (dim + 1), after.boundaryVertices.length);
      assert.strictEqual(after.cycleVertexOffsets[count], after.cycleVertices.length);
      assert.deepStrictEqual(Array.from({ length: count }, (_, r) => rows(after, r)), expected, `dim ${dim} at ${m}`);
    }
  }
});

test('volumeOptimalCycles with `pair` answers that pair whatever minPersistence is', () => {
  const alpha = tda.alphaComplex(RANDOM3);
  const all = tda.volumeOptimalCycles(alpha, { dim: 2 });
  const pair = [all.births[0], all.deaths[0]];
  assertSameBytes(
    tda.volumeOptimalCycles(alpha, { dim: 2, pair, minPersistence: Number.MAX_VALUE }),
    tda.volumeOptimalCycles(alpha, { dim: 2, pair })
  );
});

test('zigzag with values: minPersistence measures the bars on the values; indexPairs stay whole', () => {
  const tie = 0.1 + 0.2;
  // H0: vertex 1 is born at 0.3 and merges at 0.1 + 0.2, one ulp later;
  // vertex 3 merges at 2.5, and the removal of that edge at 4 splits it off again.
  const ops = [
    insertOp(0, [], 0, 0),
    insertOp(1, [], 0, 0.3),
    insertOp(2, [0, 1], 1, tie),
    insertOp(3, [], 0, 1),
    insertOp(4, [0, 3], 1, 2.5),
    removeOp(4, 4)
  ];
  const before = tda.zigzagPersistence(ops);
  const sorted = (p) => triples([p]).map(([, b, d]) => [b, d]).sort((x, y) => x[0] - y[0] || x[1] - y[1]);
  assert.deepStrictEqual(sorted(before.pairs[0]), [[0, Infinity], [0.3, tie], [1, 2.5], [4, Infinity]]);
  const after = tda.zigzagPersistence(ops, { minPersistence: 1e-12 });
  assert.deepStrictEqual(sorted(after.pairs[0]), [[0, Infinity], [1, 2.5], [4, Infinity]]);
  assertSameBytes(after.indexPairs, before.indexPairs, 'indexPairs');
  const wide = tda.zigzagPersistence(ops, { minPersistence: 1.5 });
  assert.deepStrictEqual(wide.pairs, expectedPairs(before.pairs, 1.5));
  assert.deepStrictEqual(sorted(wide.pairs[0]), [[0, Infinity], [4, Infinity]]);
  assertSameBytes(wide.indexPairs, before.indexPairs, 'indexPairs');
});

test('zigzag without values: minPersistence measures the bars in operations', () => {
  const ops = [insertOp(0, [], 0), insertOp(1, [], 0), insertOp(2, [0, 1], 1), insertOp(3, [], 0), insertOp(4, [0, 3], 1), removeOp(4)];
  const before = tda.zigzagPersistence(ops);
  assert.strictEqual(before.pairs, undefined);
  const lens = before.indexPairs.flatMap(lengths).filter((l) => l !== Infinity).sort();
  assert.deepStrictEqual(lens, [1, 1]);
  assertSameBytes(tda.zigzagPersistence(ops, { minPersistence: 0.5 }), before);
  const after = tda.zigzagPersistence(ops, { minPersistence: 1 });
  assert.deepStrictEqual(after.indexPairs, expectedPairs(before.indexPairs, 1));
  assert.deepStrictEqual(triples(after.indexPairs).filter(([, , d]) => d !== Infinity), []);
  assert.strictEqual(after.pairs, undefined);
});

test('zigzag options must be an object', () => {
  const ops = [insertOp(0, [], 0)];
  assert.throws(() => tda.zigzagPersistence(ops, 1e-12), { name: 'TypeError', message: /opts must be an object/ });
});

test('an invalid minPersistence is refused, naming it', () => {
  const zigzag = (o) => tda.zigzagPersistence([insertOp(0, [], 0)], o);
  const voc = (o) => tda.volumeOptimalCycles(tda.alphaComplex(RANDOM3), { dim: 2, ...o });
  const all = { ...CALLS, zigzagPersistence: zigzag, volumeOptimalCycles: voc };
  for (const [name, call] of Object.entries(all)) {
    for (const bad of [-1, -1e-300, NaN, Infinity, -Infinity]) {
      assert.throws(() => call({ minPersistence: bad }), { name: 'RangeError', message: /^minPersistence must be a finite non-negative number, got / }, `${name}: ${bad}`);
    }
    for (const bad of ['1e-12', null, true, 1n, [0]]) {
      assert.throws(() => call({ minPersistence: bad }), { name: 'TypeError', message: /^minPersistence must be a number, got / }, `${name}: ${String(bad)}`);
    }
  }
});
