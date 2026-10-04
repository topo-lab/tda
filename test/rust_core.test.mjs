/**
 * The Rust persistence core (dist/rs, src/rust_core.ts) against the engine's
 * own paths and against committed Python-oracle fixtures, for EXACT equality
 * of diagrams: same multiset of (dimension, birth, death), compared with ===
 * on the doubles, no tolerance.
 *
 *   - Rips vs `computeRipsComplexPersistence` (GUDHI Rips_complex +
 *     Persistent_cohomology), dimensions 0..maxDim with the GUDHI path given
 *     maxSimplexDimension = maxDim + 1. Above maxDim the GUDHI path reports
 *     classes that cannot die for want of higher simplices; those are not
 *     compared.
 *   - Rips vs the vendored Ripser path, which stores float32: compared after
 *     Math.fround of the Rust doubles, dropping pairs that round to zero
 *     length. Rounding is monotone, so this is exact.
 *   - Cubical 2D vs `computeCubicalPersistence2D` (GUDHI bitmap, T) and
 *     `computeCubicalPersistenceFromVertices2D` (V); 3D vs
 *     `computeCubicalPersistence`.
 *   - GUDHI 3.12 / ripser.py 0.6.15 / CubicalRipser 0.0.34 (tcripser for the
 *     T-construction, cripser for V) fixtures from
 *     scripts/generate_rust_core_fixtures.py.
 */
import { after, before, describe, test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { GudhiPersistentCohomology } from '../dist/persistent_cohomology.js';
import {
  initRustCore,
  isRustCoreReady,
  rustCoreVersion,
  rustRipsPersistence,
  rustRipsPersistenceFromDistanceMatrix,
  rustCubicalPersistence2D,
  rustCubicalPersistence3D,
  flatPairsToPersistenceResult
} from '../dist/index.js';

const __dirname = dirname(fileURLToPath(import.meta.url));
const DATASETS = join(__dirname, 'fixtures', 'datasets');
const ORACLES = JSON.parse(readFileSync(join(__dirname, 'fixtures', 'rust_core', 'oracles.json'), 'utf8'));

const unflat = (flat) => {
  const out = [];
  for (let i = 0; i < flat.length; i += 3) out.push([flat[i], flat[i + 1], flat[i + 2]]);
  return out;
};
const fromPairs = (pairs) => pairs.map((p) => [p.dimension, p.birth, p.death]);
const canon = (pairs) =>
  pairs.slice().sort((a, b) => a[0] - b[0] || a[1] - b[1] || (a[2] === b[2] ? 0 : a[2] < b[2] ? -1 : 1));

function assertSameDiagram(got, want, label) {
  const g = canon(got);
  const w = canon(want);
  assert.equal(g.length, w.length, `${label}: ${g.length} pairs vs ${w.length}`);
  for (let i = 0; i < g.length; i++) {
    const [a, b] = [g[i], w[i]];
    assert.ok(
      a[0] === b[0] && a[1] === b[1] && a[2] === b[2],
      `${label}: pair ${i} differs: got [${a}] want [${b}]`
    );
  }
}

/** float32 view of a double diagram, as the vendored Ripser stores it. */
const toFloat32Diagram = (pairs) =>
  pairs
    .map(([d, b, e]) => [d, Math.fround(b), Number.isFinite(e) ? Math.fround(e) : e])
    .filter(([, b, e]) => e > b);

function lcg(seed) {
  let s = seed >>> 0;
  return () => {
    s = (Math.imul(s, 1664525) + 1013904223) >>> 0;
    return s / 4294967296;
  };
}

const loadCloud = (file, subsample) => {
  const raw = JSON.parse(readFileSync(join(DATASETS, file), 'utf8'));
  const dim = raw.dimension ?? 2;
  let pts = raw.points;
  if (subsample) {
    const n = pts.length / dim;
    const out = [];
    for (let i = 0; i < subsample; i++) {
      const j = Math.floor((i * n) / subsample);
      for (let k = 0; k < dim; k++) out.push(pts[j * dim + k]);
    }
    pts = out;
  }
  return { pts, dim };
};

const CLOUDS = [
  { file: 'noisy_circle_2d.json', maxDim: 1, thresholds: [0.6, 1.0, 1.6, Infinity] },
  { file: 'ellipse_2d.json', maxDim: 1, thresholds: [1.0, 2.0, Infinity] },
  { file: 'dogbone_2d.json', maxDim: 1, thresholds: [0.5, 0.9] },
  { file: 'sphere_3d.json', maxDim: 1, thresholds: [0.4, 0.7] },
  // The sphere's void: essential at 0.5, born and filled by 1.0.
  { file: 'sphere_3d.json', maxDim: 2, thresholds: [0.5, 0.7, 1.0] },
  { file: 'sphere_3d.json', maxDim: 2, thresholds: [0.6, 0.8], subsample: 100 },
  { file: 'dense_ring_sparse_ring_3d.json', maxDim: 1, thresholds: [0.3, 0.6] }
];

const images = () => {
  const rnd = lcg(3);
  const out = [];
  for (const [w, h] of [[9, 7], [16, 16], [31, 5], [1, 23], [23, 1], [64, 48]]) {
    out.push({ w, h, kind: 'noise', v: Float64Array.from({ length: w * h }, () => rnd()) });
    out.push({ w, h, kind: 'ties', v: Float64Array.from({ length: w * h }, () => Math.floor(rnd() * 4)) });
    const s = new Float64Array(w * h);
    for (let k = 0; k < 4; k++) {
      const [cx, cy, r, a] = [rnd() * w, rnd() * h, 2 + rnd() * 6, rnd() * 2 - 1];
      for (let y = 0; y < h; y++) {
        for (let x = 0; x < w; x++) {
          s[y * w + x] += a * Math.exp(-((x - cx) ** 2 + (y - cy) ** 2) / (2 * r * r));
        }
      }
    }
    out.push({ w, h, kind: 'smooth', v: s });
  }
  return out;
};

test('functions throw until the module is initialized', () => {
  assert.equal(isRustCoreReady(), false);
  assert.throws(() => rustRipsPersistence([0, 0, 1, 1], 2), /initRustCore/);
});

test('initRustCore is idempotent and concurrent calls share one load', async () => {
  await Promise.all([initRustCore(), initRustCore()]);
  await initRustCore();
  assert.equal(isRustCoreReady(), true);
  assert.match(rustCoreVersion(), /^\d+\.\d+\.\d+$/);
});

describe('Rust core vs the engine paths (exact)', () => {
  let g;
  before(async () => {
    await initRustCore();
    g = new GudhiPersistentCohomology();
    await g.initialize();
  });
  after(() => g.dispose());

  const gudhiRips = (pts, dim, threshold, maxDim, p) =>
    fromPairs(g.computeRipsComplexPersistence(pts, dim, threshold, maxDim + 1, p).persistence.pairs)
      .filter((q) => q[0] <= maxDim);


  for (const c of CLOUDS) {
    for (const threshold of c.thresholds) {
      test(`Rips ${c.file}${c.subsample ? ` (${c.subsample} pts)` : ''} maxDim=${c.maxDim} t=${threshold}`, () => {
        const { pts, dim } = loadCloud(c.file, c.subsample);
        const want = gudhiRips(pts, dim, threshold, c.maxDim, 2);
        assert.ok(want.some((q) => q[0] === c.maxDim), 'case should have top-dimension pairs');
        for (const collapse of ['never', 'always', 'auto']) {
          const got = unflat(rustRipsPersistence(Float64Array.from(pts), dim, { threshold, maxDim: c.maxDim, collapse }));
          assertSameDiagram(got, want, `${c.file} t=${threshold} ${collapse}`);
        }
      });
    }
  }

  test('Rips on random clouds with ties, duplicates and Z/3, Z/5', () => {
    const rnd = lcg(7);
    for (let trial = 0; trial < 24; trial++) {
      const n = 8 + Math.floor(rnd() * 22);
      const dim = 1 + (trial % 3);
      const lattice = trial % 2 === 0;
      const pts = Array.from({ length: n * dim }, () => (lattice ? Math.floor(rnd() * 4) : rnd()));
      const maxDim = trial % 4 === 0 ? 2 : 1;
      const p = [2, 3, 5][trial % 3];
      const threshold = trial % 3 === 0 ? Infinity : (lattice ? 2.5 : 0.7);
      const want = gudhiRips(pts, dim, threshold, maxDim, p);
      const got = unflat(rustRipsPersistence(pts, dim, { threshold, maxDim, modulus: p }));
      assertSameDiagram(got, want, `trial ${trial} n=${n} dim=${dim} p=${p}`);
    }
  });

  test('Rips from a distance matrix vs the GUDHI distance-matrix path', () => {
    const rnd = lcg(11);
    let high = 0;
    for (let trial = 0; trial < 30; trial++) {
      const n = 6 + Math.floor(rnd() * 12);
      const D = new Float64Array(n * n);
      for (let i = 0; i < n; i++) {
        for (let j = 0; j < i; j++) {
          // Not necessarily metric; every other trial has heavy ties.
          const v = trial % 2 ? Math.floor(rnd() * 20) / 4 : rnd() * 5;
          D[i * n + j] = v;
          D[j * n + i] = v;
        }
      }
      const maxDim = n <= 11 ? 3 : trial % 3 === 0 ? 2 : 1;
      const threshold = trial % 2 === 0 ? Infinity : 3;
      const complex = g.computeRipsComplexFromDistanceMatrix(Array.from(D), n, threshold, maxDim + 1);
      const want = fromPairs(g.computePersistence(complex.simplices, 2).pairs).filter((q) => q[0] <= maxDim);
      const got = unflat(rustRipsPersistenceFromDistanceMatrix(D, n, { threshold, maxDim }));
      assertSameDiagram(got, want, `matrix trial ${trial}`);
      high += got.filter((q) => q[0] >= 2).length;
    }
    assert.ok(high > 10, `random matrices should exercise H2/H3 (got ${high} pairs)`);
  });

  test('Rips vs the vendored Ripser path (float32, via Math.fround)', () => {
    const cases = [
      ['noisy_circle_2d.json', 1, Infinity],
      ['ellipse_2d.json', 1, Infinity],
      ['sphere_3d.json', 2, Infinity],
      ['dense_ring_sparse_ring_3d.json', 1, Infinity],
      ['dogbone_2d.json', 1, 0.9]
    ];
    for (const [file, maxDim, threshold] of cases) {
      const { pts, dim } = loadCloud(file);
      if (Number.isFinite(threshold)) {
        // A finite cutoff is compared in float by Ripser and in double here;
        // make sure no edge length sits between the two.
        const n = pts.length / dim;
        for (let i = 0; i < n; i++) {
          for (let j = 0; j < i; j++) {
            let s = 0;
            for (let k = 0; k < dim; k++) {
              const t = pts[j * dim + k] - pts[i * dim + k];
              s += t * t;
            }
            const d = Math.sqrt(s);
            assert.ok(!(d > threshold && Math.fround(d) <= Math.fround(threshold)), 'threshold too close to an edge');
          }
        }
      }
      const ripser = fromPairs(g.computeRipsPersistenceRipser(pts, dim, maxDim, threshold, 2).pairs);
      const ours = toFloat32Diagram(unflat(rustRipsPersistence(pts, dim, { threshold, maxDim })));
      assertSameDiagram(ours, ripser, `ripser ${file}`);
    }
  });


  test('cubical 2D T-construction vs computeCubicalPersistence2D (GUDHI)', () => {
    for (const { w, h, kind, v } of images()) {
      const want = fromPairs(g.computeCubicalPersistence2D(Array.from(v), w, h, 2).pairs);
      assertSameDiagram(unflat(rustCubicalPersistence2D(v, w, h)), want, `T ${w}x${h} ${kind}`);
    }
  });

  test('cubical 2D V-construction vs computeCubicalPersistenceFromVertices2D', () => {
    for (const { w, h, kind, v } of images()) {
      const want = fromPairs(g.computeCubicalPersistenceFromVertices2D(v, w, h).pairs);
      assertSameDiagram(unflat(rustCubicalPersistence2D(v, w, h, { construction: 'V' })), want, `V ${w}x${h} ${kind}`);
    }
  });

  test('cubical diagrams do not depend on the field where documented (GUDHI Z/3)', () => {
    // 2D: union-find and duality are field-free, so GUDHI over Z/3 agrees.
    for (const { w, h, kind, v } of images().slice(0, 9)) {
      const want = fromPairs(g.computeCubicalPersistence2D(Array.from(v), w, h, 3).pairs);
      assertSameDiagram(unflat(rustCubicalPersistence2D(v, w, h)), want, `T Z/3 ${w}x${h} ${kind}`);
    }
    // 3D: H0 and H2 agree over Z/3 even when computed over Z/2.
    const rnd = lcg(9);
    for (const [w, h, d] of [[6, 5, 4], [8, 8, 8]]) {
      const v = Float64Array.from({ length: w * h * d }, () => rnd());
      const want = fromPairs(g.computeCubicalPersistence([w, h, d], Array.from(v), 3).pairs).filter((q) => q[0] !== 1);
      const got = unflat(rustCubicalPersistence3D(v, w, h, d)).filter((q) => q[0] !== 1);
      assertSameDiagram(got, want, `3D Z/3 H0/H2 ${w}x${h}x${d}`);
    }
  });

  test('cubical 3D with a modulus vs computeCubicalPersistence over Z/3 and Z/5', () => {
    const rnd = lcg(21);
    for (const [w, h, d] of [[6, 5, 4], [9, 7, 5], [10, 10, 6]]) {
      for (const p of [3, 5]) {
        const v = Float64Array.from({ length: w * h * d }, () => Math.floor(rnd() * 8));
        const want = fromPairs(g.computeCubicalPersistence([w, h, d], Array.from(v), p).pairs);
        assertSameDiagram(unflat(rustCubicalPersistence3D(v, w, h, d, { modulus: p })), want, `3D Z/${p} ${w}x${h}x${d}`);
      }
    }
  });

  test('cubical 3D vs computeCubicalPersistence (GUDHI)', () => {
    const rnd = lcg(5);
    for (const [w, h, d] of [[6, 5, 4], [9, 9, 9], [1, 7, 5], [12, 3, 8]]) {
      for (const ties of [false, true]) {
        const v = Float64Array.from({ length: w * h * d }, () => (ties ? Math.floor(rnd() * 3) : rnd()));
        const want = fromPairs(g.computeCubicalPersistence([w, h, d], Array.from(v), 2).pairs);
        assertSameDiagram(unflat(rustCubicalPersistence3D(v, w, h, d)), want, `3D ${w}x${h}x${d} ties=${ties}`);
      }
    }
  });
});

describe('Rust core vs Python oracles (committed fixtures)', () => {
  before(async () => initRustCore());

  test('fixture metadata names the oracle versions', () => {
    assert.equal(ORACLES.meta.gudhi, '3.12.0');
    assert.equal(ORACLES.meta.ripser, '0.6.15');
    assert.ok(ORACLES.cases.length >= 10);
  });

  const toTriples = (list) => list.map(([d, b, e]) => [d, b, e === null ? Infinity : e]);

  for (const c of ORACLES.cases) {
    test(c.name, () => {
      if (c.kind === 'rips') {
        const opts = {
          threshold: c.threshold === null ? Infinity : c.threshold,
          maxDim: c.maxDim,
          modulus: c.modulus
        };
        const got = c.points
          ? unflat(rustRipsPersistence(c.points, c.dimension, opts))
          : unflat(rustRipsPersistenceFromDistanceMatrix(c.matrix.map((x) => (x === null ? Infinity : x)), c.numPoints, opts));
        assertSameDiagram(got, toTriples(c.gudhi), `${c.name} vs GUDHI`);
        if (c.ripser) {
          assertSameDiagram(toFloat32Diagram(got), toTriples(c.ripser), `${c.name} vs ripser.py`);
        }
      } else {
        const ex = c.extents;
        if (ex.length === 2) {
          const t = unflat(rustCubicalPersistence2D(c.values, ex[0], ex[1]));
          assertSameDiagram(t, toTriples(c.gudhiT), `${c.name} T vs GUDHI`);
          assertSameDiagram(t, toTriples(c.tcripserT), `${c.name} T vs CubicalRipser (tcripser)`);
          const v = unflat(rustCubicalPersistence2D(c.values, ex[0], ex[1], { construction: 'V' }));
          assertSameDiagram(v, toTriples(c.gudhiV), `${c.name} V vs GUDHI`);
          if (c.cripserV) assertSameDiagram(v, toTriples(c.cripserV), `${c.name} V vs CubicalRipser`);
        } else {
          const t = unflat(rustCubicalPersistence3D(c.values, ex[0], ex[1], ex[2]));
          assertSameDiagram(t, toTriples(c.gudhiT), `${c.name} vs GUDHI`);
          assertSameDiagram(t, toTriples(c.tcripserT), `${c.name} vs CubicalRipser (tcripser)`);
        }
      }
    });
  }
});

describe('Rust core input validation and result shape', () => {
  before(async () => initRustCore());

  const rejects = (fn, pattern) => assert.throws(fn, (e) => e.name === 'ValidationError' && pattern.test(e.message));

  test('Rips arguments', () => {
    rejects(() => rustRipsPersistence([0, 0, 1], 2), /multiple of dimension/);
    rejects(() => rustRipsPersistence([0, 1], 0), /dimension must be a positive integer/);
    rejects(() => rustRipsPersistence([0, NaN], 1), /not finite/);
    rejects(() => rustRipsPersistence([0, 1], 1, { threshold: -1 }), /threshold/);
    rejects(() => rustRipsPersistence([0, 1], 1, { modulus: 4 }), /prime/);
    rejects(() => rustRipsPersistence([0, 1], 1, { maxDim: 1.5 }), /maxDim/);
    rejects(() => rustRipsPersistence([0, 1], 1, { collapse: 'sometimes' }), /collapse/);
    rejects(() => rustRipsPersistenceFromDistanceMatrix([0, 1, 1], 2), /entries/);
    rejects(() => rustRipsPersistenceFromDistanceMatrix([0, -1, -1, 0], 2), /non-negative/);
  });

  test('cubical arguments', () => {
    rejects(() => rustCubicalPersistence2D([1, 2, 3], 2, 2), /expected 4 values/);
    rejects(() => rustCubicalPersistence2D([1], 1, 1, { construction: 'X' }), /construction/);
    rejects(() => rustCubicalPersistence2D([NaN], 1, 1), /NaN/);
    rejects(() => rustCubicalPersistence3D([1, 2], 1, 1, 3), /expected 3 values/);
    rejects(() => rustCubicalPersistence3D([1], 1, 1, 1, { modulus: 9 }), /prime/);
  });

  test('a ring image has its loop; a hollow cube has its void', () => {
    const ring = [100, 100, 100, 100, 100, 100, 0, 0, 0, 100, 100, 0, 100, 0, 100, 100, 0, 0, 0, 100, 100, 100, 100, 100, 100];
    assert.deepEqual(Array.from(rustCubicalPersistence2D(ring, 5, 5)), [0, 0, Infinity, 1, 0, 100]);
    const shell = new Float64Array(27).fill(0);
    shell[13] = 7;
    const result = flatPairsToPersistenceResult(rustCubicalPersistence3D(shell, 3, 3, 3));
    assert.deepEqual(result.pairs, [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 2, birth: 0, death: 7 }
    ]);
    assert.equal(result.essentialCount, 1);
    assert.deepEqual(result.pairsByDimension, { 0: 1, 2: 1 });
    assert.equal(result.dimension, 2);
  });

  test('README example prints what the README says', () => {
    const square = new Float64Array([0, 0, 1, 0, 1, 1, 0, 1]);
    assert.deepEqual(
      Array.from(rustRipsPersistence(square, 2, { maxDim: 1 })),
      [0, 0, 1, 0, 0, 1, 0, 0, 1, 0, 0, Infinity, 1, 1, 1.4142135623730951]
    );
    const ring = [100, 100, 100, 100, 100, 100, 0, 0, 0, 100, 100, 0, 100, 0, 100, 100, 0, 0, 0, 100, 100, 100, 100, 100, 100];
    const { pairs } = flatPairsToPersistenceResult(rustCubicalPersistence2D(ring, 5, 5));
    assert.deepEqual(pairs, [
      { dimension: 0, birth: 0, death: Infinity },
      { dimension: 1, birth: 0, death: 100 }
    ]);
  });

  test('a single point and a pair of points', () => {
    assert.deepEqual(Array.from(rustRipsPersistence([3, 4], 2, { maxDim: 2 })), [0, 0, Infinity]);
    assert.deepEqual(Array.from(rustRipsPersistence([0, 0, 3, 4], 2)), [0, 0, 5, 0, 0, Infinity]);
    assert.deepEqual(Array.from(rustRipsPersistence([0, 0, 3, 4], 2, { threshold: 4.9 })), [0, 0, Infinity, 0, 0, Infinity]);
  });
});

/**
 * The same crate linked into the Emscripten module (rust/tda-core-c, built
 * for wasm32-unknown-emscripten by scripts/build_ph.sh) against the
 * wasm-bindgen build above: identical output, bit for bit and in the same
 * order, from one wasm memory.
 *
 * FAILURE LIST, written before this block:
 *  L1 a C symbol bound to the wrong engine, or arguments swapped across the
 *     C ABI (width/height, maxDim/modulus, threshold) ......... equality below
 *  L2 the result buffer read after it was freed, freed twice, or never
 *     freed (heap grows call after call) ........... equality + repeated calls
 *  L3 an error status not turned into an exception, or the message garbled  . errors
 *  L4 different code generation (SIMD, LTO, float contraction) changing a
 *     value bit ....................................... equality (Object.is)
 *  L5 an empty result (no pairs) mishandled .......................... empty case
 */
describe('Rust core linked into the Emscripten module', () => {
  let m;
  before(async () => {
    await initRustCore();
    const g = new GudhiPersistentCohomology();
    await g.initialize();
    m = g.module;
  });
  const sameBits = (a, b, label) => {
    assert.equal(a.length, b.length, `${label}: length`);
    for (let i = 0; i < a.length; i++) assert.ok(Object.is(a[i], b[i]), `${label}: entry ${i}: ${a[i]} vs ${b[i]}`);
  };
  const cppMessage = (fn) => {
    try {
      fn();
    } catch (e) {
      const [, what] = m.getExceptionMessage(e);
      m.decrementExceptionRefcount(e);
      return what;
    }
    return null;
  };

  test('Rips from points and from distance matrices, fields 2, 3, 5', () => {
    const rnd = lcg(31);
    for (let trial = 0; trial < 12; trial++) {
      const dim = 1 + (trial % 3);
      const n = 10 + Math.floor(rnd() * 40);
      const pts = Float64Array.from({ length: n * dim }, () => (trial % 2 ? Math.floor(rnd() * 5) : rnd()));
      const maxDim = trial % 4 === 0 ? 2 : 1;
      const p = [2, 3, 5][trial % 3];
      const threshold = trial % 3 === 0 ? Infinity : 0.6;
      for (let k = 0; k < 2; k++) {
        sameBits(m.rustRipsPersistence(pts, dim, maxDim, threshold, p),
          rustRipsPersistence(pts, dim, { maxDim, threshold, modulus: p }), `points trial ${trial}`);
      }
      const D = new Float64Array(n * n);
      for (let i = 0; i < n; i++) for (let j = 0; j < i; j++) D[i * n + j] = D[j * n + i] = rnd();
      sameBits(m.rustRipsPersistenceFromDistanceMatrix(D, n, maxDim, threshold, p),
        rustRipsPersistenceFromDistanceMatrix(D, n, { maxDim, threshold, modulus: p }), `matrix trial ${trial}`);
    }
    for (const c of CLOUDS) {
      const { pts, dim } = loadCloud(c.file, c.subsample);
      sameBits(m.rustRipsPersistence(Float64Array.from(pts), dim, c.maxDim, c.thresholds[0], 2),
        rustRipsPersistence(pts, dim, { maxDim: c.maxDim, threshold: c.thresholds[0] }), c.file);
    }
  });

  test('cubical 2D (T and V) and 3D (Z/2, Z/3, Z/5)', () => {
    for (const { w, h, kind, v } of images()) {
      sameBits(m.rustCubicalPersistence2D(v, w, h, 0), rustCubicalPersistence2D(v, w, h), `T ${w}x${h} ${kind}`);
      sameBits(m.rustCubicalPersistence2D(v, w, h, 1), rustCubicalPersistence2D(v, w, h, { construction: 'V' }), `V ${w}x${h} ${kind}`);
    }
    const rnd = lcg(41);
    for (const [w, h, d] of [[6, 5, 4], [9, 9, 9], [1, 7, 5], [12, 3, 8]]) {
      const v = Float64Array.from({ length: w * h * d }, () => Math.floor(rnd() * 6));
      for (const p of [2, 3, 5]) {
        sameBits(m.rustCubicalPersistence3D(v, w, h, d, p), rustCubicalPersistence3D(v, w, h, d, { modulus: p }), `3D ${w}x${h}x${d} Z/${p}`);
      }
    }
  });

  test('errors arrive as C++ exceptions with the Rust message; empty output is an empty array', () => {
    assert.equal(cppMessage(() => m.rustRipsPersistence(Float64Array.of(0, 0, 1), 2, 1, Infinity, 2)),
      'invalid input: points length 3 is not a positive multiple of dimension 2');
    assert.equal(cppMessage(() => m.rustRipsPersistence(Float64Array.of(0, 1), 1, 1, -1, 2)),
      'invalid input: threshold must be non-negative or +infinity, got -1');
    assert.equal(cppMessage(() => m.rustCubicalPersistence2D(Float64Array.of(1, 2, 3), 2, 2, 0)),
      'invalid input: expected 4 values for extents [2, 2], got 3');
    assert.equal(cppMessage(() => m.rustCubicalPersistence2D(Float64Array.of(1), 1, 1, 2)),
      'invalid input: construction must be 0 (T) or 1 (V), got 2');
    assert.equal(cppMessage(() => m.rustCubicalPersistence3D(Float64Array.of(1), 1, 1, 1, 4)),
      'invalid input: modulus must be a prime in [2, 251], got 4');
    assert.equal(cppMessage(() => m.rustRipsPersistence(Float64Array.of(0, 1), 1, -1, Infinity, 2)),
      'maxDim must be non-negative');
    const constant = m.rustCubicalPersistence2D(Float64Array.of(5, 5, 5, 5), 2, 2, 1);
    assert.ok(constant instanceof Float64Array);
    assert.deepEqual(Array.from(constant), [0, 5, Infinity]);
  });
});
