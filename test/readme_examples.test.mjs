/**
 * Every ```js block of MANUAL.md runs here as written, and what each
 * `console.log` prints is compared with the comment after it.
 *
 * A block is a complete ES module: it imports from '@topolab/tda' (or
 * '/ladder', '/experimental'), loads the module itself and prints with
 * `console.log(…); // <value>`. The test resolves the package specifiers
 * through the package's own `exports` (import.meta.resolve from this file,
 * which is how Node resolves them in a checkout), imports the block as a
 * data: URL module, records the arguments of every `console.log`, and
 * compares them, typed arrays as arrays, with the comment read as a list of
 * JavaScript values (`// 1, 'radius'` is `[1, 'radius']`), exactly
 * (assert.deepStrictEqual: every value bit, -0 apart from 0). A `console.log`
 * line without a value comment, a block that prints more or fewer times than
 * it has comments, and a block that throws all fail.
 *
 * What this catches:
 * - an example that no longer runs (a renamed function or option, a removed
 *   export, an argument the checks refuse);
 * - a printed value that moved (an engine change, another order, another
 *   scale) while the README kept the old number;
 * - an example removed or moved to another section without this list
 *   following (the headings are pinned below);
 * - a README claim stated in prose next to an example that the example's
 *   output does not show (the cross-checks after the examples).
 */
import { readFileSync } from 'node:fs';
import { describe, test } from 'node:test';
import assert from 'node:assert/strict';

const readme = readFileSync(new URL('../MANUAL.md', import.meta.url), 'utf8');

/** The ```js blocks of the README, each with the heading it sits under and its first line number. */
function jsBlocks(text) {
  const lines = text.split('\n');
  const out = [];
  let heading = '';
  for (let i = 0; i < lines.length; i++) {
    const fence = /^```(\S*)\s*$/.exec(lines[i]);
    if (fence) {
      let j = i + 1;
      while (j < lines.length && lines[j] !== '```') j++;
      assert.ok(j < lines.length, `MANUAL.md line ${i + 1}: a code block is not closed`);
      if (fence[1] === 'js') out.push({ heading, line: i + 2, code: lines.slice(i + 1, j).join('\n') });
      i = j;
      continue;
    }
    const h = /^#{2,4} (.*)$/.exec(lines[i]);
    if (h) heading = h[1];
  }
  return out;
}

/** The value comments of a block's `console.log` lines, in order. */
function expectations(block) {
  return block.code.split('\n').flatMap((line, i) => {
    const at = line.indexOf('console.log(');
    if (at === -1) return [];
    const sep = line.indexOf(' // ', at);
    assert.ok(sep !== -1, `MANUAL.md line ${block.line + i}: console.log without the value it prints`);
    const source = line.slice(sep + 4).trim();
    let value;
    try {
      value = new Function(`return [${source}];`)();
    } catch (e) {
      assert.fail(`MANUAL.md line ${block.line + i}: the comment "${source}" is not a list of JavaScript values (${e.message})`);
    }
    return [{ line: block.line + i, source, value }];
  });
}

/** The block with the package specifiers resolved as Node resolves them inside the package. */
function resolved(code) {
  return code.replace(/from '(@topolab\/tda(?:\/[a-z.]+)?)'/g, (_, specifier) => `from '${import.meta.resolve(specifier)}'`);
}

/** Typed arrays as arrays, recursively, so that printed values compare with literals. */
function plain(v) {
  if (ArrayBuffer.isView(v)) return Array.from(v);
  if (Array.isArray(v)) return v.map(plain);
  if (v !== null && typeof v === 'object') return Object.fromEntries(Object.entries(v).map(([k, x]) => [k, plain(x)]));
  return v;
}

/** Run a block as an ES module; returns the arguments of every console.log, in order. */
async function run(block) {
  const printed = [];
  const original = console.log;
  console.log = (...args) => {
    printed.push(args);
  };
  try {
    await import(`data:text/javascript;base64,${Buffer.from(resolved(block.code)).toString('base64')}`);
  } finally {
    console.log = original;
  }
  return printed;
}

const blocks = jsBlocks(readme);

test('the README examples are where they were (one js block per entry)', () => {
  assert.deepEqual(
    blocks.map((b) => b.heading),
    [
      'Quick start',
      'A complex, step by step',
      'Point clouds and distance matrices',
      'Images and volumes',
      'Bars one ulp long (`minPersistence`)',
      'Errors',
      'Coefficient fields',
      'Rips complex and persistence',
      'Čech and Delaunay–Čech complexes',
      'Alpha complex (weighted or unweighted)',
      'Ellipsoid complex (Rips-type)',
      'Ellipsoidal Čech complex (a true nerve)',
      'Wing complex (2D, flag / Rips-type)',
      'order-k Delaunay mosaic (multicover, fixed k)',
      'Box filtration (2D/3D, a nerve)',
      'Euclidean witness complex',
      'Chromatic and coupled alpha complexes',
      'Fused build and persistence',
      'Betti numbers and curves',
      'Bottleneck and Wasserstein distances',
      'Persistence landscapes',
      'Persistence images',
      'Cubical complexes (images and volumes)',
      'Cubical complexes (images and volumes)',
      'Zigzag persistence',
      'Vineyards',
      'Vineyards',
      'Vineyards',
      'Vineyards',
      'Representatives of Rips bars',
      'Volume-optimal cycles',
      'Volume-optimal cycles',
      'Commutative ladders (`@topolab/tda/ladder`)',
      'Prepared complexes (`@topolab/tda/experimental`, experimental)',
      'Rust persistence core'
    ]
  );
  // Every example sits above the generated reference.
  const reference = readme.indexOf('## API Reference');
  for (const b of blocks) assert.ok(readme.indexOf(b.code) < reference, `${b.heading}: below ## API Reference`);
});

describe('README examples, run as written', () => {
  for (const block of blocks) {
    test(`${block.heading} (MANUAL.md line ${block.line})`, async () => {
      const expected = expectations(block);
      assert.ok(expected.length > 0, 'an example prints nothing to check');
      assert.match(block.code, /from '@topolab\/tda(\/[a-z]+)?'/, 'an example imports the package by its name');
      const printed = await run(block);
      assert.equal(printed.length, expected.length, 'the example printed another number of times than it has value comments');
      printed.forEach((args, k) => {
        assert.deepStrictEqual(plain(args), expected[k].value, `MANUAL.md line ${expected[k].line}: printed ${JSON.stringify(plain(args))}, the comment says ${expected[k].source}`);
      });
    });
  }
});

describe('README claims next to the examples', () => {
  test('the Rips octagon: the loop is born with the sides and filled with the chords over three sides, 2 sin(π/8) and 2 sin(3π/8)', async () => {
    const tda = await import('@topolab/tda');
    await tda.load();
    // The octagon of "Rips complex and persistence": coordinates 0, ±1 and ±√½ (Math.SQRT1_2, √½ correctly rounded).
    const s = Math.SQRT1_2;
    const rows = [[1, 0], [s, s], [0, 1], [-s, s], [-1, 0], [-s, -s], [0, -1], [s, -s]];
    const D = tda.ripsPersistence(tda.pointCloud(rows));
    assert.equal(D.pairs[1].length, 2);
    const [birth, death] = D.pairs[1];
    // Exactly, for this input: an edge is valued sqrt(dx² + dy²) in double precision, the squares summed in
    // coordinate order (rust/tda-core/src/rips/graph.rs). The literal octagon is exactly symmetric, so its eight
    // sides have one length and its eight chords over three sides another, and the loop is born with the first
    // and filled with the second.
    const length = (i, j) => {
      const dx = rows[i][0] - rows[j][0];
      const dy = rows[i][1] - rows[j][1];
      return Math.sqrt(dx * dx + dy * dy);
    };
    for (let i = 0; i < 8; i++) {
      assert.equal(length(i, (i + 1) % 8), birth, `side ${i}, ${(i + 1) % 8}`);
      assert.equal(length(i, (i + 3) % 8), death, `chord ${i}, ${(i + 3) % 8}`);
    }
    // And the regular octagon's values: each coordinate is within half an ulp of the exact one, so the lengths are
    // within a few ulps (1e-15 is about 9 ulps at these values) of 2 sin(π/8) and 2 sin(3π/8).
    assert.ok(Math.abs(birth - 2 * Math.sin(Math.PI / 8)) < 1e-15);
    assert.ok(Math.abs(death - 2 * Math.sin((3 * Math.PI) / 8)) < 1e-15);
  });

  test('the representatives: the pair is the diagram pair, born with the longest side [5, 6] and filled with the chord [0, 5]; the cycle is the eight sides in filtration order, the cocycle the birth edge and two chords', async () => {
    const tda = await import('@topolab/tda');
    await tda.load();
    // The octagon of "Representatives of Rips bars": literal coordinates near the unit circle, no two edges of one length.
    const rows = [[1, 0], [0.65, 0.82], [0.05, 1.02], [-0.6, 0.74], [-1.02, 0.11], [-0.73, -0.63], [0.12, -1.04], [0.74, -0.73]];
    const points = tda.pointCloud(rows);
    const result = tda.ripsPersistence(points, { representatives: { dims: [1] } });
    const [loop] = tda.materialize(result.representatives);
    assert.equal(result.pairs[1][2 * loop.pairIndex], loop.birth);
    assert.equal(result.pairs[1][2 * loop.pairIndex + 1], loop.death);
    // Exactly, for this input, with the edge values of rust/tda-core/src/rips/graph.rs (above): the loop is born with
    // the longest side and filled with the chord [0, 5], three sides apart.
    const length = ([i, j]) => {
      const dx = rows[i][0] - rows[j][0];
      const dy = rows[i][1] - rows[j][1];
      return Math.sqrt(dx * dx + dy * dy);
    };
    const sides = Array.from({ length: 8 }, (_, i) => [i, (i + 1) % 8].sort((a, b) => a - b));
    assert.equal(length([5, 6]), loop.birth);
    for (const side of sides) if (side.join() !== '5,6') assert.ok(length(side) < loop.birth, `side ${side}`);
    assert.equal(length([0, 5]), loop.death);
    // "The eight edges are the octagon itself, in filtration order" (no two sides tie), so "every simplex of a cycle
    // has diameter at most its birth, at least one attains it".
    assert.deepEqual(loop.simplices, [...sides].sort((a, b) => length(a) - length(b)));
    assert.deepEqual(loop.vertices, [0, 1, 2, 3, 4, 5, 6, 7]);
    // "returns the same pairs": the multiset of every dimension equals the plain diagram's.
    const sorted = (p) => {
      const out = [];
      for (let i = 0; i < p.length; i += 2) out.push(`${p[i]}:${p[i + 1]}`);
      return out.sort();
    };
    const plainDiagram = tda.ripsPersistence(points);
    assert.equal(result.pairs.length, plainDiagram.pairs.length);
    result.pairs.forEach((p, k) => assert.deepEqual(sorted(p), sorted(plainDiagram.pairs[k])));
    // A cycle over Z/2: every vertex of the loop meets an even number of its edges.
    const degree = new Map();
    for (const [a, b] of loop.simplices) for (const v of [a, b]) degree.set(v, (degree.get(v) ?? 0) + 1);
    for (const d of degree.values()) assert.equal(d % 2, 0);
    // "The cocycle is the birth edge plus two of the chords: zero on the boundary of every triangle that enters
    // before the death" (over Z/2: an even number of its edges on every such triangle).
    const [cocycle] = tda.materialize(tda.ripsPersistence(points, { representatives: { kind: 'cocycles', dims: [1] } }).representatives);
    assert.deepEqual(cocycle.simplices[0], [5, 6]);
    assert.equal(cocycle.simplices.length, 3);
    for (const edge of cocycle.simplices.slice(1)) assert.ok(!sides.some((side) => side.join() === edge.join()), `${edge} is a chord`);
    const on = new Set(cocycle.simplices.map((e) => e.join()));
    for (let a = 0; a < 8; a++) {
      for (let b = a + 1; b < 8; b++) {
        for (let c = b + 1; c < 8; c++) {
          if (Math.max(length([a, b]), length([a, c]), length([b, c])) >= loop.death) continue;
          assert.equal([[a, b], [a, c], [b, c]].filter((e) => on.has(e.join())).length % 2, 0, `triangle ${a}, ${b}, ${c}`);
        }
      }
    }
  });

  test('volume-optimal cycles: the same answer from the typed arrays, the object list and bare number arrays', async () => {
    const tda = await import('@topolab/tda');
    await tda.load();
    const points = tda.pointCloud([[0, 0, 0], [1, 0, 0], [0.5, Math.sqrt(3) / 2, 0], [0.5, Math.sqrt(3) / 6, Math.sqrt(2 / 3)]]);
    const alpha = tda.alphaComplex(points);
    const all = tda.materialize(tda.volumeOptimalCycles(alpha, { dim: 2 }));
    assert.deepEqual(tda.materialize(tda.volumeOptimalCycles(tda.flatten(tda.materialize(alpha)), { dim: 2 })), all);
    const bare = { vertices: Array.from(alpha.vertices), offsets: Array.from(alpha.offsets), filtrations: Array.from(alpha.filtrations) };
    assert.deepEqual(tda.materialize(tda.volumeOptimalCycles(bare, { dim: 2 })), all);
  });

  test('the ellipsoidal Čech 1-skeleton is the Rips-type one halved, bit for bit, and the nerve is a subcomplex', async () => {
    const tda = await import('@topolab/tda');
    await tda.load();
    // The README's ellipse: twelve points at the irregular angles 2π(i + delta[i]) / 12, rounded to five decimals as there.
    const round5 = (x) => Math.round(x * 1e5) / 1e5;
    const delta = [0, 0.09, -0.1, 0.22, 0.15, -0.07, -0.08, 0.11, -0.19, 0, -0.06, 0.01];
    const rows = delta.map((d, i) => [round5(2 * Math.cos((2 * Math.PI * (i + d)) / 12)), round5(Math.sin((2 * Math.PI * (i + d)) / 12))]);
    const points = tda.pointCloud(rows);
    const flag = tda.ripsTypeEllipsoidComplex(points, { neighbors: 4, axes: 2, maxSimplexDim: 2 });
    const nerve = tda.ellipsoidalCechComplex(points, { neighbors: 4, axes: 2, maxSimplexDim: 2 });
    const values = (c) => {
      const m = new Map();
      for (let i = 0; i < c.filtrations.length; i++) m.set(Array.from(c.vertices.subarray(c.offsets[i], c.offsets[i + 1])).join(','), c.filtrations[i]);
      return m;
    };
    const f = values(flag);
    const n = values(nerve);
    for (const [key, radius] of n) {
      assert.ok(f.has(key), `${key} is in the nerve but not in the flag complex`);
      if (key.split(',').length === 2) assert.equal(2 * radius, f.get(key), `edge ${key}`);
      else assert.ok(2 * radius >= f.get(key), `${key} is born earlier in the nerve`);
    }
  });

  test('the box filtration values are whole multiples of stepSize', async () => {
    const tda = await import('@topolab/tda');
    await tda.load();
    // The README's twelve points, rounded to five decimals as there.
    const round5 = (x) => Math.round(x * 1e5) / 1e5;
    const rows = [];
    for (let i = 0; i < 12; i++) rows.push([round5(Math.cos((2 * Math.PI * i) / 12)), round5(Math.sin((2 * Math.PI * i) / 12))]);
    const box = tda.boxFiltration(tda.pointCloud(rows), { stepSize: 0.1, weight: 0.5, maxSimplexDim: 2 });
    for (const v of box.filtrations) assert.equal(v, Math.round(v / 0.1) * 0.1);
  });

  test('a builder\'s …Persistence gives the pairs of persistence(xComplex(…)) as a multiset, and complex: true the complex', async () => {
    const tda = await import('@topolab/tda');
    await tda.load();
    let seed = 7;
    const random = () => (seed = (seed * 48271) % 2147483647) / 2147483647;
    const cloud = (n, d) => tda.pointCloud(Array.from({ length: n }, () => Array.from({ length: d }, random)));
    const sorted = (D) => D.pairs.map((p) => {
      const out = [];
      for (let i = 0; i < p.length; i += 2) out.push(`${Object.is(p[i], -0) ? '-0' : p[i]}:${p[i + 1]}`);
      return out.sort().join(' ');
    });
    const sameComplex = (a, b) =>
      ['vertices', 'offsets', 'filtrations'].every((k) => a[k].length === b[k].length && a[k].every((x, i) => Object.is(x, b[k][i])));
    const P3 = cloud(30, 3);
    const P2 = cloud(25, 2);
    const cases = [
      ['alpha', tda.alphaPersistence(P3, { complex: true }), tda.alphaComplex(P3)],
      ['cech (Delaunay–Čech)', tda.cechPersistence(P2, { maxRadius: 0.3, maxSimplexDim: 2, complex: true }), tda.delaunayCechComplex(P2, { maxRadius: 0.3 })],
      ['k-fold', tda.orderKDelaunayMosaicPersistence(P3, { k: 2, complex: true }), tda.orderKDelaunayMosaic(P3, { k: 2 })],
      ['ellipsoid Rips', tda.ripsTypeEllipsoidPersistence(P2, { neighbors: 5, axes: 2, complex: true }), tda.ripsTypeEllipsoidComplex(P2, { neighbors: 5, axes: 2 })],
      ['ellipsoidal Čech', tda.ellipsoidalCechPersistence(P2, { neighbors: 5, axes: 2, maxRadius: 0.3, complex: true }), tda.ellipsoidalCechComplex(P2, { neighbors: 5, axes: 2, maxRadius: 0.3 })],
      ['wing', tda.wingPersistence(P2, { q: 0.3, theta: 1, normals: 5, maxSimplexDim: 2, complex: true }), tda.wingComplex(P2, { q: 0.3, theta: 1, normals: 5, maxSimplexDim: 2 })],
      ['box', tda.boxFiltrationPersistence(P2, { stepSize: 0.05, weight: 0.5, maxSimplexDim: 2, complex: true }), tda.boxFiltration(P2, { stepSize: 0.05, weight: 0.5, maxSimplexDim: 2 })]
    ];
    for (const [name, fused, built] of cases) {
      assert.ok(sameComplex(fused.complex, built), `${name}: complex: true is not the builder's complex`);
      assert.deepEqual(fused.complex.scale, built.scale, name);
      assert.deepEqual(sorted(fused), sorted(tda.persistence(built)), `${name}: other pairs than persistence(xComplex(…))`);
    }
    assert.equal(cases[2][1].complex.mosaicVertices.length, cases[2][2].mosaicVertices.length, 'k-fold extras');
    assert.deepEqual(Object.keys(tda.alphaPersistence(P3)).sort(), ['coeff', 'pairs', 'scale'], 'no complex without complex: true');
  });
});
