import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { test } from 'node:test';
import {
  load,
  pointCloud,
  chromaticAlphaComplex,
  coupledAlphaComplex,
  chromaticSubcomplexIndices,
  materialize,
  flatten,
  persistence
} from '@topolab/tda';

await load();
const cases = JSON.parse(readFileSync(new URL('./fixtures/chromatic_alpha/cases.json', import.meta.url)));

function compare(actual, expected) {
  const byVertices = new Map(expected.map(([s, v]) => [s.join(','), v]));
  assert.equal(actual.length, byVertices.size);
  for (const { vertices, filtration } of actual) {
    const v = byVertices.get(vertices.join(','));
    assert.ok(v !== undefined && Math.abs(filtration - v) <= 2 ** -44 * v, `${vertices}: ${filtration} vs ${v}`);
  }
}

// Filter the inclusion L ⊂ K at 0 and 1. Infinite bars born at 0
// count image ranks. All bars born at 0 count the Betti numbers of L.
function ranks(target, source) {
  const k = flatten(target.map((s) => ({ vertices: s.vertices, filtration: source.has(s) ? 0 : 1 })));
  const diagram = persistence(k);
  const image = [0, 0, 0],
    betti = [0, 0, 0];
  for (let d = 0; d < 3; d++) {
    const pairs = diagram.pairs[d] ?? [];
    for (let i = 0; i < pairs.length; i += 2) {
      if (pairs[i] === 0) {
        betti[d]++;
        if (pairs[i + 1] === Infinity) image[d]++;
      }
    }
  }
  return [image, betti];
}

for (const c of cases)
  test(`chromatic alpha against independent oracles: ${c.name}`, () => {
    const { colors } = c,
      p = pointCloud(c.points);
    const full = chromaticAlphaComplex(p, { colors });
    const simplices = materialize(full);
    compare(simplices, c.simplices);
    assert.deepEqual(full, chromaticAlphaComplex(p, { colors }));
    // Leave the first layer and every other difference empty.
    const layers = colors.map((c) => 2 * c + 1);
    const nested = chromaticAlphaComplex(p, { colors: layers, layers: Math.max(...layers) + 2 });
    assert.deepEqual(nested.complex, full);
    nested.rows.forEach((row, j) => {
      assert.deepEqual(
        row,
        chromaticSubcomplexIndices(
          full,
          layers,
          layers.filter((x) => x <= j)
        )
      );
      if (j % 2 === 0) assert.deepEqual([...row], j ? [...nested.rows[j - 1]] : []);
    });
    const subsets = new Map();
    for (const [selection, r, R, image, betti] of c.probes) {
      const key = selection.join(',');
      if (!subsets.has(key)) {
        const row = [...chromaticSubcomplexIndices(full, colors, selection)].map((i) => simplices[i]);
        const ids = colors.map((_, i) => i).filter((i) => selection.includes(colors[i]));
        const sub = chromaticAlphaComplex(pointCloud(ids.map((i) => c.points[i])), {
          colors: ids.map((i) => colors[i])
        });
        compare(
          row,
          materialize(sub).map((s) => [s.vertices.map((i) => ids[i]), s.filtration])
        );
        subsets.set(key, row);
      }
      const small = new Set(subsets.get(key).filter((s) => s.filtration <= r));
      assert.deepEqual(
        ranks(
          simplices.filter((s) => s.filtration <= R),
          small
        ),
        [image, betti]
      );
    }
  });

test('coupled alpha with X and all points uses both copies of X and carries the same inclusion ranks', () => {
  for (const c of cases.filter((c) => c.kind === 'generic' && Math.max(...c.colors) === 1)) {
    const { points, colors } = c,
      p = pointCloud(points);
    const subsetX = points.filter((_, i) => colors[i] === 0);
    const labels = [...subsetX.map(() => 0), ...points.map(() => 1)];
    for (const encoding of ['subset-x-and-complement', 'subset-x-and-all-points']) {
      const allPoints = encoding === 'subset-x-and-all-points';
      const full = coupledAlphaComplex(p, { colors, encoding });
      const manual = chromaticAlphaComplex(allPoints ? pointCloud([...subsetX, ...points]) : p, {
        colors: allPoints ? labels : colors
      });
      assert.deepEqual(full, manual);
      const simplices = materialize(full);
      const row = [...chromaticSubcomplexIndices(full, allPoints ? labels : colors, [0])].map((i) => simplices[i]);
      for (const [sel, r, R, image, betti] of c.probes.filter(([sel]) => sel.join() === '0')) {
        assert.deepEqual(
          ranks(
            simplices.filter((s) => s.filtration <= R),
            new Set(row.filter((s) => s.filtration <= r))
          ),
          [image, betti],
          sel.join()
        );
      }
    }
  }
});

test('chromatic refuses malformed clouds and unrepresentable squared radii', () => {
  for (const [d, coords, colors, message] of [
    [2, Array(10).fill(0), [0, 1, 2, 3, 4], /2D supports at most 4/],
    [3, Array(12).fill(0), [0, 1, 2, 3], /3D supports at most 3/],
    [2, [], [], /positive whole number/],
    [2, [1, 2], [], /one colour per point/],
    [2, [NaN, 0], [0], /finite/],
    [3, [0, Infinity, 0], [0], /finite/],
    [1, [0], [0], /2 or 3/],
    [4, [0, 0, 0, 0], [0], /2 or 3/],
    [2, [-1e308, 0, 1e308, 0], [0, 1], /squared radius overflows/]
  ])
    assert.throws(() => chromaticAlphaComplex({ d, coords: Float64Array.from(coords) }, { colors }), message);
  assert.throws(
    () => coupledAlphaComplex(pointCloud([[0, 0]]), { colors: [0], encoding: 'bad' }),
    /encoding/
  );
});

test('layers must be a positive integer and labels must fit the requested rows', () => {
  const points = pointCloud([[0, 0], [1, 0]]);
  const colors = [0, 1];
  assert.throws(() => chromaticAlphaComplex(points, { colors, layers: '3' }),
    { name: 'TypeError', message: 'layers must be a number, got string 3' });
  assert.throws(() => chromaticAlphaComplex(points, { colors, layers: 0 }), RangeError);
  assert.throws(() => chromaticAlphaComplex(points, { colors, layers: 1 }),
    { name: 'RangeError', message: 'layer index outside layer count' });
  const { complex, rows } = chromaticAlphaComplex(points, { colors, layers: 3 });
  assert.deepEqual(complex, chromaticAlphaComplex(points, { colors }));
  assert.deepEqual(rows[0], chromaticSubcomplexIndices(complex, colors, [0]));
  assert.deepEqual(rows[1], rows[2]);
});

test('chromatic alpha validates first-layer labels before constructing the mosaic', () => {
  assert.throws(
    () => chromaticAlphaComplex(pointCloud([[-1e308, 0], [1e308, 0]]), { colors: [0, 1], layers: 1 }),
    /layer index outside layer count/
  );
});

test('a planar four-colour simplex fills the H2 of its boundary', () => {
  const c = cases.find((c) => c.name === 'four singleton colours in the plane');
  const k = materialize(chromaticAlphaComplex(pointCloud(c.points), { colors: c.colors }));
  const boundary = k.filter((s) => s.vertices.length <= 3);
  assert.deepEqual(ranks(k, new Set(boundary)), [
    [1, 0, 0],
    [1, 0, 1]
  ]);
});

test('TypeScript chromatic alpha examples give the documented results', async () => {
  const { execFileSync } = await import('node:child_process');
  const expected = JSON.parse(
    readFileSync(new URL('./fixtures/chromatic_alpha/examples.json', import.meta.url))
  );
  const cwd = new URL('../', import.meta.url);
  execFileSync(
    process.execPath,
    [
      'node_modules/typescript/bin/tsc',
      '--ignoreConfig',
      '--noEmit',
      '--strict',
      '--target',
      'ES2022',
      '--module',
      'NodeNext',
      '--resolveJsonModule',
      '--skipLibCheck',
      'examples/web/chromatic-alpha.ts'
    ],
    { cwd }
  );
  const result = execFileSync(process.execPath, ['--experimental-strip-types', 'examples/web/chromatic-alpha.ts'], {
    cwd,
    encoding: 'utf8'
  });
  assert.deepEqual(JSON.parse(result), expected);

  // Cover the same example's page output in a fresh module instance.
  const render = `
    import assert from 'node:assert/strict';
    const pre = { textContent: 'Computing…' };
    globalThis.document = {
      querySelector(selector) {
        assert.equal(selector, 'pre');
        return pre;
      }
    };
    await import('./examples/web/chromatic-alpha.ts');
    process.stdout.write(pre.textContent);
  `;
  const rendered = execFileSync(
    process.execPath,
    ['--experimental-strip-types', '--input-type=module', '-e', render],
    { cwd, encoding: 'utf8' }
  );
  assert.equal(rendered, JSON.stringify(expected, null, 2));
});

test('comparison packages remain outside the shipped dependencies', () => {
  for (const file of ['rust/Cargo.lock', 'python/Cargo.lock', 'python/pyproject.toml', 'package-lock.json']) {
    assert.doesNotMatch(
      readFileSync(new URL('../' + file, import.meta.url), 'utf8'),
      /["/](?:chalc|chromatic[-_]tda)(?:["/ <>=~])/i
    );
  }
});

test('chromatic and coupled alpha check range before either cutoff', () => {
  for (const d of [2, 3]) {
    const cloud = x => pointCloud([[0, 0, 0].slice(0, d), [x, 0, 0].slice(0, d)]);
    for (const build of [chromaticAlphaComplex, coupledAlphaComplex]) {
      for (const [x, birth] of [[0, 0], [2 ** -536, Number.MIN_VALUE]]) {
        const k = build(cloud(x), {colors: [0, 1], maxSquaredRadius: birth});
        assert.deepEqual([...k.filtrations], [0, 0, birth]);
      }
      for (const [x,message] of [[2 ** -539,/rounds to zero.*rescale/], [1e308,/overflows.*rescale/]]) {
        for (const options of [{}, {maxSquaredRadius: 0}, {maxSimplexDim: 0}]) {
          assert.throws(() => build(cloud(x), {colors: [0, 1], ...options}), {name:'RangeError', message});
        }
      }
    }
  }
});

test('empty and full choices of X', () => {
  for (const colors of [
    [0, 0],
    [1, 1]
  ]) {
    const a = [
        [0, 0],
        [1, 2]
      ],
      s = a.filter((_, i) => colors[i] === 0);
    assert.deepEqual(
      coupledAlphaComplex(pointCloud(a), { colors, encoding: 'subset-x-and-all-points' }),
      chromaticAlphaComplex(pointCloud([...s, ...a]), { colors: [...s.map(() => 0), 1, 1] })
    );
  }
});

test('the guide builds the three nested rows at the documented squared radii', async () => {
  const { execFileSync } = await import('node:child_process');
  const guide = readFileSync(new URL('../docs/CHROMATIC_ALPHA.md', import.meta.url), 'utf8');
  const [, example] = guide.match(/^```js\n([\s\S]*?)^```$/m);
  const check = `
    import assert from 'node:assert/strict';
    assert.deepEqual(rows.map(row => row.length), [1, 3, 7]);
    assert.deepEqual(complex, k);
    assert.equal(complex.filtrations.at(-1), 2);
    assert.equal(redAndBlue.length, 3);
  `;
  execFileSync(process.execPath, ['--input-type=module', '-e', example + check], {
    cwd: new URL('../', import.meta.url)
  });
});

test('nested rows use the same labels that were validated and passed to the builder', () => {
  let reads = 0;
  const colors = { length: 2, 0: 0, get 1() { return ++reads === 1 ? 1 : 2; } };
  const { rows } = chromaticAlphaComplex(pointCloud([[0, 0], [1, 0]]), { colors, layers: 2 });
  assert.deepEqual(rows.map(row => row.length), [1, 3]);
});

test('coupled alpha rejects the former option values', () => {
  for (const encoding of ['pair', 'partition']) {
    assert.throws(
      () => coupledAlphaComplex(pointCloud([[0, 0]]), { colors: [0], encoding }),
      { message: `encoding must be "subset-x-and-complement" or "subset-x-and-all-points", got "${encoding}"` }
    );
  }
});
