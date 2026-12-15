import assert from 'node:assert/strict';
import { readFileSync, readdirSync } from 'node:fs';
import { test } from 'node:test';
import * as t from '@topolab/tda';

const read = path => readFileSync(new URL('../' + path, import.meta.url), 'utf8');
await t.load();

test('weighted_vertex_outside_own_cell', () => {
  // x² - 2 = (x-1)² at x=1.5, the nearest point of the second cell.
  const complex = t.alphaComplex(t.pointCloud([[0,0,0], [1,0,0]]), { weights: [2,0] });
  assert.deepEqual(t.materialize(complex), [
    { vertices: [0], filtration: -2 }, { vertices: [1], filtration: 0.25 },
    { vertices: [0,1], filtration: 0.25 }
  ]);
  for (const file of ['src/complex.ts', 'dist/complex.d.ts', 'MANUAL.md', 'examples/web/index.html', 'python/python/topolab_tda/_complex.py']) {
    const text = read(file).replace(/\s+\*?\s*/g, ' ');
    const claims = [...text.matchAll(/minus its weight[^.]*\./g)];
    assert.ok(claims.length >= (file === 'MANUAL.md' ? 3 : 1), file);
    for (const [claim] of claims) assert.match(claim, /only when the site lies in its own power cell/, file);
  }
});

test('coupled_docs_match_build', () => {
  const guide = read('docs/CHROMATIC_ALPHA.md').replace(/\s+/g, ' ');
  assert.match(guide, /four nonempty colours in 2D|2D it supports up to four nonempty colours/);
  assert.match(guide, /survivors-and-all-points/);
  assert.doesNotMatch(guide, /software binary128|long double|under 10 ms/);
  for (const d of [2, 3]) {
    const points = t.pointCloud(Array.from({length: 25}, (_,i) => [i, 0, 0].slice(0,d)));
    const opts = {colors: Array.from({length:25}, (_,i) => i % 2)};
    assert.deepEqual(t.coupledAlphaComplex(points, opts), t.chromaticAlphaComplex(points, opts));
  }
});

test('public_tda_verbs and the unit square', async () => {
  const code = read('docs/API-INTRODUCTION.md').split('```js')[1].split('```')[0];
  const { diagram } = await import('data:text/javascript,' + encodeURIComponent(code
    .replace("'@topolab/tda'", JSON.stringify(import.meta.resolve('@topolab/tda'))) + '\nexport {diagram}'));
  assert.deepEqual([...diagram.pairs[1]], [1, Math.SQRT2]);
  const files = ['README.md', 'README.npm.md', 'MANUAL.md'];
  for (const dir of ['docs', 'examples', 'src', 'rust/tda-core/src']) {
    for (const name of readdirSync(dir, { recursive: true })) {
      if (/\.(md|ts|mjs|html|rs)$/.test(name) && name !== 'REFERENCES.md') files.push(dir + '/' + name);
    }
  }
  const bad = [];
  for (const file of files) {
    const text = read(file).split('\n').filter(line => !file.endsWith('.rs') || /^\s*\/\/[!\/]/.test(line)).join('\n');
    const visible = text.replace(/`[^`\n]*`/g, '').replace(/"[^"\n]*"/g, '');
    if (/\b(born|alive|dies|die)\b/i.test(visible)) bad.push(file);
  }
  assert.deepEqual(bad, []);
});
