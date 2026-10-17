import { test } from 'node:test';
import assert from 'node:assert';
import * as fs from 'node:fs';
import * as path from 'node:path';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const FIXTURES_DIR = path.resolve('test/fixtures/upstream/homcloud');

function readFixture(filename) {
  const filepath = path.join(FIXTURES_DIR, filename);
  return JSON.parse(fs.readFileSync(filepath, 'utf8'));
}

function toComplex(c) {
  return {
    vertices: Int32Array.from(c.vertices),
    offsets: Uint32Array.from(c.offsets),
    filtrations: Float64Array.from(c.filtrations),
  };
}

function key(s) {
  return s.slice().sort((a, b) => a - b).join(',');
}

function sortSimplices(simplices) {
  return simplices.map((s) => s.slice().sort((a, b) => a - b)).sort((a, b) => {
    if (a.length !== b.length) return a.length - b.length;
    return key(a).localeCompare(key(b));
  });
}

test('HomCloud upstream - tetragon 1 (MAP1) volume-optimal cycles', () => {
  const cases = readFixture('optimal_volume_cases.json');
  const c = cases.tetragon_map1;
  const complex = toComplex(c);

  const res = tda.volumeOptimalCycles(complex, { dim: c.dim });
  const mat = tda.materialize(res);

  assert.strictEqual(mat.length, c.expected_cycles.length);

  for (let i = 0; i < c.expected_cycles.length; i++) {
    const exp = c.expected_cycles[i];
    const actual = mat[i];
    assert.strictEqual(actual.birth, exp.birth);
    assert.strictEqual(actual.death, exp.death);
    assert.deepStrictEqual(
      Array.from(actual.cycleVertices).sort((a, b) => a - b),
      exp.cycleVertices.slice().sort((a, b) => a - b)
    );
    assert.deepStrictEqual(
      sortSimplices(actual.volumeSimplices),
      sortSimplices(exp.volumeSimplices)
    );
    assert.deepStrictEqual(
      sortSimplices(actual.cycleSimplices),
      sortSimplices(exp.cycleSimplices)
    );
  }

  // Also query specific pair [1.0, 4.0]
  const singleRes = tda.volumeOptimalCycles(complex, { dim: 1, pair: [1.0, 4.0] });
  const singleMat = tda.materialize(singleRes);
  assert.strictEqual(singleMat.length, 1);
  assert.strictEqual(singleMat[0].birth, 1.0);
  assert.strictEqual(singleMat[0].death, 4.0);
  assert.deepStrictEqual(
    sortSimplices(singleMat[0].volumeSimplices),
    sortSimplices([[0, 1, 3], [1, 2, 3]])
  );
});

test('HomCloud upstream - tetragon 2 (MAP2) volume-optimal cycles', () => {
  const cases = readFixture('optimal_volume_cases.json');
  const c = cases.tetragon_map2;
  const complex = toComplex(c);

  const res = tda.volumeOptimalCycles(complex, { dim: c.dim });
  const mat = tda.materialize(res);

  assert.strictEqual(mat.length, c.expected_cycles.length);

  for (let i = 0; i < c.expected_cycles.length; i++) {
    const exp = c.expected_cycles[i];
    const actual = mat[i];
    assert.strictEqual(actual.birth, exp.birth);
    assert.strictEqual(actual.death, exp.death);
    assert.deepStrictEqual(
      Array.from(actual.cycleVertices).sort((a, b) => a - b),
      exp.cycleVertices.slice().sort((a, b) => a - b)
    );
    assert.deepStrictEqual(
      sortSimplices(actual.volumeSimplices),
      sortSimplices(exp.volumeSimplices)
    );
    assert.deepStrictEqual(
      sortSimplices(actual.cycleSimplices),
      sortSimplices(exp.cycleSimplices)
    );
  }
});

test('HomCloud upstream - tetrahedron boundary optimal 1-cycle', () => {
  const cases = readFixture('optimal_volume_cases.json');
  const c = cases.tetrahedron_boundary;
  const complex = toComplex(c);

  const res = tda.volumeOptimalCycles(complex, { dim: c.dim, pair: c.query_pair });
  const mat = tda.materialize(res);

  assert.strictEqual(mat.length, 1);
  const cycle = mat[0];
  assert.strictEqual(cycle.found, true);
  assert.strictEqual(cycle.birth, c.expected_cycle.birth);
  assert.strictEqual(cycle.death, c.expected_cycle.death);
  assert.deepStrictEqual(
    Array.from(cycle.cycleVertices).sort((a, b) => a - b),
    c.expected_cycle.cycleVertices.slice().sort((a, b) => a - b)
  );
  assert.deepStrictEqual(
    sortSimplices(cycle.cycleSimplices),
    sortSimplices(c.expected_cycle.cycleSimplices)
  );
  assert.deepStrictEqual(
    sortSimplices(cycle.volumeSimplices),
    sortSimplices(c.expected_cycle.volumeSimplices)
  );
});

import { registerObservations } from './upstream_observed_helpers.mjs';
registerObservations('homcloud');
