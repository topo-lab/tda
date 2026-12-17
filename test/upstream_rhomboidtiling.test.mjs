import { test } from 'node:test';
import assert from 'node:assert';
import * as fs from 'node:fs';
import * as path from 'node:path';
import * as tda from '@topolab/tda';

await tda.load();

const FIXTURES_DIR = path.resolve('test/fixtures/upstream/rhomboidtiling');

function readFixture(filename) {
  const filepath = path.join(FIXTURES_DIR, filename);
  return JSON.parse(fs.readFileSync(filepath, 'utf8'));
}

const key = (v) => v.slice().sort((a, b) => a - b).join(',');

test('rhomboidtiling upstream - 3D toy example order k=1', () => {
  const cases = readFixture('kfold_cases.json');
  const c = cases.toy_example_k1;
  const res = tda.orderKDelaunayMosaic(
    { coords: Float64Array.from(c.points), d: 3 },
    { k: c.k }
  );

  const simplices = tda.materialize(res);
  const byKey = new Map(simplices.map((s) => [key(s.vertices), s.filtration]));

  // Check expected tetrahedra
  const tets = simplices
    .filter((s) => s.vertices.length === 4)
    .map((s) => s.vertices.slice().sort((a, b) => a - b));

  assert.strictEqual(tets.length, c.expected_tetrahedra.length);
  for (const expectedTet of c.expected_tetrahedra) {
    const k = key(expectedTet);
    assert.ok(byKey.has(k), `Missing expected tetrahedron ${k}`);
  }

  // Check all expected simplices and filtration values
  for (const expectedSimplex of c.expected_simplices) {
    const k = key(expectedSimplex.vertices);
    assert.ok(byKey.has(k), `Missing expected simplex ${k}`);
    const actual = byKey.get(k);
    const diff = Math.abs(actual - expectedSimplex.filtration);
    assert.ok(
      diff <= 2 ** -44 * Math.abs(expectedSimplex.filtration),
      `Filtration mismatch on ${k}: got ${actual}, expected ${expectedSimplex.filtration}`
    );
  }
});

test('rhomboidtiling upstream - 3D toy example order k=2', () => {
  const cases = readFixture('kfold_cases.json');
  const c = cases.toy_example_k2;
  const res = tda.orderKDelaunayMosaic(
    { coords: Float64Array.from(c.points), d: 3 },
    { k: c.k }
  );

  assert.strictEqual(res.mosaicVertices.length, 10);
  assert.strictEqual(res.diagnostics.topRhomboids, c.expected_diagnostics.topRhomboids);
  assert.strictEqual(res.diagnostics.octahedra, c.expected_diagnostics.octahedra);

  const simplices = tda.materialize(res);

  // Check vertex filtrations
  const vertexSimplices = simplices.filter((s) => s.vertices.length === 1);
  for (const s of vertexSimplices) {
    const subsetKey = res.mosaicVertices[s.vertices[0]].slice().sort((a, b) => a - b).join(',');
    const expected = c.expected_vertex_filtrations[subsetKey];
    assert.notStrictEqual(expected, undefined, `Unexpected mosaic vertex ${subsetKey}`);
    const diff = Math.abs(s.filtration - expected);
    assert.ok(
      diff <= 2 ** -44 * Math.abs(expected),
      `Vertex ${subsetKey} filtration mismatch: got ${s.filtration}, expected ${expected}`
    );
  }

  // Check key edge filtrations
  const findSimplex = (lbls) => {
    const vIndices = lbls.map((lbl) =>
      res.mosaicVertices.findIndex((m) => m.join(',') === lbl.join(','))
    );
    vIndices.sort((a, b) => a - b);
    return simplices.find(
      (s) =>
        s.vertices.length === vIndices.length &&
        s.vertices.every((v, i) => v === vIndices[i])
    );
  };

  const e1 = findSimplex([[0, 1], [0, 4]]);
  assert.ok(e1, 'Missing edge {0,1}-{0,4}');
  assert.ok(
    Math.abs(e1.filtration - c.expected_edge_filtrations['0,1|0,4']) <= 2 ** -44 * Math.abs(c.expected_edge_filtrations['0,1|0,4']),
    `Edge {0,1}-{0,4} mismatch: got ${e1.filtration}, expected ${c.expected_edge_filtrations['0,1|0,4']}`
  );

  const e2 = findSimplex([[0, 2], [0, 4]]);
  assert.ok(e2, 'Missing edge {0,2}-{0,4}');
  assert.ok(
    Math.abs(e2.filtration - c.expected_edge_filtrations['0,2|0,4']) <= 2 ** -44 * Math.abs(c.expected_edge_filtrations['0,2|0,4']),
    `Edge {0,2}-{0,4} mismatch: got ${e2.filtration}, expected ${c.expected_edge_filtrations['0,2|0,4']}`
  );
});

test('rhomboidtiling upstream - minimal noncritical 3D example order k=1', () => {
  const cases = readFixture('kfold_cases.json');
  const c = cases.noncritical_minimal_k1;
  const res = tda.orderKDelaunayMosaic(
    { coords: Float64Array.from(c.points), d: 3 },
    { k: c.k }
  );

  const simplices = tda.materialize(res);
  const byKey = new Map(simplices.map((s) => [key(s.vertices), s.filtration]));

  for (const expectedSimplex of c.expected_simplices) {
    const k = key(expectedSimplex.vertices);
    assert.ok(byKey.has(k), `Missing expected simplex ${k}`);
    const actual = byKey.get(k);
    const diff = Math.abs(actual - expectedSimplex.filtration);
    assert.ok(
      diff <= 2 ** -44 * Math.abs(expectedSimplex.filtration),
      `Filtration mismatch on ${k}: got ${actual}, expected ${expectedSimplex.filtration}`
    );
  }
});

test('rhomboidtiling upstream - non-convex cluster order k=2', () => {
  const cases = readFixture('kfold_cases.json');
  const c = cases.non_convex_cluster_k2;
  const res = tda.orderKDelaunayMosaic(
    { coords: Float64Array.from(c.points), d: 3 },
    { k: c.k }
  );

  let topDim = -1;
  for (let i = 0; i + 1 < res.offsets.length; i++) {
    topDim = Math.max(topDim, res.offsets[i + 1] - res.offsets[i] - 1);
  }
  assert.strictEqual(topDim, c.expected_top_dimension);

  // Verify complex is closed under faces and monotone
  const simplices = tda.materialize(res);
  const byKey = new Map(simplices.map((s) => [key(s.vertices), s.filtration]));
  for (const s of simplices) {
    if (s.vertices.length < 2) continue;
    for (let skip = 0; skip < s.vertices.length; skip++) {
      const facet = s.vertices.filter((_, i) => i !== skip);
      const f = byKey.get(key(facet));
      assert.notStrictEqual(f, undefined, 'complex is not closed under faces');
      assert.ok(f <= s.filtration + 2 ** -44 * Math.abs(s.filtration), 'filtration is not monotone');
    }
  }
});

import { registerObservations } from './upstream_observed_helpers.mjs';
registerObservations('rhomboidtiling');
