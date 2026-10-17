import { test } from 'node:test';
import assert from 'node:assert';
import * as fs from 'node:fs';
import * as path from 'node:path';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const FIXTURES_DIR = path.resolve('test/fixtures/upstream/giotto_tda');

function readFixture(filename) {
  const filepath = path.join(FIXTURES_DIR, filename);
  return JSON.parse(fs.readFileSync(filepath, 'utf8'));
}

test('giotto-tda upstream - Vietoris-Rips persistence', () => {
  const cases = readFixture('simplicial_vrp.json');
  for (const [name, c] of Object.entries(cases)) {
    const res = tda.ripsPersistence(
      { coords: Float64Array.from(c.points), d: c.d },
      { maxEdgeLength: c.max_edge_length, maxSimplexDim: 2 }
    );

    // Filter finite H0 pairs
    const actualH0 = [];
    for (let i = 0; i < res.pairs[0].length; i += 2) {
      const b = res.pairs[0][i];
      const d = res.pairs[0][i + 1];
      if (Number.isFinite(d)) {
        actualH0.push([b, d]);
      }
    }
    actualH0.sort((a, b) => (a[1] - a[0]) - (b[1] - b[0]));
    const expectedH0 = c.expected_pairs_h0.slice().sort((a, b) => (a[1] - a[0]) - (b[1] - b[0]));

    assert.strictEqual(actualH0.length, expectedH0.length, `${name} H0 count mismatch`);
    for (let i = 0; i < expectedH0.length; i++) {
      assert.ok(
        Math.abs(actualH0[i][0] - expectedH0[i][0]) <= c.tolerance,
        `${name} H0 birth mismatch at ${i}`
      );
      assert.ok(
        Math.abs(actualH0[i][1] - expectedH0[i][1]) <= c.tolerance,
        `${name} H0 death mismatch at ${i}`
      );
    }

    // Filter finite H1 pairs
    const actualH1 = [];
    for (let i = 0; i < res.pairs[1].length; i += 2) {
      const b = res.pairs[1][i];
      const d = res.pairs[1][i + 1];
      if (Number.isFinite(d)) {
        actualH1.push([b, d]);
      }
    }
    actualH1.sort((a, b) => (a[1] - a[0]) - (b[1] - b[0]));
    const expectedH1 = c.expected_pairs_h1.slice().sort((a, b) => (a[1] - a[0]) - (b[1] - b[0]));

    assert.strictEqual(actualH1.length, expectedH1.length, `${name} H1 count mismatch`);
    for (let i = 0; i < expectedH1.length; i++) {
      assert.ok(
        Math.abs(actualH1[i][0] - expectedH1[i][0]) <= c.tolerance,
        `${name} H1 birth mismatch at ${i}`
      );
      assert.ok(
        Math.abs(actualH1[i][1] - expectedH1[i][1]) <= c.tolerance,
        `${name} H1 death mismatch at ${i}`
      );
    }
  }
});

test('giotto-tda upstream - cubical persistence on 2D grid', () => {
  const cases = readFixture('cubical.json');
  const c = cases.test_cubical_5x2;
  const res = tda.cubicalPersistence({
    shape: c.shape,
    values: Float64Array.from(c.values),
  });

  const finiteH0 = [];
  for (let i = 0; i < res.pairs[0].length; i += 2) {
    const b = res.pairs[0][i];
    const d = res.pairs[0][i + 1];
    if (Number.isFinite(d)) {
      finiteH0.push([b, d]);
    }
  }

  assert.strictEqual(finiteH0.length, c.expected_pairs_h0.length);
  for (let i = 0; i < c.expected_pairs_h0.length; i++) {
    assert.ok(
      Math.abs(finiteH0[i][0] - c.expected_pairs_h0[i][0]) <= c.tolerance,
      `Cubical H0 birth mismatch`
    );
    assert.ok(
      Math.abs(finiteH0[i][1] - c.expected_pairs_h0[i][1]) <= c.tolerance,
      `Cubical H0 death mismatch`
    );
  }
});

test('giotto-tda upstream - Betti curves', () => {
  const cases = readFixture('diagram_representations.json');
  const c = cases.test_betti_curve;
  const diagram = {
    pairs: [
      Float64Array.from(c.diagram_h0),
      Float64Array.from(c.diagram_h1),
    ],
  };

  const curvesH0 = tda.bettiCurve(diagram, c.grid_h0);
  const curvesH1 = tda.bettiCurve(diagram, c.grid_h1);

  assert.deepStrictEqual(Array.from(curvesH0[0]), c.expected_curve_h0);
  assert.deepStrictEqual(Array.from(curvesH1[1]), c.expected_curve_h1);
});

test('giotto-tda upstream - persistence landscapes', () => {
  const cases = readFixture('diagram_representations.json');
  const c = cases.test_persistence_landscape;

  const lsH0 = tda.persistenceLandscape(c.diagram_h0, {
    grid: c.grid_h0,
    layers: c.layers,
  });
  const lsH1 = tda.persistenceLandscape(c.diagram_h1, {
    grid: c.grid_h1,
    layers: c.layers,
  });

  for (let l = 0; l < c.layers; l++) {
    for (let i = 0; i < c.grid_h0.length; i++) {
      const diff0 = Math.abs(lsH0[l][i] - c.expected_layers_h0[l][i]);
      assert.ok(diff0 <= c.tolerance, `H0 layer ${l} pt ${i} mismatch`);
    }
    for (let i = 0; i < c.grid_h1.length; i++) {
      const diff1 = Math.abs(lsH1[l][i] - c.expected_layers_h1[l][i]);
      assert.ok(diff1 <= c.tolerance, `H1 layer ${l} pt ${i} mismatch`);
    }
  }
});

test('giotto-tda upstream - bottleneck amplitudes', () => {
  const data = readFixture('distances.json');
  const c = data.bottleneck_amplitudes;
  const tol = c.tolerance || 1e-12;

  // Diagram 0
  const d0H0 = tda.diagramBottleneck(c.diagram_0.h0, []).distance;
  const d0H1 = tda.diagramBottleneck(c.diagram_0.h1, []).distance;
  assert.ok(Math.abs(d0H0 - c.diagram_0.expected_h0_ampl) <= tol);
  assert.ok(Math.abs(d0H1 - c.diagram_0.expected_h1_ampl) <= tol);

  // Diagram 1
  const d1H0 = tda.diagramBottleneck(c.diagram_1.h0, []).distance;
  const d1H1 = tda.diagramBottleneck(c.diagram_1.h1, []).distance;
  assert.ok(Math.abs(d1H0 - c.diagram_1.expected_h0_ampl) <= tol);
  assert.ok(Math.abs(d1H1 - c.diagram_1.expected_h1_ampl) <= tol);

  // Diagram 2
  const d2H0 = tda.diagramBottleneck(c.diagram_2.h0, []).distance;
  const d2H1 = tda.diagramBottleneck(c.diagram_2.h1, []).distance;
  assert.ok(Math.abs(d2H0 - c.diagram_2.expected_h0_ampl) <= tol);
  assert.ok(Math.abs(d2H1 - c.diagram_2.expected_h1_ampl) <= tol);
});

import { registerObservations } from './upstream_observed_helpers.mjs';
registerObservations('giotto_tda');
