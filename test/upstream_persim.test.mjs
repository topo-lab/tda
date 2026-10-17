import { test } from 'node:test';
import assert from 'node:assert';
import * as fs from 'node:fs';
import * as path from 'node:path';
import * as tda from '@topolab/tda-wasm';

await tda.load();

const FIXTURES_DIR = path.resolve('test/fixtures/upstream/persim');

function readFixture(filename) {
  const filepath = path.join(FIXTURES_DIR, filename);
  return JSON.parse(fs.readFileSync(filepath, 'utf8'));
}

test('persim upstream - bottleneck distances', () => {
  const data = readFixture('distances.json');
  for (const [name, c] of Object.entries(data.bottleneck)) {
    const res = tda.diagramBottleneck(c.diagram_a, c.diagram_b);
    const diff = Math.abs(res.distance - c.expected);
    const tol = c.tolerance || 1e-12;
    assert.ok(
      diff <= tol,
      `Bottleneck ${name} failed: got ${res.distance}, expected ${c.expected}, diff ${diff} > ${tol}`
    );
  }
});

test('persim upstream - wasserstein distances', () => {
  const data = readFixture('distances.json');
  for (const [name, c] of Object.entries(data.wasserstein)) {
    const res = tda.diagramWasserstein(c.diagram_a, c.diagram_b, {
      order: c.order,
      internalP: c.internal_p,
    });
    const diff = Math.abs(res.distance - c.expected);
    const tol = c.tolerance || 1e-12;
    assert.ok(
      diff <= tol,
      `Wasserstein ${name} failed: got ${res.distance}, expected ${c.expected}, diff ${diff} > ${tol}`
    );
  }
});

test('persim upstream - persistence landscapes agree on exact evaluations', () => {
  const data = readFixture('landscapes.json');
  for (const [name, c] of Object.entries(data)) {
    if (c.disagreement) {
      // Disagreeing cases are verified in the dedicated disagreement test below
      continue;
    }
    const layers = tda.persistenceLandscape(c.diagram, {
      grid: c.grid,
      layers: c.layers,
    });
    assert.strictEqual(layers.length, c.layers);
    for (let l = 0; l < c.layers; l++) {
      for (let i = 0; i < c.grid.length; i++) {
        const diff = Math.abs(layers[l][i] - c.expected[l][i]);
        assert.ok(
          diff <= (c.tolerance || 1e-12),
          `Landscape ${name} layer ${l} pt ${i} failed: got ${layers[l][i]}, expected ${c.expected[l][i]}`
        );
      }
    }
  }
});

test('persim upstream - persistence landscapes known disagreement on duplicate bars', () => {
  // KNOWN DISAGREEMENT: see test/fixtures/upstream/persim/DISAGREEMENTS.md
  // Upstream persim has a bug in PersLandscapeExact where duplicate bars
  // trigger L.append(L[-1]), duplicating the full landscape curve of layer 1
  // rather than the pointwise multiset maximum.
  // We assert OUR current mathematically correct output.
  const data = readFixture('landscapes.json');
  const c = data.duplicate_bars;
  const layers = tda.persistenceLandscape(c.diagram, {
    grid: c.grid,
    layers: c.layers,
  });

  assert.strictEqual(layers.length, 3);
  for (let l = 0; l < c.layers; l++) {
    for (let i = 0; i < c.grid.length; i++) {
      const diff = Math.abs(layers[l][i] - c.mathematical_correct_expected[l][i]);
      assert.ok(
        diff <= (c.tolerance || 1e-12),
        `duplicate_bars layer ${l} pt ${i}: got ${layers[l][i]}, expected ${c.mathematical_correct_expected[l][i]}`
      );
    }
  }

  // Confirm that at t = 4.5 (index 3), our layer 2 is 0.5, while upstream asserted 1.5
  assert.strictEqual(layers[1][3], 0.5);
  assert.notStrictEqual(layers[1][3], c.upstream_persim_expected[1][3]);
});

test('persim upstream - persistence image empty diagram', () => {
  const data = readFixture('images.json');
  const c = data.empty_diagram;
  const img = tda.persistenceImage(c.diagram, {
    bounds: c.bounds,
    resolution: c.resolution,
  });
  assert.deepStrictEqual(img.shape, c.expected_shape);
  for (const v of img.values) {
    assert.strictEqual(v, 0);
  }
});

import { registerObservations } from './upstream_observed_helpers.mjs';
registerObservations('persim');
