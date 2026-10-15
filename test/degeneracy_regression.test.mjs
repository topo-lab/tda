/**
 * Degeneracy and reproducibility regression tests (WASM).
 *
 * Based on WASM_HONESTY.md facts:
 *  - Box filtration: deterministic, bit-identical on all input (no randomized
 *    insertion order).
 *  - Alpha / other Delaunay-backed paths: reproducible on all input since the
 *    Rust triangulations (2026-10-15), duplicate points and cocircular planar
 *    input included (see the Reproducibility row and
 *    test/triangulation_oracle.test.mjs); until then Geogram's randomized
 *    insertion order made them vary on such input.
 *  - Emission order: every builder lists its simplices in one documented
 *    order (value, then dimension, then lexicographic), and the persistence diagram
 *    does not depend on the order a complex's simplices are given in.
 */

import { test } from 'node:test';
import assert from 'node:assert';
import * as tda from '@topolab/tda-wasm';

await tda.load();

/** A point cloud from a flat coordinate array, `d` per point. */
const cloud = (flat, d) => ({ coords: Float64Array.from(flat), d });

/* ------------------------------------------------------------------ *
 * Degenerate inputs that must be handled explicitly, not crash.
 * ------------------------------------------------------------------ */

test('box_filtration - duplicate points connect at filtration 0', () => {
  const result = tda.boxFiltration(
    cloud([0, 0, 0, 0, 1, 1], 2), { stepSize: 0.25, growth: 0.5, maxSimplexDim: 2, boxes: true }
  );
  // Duplicate boxes always coincide — a well-defined pair.
  const map = new Map();
  for (const s of tda.materialize(result)) {
    const key = s.vertices.sort((a, b) => a - b).join(',');
    map.set(key, s.filtration);
  }
  assert.strictEqual(map.get('0,1'), 0, 'duplicate points must meet at 0');
});

test('box_filtration - coincident multi-point cloud', () => {
  // Three identical points — extreme degeneracy for any geometric algorithm.
  const result = tda.boxFiltration(
    cloud([0, 0, 0, 0, 0, 0], 2), { stepSize: 0.2, growth: 0.5, maxSimplexDim: 2, boxes: true }
  );
  assert.strictEqual(result.diagnostics.iterationCapHits, 0);
  // All pairs exist at 0; the complex is complete from step 0.
  assert.ok(result.numEdges >= 3, 'all pairs of coincident points connect');
});

test('box_filtration - collinear cloud is accepted', () => {
  const result = tda.boxFiltration(
    cloud([0, 0, 1, 0, 2, 0, 3, 0], 2), { stepSize: 0.5, growth: 0.5, maxSimplexDim: 2, boxes: true }
  );
  assert.strictEqual(result.diagnostics.iterationCapHits, 0);
  assert.ok(result.numEdges > 0, 'collinear cloud still connects');
});

test('box_filtration - single point is accepted, an empty cloud refused', () => {
  // A point cloud holds at least one point; 0.2 returned an empty complex.
  assert.throws(
    () => tda.boxFiltration({ coords: new Float64Array(0), d: 2 }, { stepSize: 0.5, growth: 0.5, maxSimplexDim: 2, boxes: true }),
    { name: 'RangeError', message: /^points\.coords must hold a positive whole number of points of 2 coordinates, got length 0$/ }
  );

  const single = tda.boxFiltration(
    cloud([1, 2, 3], 3), { stepSize: 0.5, growth: 0.5, maxSimplexDim: 2, boxes: true }
  );
  assert.strictEqual(single.filtrations.length, 1);
  assert.strictEqual(single.numEdges, 0);
  assert.strictEqual(single.numSteps, 0);
});

/* ------------------------------------------------------------------ *
 * Reproducibility: box is deterministic (integer steps, exact intervals).
 * ------------------------------------------------------------------ */

test('box_filtration - two calls on identical input are bit-identical', () => {
  // A non-trivial 3D cloud where randomness could matter if it existed.
  const points = cloud([
    0, 0, 0, 0.9, 0.2, 0.1, 0.3, 1.1, 0.4, 1.2, 1.0, 0.8,
    0.2, 0.4, 1.3, 1.4, 0.1, 1.1
  ], 3);
  const options = { stepSize: 0.2, growth: 0.5, maxSimplexDim: 3, boxes: true };
  const firstFlat = tda.boxFiltration(points, options);
  const secondFlat = tda.boxFiltration(points, options);
  const first = { simplices: tda.materialize(firstFlat), diagnostics: firstFlat.diagnostics };
  const second = { simplices: tda.materialize(secondFlat), diagnostics: secondFlat.diagnostics };

  assert.strictEqual(first.simplices.length, second.simplices.length);
  for (let i = 0; i < first.simplices.length; i++) {
    assert.deepStrictEqual(
      first.simplices[i].vertices.sort((a, b) => a - b),
      second.simplices[i].vertices.sort((a, b) => a - b)
    );
    assert.strictEqual(
      first.simplices[i].filtration,
      second.simplices[i].filtration,
      `simplex ${i} filtration mismatch`
    );
  }
  assert.deepStrictEqual(first.diagnostics, second.diagnostics);
});

/* ------------------------------------------------------------------ *
 * The order the simplices are given in does not change the diagram.
 * ------------------------------------------------------------------ */

test('box_filtration - result order does not affect persistence diagram', () => {
  const points = cloud([0, 0, 0.7, 0.2, 2, 1.5, 1, -1], 2);
  // Five steps leave the four points apart; without the cap two pairs of
  // them connect, so the second diagram has finite pairs.
  for (const maxSteps of [5, undefined]) {
    const result = tda.boxFiltration(points, { stepSize: 0.1, growth: 0.5, maxSteps, maxSimplexDim: 2 });
    const diagram = tda.persistence(result, { coeff: 2 });
    if (maxSteps === undefined) {
      assert.ok(diagram.pairs[0].some((death, i) => i % 2 === 1 && Number.isFinite(death)), 'expected finite H0 pairs');
    }

    // persistence() puts the simplices in the documented order itself, so the
    // same complex listed backwards, each simplex's vertices reversed, has the
    // same diagram, pair for pair.
    const shuffled = tda.flatten(
      tda.materialize(result).reverse().map((s) => ({ vertices: [...s.vertices].reverse(), filtration: s.filtration })),
      result.scale
    );
    assert.deepStrictEqual(tda.persistence(shuffled, { coeff: 2 }), diagram, `maxSteps ${maxSteps}`);
  }
});
