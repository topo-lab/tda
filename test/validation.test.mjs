/**
 * The weighted alpha complex against GUDHI's documentation example:
 * https://gudhi.inria.fr/doc/latest/group__alpha__complex.html
 *
 * Expected from GUDHI's weighted 3D example (not the 4D unweighted one):
 * dimension 3, 29 simplices, 5 vertices (5, 10, 10 and 4 simplices of
 * dimensions 0 to 3). Each site here lies in its own power cell, so the value is minus its weight (here -4 for four
 * of them), not 0.
 */

import { test } from 'node:test';
import assert from 'node:assert/strict';
import * as tda from '@topolab/tda';

await tda.load();

// Weighted points from the GUDHI example.
const POINTS = tda.pointCloud([
  [1, -1, -1],
  [-1, 1, -1],
  [-1, -1, 1],
  [1, 1, 1],
  [2, 2, 2]
]);
const WEIGHTS = [4, 4, 4, 4, 1];

test("the weighted alpha complex of GUDHI's documentation example", () => {
  const complex = tda.alphaComplex(POINTS, { weights: WEIGHTS });
  const simplices = tda.materialize(complex);
  const counts = [0, 0, 0, 0];
  for (const s of simplices) counts[s.vertices.length - 1]++;
  assert.equal(complex.scale, 'squaredRadius');
  assert.equal(simplices.length, 29);
  assert.deepEqual(counts, [5, 10, 10, 4]);
  const vertexValues = simplices.filter((s) => s.vertices.length === 1).map((s) => s.filtration);
  assert.deepEqual(vertexValues.sort((a, b) => a - b), [-4, -4, -4, -4, -1]);
  // The documented order: value, then dimension, then lexicographic on the
  // increasing vertex lists, every simplex's vertices increasing.
  const compare = (a, b) => {
    if (a.filtration !== b.filtration) return a.filtration - b.filtration;
    if (a.vertices.length !== b.vertices.length) return a.vertices.length - b.vertices.length;
    const k = a.vertices.findIndex((v, j) => v !== b.vertices[j]);
    return k < 0 ? 0 : a.vertices[k] - b.vertices[k];
  };
  for (let i = 1; i < simplices.length; i++) {
    assert.ok(compare(simplices[i - 1], simplices[i]) < 0, `simplices ${i - 1} and ${i} out of the documented order`);
  }
  for (const s of simplices) for (let k = 1; k < s.vertices.length; k++) assert.ok(s.vertices[k - 1] < s.vertices[k]);
});
