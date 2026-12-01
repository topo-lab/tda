/**
 * Unit tests of the prepared complex figure's data and helpers (src/tda-docs/examples/prepared-complex-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  COEFFS,
  DEFAULT_COEFF,
  DIAGRAM_MAX,
  MIN_PERSISTENCE_MAX,
  MIN_PERSISTENCE_STEP,
  RP2_EDGES,
  RP2_INNER,
  RP2_OUTER,
  RP2_TRIANGLES,
  TIMING_BATCHES,
  TIMING_CALLS,
  median,
  rp2Simplices,
} from "../../src/tda-docs/examples/prepared-complex-example.ts";

test("the six-vertex projective plane: 15 edges, every pair of vertices, each edge on two triangles, χ = 1", () => {
  assert.equal(RP2_TRIANGLES.length, 10);
  assert.equal(RP2_EDGES.length, 15);
  const keys = new Set(RP2_EDGES.map((e) => e.join()));
  for (let a = 0; a < 6; a++) for (let b = a + 1; b < 6; b++) assert.ok(keys.has(`${a},${b}`));
  for (const [a, b] of RP2_EDGES) {
    const on = RP2_TRIANGLES.filter((t) => t.includes(a) && t.includes(b)).length;
    assert.equal(on, 2, `edge ${a},${b}`);
  }
  // Every vertex link is a 5-cycle: each vertex is on 5 triangles.
  for (let v = 0; v < 6; v++) assert.equal(RP2_TRIANGLES.filter((t) => t.includes(v)).length, 5);
  assert.equal(6 - 15 + 10, 1);
});

test("rp2Simplices: 31 simplices, each face entering no later than its cofaces, the last triangle 2 4 5 at 5.25", () => {
  const s = rp2Simplices();
  assert.equal(s.length, 31);
  const value = new Map(s.map((x) => [x.vertices.join(), x.filtration]));
  for (const x of s)
    if (x.vertices.length > 1)
      for (let i = 0; i < x.vertices.length; i++) {
        const face = x.vertices.filter((_, j) => j !== i).join();
        assert.ok(value.get(face)! <= x.filtration, `${face} before ${x.vertices}`);
      }
  assert.deepEqual(s[30], { vertices: [2, 4, 5], filtration: 5.25 });
  assert.equal(Math.max(...s.map((x) => x.filtration)), 5.25);
  assert.equal(Math.min(...s.filter((x) => x.vertices.length === 2).map((x) => x.filtration)), 1);
  assert.equal(Math.max(...s.filter((x) => x.vertices.length === 2).map((x) => x.filtration)), 2.4);
});

test("the disc picture: each outer copy closes a triangle of the complex on its pentagon edge", () => {
  assert.equal(RP2_INNER.length, 6);
  assert.deepEqual(RP2_INNER[0], [0, 0]);
  const tri = new Set(RP2_TRIANGLES.map((t) => [...t].sort().join()));
  for (const o of RP2_OUTER) {
    assert.ok(tri.has([...o.edge, o.vertex].sort().join()));
    assert.ok(Math.abs(Math.hypot(o.at[0], o.at[1]) - 1.75) < 1e-12);
  }
  // With the five fan triangles around vertex 0, the picture shows all ten.
  assert.equal(RP2_OUTER.length + 5, RP2_TRIANGLES.length);
});

test("median, the timing plan and the controls' ranges", () => {
  assert.equal(median([3, 1, 2]), 2);
  assert.equal(median([4, 1, 2, 3]), 2.5);
  assert.equal(TIMING_BATCHES * TIMING_CALLS, 100);
  assert.ok((COEFFS as readonly number[]).includes(DEFAULT_COEFF));
  assert.ok(MIN_PERSISTENCE_STEP > 0 && MIN_PERSISTENCE_MAX < DIAGRAM_MAX);
});
