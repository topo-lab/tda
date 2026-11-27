/**
 * Unit tests of the Volume-optimal cycles figure's pure helpers
 * (src/tda-docs/examples/volume-optimal-cycles-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DIAGRAM_MAX,
  DIAGRAM_TICKS,
  MESH_BOUNDS,
  MIN_PERSISTENCE,
  VOC_POINTS,
  fmt3,
  linScale,
  meshEdgesOf,
  sortCycles,
  vocRows,
} from "../../src/tda-docs/examples/volume-optimal-cycles-example.ts";

test("constants: 21 planar points inside MESH_BOUNDS, MIN_PERSISTENCE and round diagram ticks", () => {
  assert.equal(VOC_POINTS.length, 21);
  assert.equal(MIN_PERSISTENCE, 0.02);

  const seen = new Set<string>();
  for (const [x, y, z] of VOC_POINTS) {
    assert.equal(z, 0, "all points lie in z = 0");
    assert.ok(x > MESH_BOUNDS.xMin && x < MESH_BOUNDS.xMax);
    assert.ok(y > MESH_BOUNDS.yMin && y < MESH_BOUNDS.yMax);
    const key = `${x},${y}`;
    assert.ok(!seen.has(key), `duplicate point ${key}`);
    seen.add(key);
  }

  // Diagram ticks are round tenths, strictly increasing, and cover [0, DIAGRAM_MAX].
  assert.equal(DIAGRAM_TICKS[0], 0);
  assert.equal(DIAGRAM_TICKS[DIAGRAM_TICKS.length - 1], DIAGRAM_MAX);
  for (let i = 0; i < DIAGRAM_TICKS.length; i++) {
    const v = DIAGRAM_TICKS[i]!;
    assert.ok(Math.abs(Math.round(v * 10) / 10 - v) < 1e-12, `tick ${v} is a round tenth`);
    if (i > 0) assert.ok(v > DIAGRAM_TICKS[i - 1]!);
  }
});

test("vocRows: returns fresh mutable 3D rows matching VOC_POINTS", () => {
  const rows = vocRows();
  assert.equal(rows.length, VOC_POINTS.length);
  for (let i = 0; i < VOC_POINTS.length; i++) {
    assert.deepEqual(rows[i], [...VOC_POINTS[i]!]);
  }
  rows[0]![0] = 123;
  assert.equal(VOC_POINTS[0]![0], -0.07);
  assert.equal(vocRows()[0]![0], -0.07);
});

test("linScale: maps domain endpoints to panel endpoints for mesh and diagram panels", () => {
  const sx = linScale(MESH_BOUNDS.xMin, MESH_BOUNDS.xMax, 16, 364);
  assert.equal(sx(MESH_BOUNDS.xMin), 16);
  assert.equal(sx(MESH_BOUNDS.xMax), 364);
  assert.ok(Math.abs(sx((MESH_BOUNDS.xMin + MESH_BOUNDS.xMax) / 2) - 190) < 1e-12);

  const sy = linScale(MESH_BOUNDS.yMin, MESH_BOUNDS.yMax, 234, 16);
  assert.equal(sy(MESH_BOUNDS.yMin), 234);
  assert.equal(sy(MESH_BOUNDS.yMax), 16);

  const dx = linScale(0, DIAGRAM_MAX, 38, 264);
  assert.equal(dx(0), 38);
  assert.equal(dx(DIAGRAM_MAX), 264);
});

test("sortCycles: filters unfound items, computes persistence, sorts persistence desc then birth asc", () => {
  assert.deepEqual(sortCycles([]), []);
  assert.deepEqual(
    sortCycles([
      {
        birth: 0.1,
        death: 0.3,
        cycleVertices: [],
        cycleSimplices: [],
        volumeSimplices: [],
        found: false,
      },
    ]),
    [],
  );

  // Single found item.
  const single = sortCycles([
    {
      birth: 0.05,
      death: 0.25,
      cycleVertices: [0, 1, 2],
      cycleSimplices: [
        [0, 1],
        [1, 2],
        [0, 2],
      ],
      volumeSimplices: [[0, 1, 2]],
      found: true,
    },
  ]);
  assert.equal(single.length, 1);
  assert.ok(Math.abs(single[0]!.persistence - 0.2) < 1e-12);
  assert.deepEqual(single[0]!.cycleVertices, [0, 1, 2]);

  // Multiple items with unfound entry and an exact persistence tie (broken by birth ascending).
  const sorted = sortCycles([
    {
      birth: 0.2,
      death: 0.3,
      cycleVertices: [3, 4, 5],
      cycleSimplices: [],
      volumeSimplices: [],
      found: true,
    },
    {
      birth: 0.05,
      death: 0.45,
      cycleVertices: [0, 1, 2],
      cycleSimplices: [],
      volumeSimplices: [],
      found: true,
    },
    {
      birth: 0.1,
      death: 0.2,
      cycleVertices: [6, 7, 8],
      cycleSimplices: [],
      volumeSimplices: [],
      found: true,
    },
    {
      birth: 0.01,
      death: 0.99,
      cycleVertices: [9],
      cycleSimplices: [],
      volumeSimplices: [],
      found: false,
    },
    {
      birth: 0.15,
      death: 0.15,
      cycleVertices: [10],
      cycleSimplices: [],
      volumeSimplices: [],
      found: true,
    },
  ]);

  assert.equal(sorted.length, 4);
  assert.deepEqual(
    sorted.map((c) => c.birth),
    [0.05, 0.1, 0.2, 0.15],
  );
  assert.ok(Math.abs(sorted[0]!.persistence - 0.4) < 1e-12);
  assert.ok(Math.abs(sorted[1]!.persistence - 0.1) < 1e-12);
  assert.ok(Math.abs(sorted[2]!.persistence - 0.1) < 1e-12);
  assert.equal(sorted[3]!.persistence, 0);
});

test("meshEdgesOf: keeps only 1-simplices in order and handles empty or vertex-only inputs", () => {
  assert.deepEqual(meshEdgesOf([]), []);
  assert.deepEqual(meshEdgesOf([{ vertices: [0] }]), []);
  assert.deepEqual(
    meshEdgesOf([
      { vertices: [0] },
      { vertices: [0, 1] },
      { vertices: [0, 1, 2] },
      { vertices: [1, 2] },
      { vertices: [0, 1, 2, 3] },
    ]),
    [
      [0, 1],
      [1, 2],
    ],
  );
});

test("fmt3: formats finite numbers, zero, negative zero and Infinity", () => {
  assert.equal(fmt3(0), "0.000");
  assert.equal(fmt3(-0), "0.000");
  assert.equal(fmt3(Infinity), "∞");
  assert.equal(fmt3(0.049725), "0.050");
  assert.equal(fmt3(0.459004), "0.459");
  assert.equal(fmt3(-0.1234), "-0.123");
});
