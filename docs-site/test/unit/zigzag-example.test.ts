/**
 * Unit tests of the zigzag persistence figure's pure helpers (src/tda-docs/examples/zigzag-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  DEFAULT_STEP,
  VERTEX_POS,
  ZIGZAG_SEQUENCES,
  activeBetti,
  complexAt,
  zigzagBarsOf,
  type ZigzagBar,
  type ZigzagSequenceId,
  type ZigzagStep,
} from "../../src/tda-docs/examples/zigzag-example.ts";

const SEQUENCE_IDS: readonly ZigzagSequenceId[] = ["break-rebuild", "cap-puncture", "merge-loops"];

test("VERTEX_POS places four distinct vertices inside [0, 1] x [0, 1]", () => {
  const keys = Object.keys(VERTEX_POS)
    .map(Number)
    .sort((a, b) => a - b);
  assert.deepEqual(keys, [0, 1, 2, 3]);
  const seen = new Set<string>();
  for (const v of keys) {
    const [x, y] = VERTEX_POS[v]!;
    assert.ok(x >= 0 && x <= 1 && y >= 0 && y <= 1, `vertex ${v} out of unit square`);
    seen.add(`${x},${y}`);
  }
  assert.equal(seen.size, 4);
});

test("DEFAULT_STEP is within bounds for every sequence", () => {
  for (const id of SEQUENCE_IDS) {
    const seq = ZIGZAG_SEQUENCES[id];
    assert.ok(seq.length > 0, `${id} is non-empty`);
    const def = DEFAULT_STEP[id];
    assert.ok(Number.isInteger(def) && def >= 0 && def < seq.length, `${id} default step ${def} in range`);
  }
});

test("every sequence in ZIGZAG_SEQUENCES is a valid zigzag of simplicial complexes", () => {
  for (const id of SEQUENCE_IDS) {
    const seq = ZIGZAG_SEQUENCES[id];
    const present = new Map<number, ZigzagStep>();
    for (let i = 0; i < seq.length; i++) {
      const s = seq[i]!;
      if (s.type === "insert") {
        assert.ok(!present.has(s.cell), `${id} op ${i}: cell ${s.cell} already present`);
        if (s.dim === 0) {
          assert.equal(s.boundary.length, 0);
          assert.deepEqual(s.verts, [s.cell]);
          assert.ok(s.cell in VERTEX_POS);
        } else if (s.dim === 1) {
          assert.equal(s.boundary.length, 2);
          assert.notEqual(s.boundary[0], s.boundary[1]);
          for (const face of s.boundary) {
            const f = present.get(face);
            assert.ok(f && f.dim === 0, `${id} op ${i}: missing 0-face ${face}`);
          }
          assert.deepEqual(
            [...s.verts].sort((a, b) => a - b),
            [...s.boundary].sort((a, b) => a - b),
          );
        } else {
          assert.equal(s.boundary.length, 3);
          const vCount = new Map<number, number>();
          for (const face of s.boundary) {
            const f = present.get(face);
            assert.ok(f && f.dim === 1, `${id} op ${i}: missing 1-face ${face}`);
            for (const v of f.verts) vCount.set(v, (vCount.get(v) ?? 0) + 1);
          }
          for (const [v, count] of vCount) {
            assert.equal(count % 2, 0, `${id} op ${i}: boundary of boundary non-zero at vertex ${v}`);
          }
          assert.deepEqual(
            [...s.verts].sort((a, b) => a - b),
            [...vCount.keys()].sort((a, b) => a - b),
          );
        }
        present.set(s.cell, s);
      } else {
        assert.ok(present.has(s.cell), `${id} op ${i}: cannot remove absent cell ${s.cell}`);
        assert.equal(s.boundary.length, 0);
        for (const [otherId, other] of present) {
          if (otherId !== s.cell) {
            assert.ok(
              !other.boundary.includes(s.cell),
              `${id} op ${i}: cell ${s.cell} still has coface ${otherId}`,
            );
          }
        }
        present.delete(s.cell);
      }
    }
  }
});

test("complexAt: reconstructs insertions, removals, and cell-id reuse in break-rebuild", () => {
  const seq = ZIGZAG_SEQUENCES["break-rebuild"];

  const at0 = complexAt(seq, 0);
  assert.deepEqual(at0.vertices, [0]);
  assert.deepEqual(at0.edges, []);
  assert.deepEqual(at0.triangles, []);
  assert.deepEqual(at0.changed, seq[0]);

  // Step 7 closes the 4-cycle.
  const at7 = complexAt(seq, 7);
  assert.deepEqual(at7.vertices, [0, 1, 2, 3]);
  assert.equal(at7.edges.length, 4);
  assert.equal(at7.changed.cell, 13);
  assert.equal(at7.changed.type, "insert");

  // Step 10 removes vertex 3 after removing its two incident edges.
  const at10 = complexAt(seq, 10);
  assert.deepEqual(at10.vertices, [0, 1, 2]);
  assert.deepEqual(
    at10.edges.map((e) => e.cell),
    [10, 11],
  );
  assert.equal(at10.changed.type, "remove");
  assert.equal(at10.changed.cell, 3);

  // Step 13 reinserts the reused ids and restores the full 4-cycle.
  const at13 = complexAt(seq, 13);
  assert.deepEqual(at13.vertices, [0, 1, 2, 3]);
  assert.deepEqual(
    at13.edges.map((e) => e.cell).sort((a, b) => a - b),
    [10, 11, 12, 13],
  );
});

test("complexAt: tracks triangles and clamps out-of-range step indices", () => {
  const seq = ZIGZAG_SEQUENCES["cap-puncture"];
  assert.equal(complexAt(seq, 6).triangles.length, 1);
  assert.deepEqual(complexAt(seq, 6).triangles[0], { cell: 20, verts: [0, 1, 2] });
  assert.equal(complexAt(seq, 7).triangles.length, 0);
  assert.equal(complexAt(seq, 11).triangles.length, 1);

  // Extremes and out-of-range clamping.
  assert.deepEqual(complexAt(seq, -5), complexAt(seq, 0));
  assert.deepEqual(complexAt(seq, 999), complexAt(seq, seq.length - 1));
});

test("complexAt: single-step sequence and vertex sorting regardless of insertion order", () => {
  const only: readonly ZigzagStep[] = [{ type: "insert", cell: 2, dim: 0, boundary: [], verts: [2] }];
  const snap1 = complexAt(only, 0);
  assert.deepEqual(snap1.vertices, [2]);
  assert.deepEqual(snap1.edges, []);
  assert.deepEqual(snap1.triangles, []);
  assert.deepEqual(complexAt(only, 5), snap1);

  const reverseOrder: readonly ZigzagStep[] = [
    { type: "insert", cell: 3, dim: 0, boundary: [], verts: [3] },
    { type: "insert", cell: 1, dim: 0, boundary: [], verts: [1] },
    { type: "insert", cell: 0, dim: 0, boundary: [], verts: [0] },
  ];
  assert.deepEqual(complexAt(reverseOrder, 2).vertices, [0, 1, 3]);
});

test("zigzagBarsOf: sorts within each dimension, annotates all endpoint kinds, handles ties", () => {
  const steps: readonly ZigzagStep[] = [
    { type: "insert", cell: 0, dim: 0, boundary: [], verts: [0] }, // 0: insert
    { type: "remove", cell: 0, dim: 0, boundary: [], verts: [0] }, // 1: remove
    { type: "insert", cell: 1, dim: 0, boundary: [], verts: [1] }, // 2: insert
    { type: "remove", cell: 1, dim: 0, boundary: [], verts: [1] }, // 3: remove
  ];
  // Unsorted input with birth tie in H0 (2 -> 3 and 2 -> Infinity) and all 4 finite kinds + persists.
  const indexPairs = [
    Float64Array.of(2, Infinity, 2, 3, 0, 2),
    Float64Array.of(1, 3, 1, 2, 0, 1, 3, Infinity),
  ];
  const bars = zigzagBarsOf(indexPairs, steps);
  assert.deepEqual(bars, [
    { dim: 0, birth: 0, death: 2, birthKind: "insert", deathKind: "insert" },
    { dim: 0, birth: 2, death: 3, birthKind: "insert", deathKind: "remove" },
    { dim: 0, birth: 2, death: Infinity, birthKind: "insert", deathKind: "persists" },
    { dim: 1, birth: 0, death: 1, birthKind: "insert", deathKind: "remove" },
    { dim: 1, birth: 1, death: 2, birthKind: "remove", deathKind: "insert" },
    { dim: 1, birth: 1, death: 3, birthKind: "remove", deathKind: "remove" },
    { dim: 1, birth: 3, death: Infinity, birthKind: "remove", deathKind: "persists" },
  ]);
});

test("zigzagBarsOf: edge cases (empty inputs, odd trailing element, out-of-range indices)", () => {
  assert.deepEqual(zigzagBarsOf([], []), []);
  assert.deepEqual(zigzagBarsOf([[], []], []), []);
  // Odd length ignores dangling unpaired element; out-of-range step falls back to defaults.
  assert.deepEqual(zigzagBarsOf([[5, 9, 99]], []), [
    { dim: 0, birth: 5, death: 9, birthKind: "insert", deathKind: "remove" },
  ]);
});

test("activeBetti: half-open [birth, death) boundaries, essential bars, ties, and higher dims", () => {
  assert.deepEqual(activeBetti([], 0), [0, 0]);

  const bars: readonly ZigzagBar[] = [
    { dim: 0, birth: 0, death: Infinity, birthKind: "insert", deathKind: "persists" },
    { dim: 0, birth: 2, death: 4, birthKind: "insert", deathKind: "insert" },
    { dim: 0, birth: 2, death: 2, birthKind: "insert", deathKind: "remove" }, // zero-length
    { dim: 1, birth: 4, death: 6, birthKind: "insert", deathKind: "remove" },
    { dim: 1, birth: 4, death: Infinity, birthKind: "remove", deathKind: "persists" },
    { dim: 2, birth: 0, death: Infinity, birthKind: "insert", deathKind: "persists" }, // dim >= 2 ignored
  ];

  assert.deepEqual(activeBetti(bars, -1), [0, 0]);
  assert.deepEqual(activeBetti(bars, 0), [1, 0]);
  assert.deepEqual(activeBetti(bars, 1), [1, 0]);
  assert.deepEqual(activeBetti(bars, 2), [2, 0]);
  assert.deepEqual(activeBetti(bars, 3), [2, 0]);
  // At step 4, [2, 4) has died and both H1 bars born at 4 are active.
  assert.deepEqual(activeBetti(bars, 4), [1, 2]);
  assert.deepEqual(activeBetti(bars, 5), [1, 2]);
  // At step 6, [4, 6) has died while [4, Infinity) persists.
  assert.deepEqual(activeBetti(bars, 6), [1, 1]);
  assert.deepEqual(activeBetti(bars, 1000), [1, 1]);
});
