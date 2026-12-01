/**
 * Integration test of the cubical cells figure (CubicalCellsExample.tsx): its own computation (computeCubicalCells)
 * through @topolab/tda, checked against an independent T-construction (every bitmap position, valued by the
 * smallest pixel containing it, in the order value, dimension, position).
 * Run by `npm run test:integration`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import * as tda from "@topolab/tda";
import {
  PRESETS,
  byValue,
  computeCubicalCells,
  cycled,
  type Image,
} from "../../src/tda-docs/examples/cubical-cells-example.ts";

await tda.load();

/** The T-construction by hand: cell (r, c) of the bitmap is in the pixels (pr, pc) with |2pr + 1 − r| <= 1, etc. */
function independent(im: Image) {
  const [h, w] = im.shape;
  const cells: { r: number; c: number; dim: number; value: number; pos: number }[] = [];
  for (let r = 0; r <= 2 * h; r++)
    for (let c = 0; c <= 2 * w; c++) {
      let value = Infinity;
      for (let pr = 0; pr < h; pr++)
        for (let pc = 0; pc < w; pc++)
          if (Math.abs(2 * pr + 1 - r) <= 1 && Math.abs(2 * pc + 1 - c) <= 1)
            value = Math.min(value, im.values[pr * w + pc]!);
      cells.push({ r, c, dim: (r % 2) + (c % 2), value, pos: r * (2 * w + 1) + c });
    }
  cells.sort((a, b) => a.value - b.value || a.dim - b.dim || a.pos - b.pos);
  return cells.map(({ r, c, dim, value }) => ({ r, c, dim, value }));
}

const strip = (cells: { r: number; c: number; dim: number; value: number }[]) =>
  cells.map(({ r, c, dim, value }) => ({ r, c, dim, value }));

test("every preset: the cells, their values and their order are the T-construction's", () => {
  for (const [name, im] of Object.entries(PRESETS)) {
    const res = computeCubicalCells(tda, im);
    assert.deepEqual(strip(res.cells), independent(im), name);
    const [h, w] = im.shape;
    assert.deepEqual(res.counts, [(h + 1) * (w + 1), h * (w + 1) + (h + 1) * w, h * w], name);
    assert.deepEqual(
      res.cells.map((c) => c.order),
      res.cells.map((_, i) => i),
    );
  }
});

test("edited images: after raising pixels the cells still match", () => {
  let im = PRESETS.ramp;
  for (const i of [0, 5, 5, 11, 2, 7]) {
    im = cycled(im, i);
    assert.deepEqual(strip(computeCubicalCells(tda, im).cells), independent(im));
  }
});

test("the figure's readouts: ring and diagonal", () => {
  const ring = computeCubicalCells(tda, PRESETS.ring);
  assert.deepEqual(ring.counts, [36, 60, 25]);
  assert.equal(ring.cells.length, 121);
  assert.deepEqual(ring.cells[0], { r: 2, c: 2, dim: 0, value: 0, order: 0 });
  assert.equal(ring.cells.at(-1)!.value, 3);
  // The two diagonal pixels at 0 share their corner vertex (2, 2), which enters at 0.
  const diag = computeCubicalCells(tda, PRESETS.diagonal);
  assert.equal(diag.cells.find((c) => c.r === 2 && c.c === 2)!.value, 0);
  assert.equal(diag.cells.filter((c) => c.value === 0).length, 17);
});

test("the table rows: one per value, together covering every cell once in order", () => {
  for (const im of Object.values(PRESETS)) {
    const res = computeCubicalCells(tda, im);
    const rows = byValue(res.cells);
    assert.deepEqual(
      rows.map((r) => r.value),
      [...new Set(im.values)].sort((a, b) => a - b),
    );
    let next = 0;
    for (const r of rows) {
      assert.equal(r.first, next);
      assert.equal(
        r.last - r.first + 1,
        r.counts.reduce((a, b) => a + b, 0),
      );
      next = r.last + 1;
    }
    assert.equal(next, res.cells.length);
  }
  assert.deepEqual(
    byValue(computeCubicalCells(tda, PRESETS.ring).cells).map((r) => [r.value, ...r.counts]),
    [
      [0, 16, 24, 8],
      [3, 20, 36, 17],
    ],
  );
});
