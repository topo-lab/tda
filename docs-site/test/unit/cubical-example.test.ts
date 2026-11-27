/**
 * Unit tests of the Cubical complexes figure's pure helpers (src/tda-docs/examples/cubical-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  BRUSH_STEP,
  DEFAULT_THRESHOLD,
  GRID_SIZE,
  MAX_VALUE,
  MIN_VALUE,
  defaultImage,
  extractPairs,
  fmtValue,
  greyOpacity,
  groupPairs,
  isPairActive,
  paintPixel,
  scale,
  vSublevelCells,
  type PersistencePair,
} from "../../src/tda-docs/examples/cubical-example.ts";

test("defaultImage: 16×16 deterministic grid with documented left ring and right diagonal diamond", () => {
  const a = defaultImage();
  const b = defaultImage();
  assert.equal(a.length, GRID_SIZE * GRID_SIZE);
  assert.deepEqual(a, b);
  a[0] = 0;
  assert.equal(b[0], MAX_VALUE, "each call returns an independent copy");

  for (const v of b) {
    assert.ok(Number.isInteger(v) && v >= MIN_VALUE && v <= MAX_VALUE);
  }

  const at = (r: number, c: number) => b[r * GRID_SIZE + c];

  // Left ring: border of [3..11] × [1..7] is 1 except (7, 1) = 0; interior is MAX_VALUE (9).
  assert.equal(at(7, 1), 0);
  assert.equal(at(3, 1), 1);
  assert.equal(at(3, 4), 1);
  assert.equal(at(11, 7), 1);
  assert.equal(at(7, 4), MAX_VALUE);

  // Right diamond around (7, 12): 8 pixels at L1 distance 2 have value 2; 5 interior pixels have value 8.
  let dist2 = 0;
  let distLt2 = 0;
  for (let r = 4; r <= 10; r++) {
    for (let c = 9; c <= 15; c++) {
      const dist = Math.abs(r - 7) + Math.abs(c - 12);
      if (dist === 2) {
        assert.equal(at(r, c), 2);
        dist2++;
      } else if (dist < 2) {
        assert.equal(at(r, c), 8);
        distLt2++;
      } else {
        assert.equal(at(r, c), MAX_VALUE);
      }
    }
  }
  assert.equal(dist2, 8);
  assert.equal(distLt2, 5);

  // Background corners are MAX_VALUE.
  assert.equal(at(0, 0), MAX_VALUE);
  assert.equal(at(GRID_SIZE - 1, GRID_SIZE - 1), MAX_VALUE);
});

test("paintPixel: shifts by BRUSH_STEP, clamps to [MIN_VALUE, MAX_VALUE], never mutates input", () => {
  const img = defaultImage();
  const lowered = paintPixel(img, 0, 0, "lower");
  assert.equal(img[0], MAX_VALUE, "input unchanged");
  assert.equal(lowered[0], MAX_VALUE - BRUSH_STEP);

  const raised = paintPixel(lowered, 0, 0, "raise");
  assert.equal(raised[0], MAX_VALUE);

  // Clamping at MIN_VALUE and MAX_VALUE.
  const atMin = paintPixel(img, 7, 1, "lower"); // already 0
  assert.equal(atMin[7 * GRID_SIZE + 1], MIN_VALUE);
  assert.notEqual(atMin, img, "returns a copy even when clamped");

  const nearMin = paintPixel(img, 3, 1, "lower"); // 1 -> clamped to 0
  assert.equal(nearMin[3 * GRID_SIZE + 1], MIN_VALUE);

  const atMax = paintPixel(img, 0, 0, "raise"); // already 9
  assert.equal(atMax[0], MAX_VALUE);

  const nearMax = paintPixel(img, 7, 12, "raise"); // 8 -> clamped to 9
  assert.equal(nearMax[7 * GRID_SIZE + 12], MAX_VALUE);
});

test("paintPixel: out-of-bounds rows/cols and short arrays return an unchanged copy without wrapping", () => {
  const img = defaultImage();
  for (const [r, c] of [
    [-1, 0],
    [0, -1],
    [1, -1],
    [0, GRID_SIZE],
    [GRID_SIZE, 0],
    [GRID_SIZE, GRID_SIZE],
  ]) {
    const out = paintPixel(img, r, c, "lower");
    assert.deepEqual(out, img, `out-of-bounds (${r}, ${c}) must not modify any pixel`);
    assert.notEqual(out, img);
  }

  assert.deepEqual(paintPixel([], 0, 0, "lower"), []);
  assert.deepEqual(paintPixel([5], 0, 0, "lower"), [2]);
  assert.deepEqual(paintPixel([5], 0, 1, "lower"), [5]);
});

test("extractPairs: sorts by descending persistence, then ascending birth and death, per dimension", () => {
  assert.deepEqual(extractPairs([]), []);
  assert.deepEqual(extractPairs([[], []]), []);

  // Single pair and odd trailing entry ignored; H2 ignored.
  assert.deepEqual(extractPairs([[1, 5, 99], [], [0, 10]]), [{ dim: 0, birth: 1, death: 5 }]);

  const pairs = extractPairs([
    // H0: unsorted with essential class, tied persistence, and tied birth
    [2, 5, 0, Infinity, 1, 4, 1, 6, 2, 5],
    // H1: two finite pairs
    [2, 8, 1, 9],
  ]);

  assert.deepEqual(pairs, [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 1, death: 6 }, // persistence 5
    { dim: 0, birth: 1, death: 4 }, // persistence 3, birth 1
    { dim: 0, birth: 2, death: 5 }, // persistence 3, birth 2
    { dim: 0, birth: 2, death: 5 },
    { dim: 1, birth: 1, death: 9 }, // persistence 8
    { dim: 1, birth: 2, death: 8 }, // persistence 6
  ]);

  // Works with Float64Array inputs as returned by @topolab/tda.
  const typed = extractPairs([Float64Array.of(2, 9, 0, Infinity), Float64Array.of(2, 8, 1, 9)]);
  assert.deepEqual(typed, [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 2, death: 9 },
    { dim: 1, birth: 1, death: 9 },
    { dim: 1, birth: 2, death: 8 },
  ]);
});

test("groupPairs: collapses identical (dim, birth, death) pairs with counts and separates dims", () => {
  assert.deepEqual(groupPairs([]), []);

  const single: PersistencePair[] = [{ dim: 0, birth: 0, death: Infinity }];
  assert.deepEqual(groupPairs(single), [{ dim: 0, birth: 0, death: Infinity, count: 1 }]);

  const input: PersistencePair[] = [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 2, death: 8 },
    { dim: 0, birth: 2, death: 8 },
    { dim: 0, birth: 2, death: 8 },
    { dim: 1, birth: 2, death: 8 },
  ];
  assert.deepEqual(groupPairs(input), [
    { dim: 0, birth: 0, death: Infinity, count: 1 },
    { dim: 0, birth: 2, death: 8, count: 3 },
    { dim: 1, birth: 2, death: 8, count: 1 },
  ]);
});

test("isPairActive: half-open [birth, death) across boundaries, essential pairs, and slider extremes", () => {
  const finite: PersistencePair = { dim: 1, birth: 2, death: 8 };
  assert.equal(isPairActive(finite, MIN_VALUE), false);
  assert.equal(isPairActive(finite, 1), false);
  assert.equal(isPairActive(finite, 2), true, "active at exact birth");
  assert.equal(isPairActive(finite, DEFAULT_THRESHOLD), true);
  assert.equal(isPairActive(finite, 7), true);
  assert.equal(isPairActive(finite, 8), false, "inactive at exact death");
  assert.equal(isPairActive(finite, MAX_VALUE), false);

  const essential: PersistencePair = { dim: 0, birth: 1, death: Infinity };
  assert.equal(isPairActive(essential, 0), false);
  assert.equal(isPairActive(essential, 1), true);
  assert.equal(isPairActive(essential, MAX_VALUE), true);
  assert.equal(isPairActive(essential, 1e9), true);

  const zeroLen: PersistencePair = { dim: 0, birth: 3, death: 3 };
  assert.equal(isPairActive(zeroLen, 3), false);
});

test("vSublevelCells: edge and square counts on empty, single, diagonal, 2×2, boundary, and default grids", () => {
  // All pixels above threshold -> empty.
  const allMax = new Array<number>(GRID_SIZE * GRID_SIZE).fill(MAX_VALUE);
  assert.deepEqual(vSublevelCells(allMax, MIN_VALUE), { edges: [], squares: [] });

  // Single active pixel -> 0 edges, 0 squares.
  const single = [...allMax];
  single[5 * GRID_SIZE + 5] = 0;
  assert.deepEqual(vSublevelCells(single, 0), { edges: [], squares: [] });

  // Two diagonally adjacent pixels -> 0 edges, 0 squares (core V-construction property).
  const diag = [...allMax];
  diag[5 * GRID_SIZE + 5] = 2;
  diag[6 * GRID_SIZE + 6] = 2;
  assert.deepEqual(vSublevelCells(diag, 2), { edges: [], squares: [] });

  // 2×2 block at bottom-right boundary -> 4 edges, 1 square.
  const block = [...allMax];
  const last = GRID_SIZE - 1;
  block[(last - 1) * GRID_SIZE + (last - 1)] = 1;
  block[(last - 1) * GRID_SIZE + last] = 2;
  block[last * GRID_SIZE + (last - 1)] = 2;
  block[last * GRID_SIZE + last] = 3;
  // At threshold 2: 3 of 4 vertices active -> 2 edges, 0 squares.
  const at2 = vSublevelCells(block, 2);
  assert.equal(at2.edges.length, 2);
  assert.equal(at2.squares.length, 0);
  // At threshold 3: all 4 active -> 4 edges, 1 square at (14, 14).
  const at3 = vSublevelCells(block, 3);
  assert.equal(at3.edges.length, 4);
  assert.deepEqual(at3.squares, [{ r: last - 1, c: last - 1 }]);

  // Default image at extremes and default threshold.
  const def = defaultImage();
  assert.deepEqual(vSublevelCells(def, MIN_VALUE), { edges: [], squares: [] });

  // At t = 3: left ring has 28 vertices forming a 4-connected cycle -> 28 edges, 0 squares;
  // right diamond's 8 diagonal pixels contribute 0 edges and 0 squares.
  const defAt3 = vSublevelCells(def, DEFAULT_THRESHOLD);
  assert.equal(defAt3.edges.length, 28);
  assert.equal(defAt3.squares.length, 0);

  // At t = MAX_VALUE: full 16×16 grid has 2*16*15 = 480 edges and 15*15 = 225 squares.
  const defAtMax = vSublevelCells(def, MAX_VALUE);
  assert.equal(defAtMax.edges.length, 2 * GRID_SIZE * (GRID_SIZE - 1));
  assert.equal(defAtMax.squares.length, (GRID_SIZE - 1) * (GRID_SIZE - 1));
});

test("fmtValue: formats Infinity, zero/-zero, integers, and up to 3 decimal places", () => {
  assert.equal(fmtValue(Infinity), "∞");
  assert.equal(fmtValue(0), "0");
  assert.equal(fmtValue(-0), "0");
  assert.equal(fmtValue(7), "7");
  assert.equal(fmtValue(-3), "-3");
  assert.equal(fmtValue(1.5), "1.5");
  assert.equal(fmtValue(1.25), "1.25");
  assert.equal(fmtValue(1.1234), "1.123");
  assert.equal(fmtValue(1.1236), "1.124");
});

test("greyOpacity: endpoints, monotonicity, and clamping outside [MIN_VALUE, MAX_VALUE]", () => {
  assert.ok(Math.abs(greyOpacity(MIN_VALUE) - 0.82) < 1e-12);
  assert.ok(Math.abs(greyOpacity(MAX_VALUE) - 0.04) < 1e-12);
  assert.equal(greyOpacity(MIN_VALUE - 5), greyOpacity(MIN_VALUE));
  assert.equal(greyOpacity(MAX_VALUE + 5), greyOpacity(MAX_VALUE));
  for (let v = MIN_VALUE; v < MAX_VALUE; v++) {
    assert.ok(greyOpacity(v) > greyOpacity(v + 1), `opacity strictly decreases from ${v} to ${v + 1}`);
  }
});

test("scale: maps domain endpoints to panel endpoints for forward and inverted axes", () => {
  const x = scale(MIN_VALUE, MAX_VALUE, 38, 324);
  assert.equal(x(MIN_VALUE), 38);
  assert.equal(x(MAX_VALUE), 324);
  assert.equal(x((MIN_VALUE + MAX_VALUE) / 2), (38 + 324) / 2);

  const infVal = MAX_VALUE + 1.3;
  const y = scale(MIN_VALUE, infVal, 264, 26);
  assert.equal(y(MIN_VALUE), 264);
  assert.equal(y(infVal), 26);
  assert.ok(Math.abs(y(infVal / 2) - (264 + 26) / 2) < 1e-12);
});
