/**
 * Unit tests of the Getting started alpha example's pure helpers
 * (src/tda-docs/examples/alpha-example.ts).
 * Run by `npm run test:unit`.
 */
import { test } from "node:test";
import assert from "node:assert/strict";
import {
  CLOUD_PAD,
  CLOUD_RADIUS,
  CLOUD_SIZE,
  EXAMPLE_ROWS,
  INITIAL_T,
  TABLE_LIMIT,
  barsOf,
  cloudScale,
  exampleRows,
  fmt,
  niceTicks,
  persistenceOf,
  rowsForTable,
  tMaxFor,
  type Bar,
} from "../../src/tda-docs/examples/alpha-example.ts";

test("EXAMPLE_ROWS and exampleRows: 12 planar points inside CLOUD_RADIUS, returned as fresh copies", () => {
  assert.equal(EXAMPLE_ROWS.length, 12);
  assert.equal(INITIAL_T, 0.3);

  const a = exampleRows();
  const b = exampleRows();
  assert.equal(a.length, 12);
  assert.deepEqual(a, b);
  assert.notEqual(a, b);

  a[0]![0] = 42;
  assert.notEqual(EXAMPLE_ROWS[0]![0], 42);
  assert.notEqual(b[0]![0], 42);

  let maxCoord = 0;
  for (const row of EXAMPLE_ROWS) {
    assert.equal(row.length, 3);
    assert.equal(row[2], 0, "planar in z = 0");
    const c = Math.max(Math.abs(row[0]!), Math.abs(row[1]!));
    if (c > maxCoord) maxCoord = c;
    assert.ok(c <= CLOUD_RADIUS, `coordinate magnitude ${c} <= ${CLOUD_RADIUS}`);
  }
  assert.ok(Math.abs(maxCoord - 1.143) < 1e-12);
});

test("barsOf: converts flat pair arrays per dimension, longest first, essential first", () => {
  assert.deepEqual(barsOf([]), []);
  assert.deepEqual(barsOf([[], []]), []);

  // Single pair, multiple pairs with ties, essential bar, and trailing unpaired number ignored.
  const bars = barsOf([
    Float64Array.of(0, 0.066, 0, Infinity, 0, 0.086, 0, 0.066),
    Float64Array.of(0.088, 0.788, 99),
  ]);

  assert.deepEqual(bars, [
    { dim: 0, birth: 0, death: Infinity },
    { dim: 0, birth: 0, death: 0.086 },
    { dim: 0, birth: 0, death: 0.066 },
    { dim: 0, birth: 0, death: 0.066 },
    { dim: 1, birth: 0.088, death: 0.788 },
  ]);

  // Two essential bars in the same dimension do not crash or drop entries.
  const twoEss = barsOf([[0, Infinity, 0.1, Infinity, 0, 0.5]]);
  assert.equal(twoEss.length, 3);
  assert.equal(twoEss[0]!.death, Infinity);
  assert.equal(twoEss[1]!.death, Infinity);
  assert.equal(twoEss[2]!.death, 0.5);
});

test("fmt: formats Infinity, 0, -0, and five significant digits", () => {
  assert.equal(fmt(Infinity), "∞");
  assert.equal(fmt(0), "0");
  assert.equal(fmt(-0), "0");
  assert.equal(fmt(0.3), "0.3");
  assert.equal(fmt(0.08786725), "0.087867");
  assert.equal(fmt(0.7883927373), "0.78839");
  assert.equal(fmt(-1.143), "-1.143");
  assert.equal(fmt(100), "100");
});

test("niceTicks: round 1/2/5*10^k steps covering [0, max], safe on non-positive and non-finite inputs", () => {
  assert.deepEqual(niceTicks(0), [0]);
  assert.deepEqual(niceTicks(-1), [0]);
  assert.deepEqual(niceTicks(Number.NaN), [0]);
  assert.deepEqual(niceTicks(Number.POSITIVE_INFINITY), [0]);

  // Example tMax ≈ 0.90665 gives [0, 0.2, 0.4, 0.6, 0.8].
  const exampleTMax = 0.7883927373008658 * 1.15;
  assert.deepEqual(niceTicks(exampleTMax), [0, 0.2, 0.4, 0.6, 0.8]);
  assert.deepEqual(niceTicks(1), [0, 0.2, 0.4, 0.6, 0.8, 1]);
  assert.deepEqual(niceTicks(2), [0, 0.5, 1, 1.5, 2]);
  assert.deepEqual(niceTicks(4), [0, 1, 2, 3, 4]);

  for (const max of [0.005, 0.15, 0.90665, 1, 2.5, 12]) {
    const ticks = niceTicks(max);
    assert.equal(ticks[0], 0);
    assert.ok(ticks.length >= 2);
    const step = ticks[1]! - ticks[0]!;
    const mantissa = step / 10 ** Math.floor(Math.log10(step));
    assert.ok(
      [1, 2, 5, 10].some((m) => Math.abs(mantissa - m) < 1e-9),
      `step ${step} has round mantissa ${mantissa}`,
    );
    for (let i = 1; i < ticks.length; i++) {
      assert.ok(ticks[i]! > ticks[i - 1]!);
      assert.ok(Math.abs(ticks[i]! - ticks[i - 1]! - step) < 1e-9);
    }
    assert.ok(ticks[ticks.length - 1]! <= max * (1 + 1e-9));
    assert.ok(ticks[ticks.length - 1]! + step > max * (1 - 1e-9));
  }
});

test("tMaxFor: 1.15x largest finite death, falling back to 1 when no finite bars exist", () => {
  assert.equal(tMaxFor([]), 1);
  assert.equal(tMaxFor([{ dim: 0, birth: 0, death: Infinity }]), 1);
  assert.ok(
    Math.abs(
      tMaxFor([
        { dim: 0, birth: 0, death: Infinity },
        { dim: 0, birth: 0, death: 0.086 },
        { dim: 1, birth: 0.088, death: 0.788 },
      ]) -
        0.788 * 1.15,
    ) < 1e-12,
  );
});

test("cloudScale: maps origin to centre, y inverted, and keeps every ball up to tMax inside [pad, size - pad]", () => {
  const tMax = 0.7883927373008658 * 1.15;
  const sc = cloudScale(tMax);

  // Origin maps to the exact centre of the panel.
  assert.equal(sc.x(0), CLOUD_SIZE / 2);
  assert.equal(sc.y(0), CLOUD_SIZE / 2);

  // Domain ends ±(CLOUD_RADIUS + sqrt(tMax)) map to panel ends [CLOUD_PAD, CLOUD_SIZE - CLOUD_PAD].
  const domainHalf = CLOUD_RADIUS + Math.sqrt(tMax);
  assert.ok(Math.abs(sc.x(-domainHalf) - CLOUD_PAD) < 1e-12);
  assert.ok(Math.abs(sc.x(domainHalf) - (CLOUD_SIZE - CLOUD_PAD)) < 1e-12);
  assert.ok(Math.abs(sc.y(domainHalf) - CLOUD_PAD) < 1e-12);
  assert.ok(Math.abs(sc.y(-domainHalf) - (CLOUD_SIZE - CLOUD_PAD)) < 1e-12);

  // Ball radius at t = 0 and negative t is 0; at t = tMax every example point's ball stays inside [pad, size - pad].
  assert.equal(sc.radius(0), 0);
  assert.equal(sc.radius(-0.5), 0);
  const rMax = sc.radius(tMax);
  assert.ok(Math.abs(rMax - Math.sqrt(tMax) * sc.s) < 1e-12);
  for (const [px, py] of EXAMPLE_ROWS) {
    const cx = sc.x(px!);
    const cy = sc.y(py!);
    assert.ok(cx - rMax >= CLOUD_PAD - 1e-12, "left edge unclipped");
    assert.ok(cx + rMax <= CLOUD_SIZE - CLOUD_PAD + 1e-12, "right edge unclipped");
    assert.ok(cy - rMax >= CLOUD_PAD - 1e-12, "top edge unclipped");
    assert.ok(cy + rMax <= CLOUD_SIZE - CLOUD_PAD + 1e-12, "bottom edge unclipped");
  }

  // Edge case: tMax = 0 still maps ±CLOUD_RADIUS to panel ends.
  const scZero = cloudScale(0);
  assert.ok(Math.abs(scZero.x(-CLOUD_RADIUS) - CLOUD_PAD) < 1e-12);
  assert.ok(Math.abs(scZero.x(CLOUD_RADIUS) - (CLOUD_SIZE - CLOUD_PAD)) < 1e-12);
  assert.equal(scZero.radius(0), 0);
});

test("persistenceOf and rowsForTable: preserves chart order up to limit, otherwise keeps longest bars", () => {
  assert.equal(persistenceOf({ dim: 0, birth: 0, death: Infinity }), Number.POSITIVE_INFINITY);
  assert.ok(Math.abs(persistenceOf({ dim: 1, birth: 0.2, death: 0.9 }) - 0.7) < 1e-12);

  const small: Bar[] = [
    { dim: 0, birth: 0, death: 0.1 },
    { dim: 1, birth: 0.2, death: 0.9 },
  ];
  assert.strictEqual(rowsForTable(small), small);
  assert.equal(TABLE_LIMIT, 50);

  // When exceeding limit, returns top `limit` bars by persistence (essential first) without mutating input.
  const many: Bar[] = Array.from({ length: 55 }, (_, i) => ({
    dim: i % 2,
    birth: 0,
    death: i === 54 ? Infinity : (i + 1) * 0.01,
  }));
  const snapshot = [...many];
  const top = rowsForTable(many);
  assert.equal(top.length, TABLE_LIMIT);
  assert.deepEqual(many, snapshot, "input not mutated");
  assert.equal(top[0]!.death, Infinity);
  assert.ok(Math.abs(top[1]!.death - 0.54) < 1e-12);
  assert.ok(Math.abs(top[TABLE_LIMIT - 1]!.death - 0.06) < 1e-12);
});
