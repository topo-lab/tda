/**
 * Lines given by an angle or by a direction are built by the Rust crate's
 * `Line::from_angle` and `Line::new`, once: npm's fiberedBarcode and the
 * augmented arrangement return the barcodes and the lines the crate computes,
 * bit for bit. test/fixtures/two_parameter_lines/lines.json is written by
 * rust/tda-core/tests/two_parameter_lines.rs (which fails when the file is
 * not the crate's output): three presentations, 34 lines (22 given by an
 * angle from 0 to 90 degrees, 12 by a direction, most of them not a unit
 * vector), the crate's barcode for each presentation and line, and the
 * crate's point and unit direction for each line. Every double is the 16
 * hexadecimal digits of its bits.
 *
 * Checks:
 *  L1 fiberedBarcode, the lines as { point, angle } and { point, direction },
 *     one call for all lines: every pair, point and direction, bit for bit
 *  L2 one line per call gives the same bits
 *  L3 the augmented arrangement's fiberedBarcode gives the same bits
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';

import { load, fiberedBarcode } from '@topolab/tda';
import { augmentedArrangement } from '@topolab/tda/experimental';

await load();

const fixture = JSON.parse(readFileSync(new URL('./fixtures/two_parameter_lines/lines.json', import.meta.url), 'utf8'));
assert.equal(fixture.format, 'tda-wasm two-parameter lines, format 1');

/** The double whose bits are the 16 hexadecimal digits `h`. */
function double(h) {
  const view = new DataView(new ArrayBuffer(8));
  view.setBigUint64(0, BigInt(`0x${h}`));
  return view.getFloat64(0);
}

function bits(v) {
  const view = new DataView(new ArrayBuffer(8));
  view.setFloat64(0, v);
  return view.getBigUint64(0).toString(16).padStart(16, '0');
}

const lines = fixture.lines.map((l) => {
  const point = l.point.map(double);
  return l.angle !== undefined ? { point, angle: double(l.angle) } : { point, direction: l.direction.map(double) };
});
const presentations = fixture.presentations.map((p) => ({
  name: p.name,
  presentation: {
    xs: Float64Array.from(p.xs, double),
    ys: Float64Array.from(p.ys, double),
    generators: Uint32Array.from(p.generators),
    relations: Uint32Array.from(p.relations),
    offsets: Uint32Array.from(p.offsets),
    rows: Uint32Array.from(p.rows),
    degree: 0
  },
  barcodes: p.barcodes
}));

/** The barcode `got` along line `i` against the crate's, bit for bit. */
function same(got, barcodes, i, what) {
  assert.deepEqual(Array.from(got.pairs, bits), barcodes[i], `${what}, line ${i}: pairs`);
  assert.deepEqual([...got.point, ...got.direction].map(bits), fixture.built[i], `${what}, line ${i}: the line`);
}

test('L0: the fixture has angle lines and direction lines, and bars along them', () => {
  assert.equal(lines.filter((l) => 'angle' in l).length, 22);
  assert.equal(lines.filter((l) => 'direction' in l).length, 12);
  for (const p of presentations) assert.ok(p.barcodes.flat().length > lines.length, p.name);
});

test('L1: fiberedBarcode is the crate\'s, bit for bit, for angles and directions', () => {
  for (const { name, presentation, barcodes } of presentations) {
    fiberedBarcode(presentation, lines).forEach((b, i) => same(b, barcodes, i, name));
  }
});

test('L2: one line per call', () => {
  for (const { name, presentation, barcodes } of presentations) {
    lines.forEach((l, i) => same(fiberedBarcode(presentation, l), barcodes, i, name));
  }
});

test('L3: the augmented arrangement is the crate\'s, bit for bit', () => {
  for (const { name, presentation, barcodes } of presentations) {
    const a = augmentedArrangement(presentation);
    try {
      a.fiberedBarcode(lines).forEach((b, i) => same(b, barcodes, i, `${name}, arrangement`));
      same(a.fiberedBarcode(lines[9]), barcodes, 9, `${name}, arrangement, one line`);
    } finally {
      a.dispose();
    }
  }
});
