/**
 * coupledAlphaComplex through the built module against the C++ builder it
 * replaced: rust/tda-core/tests/fixtures/coupled_alpha/cases.txt, recorded
 * through the public API of a build of main at c1dc2de7 (the C++ builder in
 * binary128 `long double`; see the README there). Every call is repeated
 * here and must give the same arrays, every value bit, or the same refusal
 * (error type and message). rust/tda-core/tests/coupled_alpha.rs checks the
 * same file against the Rust core natively.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

import { load, coupledAlphaComplex } from '@topolab/tda-wasm';

await load();

const here = dirname(fileURLToPath(import.meta.url));
const text = readFileSync(join(here, '..', 'rust', 'tda-core', 'tests', 'fixtures', 'coupled_alpha', 'cases.txt'), 'utf8');

const view = new DataView(new ArrayBuffer(8));
const fromHex = (h) => {
  view.setBigUint64(0, BigInt(`0x${h}`));
  return view.getFloat64(0);
};
const toHex = (x) => {
  view.setFloat64(0, x);
  return view.getBigUint64(0).toString(16).padStart(16, '0');
};

function parse() {
  const lines = text.split('\n');
  assert.equal(lines[0], 'tda-wasm coupled alpha fixtures, format 1');
  const cases = [];
  let c = null;
  for (const line of lines.slice(1)) {
    if (line === '' || line.startsWith('#')) continue;
    const space = line.indexOf(' ');
    const key = space < 0 ? line : line.slice(0, space);
    const rest = space < 0 ? '' : line.slice(space + 1);
    const words = () => (rest === '' ? [] : rest.split(' '));
    if (key === 'case') c = { name: rest };
    else if (key === 'end') cases.push(c);
    else if (key === 'points') c.points = words().map(fromHex);
    else if (key === 'colors') c.colors = words().map(Number);
    else if (key === 'cutoff') c.cutoff = fromHex(rest);
    else if (key === 'maxdim') c.maxdim = Number(rest);
    else if (key === 'vertices') c.vertices = words().map(Number);
    else if (key === 'offsets') c.offsets = words().map(Number);
    else if (key === 'values') c.values = words();
    else if (key === 'error') {
      const s = rest.indexOf(' ');
      c.error = { type: rest.slice(0, s), message: rest.slice(s + 1) };
    } else if (key !== 'how') throw new Error(`unknown key ${key}`);
  }
  return cases;
}

const cases = parse();

test('the recorded calls give the recorded complexes, bit for bit, and the recorded refusals', () => {
  assert.equal(cases.length, 84);
  let simplices = 0;
  for (const c of cases) {
    const call = () =>
      coupledAlphaComplex({ coords: Float64Array.from(c.points), d: 2 }, { colors: c.colors, maxSquaredRadius: c.cutoff, maxSimplexDim: c.maxdim });
    if (c.error) {
      assert.throws(call, (e) => e.constructor.name === c.error.type && e.message === c.error.message, c.name);
      continue;
    }
    const out = call();
    assert.equal(out.scale, 'squaredRadius', c.name);
    assert.deepEqual(Array.from(out.vertices), c.vertices, `${c.name}: vertices`);
    assert.deepEqual(Array.from(out.offsets), c.offsets, `${c.name}: offsets`);
    assert.deepEqual(Array.from(out.filtrations, toHex), c.values, `${c.name}: value bits`);
    simplices += c.values.length;
  }
  assert.equal(simplices, 5154);
});
