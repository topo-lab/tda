// Historical general-position fixtures from the planar exhaustive solver.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';

import { load, coupledAlphaComplex } from '@topolab/tda';

await load();

const here = dirname(fileURLToPath(import.meta.url));
const text = readFileSync(join(here, '..', 'rust', 'tda-core', 'tests', 'fixtures', 'coupled_alpha', 'cases.txt'), 'utf8');

const view = new DataView(new ArrayBuffer(8));
const fromHex = (h) => {
  view.setBigUint64(0, BigInt(`0x${h}`));
  return view.getFloat64(0);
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

test('generic planar clouds match the exhaustive binary128 reference within tolerance', () => {
  const generic = cases.filter(c => /^(uniform|translated)_/.test(c.name));
  assert.ok(generic.length === 13);
  for (const c of generic) {
    const out = coupledAlphaComplex({ coords: Float64Array.from(c.points), d: 2 },
      { colors: c.colors, maxSquaredRadius: c.cutoff, maxSimplexDim: c.maxdim });
    const reference = new Map(c.values.map((v, i) =>
      [c.vertices.slice(c.offsets[i], c.offsets[i + 1]).join(','), fromHex(v)]));
    assert.equal(out.filtrations.length, reference.size, c.name);
    for (let i = 0; i < out.filtrations.length; i++) {
      const ids = out.vertices.subarray(out.offsets[i], out.offsets[i + 1]).join(',');
      const r = reference.get(ids);
      assert.ok(Math.abs(out.filtrations[i] - r) <= 1e-11 * Math.max(1, r), c.name + ' ' + ids);
    }
  }
});

test('an infeasible triangle in the historical wide-exponent fixture is excluded', () => {
  const c = cases.find(row => row.name === 'scaled_11');
  const k = coupledAlphaComplex({ coords: Float64Array.from(c.points), d: 2 }, { colors: c.colors });
  // On mid(1,7) + t perp(7-1), sites 9 and 10 respectively require
  // t >= -0.107305 and t <= -0.225993 (outward-rounded rational bounds).
  for (let i = 0; i < k.filtrations.length; i++) {
    assert.notEqual(k.vertices.subarray(k.offsets[i], k.offsets[i + 1]).join(','), '1,4,7');
  }
});
