import { test } from 'node:test';
import assert from 'node:assert/strict';

import { readFileSync } from 'node:fs';
import { load, pointCloud, coupledAlphaComplex } from '@topolab/tda';

await load();

test('coupled alpha matches exact planar enumeration', () => {
  const path = new URL('./fixtures/chromatic_alpha/planar-rational.json', import.meta.url);
  for (const { points, colors, simplices } of JSON.parse(readFileSync(path, 'utf8'))) {
    const k = coupledAlphaComplex(pointCloud(points), { colors });
    const expected = new Map(simplices.map(([vertices, r]) => [vertices.join(','), r]));
    assert.equal(k.filtrations.length, expected.size);
    for (let i = 0; i < k.filtrations.length; i++) {
      const ids = k.vertices.subarray(k.offsets[i], k.offsets[i + 1]).join(',');
      const r = expected.get(ids);
      assert.ok(Math.abs(r - k.filtrations[i]) <= 1e-11 * r, ids);
    }
  }
});

test('an infeasible triangle in a wide-exponent cloud is excluded', () => {
  const points = [
    6.732593111228198e+18, 9.078112815041095e+18,
    2.831647570710629e-17, 4.241094046737999e-17,
    1.333408709615469e+20, 5.786414258182049e+19,
    4651333438232.541, 4410713785327.971,
    1.88374386401847e-11, 7.82913394505158e-11,
    99297.09925781935, 97724.88228045404,
    7.912423466332257e+24, 6.059812824241818e+23,
    5.1247471245005726e-08, 7.458218373358249e-10,
    60818074969574.81, 864423430291935.8,
    3.2677046908065674e-12, 8.524700021371245e-13,
    4.1371992114000026e-10, 9.076280072331429e-10,
    71974372211.84373, 81451851991.00525,
    85047.16630559415, 76713.04428949952,
    2.7069300250150264e+21, 3.44101978931576e+21,
  ];
  const colors = [1, 1, 0, 1, 0, 1, 1, 1, 0, 0, 1, 1, 0, 1];
  const k = coupledAlphaComplex({ coords: Float64Array.from(points), d: 2 }, { colors });
  // On mid(1,7) + t perp(7-1), sites 9 and 10 respectively require
  // t >= -0.107305 and t <= -0.225993 (outward-rounded rational bounds).
  for (let i = 0; i < k.filtrations.length; i++) {
    assert.notEqual(k.vertices.subarray(k.offsets[i], k.offsets[i + 1]).join(','), '1,4,7');
  }
});
