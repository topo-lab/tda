import assert from 'node:assert/strict';
import { test } from 'node:test';
import * as t from '@topolab/tda';
import { prepareComplex } from '@topolab/tda/experimental';

const prepare = h => prepareComplex(t.alphaComplex(t.pointCloud([[0,0,0], [h,0,0], [h,h,0], [0,h,0]])));

test('prepared_after_error', async () => {
  await t.load();
  const a = prepare(1);
  try {
    for (const coeff of [2,4,3,2]) {
      if (coeff === 4) assert.throws(() => a.persistence({ coeff }), RangeError);
      else assert.deepEqual([...a.persistence({ coeff }).pairs[1]], [0.25, 0.5]);
    }
  } finally { a.dispose(); t.unload(); }
});

test('handle_after_unload', async () => {
  await t.load();
  const a = prepare(1);
  const copy = a.persistence();
  t.unload();
  await t.load();
  const b = prepare(2);
  try {
    assert.throws(() => a.persistence(), /disposed|invalid|unload/);
    assert.deepEqual([...b.persistence().pairs[1]], [1,2]);
    assert.deepEqual([...copy.pairs[1]], [0.25,0.5]);
  } finally { b.dispose(); t.unload(); }
});
