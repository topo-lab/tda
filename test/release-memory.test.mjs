// Oversized finite diagrams must refuse before allocation, and a refused
// request must not poison the loaded instance. No approximate fallback.
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { load, diagramWasserstein } from '@topolab/tda';
await load();

test('diagram Wasserstein guards its dense cost limit and remains usable', () => {
  const d = new Float64Array(24000);
  for (let i = 0; i < 12000; i++) { d[2 * i] = i; d[2 * i + 1] = i + 1; }
  assert.throws(() => diagramWasserstein(d, d, { order: 2 }),
    { name: 'RangeError', message: /^input too large: diagramWasserstein needs 144024001 cost entries, above the limit of 16777216 / });
  assert.equal(diagramWasserstein([0, 1], [0, 1], { order: 2 }).distance, 0);
  assert.ok(Number.isFinite(diagramWasserstein(d, [], { order: 2 }).distance));
});
